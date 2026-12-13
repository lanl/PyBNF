"""The bngsim network-free model: BngsimNfModel (NFsim / RuleMonkey sessions).

Executes BNGL network-free action lines in-process via bngsim's XML-backed
session API, carrying a live session across actions and re-deriving parameters
from the PSet. Reads the bngsim package + capability flags through the _runtime
seam (ADR-0018); delegates result conversion to BngsimModel.
"""


import copy
import logging
import os
import re
import shutil
import xml.etree.ElementTree as ElementTree
from types import SimpleNamespace

import numpy as np

from . import _runtime
from ..data import Data
from ..printing import PybnfError
from ..pset import Model, _stage_and_rewrite_tfun_files
from .._seed import resolve_action_seed
from .net_model import BngsimModel, _require_continuation_start
from .parsing import (
    _collapse_action_line_continuations,
    _parse_simulate_action,
    _parse_parameter_scan_action,
    _parse_set_parameter,
    _parse_set_concentration_nf,
    _parse_add_concentration,
    _is_reset_concentrations,
    _is_reset_parameters,
    _is_save_parameters,
    _snapshot_label,
)
from .expressions import (
    action_flag,
    _bngl_failure,
    _bngl_value,
    _eval_numeric,
    _build_mutant_param_set,
    _bngl_forward_references,
    _evaluate_bngl_params,
    _parse_bngl_param_block,
)
from .scan import _resolve_scan_points
from .grid import describe_action, scan_output_grid, simulate_output_grid
from .output import _write_saved_action_outputs
from .classification import (
    _normalize_nf_action_method,
    _nf_session_backend_for_method,
    _normalize_session_timeout,
    _create_nf_session,
    _destroy_nf_session,
    _first_nf_action_method,
    missing_bngsim_nf_action_support,
)


logger = logging.getLogger(__name__)



def _xml_global_function_ids(xml_path):
    """The ids of the global functions (``ListOfFunctions``) in a BioNetGen XML file."""
    ids = set()
    for element in ElementTree.parse(xml_path).getroot().iter():
        if element.tag.rsplit('}', 1)[-1] == 'ListOfFunctions':
            ids.update(child.get('id') for child in element
                       if child.tag.rsplit('}', 1)[-1] == 'Function')
    return ids


def _action_number(value):
    """A number of a network-free action, read as BNGL arithmetic, as the ``.net`` bridge reads
    it (:func:`~pybnf.bngsim_model.expressions._eval_numeric`)."""
    return _eval_numeric(str(value))

class BngsimNfModel(Model):
    """In-process network-free simulation using bngsim's XML-backed session API."""

    def __init__(
        self,
        name,
        acts,
        suffs,
        mutants,
        xml_path,
        bngl_model_lines=None,
        split_line_index=None,
        param_names=(),
        source_dir=None,
        protocol=(),
        save_files=False,
    ):
        if not _runtime.BNGSIM_AVAILABLE:
            raise RuntimeError('bngsim is not available')

        self.name = name
        self.actions = acts
        self.suffixes = suffs
        self.mutants = mutants
        self._xml_path = xml_path
        self._bngl_model_lines = list(bngl_model_lines) if bngl_model_lines is not None else None
        self._split_line_index = split_line_index
        self._source_dir = source_dir
        self._protocol = list(protocol)
        self.save_files = save_files
        self.param_names = tuple(param_names)
        self.param_set = None
        self.bng_command = ''
        self._default_nf_method = _first_nf_action_method(acts)
        missing_nf_support = missing_bngsim_nf_action_support(acts)
        if missing_nf_support:
            raise RuntimeError(
                'bngsim does not provide {} support'.format(', '.join(missing_nf_support))
            )

        if bngl_model_lines is not None:
            self._param_exprs = _parse_bngl_param_block(bngl_model_lines)
        else:
            self._param_exprs = []
        self._function_params = self._parameters_written_as_functions()
        self._refuse_actions_that_set_a_function()

    def _parameters_written_as_functions(self):
        """The parameters of the block that BNG2.pl wrote into the XML as global functions.

        BNG2.pl writes a parameter whose definition reads a name defined below it, or reads
        such a parameter, as a function of the names it reads (#1096). The session evaluates
        it from the parameters set into it, and has no parameter of that name to set. The
        XML says which they are; it is read only when some definition reads a name defined
        below it, since otherwise there are none.
        """
        if not _bngl_forward_references(self._param_exprs, given=self.param_names):
            return frozenset()
        names = {name for name, _ in self._param_exprs}
        return frozenset(_xml_global_function_ids(self._xml_path) & names)

    def _cannot_set_a_function(self, name, setter):
        """The refusal for ``setter`` setting ``name``, which the XML holds as a function."""
        return PybnfError(
            f'Model {self.name}: {setter} sets {name}, which BNG2.pl wrote into the '
            f'network-free XML as a function, not a parameter, because its definition reads '
            f'a name defined below it in the parameters block (directly or through another '
            f'parameter). bngsim cannot set a function, so the value would be ignored. Move '
            f'the definition of {name} below the definitions it reads.')

    def _refuse_actions_that_set_a_function(self):
        """Refuse, at load, an action or condition that sets a parameter the XML holds as a
        function. :meth:`_build_nf_param_overrides` refuses any other setter when it runs."""
        if not self._function_params:
            return
        for action_line in self.actions:
            line = _collapse_action_line_continuations(action_line).strip()
            target = re.match(r'setParameter\s*\(\s*["\'](\w+)["\']', line)
            target = target.group(1) if target else (
                (_parse_parameter_scan_action(line) or {}).get('parameter'))
            if target in self._function_params:
                raise self._cannot_set_a_function(target, f'the action {line}')
        for mut in self.mutants:
            for mutation in mut:
                if mutation.name in self._function_params:
                    raise self._cannot_set_a_function(
                        mutation.name, f"the condition with suffix '{mut.suffix}'")

    def copy_with_param_set(self, pset):
        """Return a shallow copy with the requested parameter set."""
        newmodel = copy.copy(self)
        newmodel.param_set = pset
        return newmodel

    def _resolve_action_seed(self, *, explicit_seed, action_index, suffix, method):
        """Apply the stochastic_seed policy to one NF/RM action.

        Always returns an int. Under `random*` policies with no honored
        explicit seed, materializes one fresh `secrets.randbits(31)` so that
        callers using arithmetic like `(seed + i)` for per-scan-point
        variation keep working.
        """
        seed_value, overridden, policy = resolve_action_seed(
            self, explicit_seed=explicit_seed, action_index=action_index,
            suffix=suffix, method=method)
        if overridden:
            logger.debug(
                "BngsimNfModel %s action #%d (suffix=%r): overrode explicit BNGL "
                "seed=%s under stochastic_seed=%s",
                self.name, action_index, suffix, explicit_seed, policy,
            )
        if seed_value is None:
            import secrets
            seed_value = secrets.randbits(31) or 1
        return seed_value

    def _initial_param_inputs(self):
        """Return the current PSet as direct parameter inputs for BNGL re-evaluation."""
        if self.param_set is None:
            return {}
        return {
            pname: float(self.param_set[pname])
            for pname in self.param_set.keys()
        }

    def _build_nf_param_overrides(self, input_overrides=None):
        """Compute parameter overrides to apply before network-free initialization."""
        if input_overrides is None:
            input_overrides = self._initial_param_inputs()

        for name in input_overrides:
            if name in self._function_params:
                raise self._cannot_set_a_function(name, 'a value given to the simulation')

        if self._param_exprs:
            values = _evaluate_bngl_params(self._param_exprs, input_overrides)
            # The legacy __FREE tokens are parameters of the XML too: model_text writes them
            # at the top of the parameters block. A seed count or a rate law may read one
            # directly (#874), and so may a parameter BNG2.pl wrote as a function (#1096), so
            # each token is set, not only the parameters the block derives from it.
            values.update({token: float(input_overrides[token]) for token in self.param_names
                           if token in input_overrides and token not in values})
            return values

        return {
            pname: float(input_overrides[pname])
            for pname in input_overrides
        }

    def _apply_param_overrides(self, nfsim, param_overrides):
        """Apply all known parameter overrides to one network-free session.

        A parameter BNG2.pl wrote into the XML as a function (#1096) is not set: the session
        evaluates it from the parameters it reads, which are.
        """
        try:
            if hasattr(nfsim, 'clear_param_overrides'):
                nfsim.clear_param_overrides()
        except Exception:
            logger.debug('BngsimNfModel: could not clear previous NF parameter overrides')

        for pname, pval in param_overrides.items():
            if pname in self._function_params:
                continue
            try:
                nfsim.set_param(pname, pval)
            except Exception:
                logger.debug(
                    'BngsimNfModel: could not set NF parameter %s=%s',
                    pname,
                    pval,
                )

    def _run_nf_parameter_scan(self, ps_params, current_param_inputs, action_index=0,
                               timeout=None):
        """Execute one NF parameter_scan() action using one short session per point."""
        method = _normalize_nf_action_method(ps_params.get('method', 'nf'))
        session_backend = _nf_session_backend_for_method(method)
        scan_timeout = _normalize_session_timeout(timeout, session_backend)

        param_name = ps_params.get('parameter', '')
        # Every number of the action read as BNGL arithmetic, as the .net bridge reads it;
        # plain float() refused t_start=>"4/2" with a ValueError the run did not name.
        scan_where = describe_action(self._grid_label(), ps_params, 'parameter_scan')
        t_start = _action_number(ps_params.get('t_start', 0))
        # BNG2.pl runs simulate at each scan point, which requires t_end without sample_times
        # (grid.py); it used to default to 100 here. The step count only spaces the samples
        # before the final state each point records, and keeps its default.
        # Explicit output times ride through the bngsim session API
        # (NfsimSession/RuleMonkeySession.simulate(sample_times=...), bngsim >= 0.9.52 --
        # PyBNF #427 / bngsim #184): with sample_times, each point runs on the times a network
        # method's would (grid.sample_time_rows), from t_start, as the network-based scan path
        # does (net_model._resolve_scan_settings). It used to start at the first listed time
        # (#872).
        sample_times, t_end = scan_output_grid(
            ps_params, scan_where, t_start=t_start, evaluate=_action_number)
        n_steps = int(_action_number(ps_params.get('n_steps', 1)))
        suffix = ps_params.get('suffix', 'param_scan')
        print_funcs = action_flag(ps_params.get('print_functions', 0), 'print_functions',
                                  scan_where)
        gml = ps_params.get('gml')
        gml_int = int(_action_number(gml)) if gml is not None else None

        explicit_seed = (int(_action_number(ps_params['seed'])) if 'seed' in ps_params
                         else None)
        scan_base_seed = self._resolve_action_seed(
            explicit_seed=explicit_seed,
            action_index=action_index,
            suffix=suffix,
            method=method,
        )

        points = _resolve_scan_points(ps_params)
        obs_names = []
        expr_names = []
        rows = []

        for i, value in enumerate(points):
            point_inputs = dict(current_param_inputs)
            if param_name:
                point_inputs[param_name] = float(value)
            point_param_overrides = self._build_nf_param_overrides(point_inputs)
            point_seed = (scan_base_seed + i) % (2**31)

            nfsim = _create_nf_session(session_backend, self._xml_path, molecule_limit=gml_int)
            try:
                self._apply_param_overrides(nfsim, point_param_overrides)
                nfsim.initialize(point_seed)
                sim_kwargs = {}
                if scan_timeout is not None:
                    sim_kwargs['timeout'] = scan_timeout
                if sample_times is not None:
                    result = nfsim.simulate(sample_times=sample_times, **sim_kwargs)
                else:
                    result = nfsim.simulate(t_start, t_end, n_steps + 1, **sim_kwargs)
                row, row_obs, row_expr = BngsimModel._scan_result_to_row(
                    result, value, print_functions=print_funcs)
                if len(obs_names) == 0:
                    obs_names = row_obs
                    expr_names = row_expr
                rows.append(row)
            finally:
                _destroy_nf_session(nfsim)

        if rows:
            arr = np.vstack(rows)
        else:
            arr = np.zeros((0, 1))

        headers = [param_name] + obs_names + expr_names
        return {suffix: Data.from_columns(arr, headers)}

    @staticmethod
    def _result_to_data(result, print_functions=False):
        """Convert a bngsim Result to a PyBNF Data object."""
        return BngsimModel._build_data(result, print_functions=print_functions)

    def enable_output_sensitivities(self, *, params=None, ic=None):
        """Refuse the gradient path: network-free models have no forward sensitivities.

        Forward output sensitivities are a deterministic-ODE capability; an
        NFsim/RuleMonkey model can never provide them (#447). Surface that as an
        actionable PyBNF-level error rather than letting a gradient-based fit
        start against a model that cannot supply ∂g/∂θ.
        """
        raise PybnfError(
            "Model %s is network-free (NFsim/RuleMonkey); forward output "
            "sensitivities require deterministic ODE integration and are "
            "unavailable. Run a gradient-free fit for this model." % self.name
        )

    def execute(self, folder, filename, timeout, with_mutants=True):
        """Execute all NF actions in-process using XML-backed network-free sessions.

        Iterates the model's actions, dispatching each to the matching handler
        (parameter_scan / simulate / set_parameter / setConcentration /
        addConcentration / save_/reset_parameters). The live network-free session
        is carried across actions in ``sess`` and torn down in the ``finally``;
        the per-action handlers mutate ``sess`` in place so cleanup always sees
        the current session, even if a simulation raises mid-action.
        """
        ds = {}
        current_param_inputs = self._initial_param_inputs()
        current_param_overrides = self._build_nf_param_overrides(current_param_inputs)
        # saveParameters snapshots by label (None: the default slot, which starts as the
        # parameters this run was given); a labelled reset needs its own save first (#830).
        saved_param_inputs = {None: dict(current_param_inputs)}
        # ``time`` is the model time as BNG2.pl keeps it: 0 at the start, the end of each run.
        sess = SimpleNamespace(nfsim=None, method=None, gml=None, time=0.0)
        self._pybnf_current_action_info = None

        # Bootstrap seed for sessions that need to be lazily started by a
        # setConcentration / addConcentration action before any simulate runs.
        # action_index=-1 distinguishes this seed from real action seeds.
        bootstrap_seed = self._resolve_action_seed(
            explicit_seed=None,
            action_index=-1,
            suffix='_bootstrap',
            method='nf',
        )

        try:
            for action_index, action_line in enumerate(self.actions):
                line = _collapse_action_line_continuations(action_line).strip()
                if not line or line.startswith('#'):
                    continue

                self._pybnf_current_action_info = {
                    'action_index': action_index,
                    'action_line': line,
                }

                ps_params = _parse_parameter_scan_action(line)
                if ps_params is not None:
                    # Off-diagonal cross-product pruning (#484): skip a dose-response scan
                    # whose (action, condition) pair no consumer reads.
                    if self._emit_skip(ps_params.get('suffix', 'param_scan')):
                        continue
                    ds.update(self._run_nf_parameter_scan(
                        ps_params,
                        current_param_inputs,
                        action_index=action_index,
                        timeout=timeout,
                    ))
                    continue

                sim_params = _parse_simulate_action(line)
                if sim_params is not None:
                    # Off-diagonal cross-product pruning (#484): skip a simulate whose
                    # (action, condition) pair no consumer reads. _emit_context_suffix is
                    # '' for the base run and the mutant's suffix on its copy; an
                    # unregistered <name>_preequil phase is never pruned (Model._emit_skip).
                    if self._emit_skip(sim_params.get('suffix', 'time_course')):
                        continue
                    self._nf_simulate_action(
                        sim_params, sess, current_param_overrides, ds, action_index, timeout)
                    continue

                sp = _parse_set_parameter(line)
                if sp is not None:
                    param_name, param_value = sp
                    current_param_inputs[param_name] = float(param_value)
                    current_param_overrides = self._build_nf_param_overrides(current_param_inputs)
                    if sess.nfsim is not None:
                        self._apply_param_overrides(sess.nfsim, current_param_overrides)
                    continue

                sc = _parse_set_concentration_nf(line)
                if sc is not None:
                    self._nf_set_concentration_action(
                        sc, sess, current_param_overrides, bootstrap_seed)
                    continue

                ac = _parse_add_concentration(line)
                if ac is not None:
                    self._nf_add_concentration_action(
                        ac, sess, current_param_overrides, bootstrap_seed)
                    continue

                if _is_save_parameters(line):
                    saved_param_inputs[_snapshot_label(line)] = dict(current_param_inputs)
                    continue

                if _is_reset_parameters(line):
                    label = _snapshot_label(line)
                    if label not in saved_param_inputs:
                        raise PybnfError(
                            "Model %s: the action %s restores parameters saved under the label "
                            "'%s', but no saveParameters(\"%s\") runs before it."
                            % (self.name, line, label, label))
                    current_param_inputs = dict(saved_param_inputs[label])
                    current_param_overrides = self._build_nf_param_overrides(current_param_inputs)
                    if sess.nfsim is not None:
                        self._apply_param_overrides(sess.nfsim, current_param_overrides)
                    continue

                if _is_reset_concentrations(line):
                    # BioNetGen's resetConcentrations() returns to the seed species (nothing
                    # can have redefined the default snapshot here: saveConcentrations is
                    # classified network-only, so a model that saves one never reaches this
                    # bridge). A network-free session has no way back to its seed, so end it;
                    # the next action starts a fresh one from the seed species under the
                    # parameters then in force, as a synthesized experiment must (#875). A
                    # labelled reset has no snapshot here to restore and is refused.
                    if _snapshot_label(line) is not None:
                        raise PybnfError(
                            "Model %s: the network-free bridge cannot run %s: it keeps no "
                            "labelled species snapshot, and no saveConcentrations can run on it. "
                            "Use bngl_backend = bionetgen for this model." % (self.name, line))
                    _destroy_nf_session(sess.nfsim)
                    sess.nfsim, sess.method, sess.gml = None, None, None
                    # A session a setConcentration starts after the reset is seeded for this
                    # point in the action list, so two experiments never share a stream.
                    bootstrap_seed = self._resolve_action_seed(
                        explicit_seed=None,
                        action_index=action_index,
                        suffix='_bootstrap',
                        method='nf',
                    )
                    continue

                if line and not re.match(r'\s*(begin|end)\s+actions', line):
                    logger.debug("BngsimNfModel: skipping unsupported action: %s", line)
        except Exception as exc:
            self._report_nf_failure(exc, folder, filename, timeout)
        finally:
            _destroy_nf_session(sess.nfsim)

        if self.save_files:
            _write_saved_action_outputs(folder, filename, self.suffixes, ds)

        if with_mutants:
            self._run_nf_mutants(folder, filename, timeout, ds)

        return ds

    def _start_nf_session(self, seed_value, gml_value, method, param_overrides):
        """Create, parameter-override, and initialize a network-free session."""
        session_backend = _nf_session_backend_for_method(method)
        sim = _create_nf_session(session_backend, self._xml_path, molecule_limit=gml_value)
        self._apply_param_overrides(sim, param_overrides)
        sim.initialize(seed_value)
        return sim

    def _grid_label(self):
        """The model name a grid refusal gives (grid.py); a test double built without
        ``__init__`` has none, and is named by its class."""
        return getattr(self, 'name', type(self).__name__)

    def _nf_simulate_action(self, sim_params, sess, current_param_overrides, ds,
                            action_index, timeout):
        """Run one simulate() action, starting or switching the NF session as needed.

        Mutates ``sess`` (nfsim/method/gml) in place so the caller's ``finally``
        tears down the live session even if ``simulate()`` raises, and stores the
        result in ``ds`` under the action's suffix.
        """
        method = _normalize_nf_action_method(sim_params.get('method', 'nf'))

        # Explicit output times now ride through the bngsim session API
        # (NfsimSession/RuleMonkeySession.simulate(sample_times=...), bngsim >= 0.9.52 --
        # PyBNF #427 / bngsim #184): the new-era experiment: surface outputs at exactly the
        # data's independent-variable points, which the objective matches by ivar. When
        # present, sample_times overrides the uniform t_start/t_end/n_steps grid.
        sim_where = describe_action(self._grid_label(), sim_params)
        t_start = _action_number(sim_params.get('t_start', 0))
        if 't_start' in sim_params and action_flag(sim_params.get('continue', 0), 'continue',
                                                   sim_where):
            _require_continuation_start(
                describe_action(self._grid_label(), sim_params), t_start,
                getattr(sess, 'time', 0.0))
        # The output grid by BNG2.pl's NFsim rules (grid.py): n_steps and t_end > t_start are
        # required unless sample_times (a bngsim extension) gives the grid. These used to
        # default to 100 steps and t_end = 100. A sample_times grid has the times a network
        # method's would (grid.sample_time_rows): it starts at t_start, which the session's
        # clock advances from, and ends at t_end when the action gives one. It used to start
        # at the first listed time, reporting the initial state there (#872).
        sample_times, t_end, n_steps = simulate_output_grid(
            sim_params, describe_action(self._grid_label(), sim_params), method,
            t_start=t_start, evaluate=_action_number)
        print_funcs = action_flag(sim_params.get('print_functions', 0), 'print_functions',
                                  sim_where)
        suffix = sim_params.get('suffix', 'time_course')
        gml = sim_params.get('gml')
        gml_int = int(_action_number(gml)) if gml is not None else None
        explicit_seed = (int(_action_number(sim_params['seed'])) if 'seed' in sim_params
                         else None)
        action_seed = self._resolve_action_seed(
            explicit_seed=explicit_seed,
            action_index=action_index,
            suffix=suffix,
            method=method,
        )

        if sess.nfsim is None:
            sess.nfsim = self._start_nf_session(action_seed, gml_int, method, current_param_overrides)
            sess.method = method
            sess.gml = gml_int
        elif method != sess.method:
            logger.warning(
                "BngsimNfModel: switching network-free backends from %s to %s; "
                "simulator state cannot be transferred",
                sess.method,
                method,
            )
            _destroy_nf_session(sess.nfsim)
            sess.nfsim = self._start_nf_session(action_seed, gml_int, method, current_param_overrides)
            sess.method = method
            sess.gml = gml_int
        elif gml_int is not None and gml_int != sess.gml:
            sess.nfsim.set_molecule_limit(gml_int)
            sess.gml = gml_int

        sim_kwargs = {}
        nf_timeout = _normalize_session_timeout(
            timeout, _nf_session_backend_for_method(method),
        )
        if nf_timeout is not None:
            sim_kwargs['timeout'] = nf_timeout
        self._pybnf_current_action_info.update({
            'method': method,
            'suffix': suffix,
            'seed': action_seed,
            't_start': t_start,
            't_end': t_end,
            'n_steps': n_steps,
            'gml': gml_int,
        })
        if sample_times is not None:
            result = sess.nfsim.simulate(sample_times=sample_times, **sim_kwargs)
        else:
            result = sess.nfsim.simulate(t_start, t_end, n_steps + 1, **sim_kwargs)
        ds[suffix] = self._result_to_data(result, print_functions=print_funcs)
        sess.time = float(t_end) if t_end is not None else sess.time

    def _nf_set_concentration_action(self, sc, sess, current_param_overrides, bootstrap_seed):
        """Apply one setConcentration() action, lazily starting a session if needed.

        Resolves the target count (literal, current parameter override, or a
        session parameter), then adds molecules to reach it. Decreases are not
        supported by the bridge and are warned-and-skipped.
        """
        species_pattern, expr_text = sc
        if sess.nfsim is None:
            sess.method = sess.method or self._default_nf_method
            sess.nfsim = self._start_nf_session(bootstrap_seed, sess.gml, sess.method,
                                                current_param_overrides)

        if expr_text in current_param_overrides:
            count = int(round(current_param_overrides[expr_text]))
        else:
            # BNGL arithmetic over the current parameters ("2*10^3", "L0*f"), as BNG2.pl reads a
            # quoted argument. A bare name the parameters block does not hold may still be a
            # session parameter. Anything else used to log a warning and skip the action,
            # which left the species at its old count with no error.
            try:
                count = int(round(_bngl_value(expr_text, current_param_overrides)))
            except ValueError as exc:
                value = None
                if re.fullmatch(r'[A-Za-z_]\w*', expr_text):
                    try:
                        value = float(sess.nfsim.get_parameter(expr_text))
                    except Exception:
                        value = None
                if value is None:
                    raise _bngl_failure(
                        exc, 'Model %s: setConcentration("%s", "%s") cannot be evaluated: %s'
                        % (self.name, species_pattern, expr_text, exc)) from exc
                count = int(round(value))

        mol_type = species_pattern.split('(')[0]
        current = sess.nfsim.get_molecule_count(mol_type)
        to_add = count - current
        if to_add < 0:
            logger.warning(
                "BngsimNfModel: cannot decrease %s from %d to %d with the current bridge; leaving state unchanged",
                mol_type,
                current,
                count,
            )
            return
        if to_add > 0:
            sess.nfsim.add_molecules(mol_type, to_add)

    def _nf_add_concentration_action(self, ac, sess, current_param_overrides, bootstrap_seed):
        """Apply one addConcentration() action, lazily starting a session if needed."""
        species_pattern, delta = ac
        if sess.nfsim is None:
            sess.method = sess.method or self._default_nf_method
            sess.nfsim = self._start_nf_session(bootstrap_seed, sess.gml, sess.method,
                                                current_param_overrides)
        mol_type = species_pattern.split('(')[0]
        to_add = int(round(delta))
        if to_add > 0:
            sess.nfsim.add_molecules(mol_type, to_add)

    def _report_nf_failure(self, exc, folder, filename, timeout):
        """Write a failure report for an exception raised during NF execution, then
        re-raise. A bngsim ``SimulationTimeout`` is surfaced as
        ``FailedSimulationError``; any other exception propagates unchanged. This
        method never returns normally.
        """
        from ..pset import FailedSimulationError
        from .._bngsim_failure import write_failure_report
        write_failure_report(
            folder, filename,
            backend='bngsim-nf',
            bngsim_version=_runtime.BNGSIM_VERSION,
            model=self,
            exception=exc,
            input_path=getattr(self, '_xml_path', None),
            action_info=getattr(self, '_pybnf_current_action_info', None),
        )
        if isinstance(exc, _runtime.bngsim.SimulationTimeout):
            logger.warning(
                "BngsimNfModel %s: wall_time_sim=%s exceeded at %.3fs",
                self.name,
                getattr(exc, 'timeout', timeout),
                float(getattr(exc, 'elapsed', 0.0) or 0.0),
            )
            raise FailedSimulationError(str(exc)) from exc
        raise exc

    def _run_nf_mutants(self, folder, filename, timeout, ds):
        """Execute each mutant model and merge its outputs into ``ds`` (suffixed)."""
        for mut in self.mutants:
            # Off-diagonal cross-product pruning (#484): skip a condition mutant entirely
            # when no action pairs with it. A no-op when emit_suffixes is unset.
            if self.emit_suffixes is not None and not any(
                    (s[1] + mut.suffix) in self.emit_suffixes for s in self.suffixes):
                continue
            logger.debug('Working on mutant %s', mut.suffix)
            mut_model = self._get_mutant_model_nf(mut)
            # The mutant runs under its own condition suffix (keys its emit-set lookups by
            # <action suffix><mut.suffix>); shares emit_suffixes via copy.copy.
            mut_model._emit_context_suffix = mut.suffix
            mut_data = mut_model.execute(
                folder,
                filename + mut.suffix,
                timeout,
                with_mutants=False,
            )
            for suff in mut_data:
                ds[suff + mut.suffix] = mut_data[suff]
            logger.debug('Finished mutant %s', mut.suffix)

    def _get_mutant_model_nf(self, mut):
        """Create a mutant copy with a mutated parameter set."""
        mut_model = copy.copy(self)
        mut_model.param_set = _build_mutant_param_set(
            self.param_set, mut, getattr(self, '_engine_model', None))
        return mut_model

    def _saved_bngl_text(self):
        """Build a runnable BNGL copy for export/debugging when source text is available."""
        if (
            self._bngl_model_lines is None or
            self._split_line_index is None or
            self.param_set is None
        ):
            return None

        param_text_lines = [
            f'{k} {str(self.param_set[k])}'
            for k in self.param_names
        ]
        action_lines = ['begin actions\n'] + list(self.actions) + ['end actions']
        protocol_lines = []
        if self._protocol:
            protocol_lines = ['begin protocol\n'] + list(self._protocol) + ['end protocol\n']
        all_lines = (
            self._bngl_model_lines[:self._split_line_index] +
            param_text_lines +
            self._bngl_model_lines[self._split_line_index:] +
            protocol_lines +
            action_lines
        )
        return '\n'.join(all_lines) + '\n'

    def save(self, file_prefix, **kwargs):
        """Save the generated XML plus a runnable BNGL copy when possible."""
        del kwargs
        if self._xml_path and os.path.isfile(self._xml_path):
            shutil.copyfile(self._xml_path, file_prefix + '.xml')

        text = self._saved_bngl_text()
        if text is None:
            return

        text = _stage_and_rewrite_tfun_files(
            text,
            self._source_dir,
            os.path.dirname(file_prefix),
        )
        with open(file_prefix + '.bngl', 'w') as f:
            f.write(text)

    def save_all(self, file_prefix):
        """Save the current model and all mutant exports."""
        self.save(file_prefix)
        for mut in self.mutants:
            self._get_mutant_model_nf(mut).save(file_prefix + mut.suffix)

    def __getstate__(self):
        """Support pickling for worker processes."""
        return self.__dict__.copy()

    def __setstate__(self, state):
        """Restore from pickle."""
        self.__dict__.update(state)

