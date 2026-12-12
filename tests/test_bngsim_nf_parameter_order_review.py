"""Independent review of #1096: the network-free bngsim backend gives every parameter the value
BNG2.pl gives it.

Written by the independent reviewer of the #1096 change, not by its author, and shares none of
the author's helpers. It probes what the author's tests do not: parameters blocks of other
shapes (a constant later redefined as a forward reference, a function later redefined as a
constant, a redefinition across two parameters blocks), a global function that reads a legacy
``__FREE`` token, and what a live session does with a function under ``setParameter`` and
``parameter_scan``.

The oracles do not go through PyBNF's evaluator:

* BNG2.pl 2.9.5's ``writeXML``. A parameter's value is the XML's ``value``; a global function's
  value is its XML expression evaluated here by Python over the XML's own numbers (the
  expressions used here contain only names, numbers, ``*``, ``/`` and parentheses, which Python
  and BNGL read alike).
* "The session view": what a network-free session evaluates. It is the XML's parameter values
  with the backend's ``set_param`` calls laid over them, and each global function evaluated
  from those. A ``set_param`` on a name the XML holds as a function changes nothing (NFsim
  accepts and ignores it; RuleMonkey refuses it), so the view skips such calls.
* Closed-form decay: ``A() -> 0`` at rate ``k`` from ``N0`` molecules leaves a binomial count
  with mean ``N0*exp(-k*t)``.

Needs BNG2.pl (``BNGPATH``); the simulations also need bngsim.
"""

import copy
import math
import pickle
import re
import subprocess
import xml.etree.ElementTree as ElementTree

import pytest

from pybnf import pset
from pybnf.pset import BNGLModel

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

_N0 = 20000

_MODEL = """\
begin model
begin parameters
  A0 20000
{block}end parameters
{more}begin molecule types
  A()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0  {rate}
end reaction rules
end model
"""


def _text(block, rate, more_blocks=(), actions=()):
    more = ''.join('begin parameters\n' + b + 'end parameters\n' for b in more_blocks)
    text = _MODEL.format(block=block, more=more, rate=rate)
    if actions:
        text += 'begin actions\n' + ''.join(a + '\n' for a in actions) + 'end actions\n'
    return text


def _local(element):
    return element.tag.rsplit('}', 1)[-1]


def _write_xml(text, folder, name):
    """Run BNG2.pl on ``text`` (whose only action is ``writeXML()``); the XML's path."""
    (folder / f'{name}.bngl').write_text(text)
    run = subprocess.run(['perl', _BNG2, f'{name}.bngl'], cwd=folder, capture_output=True,
                         text=True)
    xml = folder / f'{name}.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return xml


def _read_xml(xml):
    """``({parameter: value}, {function: expression})`` from a BioNetGen XML file."""
    root = ElementTree.parse(xml).getroot()
    params = {e.get('id'): float(e.get('value')) for e in root.iter()
              if _local(e) == 'Parameter'}
    functions = {e.get('id'): next(c for c in e if _local(c) == 'Expression').text.strip()
                 for e in root.iter() if _local(e) == 'Function'}
    return params, functions


def _evaluate_functions(values, functions):
    """``values`` with every global function evaluated by Python from them."""
    values = dict(values)
    pending = dict(functions)
    while pending:
        ready = {n: x for n, x in pending.items()
                 if set(re.findall(r'[A-Za-z_]\w*', x)) <= set(values)}
        assert ready, pending
        for name, expr in ready.items():
            assert re.fullmatch(r'[\w.*/() ]+', expr), expr
            values[name] = float(eval(expr, {'__builtins__': {}}, dict(values)))
            del pending[name]
    return values


def _bng2_values(xml):
    """Every parameter's and every global function's value, as BNG2.pl's XML gives them."""
    params, functions = _read_xml(xml)
    return _evaluate_functions(params, functions), set(functions)


def _session_view(xml, pushed):
    """What a session built from ``xml`` evaluates after the ``pushed`` ``set_param`` calls."""
    params, functions = _read_xml(xml)
    params.update({k: v for k, v in pushed.items() if k in params})
    return _evaluate_functions(params, functions)


class _RecordingSession:
    def __init__(self):
        self.set = {}

    def clear_param_overrides(self):
        self.set.clear()

    def set_param(self, name, value):
        self.set[name] = value


def _free(name, value):
    return pset.FreeParameter(name, 'uniform_var', 0, 100, value=value)


def _model(text, folder):
    (folder / 'model.bngl').write_text(text)
    return BNGLModel(str(folder / 'model.bngl'),
                     suppress_free_param_error='__FREE' not in text)


def _staged_xml(model, values, folder, name):
    """The XML ``algorithms/base.py`` has BNG2.pl write for ``model`` at the free-parameter
    ``values``: the model's text for that PSet with ``writeXML()`` as its only action."""
    staged = copy.deepcopy(model)
    staged.actions = ['writeXML()']
    the_pset = pset.PSet([_free(n, v) for n, v in values.items()])
    return _write_xml(staged.copy_with_param_set(the_pset).model_text(), folder, name)


def _backend(model, xml, monkeypatch):
    """The network-free backend for ``model`` on ``xml``, built as ``algorithms/base.py``
    builds it."""
    import pybnf.bngsim_model as bngsim_model
    monkeypatch.setattr(bngsim_model._runtime, 'BNGSIM_AVAILABLE', True)
    return bngsim_model.BngsimNfModel(
        model.name, model.actions, model.suffixes, model.mutants, str(xml),
        bngl_model_lines=model.model_lines, split_line_index=model.split_line_index,
        param_names=model.param_names)


def _block_names(model):
    from pybnf._bngl_parameters import parameter_definitions
    return {d.name for d in parameter_definitions(model.model_lines, numbered=False)}


def _within_binomial(count, n, p, sds=5.0):
    return abs(count - n * p) <= sds * math.sqrt(n * p * (1 - p))


# --------------------------------------------------------------------------------------
# Parameters blocks of shapes the author's tests do not try

SHAPES = [
    # id, first parameters block (after A0), later blocks, bound by id {name: (default, fit)},
    # functions BNG2.pl writes
    ('constant_then_forward', 'kx 3\nkx 2*kd\nkd 5\n', (), {}, {'kx'}),
    ('constant_then_forward_bound', 'kx 3\nkx 2*kd\nkd 5\n', (), {'kd': (5.0, 0.5)}, {'kx'}),
    ('function_then_constant', 'kx 2*kd\nkd 5\nkx kd+1\n', (), {}, set()),
    # kd is a function of ky by its last definition; kx (a parameter) reads it.
    ('redefined_as_a_forward_reference', 'kd 5\nkx 2*kd\nkd 2*ky\nky 3\n', (),
     {'ky': (3.0, 0.5)}, {'kd'}),
    ('redefined_in_a_later_block', 'kd 5\nkx 2*kd\n', ('kd 6\n',), {}, set()),
    ('redefined_in_a_later_block_bound', 'kd 5\nkx 2*kd\n', ('kd 6\n',),
     {'kd': (6.0, 0.25)}, set()),
    ('reader_in_a_middle_block', 'kd 5\n', ('kx 2*kd\n', 'kd 7\n'), {}, set()),
    ('reader_of_a_function_redefined_later', 'kx 2*kd\nkd 5\nky kx\nkx 3\n', (), {}, {'ky'}),
]


@needs_bng2
@pytest.mark.parametrize('name, block, more, bound, functions', SHAPES,
                         ids=[s[0] for s in SHAPES])
def test_the_session_sees_bng2s_values_for_more_block_shapes(name, block, more, bound,
                                                             functions, tmp_path, monkeypatch):
    model = _model(_text(block, 'kx', more), tmp_path)
    default = {n: v[0] for n, v in bound.items()}
    fitted = {n: v[1] for n, v in bound.items()}
    names = _block_names(model)

    oracle, oracle_functions = _bng2_values(_staged_xml(model, fitted, tmp_path, 'oracle'))
    assert oracle_functions == functions

    xml = _staged_xml(model, default, tmp_path, 'backend')
    backend = _backend(model, xml, monkeypatch)
    # A worker gets the backend by pickle.
    backend = pickle.loads(pickle.dumps(backend))
    assert backend._function_params == functions
    run = backend.copy_with_param_set(pset.PSet([_free(n, v) for n, v in fitted.items()]))
    overrides = run._build_nf_param_overrides()
    assert overrides == pytest.approx({n: oracle[n] for n in names}, rel=1e-12)

    session = _RecordingSession()
    run._apply_param_overrides(session, overrides)
    view = _session_view(xml, session.set)
    assert {n: view[n] for n in names} == pytest.approx({n: oracle[n] for n in names},
                                                        rel=1e-12)


# --------------------------------------------------------------------------------------
# A global function that reads a legacy __FREE token

# Each: parameters block (after A0), the rate A decays at, the __FREE token's default and
# fitted values, and the rate at the fitted value worked out by hand.
FREE_TOKEN_READERS = [
    # kx reads kd, defined below it, so BNG2.pl writes kx as the function kaf__FREE*kd.
    ('product', 'kx kaf__FREE*kd\nkd 0.5\n', 'kx', 'kaf__FREE', 1.0, 4.0, 2.0),
    # A rate constant converted with physical constants defined below it.
    ('unit_conversion', 'kon kon__FREE/(NA*V)\nNA 600\nV 0.01\n', 'kon', 'kon__FREE',
     6.0, 12.0, 2.0),
]

# Found by this review and fixed before the change merged: BNG2.pl writes the parameter as a
# global function that reads the __FREE token itself. The backend skipped the function and
# pushed only the parameters of the block, never the __FREE token, so the session evaluated
# the function at the token's value in the XML (the default) and every candidate simulated at
# the default rate. Same root cause as #874. The backend now sets the tokens too.


@needs_bng2
@pytest.mark.parametrize('name, block, rate, token, default, fitted, by_hand',
                         FREE_TOKEN_READERS, ids=[c[0] for c in FREE_TOKEN_READERS])
def test_a_function_that_reads_a_free_token_sees_the_fitted_value(
        name, block, rate, token, default, fitted, by_hand, tmp_path, monkeypatch):
    model = _model(_text(block, rate), tmp_path)
    names = _block_names(model)
    oracle, oracle_functions = _bng2_values(_staged_xml(model, {token: fitted}, tmp_path,
                                                        'oracle'))
    assert rate in oracle_functions
    assert oracle[rate] == pytest.approx(by_hand, rel=1e-12)

    xml = _staged_xml(model, {token: default}, tmp_path, 'backend')
    run = _backend(model, xml, monkeypatch).copy_with_param_set(
        pset.PSet([_free(token, fitted)]))
    overrides = run._build_nf_param_overrides()
    # The backend's own arithmetic is right ...
    assert {n: overrides[n] for n in names} == pytest.approx({n: oracle[n] for n in names},
                                                             rel=1e-12)
    # ... but the session evaluates the function from what reaches it.
    session = _RecordingSession()
    run._apply_param_overrides(session, overrides)
    assert _session_view(xml, session.set)[rate] == pytest.approx(by_hand, rel=1e-12)


@needs_bng2
@pytest.mark.bngsim
@pytest.mark.parametrize('method', [
    pytest.param('nf', marks=pytest.mark.bngsim_nfsim),
    pytest.param('rm', marks=pytest.mark.bngsim_rulemonkey),
])
def test_the_simulator_decays_at_the_fitted_rate_of_a_function_of_a_free_token(
        method, tmp_path, monkeypatch):
    _, block, rate, token, default, fitted, by_hand = FREE_TOKEN_READERS[0]
    t_end = 2.0
    model = _model(_text(block, rate, actions=[
        f'simulate({{method=>"{method}",t_start=>0,t_end=>{t_end},n_steps=>1,suffix=>"tc"}})']),
        tmp_path)
    backend = _backend(model, _staged_xml(model, {token: default}, tmp_path, 'backend'),
                       monkeypatch)
    out = backend.copy_with_param_set(pset.PSet([_free(token, fitted)])).execute(
        str(tmp_path), 'job', 60)['tc']
    # by_hand = 2 gives about 366 molecules; the default rate, 0.5, about 7358.
    assert _within_binomial(out['Atot'][-1], _N0, math.exp(-by_hand * t_end))


# --------------------------------------------------------------------------------------
# What a live session does with a function

_FUNCTION_OF_KD = 'kx 2*kd\nkd 0.25\n'          # kx is a function of kd in BNG2.pl's XML


@needs_bng2
@pytest.mark.bngsim
@pytest.mark.parametrize('method', [
    pytest.param('nf', marks=pytest.mark.bngsim_nfsim),
    pytest.param('rm', marks=[pytest.mark.bngsim_rulemonkey, pytest.mark.xfail(
        strict=True, reason='#879, pre-existing: a RuleMonkey session refuses set_param once '
                            'it is running, and the bridge drops the error, so the second '
                            'simulate keeps the old kd.')]),
])
def test_set_parameter_between_simulates_moves_a_function_in_the_live_session(
        method, tmp_path, monkeypatch):
    # A decays at kx = 2*kd: kd is 0.25 until t = 1, then 1.0.
    model = _model(_text(_FUNCTION_OF_KD, 'kx', actions=[
        f'simulate({{method=>"{method}",t_start=>0,t_end=>1,n_steps=>1,suffix=>"p1"}})',
        'setParameter("kd", 1.0)',
        f'simulate({{method=>"{method}",t_start=>1,t_end=>2,n_steps=>1,suffix=>"p2"}})']),
        tmp_path)
    backend = _backend(model, _staged_xml(model, {}, tmp_path, 'backend'), monkeypatch)
    assert backend._function_params == {'kx'}
    out = backend.copy_with_param_set(pset.PSet([])).execute(str(tmp_path), 'job', 60)
    a1, a2 = out['p1']['Atot'][-1], out['p2']['Atot'][-1]
    assert _within_binomial(a1, _N0, math.exp(-0.5))
    # With the old kd the ratio would be exp(-0.5) = 0.61, not exp(-2) = 0.14.
    assert _within_binomial(a2, int(a1), math.exp(-2.0))


@needs_bng2
@pytest.mark.bngsim
@pytest.mark.parametrize('method', [
    pytest.param('nf', marks=pytest.mark.bngsim_nfsim),
    pytest.param('rm', marks=pytest.mark.bngsim_rulemonkey),
])
def test_parameter_scan_over_a_name_a_function_reads(method, tmp_path, monkeypatch):
    points = (0.25, 1.0)
    model = _model(_text(_FUNCTION_OF_KD, 'kx', actions=[
        f'parameter_scan({{method=>"{method}",parameter=>"kd",par_scan_vals=>[0.25,1.0],'
        f't_start=>0,t_end=>1,n_steps=>1,suffix=>"scan"}})']), tmp_path)
    backend = _backend(model, _staged_xml(model, {}, tmp_path, 'backend'), monkeypatch)
    out = backend.copy_with_param_set(pset.PSet([])).execute(str(tmp_path), 'job', 60)['scan']
    assert list(out['kd']) == list(points)
    for kd, count in zip(points, out['Atot']):
        assert _within_binomial(count, _N0, math.exp(-2 * kd)), (kd, count)
