"""SBML import + the measurement-model observation layer on real backends (#407, ADR-0036).

The oracle for SBML import, weakest -> strongest (the exporter cannot emit SBML, so there is
no export -> import -> re-export round trip; ADR-0036 §8):

1. **Importer** -- a crafted SBML PEtab v2 problem imports to a runnable new-era conf: the
   ``.xml`` carried **verbatim**, the expression ``observableFormula`` emitted as a measurement
   model (``observable: <id>, formula: <expr>``), free parameters bound by id.
2. **Config wiring** -- the conf's measurement-model line builds the layer with the SBML
   expression namespace (species u parameters u compartments) and a fixed-constant snapshot.
3. **Layer on a real RoadRunner trace** -- simulate the SBML model and apply the layer; the
   materialized ``observableFormula`` column equals both a closed-form analytic reference and a
   direct numpy re-computation over the trace's species (lambdify vs hand numpy).
4. **Dual-backend agreement (``-m recovery``, bngsim)** -- the layer's column agrees across
   **RoadRunner and bngsim** (and both match the analytic reference), proving the observation
   layer is backend-agnostic: neither backend exposes a computed observable; the layer does.

The crafted model (controlled here, not vendored Boehm -- which also needs the deferred
placeholder layer) is mass-action decay ``A -> B`` with rate ``cell*k1*A``, so ``A(t) =
A0*exp(-k1 t)`` and ``A + B`` is conserved. The measurement model ``scale*A/(A+B)`` therefore
has the closed form ``scale * exp(-k1 t)`` -- an analytic oracle independent of both the
backend and the layer.

``petab``/``sympy`` is the optional ``pybnf[petab]`` extra (SBML observables are 100%
expressions, so SBML import always needs it); these tests ``importorskip('petab')``.
RoadRunner is a core dependency, so the RoadRunner legs run in the normal tier; the bngsim leg
is gated ``-m recovery`` + ``@pytest.mark.bngsim``.
"""

import csv
import math
import textwrap
from pathlib import Path

import numpy as np
import pytest

from pybnf.measurement import MeasurementLayer, MeasurementModel

# The vendored BioModels EpoR fixture (Becker), whose D2D ``Epo_cells`` / ``Epo_medium``
# observables are SBML assignment rules -- the exact #464/#465 reproduction (rejected then,
# inlined to species now).
_BECKER_XML = Path(__file__).resolve().parent / 'sbml_files' / 'becker_epor.xml'
_HAS_BECKER = _BECKER_XML.exists()

# A crafted SBML L3V2 model: mass-action A -> B (rate cell*k1*A), with a fixed scale
# parameter. A(t)=10 exp(-k1 t); A+B=10 conserved. Loads in RoadRunner and bngsim alike.
DECAY_SBML = """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="decay">
    <listOfCompartments>
      <compartment id="cell" spatialDimensions="3" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="cell" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.5" constant="true"/>
      <parameter id="scale" value="100" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="conv" reversible="false">
        <listOfReactants>
          <speciesReference species="A" stoichiometry="1" constant="true"/>
        </listOfReactants>
        <listOfProducts>
          <speciesReference species="B" stoichiometry="1" constant="true"/>
        </listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>cell</ci><ci>k1</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

# The measurement model: scale*A/(A+B). With A+B conserved at 10 and scale=100, this is
# 100*A/10 = 10*A = 100*exp(-k1 t) at the published k1=0.5 (the analytic reference).
OBS_FORMULA = 'scale * A / (A + B)'
K1_TRUE = 0.5
SCALE = 100.0


def _analytic(t):
    return SCALE * np.exp(-K1_TRUE * t)


def _write_sbml_petab_problem(prob):
    """Write a crafted SBML PEtab v2 problem (an expression observable + a fixed-sigma noise)
    into directory ``prob``; the measurements are the analytic reference at t=0,1,2."""
    prob.mkdir(parents=True, exist_ok=True)
    (prob / 'model.xml').write_text(DECAY_SBML)
    (prob / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
        'k1\ttrue\t0.01\t10\t\n')
    (prob / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
        f'obs_ratio\t{OBS_FORMULA}\t1\tnormal\n')
    times = [0.0, 1.0, 2.0]
    rows = ''.join(f'obs_ratio\texp1\t{t}\t{_analytic(t)}\n' for t in times)
    (prob / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\n' + rows)
    (prob / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n')
    (prob / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\n')
    (prob / 'problem.yaml').write_text(textwrap.dedent("""\
        format_version: 2.0.0
        parameter_files:
          - parameters.tsv
        observable_files:
          - observables.tsv
        measurement_files:
          - measurements.tsv
        condition_files:
          - conditions.tsv
        experiment_files:
          - experiments.tsv
        model_files:
          model:
            location: model.xml
            language: sbml
        """))
    return prob / 'problem.yaml'


# ---------------------------------------------------------------------------
# 1. Importer: a crafted SBML problem -> a runnable conf + verbatim .xml
# ---------------------------------------------------------------------------

class TestSbmlImport:

    def test_import_carries_xml_verbatim_and_emits_a_measurement_model(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.parse import ploop
        from pybnf.petab import import_job

        yaml = _write_sbml_petab_problem(tmp_path / 'prob')
        out = import_job(yaml, tmp_path / 'out')

        # The .xml is carried byte-verbatim -- the dynamical model is never edited (ADR-0036).
        assert (out / 'model.xml').read_text() == DECAY_SBML
        conf = ploop((out / 'imported.conf').read_text().splitlines(keepends=True))
        # The expression observable became a measurement-model line (not a model edit).
        meas = {k[1]: v for k, v in conf.items()
                if isinstance(k, tuple) and k[0] == 'measurement'}
        assert meas == {'obs_ratio': OBS_FORMULA}
        # SBML free parameter bound by id (ADR-0034), the .xml model declared, sos recovered.
        assert conf[('uniform_var', 'k1')][:2] == [0.01, 10.0]
        assert conf['model'] == ['model.xml']
        assert conf['objective'] == 'sos'
        # The .exp reconstructs the analytic measurement table cell-for-cell.
        from pybnf.data import Data
        exp = Data(file_name=str(out / 'exp1.exp'))
        np.testing.assert_allclose(exp['obs_ratio'], [_analytic(t) for t in (0., 1., 2.)])

    def test_unsupported_language_still_refused(self, tmp_path):
        # The scope is BNGL + SBML; anything else is refused before any table is read.
        pytest.importorskip('petab')
        from pybnf.petab import import_job
        yaml = _write_sbml_petab_problem(tmp_path / 'prob')
        yaml.write_text(yaml.read_text().replace('language: sbml', 'language: pysb'))
        with pytest.raises(NotImplementedError, match="'bngl' or 'sbml'"):
            import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 1b. Importer: a fixed (estimate=false) SBML parameter takes the table's nominalValue (#907)
#
# PEtab gives the parameters table precedence over the model file, so the importer writes a
# fixed parameter's nominalValue into the `value` attribute of its copy of the .xml, marked
# with an XML comment, wherever the file disagrees (ADR-0149). It refuses where a new `value`
# would not be the parameter's value for the whole simulation.
# ---------------------------------------------------------------------------

_SCALE_LINE = '      <parameter id="scale" value="100" constant="true"/>\n'


def _fixed_sbml_problem(prob, fixed_rows, model_text=DECAY_SBML):
    """The crafted decay problem with k1 estimated, the estimate=false ``fixed_rows`` added to
    its parameters table, and ``model_text`` as its model."""
    yaml = _write_sbml_petab_problem(prob)
    (prob / 'model.xml').write_text(model_text)
    (prob / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
        'k1\ttrue\t0.01\t10\t\n' + fixed_rows)
    return yaml


def _libsbml_value(text, pid):
    """A parameter's value as libsbml reads it -- an independent reader of the edited copy."""
    libsbml = pytest.importorskip('libsbml')
    doc = libsbml.readSBMLFromString(text)
    assert doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0
    return doc.getModel().getParameter(pid).getValue()


def _before_model_end(snippet, model_text=DECAY_SBML):
    """``model_text`` with an SBML ``snippet`` (a listOf* block) added at the end of the
    model."""
    return model_text.replace('  </model>\n', snippet + '  </model>\n')


_MATH_ONE = '<math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>'
_NON_CONSTANT_SCALE = DECAY_SBML.replace(
    _SCALE_LINE, '      <parameter id="scale" value="100" constant="false"/>\n')


class TestSbmlFixedModelParameterImport:

    EDITED = ('      <!-- PEtab parameters.tsv: estimate=false, nominalValue 50 '
              '(model file: 100) -->\n'
              '      <parameter id="scale" value="50" constant="true"/>\n')

    def test_the_table_value_is_written_into_the_xml_copy_and_marked(self, tmp_path, capsys):
        pytest.importorskip('petab.v2')
        from petab.v2 import Problem

        from pybnf.petab import import_job
        yaml = _fixed_sbml_problem(tmp_path / 'prob', 'scale\tfalse\t\t\t50\n')
        out = import_job(yaml, tmp_path / 'out')
        copy = (out / 'model.xml').read_text()
        # Only the one start tag changed, with its comment on the line above.
        assert copy == DECAY_SBML.replace(_SCALE_LINE, self.EDITED)
        assert (tmp_path / 'prob' / 'model.xml').read_text() == DECAY_SBML
        # The external oracle: libpetab's fixed nominal values, for the ids its SBML loader
        # counts as model parameters, are the values libsbml reads from the imported copy.
        problem = Problem.from_yaml(str(yaml))
        fixed = problem.get_x_nominal_dict(free=False)
        assert fixed == {'scale': 50.0}
        assert 'scale' in set(problem.model.get_valid_parameters_for_parameter_table())
        assert _libsbml_value(copy, 'scale') == fixed['scale']
        assert ('#   scale = 50 in model.xml (the model file had 100)'
                in (out / 'imported.conf').read_text())
        assert ('PEtab import: parameters.tsv fixes scale = 50 (estimate=false); model.xml '
                'has 100, so the imported copy uses 50.') in capsys.readouterr().out

    def test_the_measurement_layer_resolves_the_table_value(self, tmp_path, monkeypatch):
        # The observableFormula `scale * A / (A + B)` names the fixed model parameter; the
        # layer resolves it as a model constant read from the imported copy, so it now scores
        # with the table's 50 (before #907 it kept the model file's 100).
        pytest.importorskip('petab')
        from pybnf import config as config_mod
        from pybnf.parse import ploop
        from pybnf.petab import import_job
        out = import_job(_fixed_sbml_problem(tmp_path / 'prob', 'scale\tfalse\t\t\t50\n'),
                         tmp_path / 'out')
        monkeypatch.chdir(out)
        cfg = config_mod.Configuration(
            ploop((out / 'imported.conf').read_text().splitlines(keepends=True)))
        (mm,) = cfg.obj.measurement.models
        assert mm.constants == {'scale': 50.0, 'cell': 1.0}

    def test_an_agreeing_model_is_carried_byte_for_byte(self, tmp_path, capsys):
        pytest.importorskip('petab')
        from pybnf.petab import import_job
        out = import_job(_fixed_sbml_problem(tmp_path / 'prob', 'scale\tfalse\t\t\t1e2\n'),
                         tmp_path / 'out')
        assert (out / 'model.xml').read_bytes() == DECAY_SBML.encode()
        assert 'Fixed model parameters' not in (out / 'imported.conf').read_text()
        assert 'PEtab import' not in capsys.readouterr().out

    def test_a_parameter_the_model_leaves_without_a_value_gets_one(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.petab import import_job
        model = DECAY_SBML.replace(_SCALE_LINE,
                                   '      <parameter id="scale" constant="true"/>\n')
        out = import_job(_fixed_sbml_problem(tmp_path / 'prob', 'scale\tfalse\t\t\t50\n',
                                             model), tmp_path / 'out')
        copy = (out / 'model.xml').read_text()
        assert copy == model.replace(
            '      <parameter id="scale" constant="true"/>\n',
            '      <!-- PEtab parameters.tsv: estimate=false, nominalValue 50 '
            '(model file: no value) -->\n'
            '      <parameter id="scale" constant="true" value="50"/>\n')
        assert _libsbml_value(copy, 'scale') == 50.0

    def test_a_non_constant_parameter_that_nothing_assigns_is_edited(self, tmp_path):
        # constant="false" only permits a rule or an event to change the value; with none,
        # the value attribute holds for the whole simulation (Alkan_SciSignal2018 has six
        # such fixed parameters that disagree with its table).
        pytest.importorskip('petab')
        from pybnf.petab import import_job
        out = import_job(_fixed_sbml_problem(tmp_path / 'prob', 'scale\tfalse\t\t\t50\n',
                                             _NON_CONSTANT_SCALE), tmp_path / 'out')
        assert _libsbml_value((out / 'model.xml').read_text(), 'scale') == 50.0

    @pytest.mark.parametrize('model, row, error, match', [
        pytest.param(DECAY_SBML, 'A\tfalse\t\t\t5\n', 'PybnfError',
                     "'A' is a species, not a parameter", id='species'),
        pytest.param(DECAY_SBML, 'cell\tfalse\t\t\t2\n', 'PybnfError',
                     "'cell' is a compartment, not a parameter", id='compartment'),
        pytest.param(_before_model_end(
            '    <listOfRules><assignmentRule variable="scale">' + _MATH_ONE
            + '</assignmentRule></listOfRules>\n', _NON_CONSTANT_SCALE),
            'scale\tfalse\t\t\t50\n', 'PybnfError',
            "'scale' .* target of an assignment rule.*PEtab does not allow a rule target",
            id='assignment-rule'),
        pytest.param(_before_model_end(
            '    <listOfRules><rateRule variable="scale">' + _MATH_ONE
            + '</rateRule></listOfRules>\n', _NON_CONSTANT_SCALE),
            'scale\tfalse\t\t\t50\n', 'PybnfError',
            "'scale' .* target of a rate rule", id='rate-rule'),
        pytest.param(_before_model_end(
            '    <listOfInitialAssignments><initialAssignment symbol="scale">' + _MATH_ONE
            + '</initialAssignment></listOfInitialAssignments>\n'),
            'scale\tfalse\t\t\t50\n', 'NotImplementedError',
            "'scale' .* also set by an initial assignment", id='initial-assignment'),
        pytest.param(_before_model_end(
            '    <listOfEvents><event id="e" useValuesFromTriggerTime="true"><trigger '
            'initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/'
            'MathML"><apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/'
            'sbml/symbols/time">t</csymbol><cn>1</cn></apply></math></trigger>'
            '<listOfEventAssignments><eventAssignment variable="scale">' + _MATH_ONE
            + '</eventAssignment></listOfEventAssignments></event></listOfEvents>\n',
            _NON_CONSTANT_SCALE),
            'scale\tfalse\t\t\t50\n', 'NotImplementedError',
            "'scale' .* also set by an event assignment", id='event-assignment'),
        pytest.param(_before_model_end(
            '    <listOfRules><algebraicRule><math xmlns="http://www.w3.org/1998/Math/MathML">'
            '<apply><minus/><ci>scale</ci><cn>1</cn></apply></math></algebraicRule>'
            '</listOfRules>\n', _NON_CONSTANT_SCALE),
            'scale\tfalse\t\t\t50\n', 'NotImplementedError',
            "'scale' .* also set by an algebraic rule", id='algebraic-rule'),
    ])
    def test_a_fixed_id_the_value_attribute_cannot_settle_is_refused(self, tmp_path, model,
                                                                     row, error, match):
        pytest.importorskip('petab')
        from pybnf.petab import import_job
        from pybnf.printing import PybnfError
        exc = {'PybnfError': PybnfError, 'NotImplementedError': NotImplementedError}[error]
        yaml = _fixed_sbml_problem(tmp_path / 'prob', row, model)
        with pytest.raises(exc, match=match):
            import_job(yaml, tmp_path / 'out')
        assert not (tmp_path / 'out' / 'model.xml').exists()   # nothing written

    def test_a_multi_model_problem_is_edited_in_every_model_that_declares_it(self, tmp_path):
        # The parameters table is global: scale fixed at 50 applies to both SBML models
        # (one says 100, the other 20), and to neither's other bytes.
        pytest.importorskip('petab')
        from pybnf.petab import export_job, import_job
        second = DECAY_SBML.replace('<model id="decay">', '<model id="decay2">').replace(
            _SCALE_LINE, '      <parameter id="scale" value="20" constant="true"/>\n')
        job = tmp_path / 'job'
        job.mkdir()
        (job / 'decay.xml').write_text(DECAY_SBML)
        (job / 'decay2.xml').write_text(second)
        (job / 'a.exp').write_text('# time\tA\n0\t10\n1\t6\n')
        (job / 'b.exp').write_text('# time\tA\n0\t10\n2\t4\n')
        (job / 'job.conf').write_text(textwrap.dedent("""\
            edition = 2
            job_type = de
            objective = sos
            model: decay.xml
            model: decay2.xml
            experiment: a, model: decay.xml, data: a.exp
            experiment: b, model: decay2.xml, data: b.exp
            uniform_var = k1 0.01 10
            """))
        petab1 = export_job(job / 'job.conf', tmp_path / 'petab1')
        (petab1 / 'parameters.tsv').write_text(
            'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
            'k1\ttrue\t0.01\t10\t\nscale\tfalse\t\t\t50\n')
        out = import_job(petab1 / 'problem.yaml', tmp_path / 'out')
        assert (out / 'decay.xml').read_text() == DECAY_SBML.replace(_SCALE_LINE, self.EDITED)
        assert (out / 'decay2.xml').read_text() == second.replace(
            '      <parameter id="scale" value="20" constant="true"/>\n',
            self.EDITED.replace('(model file: 100)', '(model file: 20)'))
        text = (out / 'imported.conf').read_text()
        assert '#   scale = 50 in decay.xml (the model file had 100)' in text
        assert '#   scale = 50 in decay2.xml (the model file had 20)' in text

    @pytest.mark.parametrize('backend', [
        pytest.param('roadrunner', marks=pytest.mark.roadrunner),
        pytest.param('bngsim', marks=pytest.mark.bngsim_sbml)])
    def test_the_simulation_runs_at_the_table_value(self, tmp_path, monkeypatch, backend):
        # k1 fixed at 0.25 by the table, 0.5 in the model file; data exact for k1 = 0.25.
        # The analytic oracle A(t) = 10 exp(-k1 t) tells the two apart on either backend.
        pytest.importorskip('petab')
        from pybnf import config as config_mod
        from pybnf.parse import ploop
        from pybnf.petab import import_job
        from pybnf.pset import PSet
        prob = tmp_path / 'prob'
        _write_sbml_petab_problem(prob)
        (prob / 'parameters.tsv').write_text(
            'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
            'scale\ttrue\t1\t1000\t\nk1\tfalse\t\t\t0.25\n')
        (prob / 'measurements.tsv').write_text(
            'observableId\texperimentId\ttime\tmeasurement\n'
            + ''.join(f'obs_ratio\texp1\t{t}\t{SCALE * math.exp(-0.25 * t)!r}\n'
                      for t in (0., 1., 2.)))
        out = import_job(prob / 'problem.yaml', tmp_path / 'out')
        conf = (out / 'imported.conf').read_text() + f'sbml_backend = {backend}\n'
        monkeypatch.chdir(out)
        cfg = config_mod.Configuration(ploop(conf.splitlines(keepends=True)))
        (name, model), = cfg.models.items()
        ps = PSet([v.set_value(SCALE) for v in cfg.variables])
        ds = model.copy_with_param_set(ps).execute(str(out), 'probe', 60)
        (sim,) = ds.values()
        np.testing.assert_allclose(sim['A'], 10 * np.exp(-0.25 * sim['time']), rtol=1e-4)
        assert cfg.obj.evaluate_multiple({name: ds}, cfg.exp_data, ps) < 1e-6


# ---------------------------------------------------------------------------
# 1a. Importer: an observableFormula referencing an SBML assignmentRule variable (#493)
# ---------------------------------------------------------------------------

def _write_ruled_sbml_petab_problem(prob, formula):
    """Write a crafted SBML PEtab v2 problem whose model carries an ``assignmentRule``
    ``total := A + B`` and whose observable's formula is ``formula`` (which references the rule
    variable ``total``). The measurements are placeholders -- these tests exercise import, not a
    fit. Returns the problem.yaml path."""
    prob.mkdir(parents=True, exist_ok=True)
    (prob / 'model.xml').write_text(RULE_SBML)
    (prob / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\n'
        'k1\ttrue\t0.01\t10\n')
    (prob / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
        f'obs_total\t{formula}\t1\tnormal\n')
    (prob / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\n'
        'obs_total\texp1\t0\t10\nobs_total\texp1\t1\t8\n')
    (prob / 'conditions.tsv').write_text('conditionId\n')
    (prob / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\n')
    (prob / 'problem.yaml').write_text(textwrap.dedent("""\
        format_version: 2.0.0
        parameter_files:
          - parameters.tsv
        observable_files:
          - observables.tsv
        measurement_files:
          - measurements.tsv
        condition_files:
          - conditions.tsv
        experiment_files:
          - experiments.tsv
        model_files:
          model:
            location: model.xml
            language: sbml
        """))
    return prob / 'problem.yaml'


class TestSbmlImportAssignmentRule:
    """The issue's exact reproduction on the import path (#493): an ``observableFormula`` that
    references an SBML ``assignmentRule`` variable -- a *derived*, algebraically-computed output,
    not a simulation-output column -- used to be rejected as "not a model entity" by ``import_job``.
    It now imports, the rule inlined to the species it is computed from (the import peer of the
    config-load inlining, #465). The two error shapes in the issue are the bare-name and the
    expression observableFormula."""

    def _import_meas(self, tmp_path, formula):
        pytest.importorskip('petab')
        from pybnf.parse import ploop
        from pybnf.petab import import_job
        yaml = _write_ruled_sbml_petab_problem(tmp_path / 'prob', formula)
        out = import_job(yaml, tmp_path / 'out')
        # The .xml carrying the assignmentRule is carried byte-verbatim (never edited, ADR-0036).
        assert (out / 'model.xml').read_text() == RULE_SBML
        conf = ploop((out / 'imported.conf').read_text().splitlines(keepends=True))
        return {k[1]: v for k, v in conf.items()
                if isinstance(k, tuple) and k[0] == 'measurement'}

    def test_bare_name_rule_variable_inlines_to_species(self, tmp_path):
        # Bare ``total`` (the "bare observableFormula ... not a model entity" shape): the rule
        # ``total := A + B`` is inlined, so the observable becomes a measurement model over A + B.
        assert self._import_meas(tmp_path, 'total') == {'obs_total': 'A + B'}

    def test_rule_variable_inside_an_expression_inlines_in_place(self, tmp_path):
        # ``scale * total`` (the "references ... not a known model entity" shape): the rule
        # variable is inlined in place, the surrounding arithmetic preserved.
        meas = self._import_meas(tmp_path, 'scale * total')
        assert set(meas) == {'obs_total'}
        # The emitted formula scores scale*(A + B): the rule variable is gone, resolved to species.
        assert 'total' not in meas['obs_total']
        from pybnf.petab.formula import compile_petab_formula
        _func, names = compile_petab_formula(meas['obs_total'], {'A', 'B', 'scale', 'cell', 'k1'})
        assert set(names) == {'A', 'B', 'scale'}


# ---------------------------------------------------------------------------
# 1b. Exporter: a native SBML PyBNF job -> a valid SBML PEtab v2 problem (#429, ADR-0040)
# ---------------------------------------------------------------------------

def _write_sbml_job(d):
    """Write a native SBML PyBNF job (a new-era conf + the verbatim ``.xml`` + a ``.exp``)
    into directory ``d``; return the conf path. The job measures ``obs_ratio`` -- a
    measurement-model formula (``observable: ... formula:``) over the SBML species, the
    exporter's input for emitting an ``observableFormula`` expression."""
    d.mkdir(parents=True, exist_ok=True)
    (d / 'decay.xml').write_text(DECAY_SBML)
    (d / 'meas.exp').write_text('# time\tobs_ratio\n0\t100\n1\t60\n2\t36\n')
    conf = d / 'job.conf'
    conf.write_text(textwrap.dedent(f"""\
        edition = 2
        job_type = de
        objective = sos
        model: decay.xml
        observable: obs_ratio, formula: {OBS_FORMULA}
        experiment: meas, data: meas.exp
        uniform_var = k1 0.01 10
        """))
    return conf


class TestSbmlExport:

    def test_exports_sbml_verbatim_with_observable_formula(self, tmp_path):
        from pybnf.petab import export_job

        out = export_job(_write_sbml_job(tmp_path / 'job'), tmp_path / 'petab')
        # problem.yaml declares the model in its own native language, at the verbatim .xml.
        yaml = (out / 'problem.yaml').read_text()
        assert 'language: sbml' in yaml
        assert 'location: decay.xml' in yaml
        # The .xml is carried byte-verbatim -- the dynamical model is never edited (ADR-0036).
        assert (out / 'decay.xml').read_text() == DECAY_SBML
        # SBML carries no observables, so the measurement-model formula is emitted as the
        # observableFormula (the mirror of the importer's measurement-model line).
        obs = (out / 'observables.tsv').read_text()
        assert 'obs_ratio' in obs and OBS_FORMULA in obs

    def test_sbml_dose_response_is_re_pinned_and_keyed_by_dose(self, tmp_path):
        # The dose-response export path is language-agnostic, so an SBML scan takes the same
        # fixes as a BNGL one: each per-dose condition re-pins the fit-and-perturbed k1 (#892),
        # and a replicate listing its doses in another order is keyed by its own doses (#895).
        from pybnf.petab import export_job

        d = tmp_path / 'job'
        d.mkdir()
        (d / 'decay.xml').write_text(DECAY_SBML)
        (d / 'tc.exp').write_text('# time\tobs_ratio\n0\t100\n1\t60\n')
        (d / 'rep1.exp').write_text('# scale\tobs_ratio\n50\t30\n100\t60\n')
        (d / 'rep2.exp').write_text('# scale\tobs_ratio\n100\t61\n50\t29\n')
        (d / 'job.conf').write_text(textwrap.dedent(f"""\
            edition = 2
            job_type = de
            objective = sos
            model: decay.xml
            observable: obs_ratio, formula: {OBS_FORMULA}
            condition: fast, perturbations: k1 * 2
            experiment: tc, condition: fast, data: tc.exp
            experiment: dr, type: parameter_scan, t_end: 1, data: rep1.exp, rep2.exp
            uniform_var = k1 0.01 10
            """))
        out = export_job(d / 'job.conf', tmp_path / 'petab')

        def rows(name):
            with open(out / name, newline='') as fh:
                return list(csv.DictReader(fh, delimiter='\t'))
        assert [(r['conditionId'], r['targetId'], r['targetValue'])
                for r in rows('conditions.tsv')] == [
            ('cond_fast', 'k1', 'k1__REF * 2'),
            ('cond_dr_0', 'scale', '50'), ('cond_dr_0', 'k1', 'k1__REF'),
            ('cond_dr_1', 'scale', '100'), ('cond_dr_1', 'k1', 'k1__REF')]
        assert [(r['experimentId'], r['measurement']) for r in rows('measurements.tsv')
                if r['experimentId'] != 'tc'] == [
            ('dr_0', '30'), ('dr_1', '60'), ('dr_1', '61'), ('dr_0', '29')]

    def test_sbml_round_trips_byte_for_byte(self, tmp_path):
        # The dominant oracle: a native SBML job exports -> imports (ADR-0036) -> re-exports,
        # reproducing every PEtab file byte-for-byte. Import needs the petab math layer.
        pytest.importorskip('petab')
        from pybnf.petab import export_job, import_job

        conf = _write_sbml_job(tmp_path / 'job')
        petab1 = export_job(conf, tmp_path / 'petab1')
        import_job(petab1 / 'problem.yaml', tmp_path / 'imported')
        petab2 = export_job(tmp_path / 'imported' / 'imported.conf', tmp_path / 'petab2')

        names = sorted(p.name for p in petab1.iterdir())
        assert names == sorted(p.name for p in petab2.iterdir())
        for name in names:
            assert (petab1 / name).read_text() == (petab2 / name).read_text(), \
                f'{name} differs after export -> import -> re-export'

    def test_exported_sbml_problem_passes_petab_validation(self, tmp_path):
        # The external oracle: the exported SBML problem loads + validates via the real
        # petablint path (an SBML model needs libsbml, which petab pulls in).
        pytest.importorskip('petab')
        from petab.v2 import Problem
        from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks

        from pybnf.petab import export_job
        out = export_job(_write_sbml_job(tmp_path / 'job'), tmp_path / 'petab')
        problem = Problem.from_yaml(str(out / 'problem.yaml'))
        errors = [type(t).__name__ for t in default_validation_tasks
                  if (i := t.run(problem)) is not None
                  and getattr(i, 'level', None) == ValidationIssueSeverity.ERROR]
        assert errors == []


# ---------------------------------------------------------------------------
# 1c. Multi-model export mixing BNGL + SBML (ADR-0041, #430): the two-model round trip
# composes with the per-language emit (ADR-0040). A job declares a BNGL model and an SBML
# model, each experiment naming the one it simulates; the exported problem.yaml lists each in
# its own language, the modelId column links each measurement row to its model, and the
# whole thing round-trips export -> import -> re-export byte-for-byte.
# ---------------------------------------------------------------------------

_DEMO_DIR = Path(__file__).resolve().parents[1] / 'examples' / 'demo'
_DEMO_BNGL = 'parabola_v2.bngl'   # v1/v2/v3, observable x + function y


def _write_mixed_job(d):
    """A two-model job mixing a BNGL model (parabola_v2: observable x) and the crafted SBML
    decay model (its obs_ratio measurement model), one experiment each naming its model."""
    import shutil
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy(_DEMO_DIR / _DEMO_BNGL, d / _DEMO_BNGL)
    (d / 'decay.xml').write_text(DECAY_SBML)
    (d / 'pa.exp').write_text('# time\tx\n0\t-10\n1\t-9\n2\t-8\n')
    (d / 'dec.exp').write_text('# time\tobs_ratio\n0\t100\n1\t60\n2\t36\n')
    conf = d / 'job.conf'
    conf.write_text(textwrap.dedent(f"""\
        edition = 2
        job_type = de
        objective = sos
        model: {_DEMO_BNGL}
        model: decay.xml
        observable: obs_ratio, formula: {OBS_FORMULA}
        experiment: pa, model: {_DEMO_BNGL}, data: pa.exp
        experiment: dec, model: decay.xml, data: dec.exp
        uniform_var = v1 0 10
        uniform_var = v2 0 10
        uniform_var = v3 0 10
        uniform_var = k1 0.01 10
        """))
    return conf


class TestMixedBnglSbmlExport:

    def test_problem_yaml_emits_each_model_in_its_language(self, tmp_path):
        from pybnf.petab import export_job
        out = export_job(_write_mixed_job(tmp_path / 'job'), tmp_path / 'petab')
        yaml = (out / 'problem.yaml').read_text()
        # The BNGL model is PEtab-cleaned (no begin actions), the SBML carried verbatim.
        assert 'location: parabola_v2.bngl' in yaml and 'language: bngl' in yaml
        assert 'location: decay.xml' in yaml and 'language: sbml' in yaml
        assert (out / 'decay.xml').read_text() == DECAY_SBML
        # The SBML observable is the measurement-model formula; the BNGL one is the bare name.
        obs = {r['observableId']: r['observableFormula']
               for r in csv.DictReader(open(out / 'observables.tsv'), delimiter='\t')}
        assert obs == {'obs_x': 'x', 'obs_ratio': OBS_FORMULA}
        # The modelId column links each measurement row to its model.
        rows = list(csv.DictReader(open(out / 'measurements.tsv'), delimiter='\t'))
        assert {r['modelId'] for r in rows} == {'parabola_v2', 'decay'}

    def test_mixed_round_trips_byte_for_byte(self, tmp_path):
        # The dominant oracle: a mixed BNGL + SBML job exports -> imports (the SBML expression
        # observable becomes a measurement model, ADR-0036) -> re-exports byte-identically.
        pytest.importorskip('petab')
        from pybnf.petab import export_job, import_job

        conf = _write_mixed_job(tmp_path / 'job')
        petab1 = export_job(conf, tmp_path / 'petab1')
        import_job(petab1 / 'problem.yaml', tmp_path / 'imported')
        petab2 = export_job(tmp_path / 'imported' / 'imported.conf', tmp_path / 'petab2')

        names = sorted(p.name for p in petab1.iterdir())
        assert names == sorted(p.name for p in petab2.iterdir())
        for name in names:
            assert (petab1 / name).read_text() == (petab2 / name).read_text(), \
                f'{name} differs after export -> import -> re-export'

    def test_imported_mixed_conf_declares_both_models(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.parse import ploop
        from pybnf.petab import export_job, import_job

        conf = _write_mixed_job(tmp_path / 'job')
        export_job(conf, tmp_path / 'petab1')
        import_job(tmp_path / 'petab1' / 'problem.yaml', tmp_path / 'imported')
        text = (tmp_path / 'imported' / 'imported.conf').read_text()
        assert 'model: parabola_v2.bngl' in text and 'model: decay.xml' in text
        # The SBML expression observable rides the measurement-model layer (ADR-0036).
        d = ploop(text.splitlines(keepends=True))
        meas = {k[1]: v for k, v in d.items()
                if isinstance(k, tuple) and k[0] == 'measurement'}
        assert meas == {'obs_ratio': OBS_FORMULA}
        # Both model files carried verbatim into the imported job.
        assert (tmp_path / 'imported' / 'decay.xml').read_text() == DECAY_SBML


# ---------------------------------------------------------------------------
# 2. Config wiring: an SBML conf's formula line builds the layer (SBML namespace)
# ---------------------------------------------------------------------------

def _sbml_config(tmp_path, *, backend='roadrunner'):
    """A real Configuration for the crafted SBML model + the measurement-model line."""
    import os

    from pybnf import config as config_mod
    from pybnf.parse import ploop
    (tmp_path / 'decay.xml').write_text(DECAY_SBML)
    (tmp_path / 'meas.exp').write_text(
        '# time\tobs_ratio\n'
        + ''.join(f'{t}\t{_analytic(t)}\n' for t in (0.0, 1.0, 2.0)))
    conf_text = textwrap.dedent(f"""\
        edition = 2
        job_type = de
        objective = sos
        sbml_backend = {backend}
        model: decay.xml
        observable: obs_ratio, formula: {OBS_FORMULA}
        experiment: meas, data: meas.exp
        uniform_var = k1 0.01 10
        population_size = 4
        max_iterations = 1
        verbosity = 0
        """)
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        return config_mod.Configuration(ploop(conf_text.splitlines(keepends=True)))
    finally:
        os.chdir(home)


class TestSbmlConfigWiring:

    def test_config_builds_layer_with_sbml_namespace(self, tmp_path):
        pytest.importorskip('petab')
        conf = _sbml_config(tmp_path)
        assert conf.obj.measurement and len(conf.obj.measurement) == 1
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs_ratio'
        # species u parameters u compartments (the SBML ParamList analogue, ADR-0036).
        assert mm.allowed_symbols == {'A', 'B', 'k1', 'scale', 'cell'}
        # scale + cell are fixed -> constants; k1 is free -> resolved from the PSet.
        assert mm.constants == {'scale': 100.0, 'cell': 1.0}


# A crafted SBML model with an assignment-rule variable: ``total := A + B`` (a value-less
# parameter assigned every step). The forward A->B kinetics are irrelevant -- the test only
# builds the Configuration, which is where the #464 namespace check lives.
RULE_SBML = DECAY_SBML.replace(
    '      <parameter id="scale" value="100" constant="true"/>\n',
    '      <parameter id="scale" value="100" constant="true"/>\n'
    '      <parameter id="total" constant="false"/>\n').replace(
    '    </listOfReactions>\n',
    '    </listOfReactions>\n'
    '    <listOfRules>\n'
    '      <assignmentRule variable="total">\n'
    '        <math xmlns="http://www.w3.org/1998/Math/MathML">\n'
    '          <apply><plus/><ci> A </ci><ci> B </ci></apply>\n'
    '        </math>\n'
    '      </assignmentRule>\n'
    '    </listOfRules>\n')


def _rule_config(tmp_path, formula):
    """Build a Configuration for ``RULE_SBML`` whose measurement formula is ``formula``.
    A reference to the assignment-rule variable ``total`` is inlined to ``A + B`` (the #465
    path), so the layer builds rather than rejecting (the superseded #464 path)."""
    import os

    from pybnf import config as config_mod
    from pybnf.parse import ploop
    (tmp_path / 'ruled.xml').write_text(RULE_SBML)
    (tmp_path / 'meas.exp').write_text('# time\tobs\n0\t1.0\n1\t1.0\n')
    conf_text = textwrap.dedent(f"""\
        edition = 2
        job_type = de
        objective = sos
        sbml_backend = roadrunner
        model: ruled.xml
        observable: obs, formula: {formula}
        experiment: meas, data: meas.exp
        uniform_var = k1 0.01 10
        population_size = 4
        max_iterations = 1
        verbosity = 0
        """)
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        return config_mod.Configuration(ploop(conf_text.splitlines(keepends=True)))
    finally:
        os.chdir(home)


class TestAssignmentRuleFormulaResolved:
    """A measurement formula that references an SBML assignment-rule variable is **resolved at
    config build** by inlining the rule's RHS down to the species it is defined over (#465, the
    option-2 successor to #464's rejection): ``observable: obs, formula: total`` becomes a layer
    over ``A + B``, since the D2D convenience observable IS the assignment rule. The rule target
    itself stays out of the allowed namespace (it is never bound as a symbol)."""

    def test_referencing_an_assignment_rule_var_inlines_to_species(self, tmp_path):
        pytest.importorskip('petab')
        conf = _rule_config(tmp_path, 'total')
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs'
        # The rule ``total := A + B`` was inlined: the model now scores ``A + B`` ...
        assert mm.formula == 'A + B'
        # ... over the species the rule is defined on, and the rule target is never a symbol.
        assert {'A', 'B'} <= mm.allowed_symbols
        assert 'total' not in mm.allowed_symbols

    def test_reconstructing_from_species_still_builds(self, tmp_path):
        # The hand-reconstructed species formula is identical to the inlined rule: it builds the
        # same layer, with the rule target absent from the allowed namespace.
        pytest.importorskip('petab')
        conf = _rule_config(tmp_path, 'A + B')
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs'
        assert mm.formula == 'A + B'
        assert {'A', 'B'} <= mm.allowed_symbols
        assert 'total' not in mm.allowed_symbols


@pytest.mark.skipif(not _HAS_BECKER, reason='becker_epor.xml fixture missing')
class TestBeckerAssignmentRuleResolved:
    """The issue's exact reproduction on the vendored BioModels EpoR fixture: a formula naming
    the D2D ``Epo_cells`` assignment-rule observable now **builds**, the rule inlined to the
    species it is defined over (``Epo_EpoRi + dEpoi``) -- the same column the sibling smoke test
    (#462) scores via the hand-reconstructed formula (#465, superseding #464's rejection)."""

    def test_becker_epo_cells_inlines_at_config_build(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.parse import ploop
        from pybnf import config as config_mod
        (tmp_path / 'becker_tc.exp').write_text(
            '# time\tEpo_cells\tEpo_cells_SD\n0\t1.0\t0.1\n10\t1.0\t0.1\n')
        conf_text = textwrap.dedent(f"""\
            edition = 2
            job_type = trf
            objective = chi_sq
            sbml_backend = roadrunner
            model: {_BECKER_XML}
            observable: Epo_cells, formula: Epo_cells
            experiment: tc, data: becker_tc.exp
            uniform_var = kon 1e-5 1e-2
            uniform_var = koff 1e-3 1e-1
            population_size = 4
            max_iterations = 1
            verbosity = 0
            """)
        import os
        home = os.getcwd()
        os.chdir(tmp_path)
        try:
            conf = config_mod.Configuration(ploop(conf_text.splitlines(keepends=True)))
        finally:
            os.chdir(home)
        mm = conf.obj.measurement.models[0]
        # The D2D ``Epo_cells := Epo_EpoRi + dEpoi`` rule was inlined to its species ...
        assert mm.observable_id == 'Epo_cells'
        assert mm.formula == 'Epo_EpoRi + dEpoi'
        # ... and the rule target itself is never bound as a namespace symbol.
        assert {'Epo_EpoRi', 'dEpoi'} <= mm.allowed_symbols
        assert 'Epo_cells' not in mm.allowed_symbols


# ---------------------------------------------------------------------------
# 2c. Antimony (.ant) config wiring: the formula namespace is built from the SBML
#     the model converts to at load, not from parsing the .ant as BNGL (#463)
# ---------------------------------------------------------------------------

# A crafted Antimony model: A -> B decay with an assignment-rule observable ``total := A + B``.
CRAFT_ANT = """\
model craft
  species A = 10, B = 0;
  k1 = 0.5;
  J0: A -> B; k1*A;
  total := A + B;
end
"""

_BECKER_ANT = Path(__file__).resolve().parent / 'sbml_files' / 'becker_epor.ant'
_HAS_BECKER_ANT = _BECKER_ANT.exists()


def _ant_config(tmp_path, formula, *, model='craft.ant', model_text=CRAFT_ANT,
                obs_col='obs', free=(('k1', 0.01, 10),)):
    """Build a Configuration for an Antimony model whose measurement formula is ``formula``.

    ``.ant`` is a bngsim-only path (no roadrunner-antimony loader), so callers gate on
    ``@pytest.mark.bngsim_antimony``. Lines are assembled explicitly (not via a dedented
    template) so a multi-line free-parameter block keeps its indentation."""
    import os

    from pybnf import config as config_mod
    from pybnf.parse import ploop
    if model_text is not None:
        (tmp_path / model).write_text(model_text)
    (tmp_path / 'meas.exp').write_text(f'# time\t{obs_col}\n0\t10\n1\t6\n')
    lines = ['edition = 2', 'job_type = de', 'objective = sos', 'sbml_backend = bngsim',
             f'model: {model}', f'observable: {obs_col}, formula: {formula}',
             'experiment: meas, data: meas.exp']
    lines += [f'uniform_var = {n} {lo} {hi}' for n, lo, hi in free]
    lines += ['population_size = 4', 'max_iterations = 1', 'verbosity = 0']
    conf_text = '\n'.join(lines) + '\n'
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        return config_mod.Configuration(ploop(conf_text.splitlines(keepends=True)))
    finally:
        os.chdir(home)


@pytest.mark.bngsim_antimony
class TestAntimonyConfigWiring:
    """A measurement formula over an Antimony model's species must validate: a ``.ant`` model
    is converted to SBML at load, so its species/parameter namespace is fully available --
    building the namespace by parsing the ``.ant`` as BNGL (the old path) wrongly rejected
    every species as "not a known model entity" (#463). The routed SBML path also inherits the
    assignment-rule handling: the target is namespace-excluded, and a formula naming it is inlined
    to species (#465)."""

    def test_ant_species_formula_builds_the_layer(self, tmp_path):
        pytest.importorskip('petab')
        conf = _ant_config(tmp_path, 'A + B')
        assert conf.obj.measurement and len(conf.obj.measurement) == 1
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs'
        # The species the .ant declares are in the namespace (the #463 regression: before, the
        # .ant parsed as BNGL and the species were absent, so this formula was rejected).
        assert {'A', 'B'} <= mm.allowed_symbols

    def test_ant_assignment_rule_var_inlines_via_sbml_path(self, tmp_path):
        # The Antimony ``total := A + B`` becomes an SBML assignmentRule, so routing .ant through
        # parse_sbml carries the #465 inlining: a formula naming it resolves to ``A + B``.
        pytest.importorskip('petab')
        conf = _ant_config(tmp_path, 'total')
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs'
        assert mm.formula == 'A + B'
        assert {'A', 'B'} <= mm.allowed_symbols
        assert 'total' not in mm.allowed_symbols

    @pytest.mark.skipif(not _HAS_BECKER_ANT, reason='becker_epor.ant fixture missing')
    def test_becker_ant_species_formula_builds(self, tmp_path):
        # The issue's exact reproduction: the becker .ant scored through a measurement formula
        # over two of its species (the D2D Epo_cells observable, reconstructed). Before #463
        # this raised "'Epo_EpoRi' is not a known model entity"; now it builds end to end.
        pytest.importorskip('petab')
        conf = _ant_config(
            tmp_path, 'Epo_EpoRi + dEpoi', model=str(_BECKER_ANT), model_text=None,
            obs_col='obs_cells', free=(('kon', 1e-5, 1e-2), ('koff', 1e-3, 1e-1)))
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'obs_cells'
        assert {'Epo_EpoRi', 'dEpoi'} <= mm.allowed_symbols
        # The assignment-rule observables are excluded from the .ant namespace (#464/#465).
        assert 'Epo_cells' not in mm.allowed_symbols

    @pytest.mark.skipif(not _HAS_BECKER_ANT, reason='becker_epor.ant fixture missing')
    def test_becker_ant_epo_cells_rule_inlines_like_xml(self, tmp_path):
        # The ``.ant`` parity acceptance (#465): naming the D2D ``Epo_cells`` assignment-rule
        # observable on the Antimony form inlines to the SAME species formula as the ``.xml``
        # peer (the Antimony ``Epo_cells := Epo_EpoRi + dEpoi`` converts to the same SBML rule).
        pytest.importorskip('petab')
        conf = _ant_config(
            tmp_path, 'Epo_cells', model=str(_BECKER_ANT), model_text=None,
            obs_col='Epo_cells', free=(('kon', 1e-5, 1e-2), ('koff', 1e-3, 1e-1)))
        mm = conf.obj.measurement.models[0]
        assert mm.observable_id == 'Epo_cells'
        assert mm.formula == 'Epo_EpoRi + dEpoi'
        assert 'Epo_cells' not in mm.allowed_symbols


# ---------------------------------------------------------------------------
# 3. The layer on a real RoadRunner SBML trace (core dependency; normal tier)
# ---------------------------------------------------------------------------

def _simulate(model_cls, xml_path):
    """Simulate the crafted model at k1=0.5 over t=0..4 (step 0.5) and return its Data."""
    from pybnf.pset import FreeParameter, PSet, TimeCourse
    ps = PSet([FreeParameter('k1', 'uniform_var', 0, 1, value=K1_TRUE)])
    model = model_cls(str(xml_path), str(xml_path), pset=ps,
                      actions=(TimeCourse({'time': '4', 'step': '0.5'}),))
    ds = model.execute(str(xml_path.parent), 'decay', 0)
    layer = MeasurementLayer([
        MeasurementModel('obs_ratio', OBS_FORMULA, {'A', 'B', 'scale'},
                         constants={'scale': SCALE})])
    layer.apply({model.name: ds}, {'k1': K1_TRUE})
    return ds[next(iter(ds))]


class TestLayerOnRoadRunnerTrace:

    def test_materialized_column_matches_analytic_and_hand_numpy(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.pset import SbmlModelNoTimeout
        (tmp_path / 'decay.xml').write_text(DECAY_SBML)
        data = _simulate(SbmlModelNoTimeout, tmp_path / 'decay.xml')

        assert 'obs_ratio' in data.cols
        t = data['time']
        # (a) matches the closed-form reference (whole pipeline, ODE tolerance)
        np.testing.assert_allclose(data['obs_ratio'], _analytic(t), rtol=1e-4)
        # (b) the layer's lambdify output is exactly a direct numpy recomputation over the
        # SAME trace's species (lambdify vs hand numpy -- isolates the layer from the ODE).
        np.testing.assert_allclose(
            data['obs_ratio'], SCALE * data['A'] / (data['A'] + data['B']), rtol=1e-12)


class TestAssignmentRuleObservableMaterializesLikeSpecies:
    """The #465 analytic oracle: a measurement formula that names an SBML assignment-rule
    variable materializes (over a real RoadRunner trace) to the **same column** as the
    hand-reconstructed species formula -- the rule ``total := A + B`` inlined to ``A + B``
    equals a direct numpy ``A + B`` over the trace, so naming the convenience observable and
    hand-writing its species form are interchangeable (the issue's acceptance test)."""

    def test_inlined_rule_observable_equals_hand_species_column(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.petab._sbml import parse_model as parse_sbml
        from pybnf.petab.formula import inline_derived_symbols
        from pybnf.pset import FreeParameter, PSet, SbmlModelNoTimeout, TimeCourse

        # RULE_SBML is DECAY_SBML + ``total := A + B``; simulate it on RoadRunner.
        (tmp_path / 'ruled.xml').write_text(RULE_SBML)
        ent = parse_sbml(RULE_SBML)
        namespace = set(ent.namespace_symbols)
        # Inline ``total`` exactly as config._load_measurement_models does, then materialize it
        # alongside the hand-reconstructed species formula on the same trace.
        inlined = inline_derived_symbols('total', ent.derived_symbols, observable_id='from_rule')
        assert inlined == 'A + B'                      # the rule resolved to its species
        assert 'total' not in namespace                # the target is never bound as a symbol

        ps = PSet([FreeParameter('k1', 'uniform_var', 0, 1, value=K1_TRUE)])
        xml = str(tmp_path / 'ruled.xml')
        model = SbmlModelNoTimeout(xml, xml, pset=ps,
                                   actions=(TimeCourse({'time': '4', 'step': '0.5'}),))
        ds = model.execute(str(tmp_path), 'decay', 0)
        MeasurementLayer([
            MeasurementModel('from_rule', inlined, namespace, dict(ent.constants)),
            MeasurementModel('from_species', 'A + B', namespace, dict(ent.constants)),
        ]).apply({model.name: ds}, {'k1': K1_TRUE})
        data = ds[next(iter(ds))]

        # The inlined-rule column equals the hand species formula's column, bit for bit ...
        np.testing.assert_allclose(data['from_rule'], data['from_species'], rtol=1e-12)
        # ... and both equal a direct numpy A + B over the same trace (lambdify vs hand numpy).
        np.testing.assert_allclose(
            data['from_rule'], np.asarray(data['A']) + np.asarray(data['B']), rtol=1e-12)


# ---------------------------------------------------------------------------
# 4. Dual-backend agreement (-m recovery, bngsim): the layer is backend-agnostic
# ---------------------------------------------------------------------------

@pytest.mark.recovery
@pytest.mark.bngsim
class TestDualBackendLayer:

    def test_layer_agrees_across_roadrunner_and_bngsim(self, tmp_path):
        """The measurement layer's computed ``observableFormula`` column agrees across
        RoadRunner and bngsim (and both match the analytic reference). Neither backend
        exposes a computed observable -- the layer materializes it identically over each
        backend's species trajectory, which is the whole point of ADR-0036."""
        pytest.importorskip('petab')
        from pybnf.bngsim_sbml_model import BngsimSbmlModelNoTimeout
        from pybnf.pset import SbmlModelNoTimeout
        (tmp_path / 'decay.xml').write_text(DECAY_SBML)

        rr = _simulate(SbmlModelNoTimeout, tmp_path / 'decay.xml')
        bg = _simulate(BngsimSbmlModelNoTimeout, tmp_path / 'decay.xml')

        t = rr['time']
        np.testing.assert_allclose(rr['time'], bg['time'])
        # Both backends' layer columns match the analytic reference (ODE tolerance)...
        np.testing.assert_allclose(rr['obs_ratio'], _analytic(t), rtol=1e-4)
        np.testing.assert_allclose(bg['obs_ratio'], _analytic(t), rtol=1e-4)
        # ...and agree with each other -- the backend-agnostic guarantee.
        np.testing.assert_allclose(rr['obs_ratio'], bg['obs_ratio'], rtol=1e-3)


# ---------------------------------------------------------------------------
# 5. The real-world Boehm problem reproduces its published data
#
# The crafted decay model above isolates the layer with an analytic oracle; this closes
# the loop on the HEADLINE milestone -- the externally-authored Boehm v2 problem imported
# end to end (ADR-0037). Simulated at the published optimum (the SBML's embedded parameter
# values) on RoadRunner, the imported measurement layer's materialized observable columns
# track the published measurement table (the fit IS the optimum), and agree across
# RoadRunner and bngsim.
#
# Tier split (mirrors the module docstring's rule): the RoadRunner leg is a core-dependency
# path and runs in the DEFAULT tier (~3s -- a real stiff-ODE sim of the full model, but a
# single one, cheap enough for the per-push gate), so it is unmarked. The bngsim cross-check
# is the expensive one and stays opt-in (-m recovery + @pytest.mark.bngsim). Keeping the
# RoadRunner leg in the default tier is what restores the one end-to-end real-backend signal
# that #515 dropped from per-push CI (#517).
# ---------------------------------------------------------------------------

_BOEHM_DIR = Path(__file__).resolve().parent / 'petab_fixtures' / 'boehm_v2'
_BOEHM_OBS = ('pSTAT5A_rel', 'pSTAT5B_rel', 'rSTAT5A_rel')
# The estimated model parameters (the 3 sd_* sigmas do not enter the trajectory).
_BOEHM_FREE = ('Epo_degradation_BaF3', 'k_exp_hetero', 'k_exp_homo',
               'k_imp_hetero', 'k_imp_homo', 'k_phos')


def _boehm_measurement_data():
    rows = list(csv.DictReader(open(_BOEHM_DIR / 'measurement_data.tsv'), delimiter='\t'))
    return {oid: (np.array([float(r['time']) for r in rows if r['observableId'] == oid]),
                  np.array([float(r['measurement']) for r in rows if r['observableId'] == oid]))
            for oid in _BOEHM_OBS}


def _simulate_boehm(model_cls, out_dir):
    """Import Boehm into ``out_dir``, simulate the SBML at the published optimum on
    ``model_cls``, apply the imported measurement layer, and return the materialized Data.

    The published optimum is the SBML's embedded parameter ``value`` attributes (read via the
    stdlib ``_sbml`` constants snapshot); the measurement models come from the imported conf's
    ``observable: <id>, formula: <expr>`` lines (specC17 already inlined, ADR-0037)."""
    from pybnf.parse import ploop
    from pybnf.petab import import_job
    from pybnf.petab._sbml import parse_model as parse_sbml
    from pybnf.pset import FreeParameter, PSet, TimeCourse
    out = import_job(_BOEHM_DIR / 'Boehm_JProteomeRes2014.yaml', out_dir)
    xml = str(out / 'model_Boehm_JProteomeRes2014.xml')
    ent = parse_sbml(Path(xml).read_text())
    consts, namespace = ent.constants, set(ent.namespace_symbols)
    layer_consts = {n: v for n, v in consts.items() if n not in _BOEHM_FREE}
    conf = ploop((out / 'imported.conf').read_text().splitlines(keepends=True))
    models = [MeasurementModel(k[1], v, namespace, layer_consts)
              for k, v in conf.items() if isinstance(k, tuple) and k[0] == 'measurement']
    pset = PSet([FreeParameter(n, 'uniform_var', 1e-6, 1e6, value=consts[n])
                 for n in _BOEHM_FREE])
    model = model_cls(xml, xml, pset=pset, actions=(TimeCourse({'time': '240', 'step': '2.5'}),))
    ds = model.execute(str(out), 'boehm', 0)
    MeasurementLayer(models).apply({model.name: ds}, {n: consts[n] for n in _BOEHM_FREE})
    return ds[next(iter(ds))]


class TestBoehmRecovery:

    def test_roadrunner_reproduces_published_data(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.pset import SbmlModelNoTimeout
        data = _simulate_boehm(SbmlModelNoTimeout, tmp_path / 'out')
        for oid, (t, y) in _boehm_measurement_data().items():
            assert oid in data.cols                       # the layer materialized the column
            pred = np.interp(t, data['time'], data[oid])
            # The model is the published optimum, so the materialized column tracks the data
            # (to its fitted noise): a high correlation and a residual small vs the data range.
            assert np.corrcoef(pred, y)[0, 1] > 0.9
            assert np.sqrt(np.mean((pred - y) ** 2)) < 0.15 * (y.max() - y.min())

    @pytest.mark.recovery
    @pytest.mark.bngsim
    def test_layer_agrees_across_roadrunner_and_bngsim_on_boehm(self, tmp_path):
        """Neither backend exposes Boehm's computed observables; the measurement layer
        materializes them identically over each backend's species trajectory (ADR-0036),
        even on a real stiff model with assignment/initial-assignment rules."""
        pytest.importorskip('petab')
        from pybnf.bngsim_sbml_model import BngsimSbmlModelNoTimeout
        from pybnf.pset import SbmlModelNoTimeout
        rr = _simulate_boehm(SbmlModelNoTimeout, tmp_path / 'rr')
        bg = _simulate_boehm(BngsimSbmlModelNoTimeout, tmp_path / 'bg')
        for oid in _BOEHM_OBS:
            on_rr_grid = np.interp(rr['time'], bg['time'], bg[oid])
            np.testing.assert_allclose(on_rr_grid, rr[oid], rtol=1e-3, atol=1e-3)


# An SBML model whose rate constant is derived: `beta_N` carries a placeholder value="0.0" and
# an initialAssignment computing it from three parameters. This is Bertozzi_PNAS2020's shape,
# which the scan of the public PEtab benchmark collection found wrong today (#795).
DERIVED_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="derived">
    <listOfCompartments>
      <compartment id="cell" size="1" constant="true"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="I" compartment="cell" initialConcentration="2" constant="false" boundaryCondition="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="R0_" value="3" constant="true"/>
      <parameter id="gamma_" value="0.5" constant="true"/>
      <parameter id="N_" value="10" constant="true"/>
      <parameter id="beta_N" value="0.0" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="beta_N">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><divide/>
            <apply><times/><ci>R0_</ci><ci>gamma_</ci></apply>
            <ci>N_</ci>
          </apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
  </model>
</sbml>
"""


class TestDerivedParameterObservable:
    """An observable over a parameter an ``initialAssignment`` derives (#795).

    The scanner drops the placeholder attribute, so the value is not silently wrong; the loader
    inlines the definition, so the observable is not merely refused either."""

    def _conf(self, tmp_path, formula, model_text=DERIVED_SBML, extra='',
              objective='objective = chi_sq'):
        import os
        import textwrap
        from pybnf import config as config_mod
        from pybnf.parse import ploop
        (tmp_path / 'derived.xml').write_text(model_text)
        (tmp_path / 'tc.exp').write_text('# time\trate\trate_SD\n0\t1.0\t0.1\n1\t1.0\t0.1\n')
        conf_text = textwrap.dedent(f"""\
            edition = 2
            job_type = trf
            {objective}
            sbml_backend = roadrunner
            model: derived.xml
            observable: rate, formula: {formula}
            experiment: tc, data: tc.exp
            uniform_var = R0_ 1 5
            population_size = 4
            max_iterations = 1
            verbosity = 0
            """) + extra
        home = os.getcwd()
        os.chdir(tmp_path)
        try:
            return config_mod.Configuration(ploop(conf_text.splitlines(keepends=True)))
        finally:
            os.chdir(home)

    def test_the_observable_inlines_to_the_entities_it_is_computed_from(self, tmp_path):
        pytest.importorskip('petab')
        conf = self._conf(tmp_path, 'beta_N * I')
        mm = conf.obj.measurement.models[0]
        assert 'beta_N' not in mm.formula        # the placeholder value is never bound
        assert {'R0_', 'gamma_', 'N_', 'I'} <= mm.allowed_symbols
        assert 'beta_N' not in mm.allowed_symbols

    def test_the_materialized_column_is_the_value_the_model_starts_from(self, tmp_path):
        # Before the fix the scanner reported beta_N = 0.0, so this column was all zeros.
        pytest.importorskip('petab')
        import numpy as np
        from pybnf.data import Data
        conf = self._conf(tmp_path, 'beta_N * I')
        mm = conf.obj.measurement.models[0]
        data = Data()
        data.cols = {'time': 0, 'I': 1}
        data.data = np.array([[0., 2.], [1., 4.]])
        got = mm.materialize(data, pset_values={'R0_': 3.0})
        np.testing.assert_allclose(got, (3.0 * 0.5 / 10.0) * np.array([2., 4.]))
        assert not np.allclose(got, 0.0)

    def test_the_column_tracks_a_fitted_dependency(self, tmp_path):
        # The property that makes the import-time view agree with the runtime (ADR-0094): R0_ is
        # a free parameter, so the derived rate constant moves with the fit rather than staying
        # at whatever the model file implied.
        pytest.importorskip('petab')
        import numpy as np
        from pybnf.data import Data
        conf = self._conf(tmp_path, 'beta_N * I')
        mm = conf.obj.measurement.models[0]
        data = Data()
        data.cols = {'time': 0, 'I': 1}
        data.data = np.array([[0., 2.]])
        low = mm.materialize(data, pset_values={'R0_': 1.0})
        high = mm.materialize(data, pset_values={'R0_': 4.0})
        np.testing.assert_allclose(high / low, 4.0)

    def test_an_assignment_over_something_that_moves_refuses_at_load(self, tmp_path):
        pytest.importorskip('petab')
        from pybnf.printing import PybnfError
        moving = DERIVED_SBML.replace('<ci>N_</ci>\n          </apply>',
                                      '<ci>I</ci>\n          </apply>')
        assert '<ci>I</ci>' in moving          # the assignment really reads the species now
        with pytest.raises(PybnfError) as excinfo:
            self._conf(tmp_path, 'beta_N * I', model_text=moving)
        message = str(excinfo.value)
        assert 'initial assignment' in message
        assert 'changes during the simulation' in message

    def test_a_prediction_noise_formula_may_name_a_derived_parameter(self, tmp_path):
        # The sibling layer reads the same model namespace, so it has to inline the same way.
        # Without this a derived parameter works in `observable:` and is rejected as an unknown
        # symbol in `sigma = prediction_formula`, which is a #465 gap the initial-assignment work
        # would otherwise have widened.
        pytest.importorskip('petab')
        conf = self._conf(
            tmp_path, 'I',
            objective='noise_model = normal, sigma = prediction_formula beta_N * I')
        formulas = [src.formula for _label, src in conf._prediction_noise_sources()]
        assert formulas and all('beta_N' not in f for f in formulas)
        assert any('R0_' in f for f in formulas)
