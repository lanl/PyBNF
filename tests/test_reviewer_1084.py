"""Reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, commit de4cee93).

Written by a reviewer who did not write the change. Each test takes its expected value from
something other than PyBNF's own output. The oracles:

1. **libpetab-python 0.11.0's ``CheckGloballyUniqueIds``**, run on the problem the exporter
   writes with its own check turned off. The exporter must refuse exactly the jobs libpetab
   finds a clash in, and name the same ids (``test_refusals_agree_with_libpetab``). These tests
   skip on a libpetab-python without the check.
2. **A hand reading of each job against PEtab v2's rule** (an id is defined once and is not a
   name the model declares; a parameter row may share a model entity's name): the ids in
   ``JOBS`` below were written down from the conf and model text before the exporter ran
   (``test_export_refuses_the_ids_read_off_the_job``). Runs on any libpetab-python.
3. **libpetab-python's SBML model** (``SbmlModel.has_entity_with_id``, libsbml's
   ``getElementBySId``) for the entities of an SBML document, and **its BNGL model**
   (``BnglModel.has_entity_with_id``) for those of a BNGL text.
4. **libpetab-python's full default lint** (``Problem.validate()``) for whether a PEtab
   problem is one a reader accepts: the source problem of the round trip, the re-exported
   shipped problems, and the two Mitra-2019 exports.
5. **A hand count from the conf and its data files** for the ids that clash inside one table
   (five doses and one time course are six experiments), and **the conf text** for what a
   refusal message may say about a name.

A test that fails at de4cee93 is ``xfail(strict=False, raises=...)`` with the finding in its
reason. ``raises`` names the one exception the finding produces, so an import error or any
other failure still fails the test.

Adapted by the author after the fixes for this review, with nothing else changed:

- The SBML cases of finding M1 that the fixed reader now agrees on (the ids of a kineticLaw,
  a unit and a listOfSpecies) move from ``DISAGREEMENTS`` to ``JOBS``, and the Level 3
  Version 2 document loses its ``xfail``. The package cases (fbc, groups) keep theirs, now
  ``strict``: the reader leaves package ids out by design, and says so.
- Finding L1: the labelled-function job moves to ``JOBS``. The reader test of a labelled
  function line now takes the BNGL grammar as its oracle (BNG2.pl reads the function ``f``,
  not ``lab``), because libpetab-python 0.11.0 reads no function from that line.
- Finding L2: the two message tests lose their ``xfail``.

Adapted again by the author after the seventh commit, which reads no function on a function line
with a line label or an index, as libpetab-python 0.11.0's BNGL reader does: the reader test of a labelled function line, whose oracle is BNG2.pl, becomes a strict ``xfail``.

Adapted again by the author after merging main at 058551cc, whose #1099 (#1095) reads a BNGL
parameters block with one shared reader and BNG2.pl's rule: its case of a parameters block
opened by ``Begin Parameters`` becomes a strict ``xfail``: main's reader opens the block only on
the lower-case keyword, and libpetab-python 0.11.0's reader in any case.
"""

import csv
import os
import re
import shutil
from importlib import import_module
from pathlib import Path

import pytest

from pybnf import config, parse
from pybnf._bngl_parameters import ParameterLineError
from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.petab.import_ import import_job
from pybnf.printing import PybnfError

from ._libsbml_ids import skip_if_libsbml_misses_l3v2_rule_ids

bngl_reader = import_module('pybnf.petab._bngl')
sbml_reader = import_module('pybnf.petab._sbml')

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
CONDITIONS = EXAMPLES / 'tutorial' / '47_condition_perturbations'
DEMO = EXAMPLES / 'demo'
SBML_TUTORIAL = EXAMPLES / 'tutorial' / '11_interop'
MIXED = EXAMPLES / 'tutorial' / '31_bngl_sbml_fit'
MITRA = EXAMPLES / 'real-world' / 'Mitra-2019'

# The checker is looked up at import, so a renamed or missing checker is an error here and
# cannot hide behind an xfail below.
_REAL_CHECK = export_module._refuse_ids_that_are_not_unique


# ---------------------------------------------------------------------------
# libpetab-python as the oracle
# ---------------------------------------------------------------------------

def _unique_ids_task():
    lint = pytest.importorskip('petab.v2.lint')
    task = getattr(lint, 'CheckGloballyUniqueIds', None)
    if task is None:
        pytest.skip('this libpetab-python has no CheckGloballyUniqueIds (added in 0.11.0)')
    return task()


def _ids_libpetab_finds_clashing(problem_yaml):
    task = _unique_ids_task()
    from petab.v2 import Problem
    issue = task.run(Problem.from_yaml(str(problem_yaml)))
    return set(re.findall(r'`([^`]+)` \(', issue.message)) if issue is not None else set()


def _libpetab_lint_errors(problem_yaml):
    """The errors of libpetab-python's full default lint, as ``[message, ...]``."""
    pytest.importorskip('petab.v2.lint')
    from petab.v2 import Problem
    return [issue.message for issue in Problem.from_yaml(str(problem_yaml)).validate()
            if type(issue).__name__ == 'ValidationError']


def _ids_the_exporter_refuses(message):
    return set(re.findall(r"'([^']+)' for ", message))


def _refused_ids(conf, out, **kwargs):
    """The ids the exporter refuses ``conf`` for; an empty set when it exports."""
    try:
        export_job(conf, out, **kwargs)
    except PybnfError as e:
        assert 'CheckGloballyUniqueIds' in str(e), str(e)
        return _ids_the_exporter_refuses(str(e))
    return set()


def _refusal(conf, out):
    with pytest.raises(PybnfError, match='CheckGloballyUniqueIds') as refused:
        export_job(conf, out)
    return str(refused.value)


def _export_unchecked(conf, out, monkeypatch, **kwargs):
    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique',
                        lambda *args, **kw: None)
    try:
        return export_job(conf, out, **kwargs)
    finally:
        monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', _REAL_CHECK)


def _column(path, name):
    with open(path) as f:
        return [row[name] for row in csv.DictReader(f, delimiter='\t')]


# ---------------------------------------------------------------------------
# Jobs
# ---------------------------------------------------------------------------

_HEAD = '''output_dir = output/x
edition = 2
model: {model}
bngl_backend = bngsim
job_type = de
objective = sos
population_size = 12
max_iterations = 30
'''

STIM_ON = 'condition: stim_on,  perturbations: Stimulus_isOn = 1'
STIM_OFF = 'condition: stim_off, perturbations: Stimulus_isOn = 0'


def _copy(src, tmp_path):
    job = tmp_path / 'job'
    shutil.copytree(src, job, ignore=shutil.ignore_patterns('output*'))
    return job


def _replace(path, old, new):
    text = path.read_text()
    assert text.count(old) == 1, (path, old)
    path.write_text(text.replace(old, new))


def _add_bngl_parameter(model, name):
    _replace(model, 'begin parameters', f'begin parameters\n  {name} 1')


def _gene(tmp_path, lines, parameters=(), free='uniform_var = k_deg  0.1  10.0',
          objective=None):
    """A job on inducible_gene.bngl (parameters k_prod, k_deg, Stimulus_isOn; molecule type A;
    observable A_tot; function prod_rate) with the given conf lines. washout.exp is a time
    course of A_tot, dose_response.exp a scan of k_prod over five doses."""
    job = _copy(PROTOCOLS, tmp_path)
    head = _HEAD.format(model='inducible_gene.bngl')
    if objective:
        head = head.replace('objective = sos\n', objective + '\n')
    conf = job / 'x.conf'
    conf.write_text(head + '\n'.join(lines) + '\n' + free + '\n')
    for name in parameters:
        _add_bngl_parameter(job / 'inducible_gene.bngl', name)
    return conf


def _washed(tmp_path, experiment='w', **kwargs):
    return _gene(tmp_path, [STIM_OFF, f'experiment: {experiment}, condition: stim_off, '
                                      f'data: washout.exp'], **kwargs)


def _preequilibrated_scan(tmp_path, experiment='pdr', wash=False, **kwargs):
    lines = [STIM_ON] + ([STIM_OFF] if wash else [])
    lines.append(f'experiment: {experiment}, preequilibrate: stim_on, '
                 + ('condition: stim_off, ' if wash else '')
                 + 'type: parameter_scan, data: dose_response.exp')
    return _gene(tmp_path, lines, **kwargs)


def _fitted_sigma(tmp_path, name):
    """The noise scale is the estimated parameter ``name``, which no model declares."""
    return _washed(tmp_path,
                   free=f'uniform_var = k_deg  0.1  10.0\nloguniform_var = {name} 0.5 30',
                   objective=f'noise_model = normal, sigma = fit {name}')


def _fitted_and_perturbed(tmp_path, knockout='knockout', parameters=()):
    """Tutorial 47: kr is fitted and the condition ko sets it to 0, so the export writes the
    parameter kr__REF and, for the unconditioned wildtype experiment, the base condition
    cond_wildtype."""
    job = _copy(CONDITIONS, tmp_path)
    conf = job / 'condition_perturbations.conf'
    text, n = re.subn(r'^experiment: knockout,', f'experiment: {knockout},', conf.read_text(),
                      flags=re.M)
    assert n == 1
    conf.write_text(text)
    for name in parameters:
        _add_bngl_parameter(job / 'reversible_conversion.bngl', name)
    return conf


def _demo(tmp_path, experiment='par1', condition=True):
    """The demo job (parabola_v2.bngl: parameters v1 v2 v3, molecule type counter, observable
    x, function y; sigmas read from _SD columns, so each observable declares a noise
    placeholder), its experiment given a condition so that it has an experimentId."""
    job = _copy(DEMO, tmp_path)
    conf = job / 'demo_bng_v2.conf'
    _replace(conf, 'experiment: par1, data: par1.exp',
             (f'condition: shifted, perturbations: v2 = 4\n'
              f'experiment: {experiment}, condition: shifted, data: par1.exp') if condition
             else f'experiment: {experiment}, data: par1.exp')
    _replace(conf, 'uniform_var = v2 0 10\n', '')   # v2 is set by the condition, not fitted
    return conf


def _mixed(tmp_path, low='low_ligand', high='high_ligand', bngl_parameter=None):
    """The two-model tutorial job (binding_low.bngl: parameters kf kr A0 B0 C0;
    binding_high.xml: species A B C, reactions assoc and dissoc), each experiment given a
    condition of its own model."""
    job = _copy(MIXED, tmp_path)
    conf = job / 'bngl_sbml_fit.conf'
    _replace(conf, 'experiment: low_ligand,  model: binding_low.bngl,  data: bind_low.exp',
             'condition: low_c, model: binding_low.bngl, perturbations: C0 = 0\n'
             f'experiment: {low}, model: binding_low.bngl, condition: low_c, '
             'data: bind_low.exp')
    _replace(conf, 'experiment: high_ligand, model: binding_high.xml, data: bind_high.exp',
             'condition: high_c, model: binding_high.xml, perturbations: kr = 0.3\n'
             f'experiment: {high}, model: binding_high.xml, condition: high_c, '
             'data: bind_high.exp')
    if bngl_parameter:
        _add_bngl_parameter(job / 'binding_low.bngl', bngl_parameter)
    return conf


_UNITS = ('<listOfUnitDefinitions><unitDefinition id="per_s"><listOfUnits>'
          '<unit id="u_sec" kind="second" exponent="-1" scale="0" multiplier="1"/>'
          '</listOfUnits></unitDefinition></listOfUnitDefinitions>\n    <listOfCompartments>')

_DECAY_L2 = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="decay">
    <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialConcentration="100"/>
      <species id="B" compartment="cell" initialConcentration="0"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5"/></listOfParameters>
    <listOfReactions>
      <reaction id="conv" reversible="false">
        <listOfReactants><speciesReference species="A"/></listOfReactants>
        <listOfProducts><speciesReference species="B"/></listOfProducts>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>cell</ci><ci>k</ci><ci>A</ci><ci>k_loc</ci></apply>
          </math>
          <listOfParameters><parameter id="k_loc" value="1"/></listOfParameters>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
'''

_FBC_OBJECTIVE = '''    <fbc:listOfObjectives fbc:activeObjective="obj1">
      <fbc:objective fbc:id="obj1" fbc:type="maximize">
        <fbc:listOfFluxObjectives><fbc:fluxObjective fbc:reaction="conv" fbc:coefficient="1"/></fbc:listOfFluxObjectives>
      </fbc:objective>
    </fbc:listOfObjectives>
  </model>'''


def _sbml(tmp_path, experiment, edit=None, text=None, fbc=False):
    """The SBML tutorial job (decay.xml, Level 3 Version 2: compartment cell, species A and B,
    parameter k, reaction conv). The experiment is given a condition that sets the
    compartment size, so that it has an experimentId."""
    job = _copy(SBML_TUTORIAL, tmp_path)
    conf = job / 'fit_sbml.conf'
    _replace(conf, 'experiment: timecourse, data: decay.exp',
             'condition: big, perturbations: cell = 2\n'
             f'experiment: {experiment}, condition: big, data: decay.exp')
    model = job / 'decay.xml'
    if text is not None:
        model.write_text(text)
    if edit:
        _replace(model, *edit)
    if fbc:
        _replace(model, 'xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" '
                        'version="2"',
                 'xmlns="http://www.sbml.org/sbml/level3/version1/core" '
                 'xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" '
                 'level="3" version="1" fbc:required="false"')
        _replace(model, '<model id="decay">', '<model id="decay" fbc:strict="false">')
        _replace(model, '<reaction id="conv" reversible="false">',
                 '<reaction id="conv" reversible="false" fast="false">')
        _replace(model, '  </model>', _FBC_OBJECTIVE)
    return conf


def _gene_model_edit(tmp_path, experiment, old, new):
    conf = _washed(tmp_path, experiment=experiment)
    _replace(conf.parent / 'inducible_gene.bngl', old, new)
    return conf


def _species_wash(tmp_path, experiment='w', parameters=()):
    """A wash that also sets the species A() to 0, which the export writes through the mapping
    table as ``species_A``. Naming the species needs BNG2.pl."""
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').is_file():
        pytest.skip('BNG2.pl not resolvable (set BNGPATH)')
    return _gene(tmp_path, [
        STIM_ON, 'condition: stim_off, perturbations: Stimulus_isOn = 0, "A()" = 0',
        f'experiment: {experiment}, preequilibrate: stim_on, condition: stim_off, '
        f'data: washout.exp'], parameters=parameters)


def _xfail(reason, raises=AssertionError):
    return pytest.mark.xfail(strict=False, raises=raises, reason=reason)


_SBML_PACKAGES_NOT_READ = (
    "Documented limit (#1084): pybnf.petab._sbml.entity_ids reads the ids of SBML core "
    "elements only. libsbml finds some package elements' ids (an fbc objective, a groups "
    "group) and not others, so a clash with one is left to a PEtab reader's check.")

# name -> (builder, the ids that must be refused: read off the job, see oracle 2)
JOBS = {
    # A pre-equilibrated dose-response: experiments pdr_0..pdr_4, conditions cond_stim_on and
    # cond_pdr_0..cond_pdr_4.
    'pre-equilibrated scan': (_preequilibrated_scan, set()),
    'pre-equilibrated scan, dose point named like a model parameter':
        (lambda t: _preequilibrated_scan(t, parameters=['pdr_2']), {'pdr_2'}),
    'pre-equilibrated scan, dose condition named like a model parameter':
        (lambda t: _preequilibrated_scan(t, parameters=['cond_pdr_3']), {'cond_pdr_3'}),
    # The scan's ids are <name>_<i>, never the bare name, so these two clash with nothing.
    'pre-equilibrated scan named like the model file':
        (lambda t: _preequilibrated_scan(t, experiment='inducible_gene'), set()),
    'pre-equilibrated scan with a wash, named like the wash conditionId':
        (lambda t: _preequilibrated_scan(t, experiment='cond_stim_off', wash=True), set()),
    'scan named like the model file':
        (lambda t: _gene(t, ['experiment: inducible_gene, data: dose_response.exp']), set()),
    # An unconditioned time course has no experimentId at all.
    'unconditioned experiment named like the model file':
        (lambda t: _gene(t, ['experiment: inducible_gene, data: washout.exp']), set()),
    'unconditioned experiment named like a model parameter':
        (lambda t: _gene(t, ['experiment: k_prod, data: washout.exp']), set()),
    'experiment named like a molecule type': (lambda t: _washed(t, experiment='A'), {'A'}),
    'experiment named like a model function':
        (lambda t: _washed(t, experiment='prod_rate'), {'prod_rate'}),
    'experiment named like a fitted model parameter':
        (lambda t: _washed(t, experiment='k_deg'), {'k_deg'}),
    # A fitted sigma is a parameter row that names no model entity.
    'fitted sigma': (lambda t: _fitted_sigma(t, 'noise_level'), set()),
    'fitted sigma named like the experiment': (lambda t: _fitted_sigma(t, 'w'), {'w'}),
    'fitted sigma named like the model file':
        (lambda t: _fitted_sigma(t, 'inducible_gene'), {'inducible_gene'}),
    'fitted sigma named like a conditionId':
        (lambda t: _fitted_sigma(t, 'cond_stim_off'), {'cond_stim_off'}),
    'fitted sigma named like an observableId':
        (lambda t: _fitted_sigma(t, 'obs_A_tot'), {'obs_A_tot'}),
    # The surrogate parameter kr__REF and the base condition cond_wildtype.
    'fitted and perturbed parameter': (_fitted_and_perturbed, set()),
    'experiment named like the surrogate parameter':
        (lambda t: _fitted_and_perturbed(t, knockout='kr__REF'), {'kr__REF'}),
    'experiment named like the base condition':
        (lambda t: _fitted_and_perturbed(t, knockout='cond_wildtype'), {'cond_wildtype'}),
    'model parameter named like the base condition':
        (lambda t: _fitted_and_perturbed(t, parameters=['cond_wildtype']), {'cond_wildtype'}),
    # kr has left the parameter table for kr__REF but is still a model parameter.
    'experiment named like the fitted and perturbed parameter':
        (lambda t: _fitted_and_perturbed(t, knockout='kr'), {'kr'}),
    # Noise placeholders from _SD columns: noiseParameter1_obs_x, noiseParameter1_func_y.
    'demo with a condition': (_demo, set()),
    'experiment named like a noise placeholder':
        (lambda t: _demo(t, experiment='noiseParameter1_obs_x'), {'noiseParameter1_obs_x'}),
    'experiment named like the noise placeholder of a function column':
        (lambda t: _demo(t, experiment='noiseParameter1_func_y'), {'noiseParameter1_func_y'}),
    'experiment named like the observableId of a function column':
        (lambda t: _demo(t, experiment='func_y'), {'func_y'}),
    'experiment named like the molecule type of the seed species':
        (lambda t: _demo(t, experiment='counter'), {'counter'}),
    # Two models. bind_low.exp measures the BNGL observable Obs_C (id obs_Obs_C) and
    # bind_high.exp the SBML species C (id obs_C); an id is compared only with the entities of
    # the models it is used with.
    'two models, SBML experiment named like a parameter both models declare':
        (lambda t: _mixed(t, high='kf'), {'kf'}),
    'two models, BNGL parameter named like the observableId only the SBML experiment uses':
        (lambda t: _mixed(t, bngl_parameter='obs_C'), set()),
    'two models, BNGL parameter named like the observableId its own experiment uses':
        (lambda t: _mixed(t, bngl_parameter='obs_Obs_C'), {'obs_Obs_C'}),
    'two models, BNGL parameter named like the SBML experiment':
        (lambda t: _mixed(t, bngl_parameter='high_ligand'), set()),
    'two models, BNGL parameter named like its own experiment':
        (lambda t: _mixed(t, bngl_parameter='low_ligand'), {'low_ligand'}),
    # SBML Level 2: a kinetic law's parameter is local to the reaction.
    'SBML level 2': (lambda t: _sbml(t, 'timecourse', text=_DECAY_L2), set()),
    'SBML level 2, experiment named like a reaction':
        (lambda t: _sbml(t, 'conv', text=_DECAY_L2), {'conv'}),
    'SBML level 2, experiment named like a local parameter':
        (lambda t: _sbml(t, 'k_loc', text=_DECAY_L2), set()),
    'SBML experiment named like a compartment': (lambda t: _sbml(t, 'cell'), {'cell'}),
    # SBML Level 3 Version 2: any element may carry an id.
    'SBML L3V2, experiment named like the id of a listOfReactants':
        (lambda t: _sbml(t, 'lreact', edit=('<listOfReactants>',
                                            '<listOfReactants id="lreact">')), {'lreact'}),
    'SBML L3V2, experiment named like a unit definition':
        (lambda t: _sbml(t, 'per_s', edit=('<listOfCompartments>', _UNITS)), set()),
    # BNGL written in unusual ways.
    'BNGL parameter on a continued line, experiment named like it':
        (lambda t: _gene_model_edit(t, 'k_extra', 'k_deg          2.0',
                                    'k_extra \\\n       7\n    k_deg          2.0'),
         {'k_extra'}),
    'BNGL compartment, experiment named like it':
        (lambda t: _gene_model_edit(
            t, 'cyt', '  begin molecule types',
            '  begin compartments\n    cyt 3 1.0\n  end compartments\n'
            '  begin molecule types'), {'cyt'}),
    'species wash, experiment named like the species id':
        (lambda t: _species_wash(t, experiment='species_A'), {'species_A'}),
    'SBML L3V2, experiment named like the id of a kineticLaw':
        (lambda t: _sbml(t, 'klaw', edit=('<kineticLaw>', '<kineticLaw id="klaw">')),
         {'klaw'}),
    'SBML L3V2, experiment named like the id of a unit':
        (lambda t: _sbml(t, 'u_sec', edit=('<listOfCompartments>', _UNITS)),
         {'u_sec'}),
    'SBML L3V2, experiment named like the id of the listOfSpecies':
        (lambda t: _sbml(t, 'lspec', edit=('<listOfSpecies>', '<listOfSpecies id="lspec">')),
         set()),
    'BNGL function line with a label, experiment named like the label':
        (lambda t: _gene_model_edit(t, 'lab', 'prod_rate()  k_prod * Stimulus_isOn',
                                    'lab: prod_rate()  k_prod * Stimulus_isOn'), set()),
}

# Jobs on which the exporter and libpetab-python 0.11.0 disagree. The expected ids are
# libpetab's.
DISAGREEMENTS = {
            'SBML with the fbc package, experiment named like an objective':
        (lambda t: _sbml(t, 'obj1', fbc=True), {'obj1'}, _SBML_PACKAGES_NOT_READ),
    }

_ALL = ([pytest.param(name, id=name) for name in sorted(JOBS)]
        + [pytest.param(name, id=name, marks=pytest.mark.xfail(
               strict=True, raises=AssertionError, reason=DISAGREEMENTS[name][2]))
           for name in sorted(DISAGREEMENTS)])


def _job(name):
    return JOBS[name][:2] if name in JOBS else DISAGREEMENTS[name][:2]


@pytest.mark.parametrize('name', _ALL)
def test_export_refuses_the_ids_read_off_the_job(name, tmp_path):
    build, expected = _job(name)
    conf = build(tmp_path)
    assert _refused_ids(conf, tmp_path / 'out') == expected
    if expected:
        assert list((tmp_path / 'out').iterdir()) == []   # refused before any file is written


@pytest.mark.parametrize('name', _ALL)
def test_refusals_agree_with_libpetab(name, tmp_path, monkeypatch):
    _unique_ids_task()
    build, _expected = _job(name)
    conf = build(tmp_path)
    refused = _refused_ids(conf, tmp_path / 'checked')
    unchecked = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _ids_libpetab_finds_clashing(unchecked / 'problem.yaml')


@pytest.mark.parametrize('experiment, expected', [
    ('par1', set()), ('func_y', {'func_y'}), ('y', {'y'}), ('obs_x', {'obs_x'})])
def test_inlined_functions_agree_with_libpetab(experiment, expected, tmp_path, monkeypatch):
    """``inline_functions=True`` writes the function column's body as the observableFormula;
    its ids must be checked the same way."""
    _unique_ids_task()
    conf = _demo(tmp_path, experiment=experiment)
    refused = _refused_ids(conf, tmp_path / 'checked', inline_functions=True)
    unchecked = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch,
                                  inline_functions=True)
    assert refused == expected
    assert refused == _ids_libpetab_finds_clashing(unchecked / 'problem.yaml')


# ---------------------------------------------------------------------------
# The entity readers, against libpetab-python's own
# ---------------------------------------------------------------------------

_MATH = '<math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math>'
_TRUE = '<math xmlns="http://www.w3.org/1998/Math/MathML"><true/></math>'

_L3V2_IDS_EVERYWHERE = f'''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
 <model id="the_model">
  <listOfUnitDefinitions id="lud"><unitDefinition id="per_second"><listOfUnits id="lu"><unit id="unit_id" kind="second" exponent="-1" scale="0" multiplier="1"/></listOfUnits></unitDefinition></listOfUnitDefinitions>
  <listOfCompartments id="lcomp"><compartment id="cell" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
  <listOfSpecies id="lspec"><species id="S1" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
  <listOfParameters id="lpar"><parameter id="k1" value="1" constant="false"/><parameter id="k2" value="1" constant="false"/></listOfParameters>
  <listOfInitialAssignments id="lia"><initialAssignment id="ia1" symbol="k2">{_MATH}</initialAssignment></listOfInitialAssignments>
  <listOfRules id="lrules"><assignmentRule id="rule1" variable="k1">{_MATH}</assignmentRule></listOfRules>
  <listOfConstraints id="lcons"><constraint id="cons1">{_TRUE}</constraint></listOfConstraints>
  <listOfReactions id="lreac"><reaction id="R1" reversible="false"><listOfReactants id="lreactants"><speciesReference id="S1_in_R1" species="S1" stoichiometry="1" constant="true"/></listOfReactants><listOfModifiers id="lmods"><modifierSpeciesReference id="mod1" species="S1"/></listOfModifiers>
   <kineticLaw id="kl1"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_local</ci><ci>S1</ci></apply></math><listOfLocalParameters id="llp"><localParameter id="k_local" value="2"/></listOfLocalParameters></kineticLaw></reaction></listOfReactions>
  <listOfEvents id="levents"><event id="E1" useValuesFromTriggerTime="true"><trigger id="trig1" initialValue="true" persistent="true">{_TRUE}</trigger><priority id="prio1">{_MATH}</priority><delay id="delay1">{_MATH}</delay><listOfEventAssignments id="leas"><eventAssignment id="ea1" variable="k2">{_MATH}</eventAssignment></listOfEventAssignments></event></listOfEvents>
 </model>
</sbml>'''

_L3V1_FBC = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" level="3" version="1" fbc:required="false">
 <model id="m" fbc:strict="false">
  <listOfCompartments><compartment id="cell" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
  <listOfSpecies><species id="S1" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
  <listOfParameters><parameter id="k1" value="1" constant="true"/></listOfParameters>
  <listOfReactions><reaction id="R1" reversible="false" fast="false" fbc:lowerFluxBound="k1" fbc:upperFluxBound="k1"><listOfReactants><speciesReference species="S1" stoichiometry="1" constant="true"/></listOfReactants>
  <fbc:geneProductAssociation fbc:id="gpa1"><fbc:geneProductRef fbc:id="gpr1" fbc:geneProduct="gp1"/></fbc:geneProductAssociation></reaction></listOfReactions>
  <fbc:listOfObjectives fbc:activeObjective="obj1"><fbc:objective fbc:id="obj1" fbc:type="maximize"><fbc:listOfFluxObjectives><fbc:fluxObjective fbc:id="fo1" fbc:reaction="R1" fbc:coefficient="1"/></fbc:listOfFluxObjectives></fbc:objective></fbc:listOfObjectives>
  <fbc:listOfGeneProducts><fbc:geneProduct fbc:id="gp1" fbc:label="g"/></fbc:listOfGeneProducts>
 </model>
</sbml>'''

_L3V1_GROUPS = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:groups="http://www.sbml.org/sbml/level3/version1/groups/version1" level="3" version="1" groups:required="false">
 <model id="m">
  <listOfCompartments><compartment id="cell" constant="true"/></listOfCompartments>
  <groups:listOfGroups><groups:group groups:id="grp1" groups:kind="collection"><groups:listOfMembers groups:id="lm1"><groups:member groups:id="mem1" groups:idRef="cell"/></groups:listOfMembers></groups:group></groups:listOfGroups>
 </model>
</sbml>'''

_L2V4_MORE = f'''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
 <model id="m2" name="named_model">
  <listOfFunctionDefinitions><functionDefinition id="fd"><math xmlns="http://www.w3.org/1998/Math/MathML"><lambda><bvar><ci>x</ci></bvar><ci>x</ci></lambda></math></functionDefinition></listOfFunctionDefinitions>
  <listOfUnitDefinitions><unitDefinition id="ud"><listOfUnits><unit kind="second"/></listOfUnits></unitDefinition></listOfUnitDefinitions>
  <listOfCompartmentTypes><compartmentType id="ct1"/></listOfCompartmentTypes>
  <listOfSpeciesTypes><speciesType id="st1"/></listOfSpeciesTypes>
  <listOfCompartments><compartment id="cell" size="1" compartmentType="ct1"/></listOfCompartments>
  <listOfSpecies><species id="S1" name="species_name" compartment="cell" initialAmount="1" speciesType="st1"/></listOfSpecies>
  <listOfParameters><parameter id="k1" value="1" constant="false"/></listOfParameters>
  <listOfReactions><reaction id="R1" reversible="false"><listOfReactants><speciesReference id="sr1" species="S1"/></listOfReactants><listOfProducts><speciesReference species="S1"><stoichiometryMath>{_MATH}</stoichiometryMath></speciesReference></listOfProducts>
   <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_l2</ci><ci>S1</ci></apply></math><listOfParameters><parameter id="k_l2" value="2"/></listOfParameters></kineticLaw></reaction></listOfReactions>
  <listOfEvents><event id="E1"><trigger>{_TRUE}</trigger><listOfEventAssignments><eventAssignment variable="k1">{_MATH}</eventAssignment></listOfEventAssignments></event></listOfEvents>
 </model>
</sbml>'''

_L3V1_PREFIXED = '''<?xml version="1.0" encoding="UTF-8"?>
<s:sbml xmlns:s="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <s:model id="m"><s:listOfCompartments><s:compartment id="cell" constant="true"/></s:listOfCompartments>
 <s:listOfParameters><s:parameter id="k1" value="1" constant="true"/></s:listOfParameters></s:model>
</s:sbml>'''

_L3V1_NOTES = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <model id="m"><notes><body xmlns="http://www.w3.org/1999/xhtml"><p id="note_id">x</p></body></notes>
 <annotation><parameter xmlns="http://www.sbml.org/sbml/level3/version1/core" id="in_annot" value="1" constant="true"/></annotation>
 <listOfCompartments><compartment id="cell" constant="true"/></listOfCompartments>
 <listOfParameters><parameter id="k1" metaid="meta_k1" name="k1_name" value="1" constant="true"/></listOfParameters></model>
</sbml>'''


def _libpetab_sbml_entities(text):
    """Every attribute value of an SBML document that libpetab-python's SBML model counts as
    a model entity."""
    libsbml = pytest.importorskip('libsbml')
    sbml_model = pytest.importorskip('petab._models.sbml_model')
    document = libsbml.readSBMLFromString(text)
    assert document.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0, \
        document.getErrorLog().toString()
    model = sbml_model.SbmlModel(document.getModel())
    return {value for value in set(re.findall(r'="([^"]+)"', text))
            if model.has_entity_with_id(value)}


@pytest.mark.parametrize('text', [
    pytest.param(_L2V4_MORE, id='level 2 version 4, types, events, stoichiometryMath'),
    pytest.param(_L3V1_PREFIXED, id='level 3, prefixed namespace'),
    pytest.param(_L3V1_NOTES, id='level 3, ids inside notes and an annotation'),
    pytest.param(_L3V2_IDS_EVERYWHERE, id='level 3 version 2, an id on every element',
                 marks=skip_if_libsbml_misses_l3v2_rule_ids),
    pytest.param(_L3V1_FBC, id='level 3 with the fbc package',
                 marks=pytest.mark.xfail(strict=True, raises=AssertionError,
                                         reason=_SBML_PACKAGES_NOT_READ)),
    pytest.param(_L3V1_GROUPS, id='level 3 with the groups package',
                 marks=pytest.mark.xfail(strict=True, raises=AssertionError,
                                         reason=_SBML_PACKAGES_NOT_READ)),
])
def test_sbml_entities_are_libpetabs(text):
    assert set(sbml_reader.entity_ids(text)) == _libpetab_sbml_entities(text)


_BNGL_UNUSUAL = '''begin model
begin parameters
  k1 \\
     1
  k2 = 2*\\
k1 # a comment that ends in a backslash \\
  3 k3 4
  lab: k4 5
end parameters
begin molecule types
  A(b,\\
    c~0~1)
  B()
  C(x)
end molecule types
begin compartments
  cyt 3 1.0
  mem 2 1.0 cyt
end compartments
begin seed species
  1 A(b,c~0) 10
  $B() 5
  @cyt:C(x) 3
  A(b!1,c~0).A(b!1,c~1) k1
end seed species
begin observables
  Molecules Atot A()
  Species \\
    Bsp B()
  Counter cnt C()
end observables
begin functions
  f() = Atot*2
  g = Atot+1
  h(x) = x*2
  i ( ) = \\
    Atot
end functions
end model
'''


def _libpetab_bngl_entities(text):
    bngl_model = pytest.importorskip('petab._models.bngl_model')
    model = bngl_model.BnglModel(bngl_model.parse_bngl(text), model_id='m')
    candidates = set(re.findall(r'[^\s=]+', text)) | set(re.findall(r'\w+', text))
    return {c for c in candidates if model.has_entity_with_id(c)}


@pytest.mark.parametrize('text', [
    pytest.param(_BNGL_UNUSUAL, id='continuations, labels, compartments, @ and $ prefixes'),
    pytest.param('Begin Parameters\n a 1\nEnd Parameters\nbegin species\n  X() 1\n'
                 'end species\nBEGIN OBSERVABLES\n Molecules o X()\nEND OBSERVABLES\n'
                 'begin molecule types\n X()\nend molecule types\n',
                 id='species alias and upper-case block names',
                 marks=pytest.mark.xfail(
                     strict=True, raises=(AssertionError, ParameterLineError), reason=(
                         "Changed on main by #1099 (#1095), not by this pull request: main's "
                         "parameters-block reader opens a block only on 'begin parameters' in "
                         "lower case, as its docstring says BNG2.pl does, so it reads no "
                         "parameter in 'Begin Parameters'; libpetab-python 0.11.0's BNGL reader "
                         "reads the block in any case."))),
    pytest.param('begin functions\r\n fa(x) = x\r\n fb() = 1\r\n gg ()  2\r\n'
                 'end functions\r\nbegin parameters\r\n\tq\t1\r\n p2=3\r\nend parameters\r\n',
                 id='CRLF, tabs, a function without ='),
])
def test_bngl_entities_are_libpetabs(text):
    ours = set(bngl_reader.parse_model(text).entity_kinds())
    theirs = _libpetab_bngl_entities(text)
    assert theirs, 'the oracle found no entity: the candidate scan is broken'
    assert ours == theirs


_READ_AS_LIBPETAB = (
    "Changed by the author (#1084, seventh commit): a function line with a line label or "
    "an index declares no function to the PEtab layer, as libpetab-python 0.11.0's BNGL "
    "reader reads it: a data column or an inlined function naming it is refused. "
    "BNG2.pl reads the function after the label. Documented in docs/petab.rst, the "
    "ADR-0028 addendum and the changelog fragment for #1084.")


@pytest.mark.xfail(strict=True, raises=AssertionError, reason=_READ_AS_LIBPETAB)
def test_a_labelled_function_line_declares_the_function_not_the_label():
    # Oracle: the BNGL grammar (a line label, "Name:" or a number, precedes the function);
    # BNG2.pl 2.9.3 reads such a line as the function f. libpetab-python 0.11.0 reads no
    # function from it.
    entities = bngl_reader.parse_model(
        'begin functions\n  lab: f() = 1\n  2 g() = 2\nend functions\n').entity_kinds()
    assert entities == {'f': 'function', 'g': 'function'}


# ---------------------------------------------------------------------------
# What a refusal says about a name (oracle: the conf text)
# ---------------------------------------------------------------------------

def test_refusal_of_an_experiment_ending_in_a_number_that_is_not_a_dose_point(tmp_path):
    # x and x_0 are two time courses; no scan, so x_0 is not "dose 0 of x".
    conf = _gene(tmp_path, [STIM_OFF, 'experiment: x, condition: stim_off, data: washout.exp',
                            'experiment: x_0, condition: stim_off, data: washout.exp'],
                 parameters=['x_0'])
    message = _refusal(conf, tmp_path / 'out')
    assert ("'x_0' for the experimentId of experiment 'x_0' and the parameter 'x_0' declared "
            "in inducible_gene.bngl") in message
    assert 'dose' not in message


def test_refusal_of_a_condition_ending_in_a_number_that_is_not_a_dose_condition(tmp_path):
    conf = _gene(tmp_path, ['condition: dr_0, perturbations: Stimulus_isOn = 0',
                            'experiment: w, condition: dr_0, data: washout.exp'],
                 parameters=['cond_dr_0'])
    message = _refusal(conf, tmp_path / 'out')
    assert "'cond_dr_0' for the conditionId of condition 'dr_0' and the parameter" in message
    assert 'dose' not in message


def test_refusal_names_the_model_observable_behind_a_renamed_column(tmp_path):
    # 'observable: A_tot, column: Signal' -- the id obs_A_tot comes from the model observable
    # A_tot, not from the data column's header.
    conf = _gene(tmp_path, [STIM_OFF, 'observable: A_tot, column: Signal',
                            'experiment: w, condition: stim_off, data: signal.exp'],
                 parameters=['obs_A_tot'])
    (conf.parent / 'signal.exp').write_text(
        (conf.parent / 'washout.exp').read_text().replace('A_tot', 'Signal'))
    message = _refusal(conf, tmp_path / 'out')
    assert ("'obs_A_tot' for the observableId of the model observable 'A_tot' and the "
            "parameter 'obs_A_tot' declared in inducible_gene.bngl") in message


def test_refusal_names_a_measurement_model(tmp_path):
    conf = _gene(tmp_path, [STIM_OFF, 'observable: w, formula: 2 * A_tot',
                            'experiment: w, condition: stim_off, data: w.exp'])
    (conf.parent / 'w.exp').write_text(
        (conf.parent / 'washout.exp').read_text().replace('A_tot', 'w'))
    message = _refusal(conf, tmp_path / 'out')
    assert ("'w' for the experimentId of experiment 'w' and the observableId of measurement "
            "model 'w'") in message


def test_refusal_names_the_base_condition_and_the_surrogate_parameter(tmp_path):
    message = _refusal(_fitted_and_perturbed(tmp_path, knockout='cond_wildtype'),
                       tmp_path / 'a')
    assert ("'cond_wildtype' for the conditionId of the base condition the exporter writes "
            "and the experimentId of experiment 'cond_wildtype'") in message
    (tmp_path / 'b').mkdir()
    message = _refusal(_fitted_and_perturbed(tmp_path / 'b', knockout='kr__REF'),
                       tmp_path / 'b' / 'out')
    assert ("'kr__REF' for the experimentId of experiment 'kr__REF' and the parameterId the "
            "exporter writes for fit parameter 'kr'") in message


def test_refusal_names_the_dose_point_when_another_scan_has_that_name(tmp_path):
    conf = _gene(tmp_path, ['experiment: dr, data: dose_response.exp',
                            'experiment: dr_1, data: dose_response.exp'], parameters=['dr_1'])
    message = _refusal(conf, tmp_path / 'out')
    assert _ids_the_exporter_refuses(message) == {'dr_1'}
    assert "the experimentId of dose 1 of experiment 'dr'" in message
    assert "the experimentId of experiment 'dr_1'" not in message


def test_refusal_names_the_dose_condition_when_an_unused_condition_has_that_name(tmp_path):
    conf = _gene(tmp_path, ['condition: dr_0, perturbations: Stimulus_isOn = 0',
                            'experiment: dr, data: dose_response.exp'],
                 parameters=['cond_dr_0'])
    message = _refusal(conf, tmp_path / 'out')
    assert _ids_the_exporter_refuses(message) == {'cond_dr_0'}
    assert "the conditionId of dose 0 of experiment 'dr'" in message
    assert "the conditionId of condition 'dr_0'" not in message


# ---------------------------------------------------------------------------
# Ids that clash inside one table (outside the commit's stated scope; the same on main)
# ---------------------------------------------------------------------------

_SAME_TABLE = ('FINDING (outside the scope of #1084; main 50e61336 does the same under '
               'libpetab-python 0.10.0 and 0.11.0): two names of the job that give the same id '
               'in ONE table are not refused. ')


def _exported_or_refused(conf, out):
    """The export folder, or ``None`` when the exporter refuses the job (either is right)."""
    try:
        return export_job(conf, out)
    except PybnfError:
        return None


@_xfail(_SAME_TABLE + "A time course named dr_0 beside a scan named dr: experiments.tsv gets "
        "the rows of both under experimentId dr_0, one experiment whose first period applies "
        "cond_stim_off and cond_dr_0 together and holds both data sets. libpetab's lint "
        "accepts the merged problem, so the result is silently wrong.")
def test_time_course_named_like_a_dose_point_stays_its_own_experiment(tmp_path):
    conf = _gene(tmp_path, [STIM_OFF, 'experiment: dr_0, condition: stim_off, data: washout.exp',
                            'experiment: dr, data: dose_response.exp'])
    doses = [line for line in (conf.parent / 'dose_response.exp').read_text().splitlines()
             if line.strip() and not line.startswith('#')]
    out = _exported_or_refused(conf, tmp_path / 'out')
    if out is None:
        return
    # One time course and one experiment per dose, counted from the conf and the data file.
    assert len(set(_column(out / 'experiments.tsv', 'experimentId'))) == 1 + len(doses)


@_xfail(_SAME_TABLE + "A condition named dr_0 beside a scan named dr: conditions.tsv gets "
        "the targets of both under conditionId cond_dr_0 (Stimulus_isOn = 0 and k_prod = 1), "
        "so the time course is simulated at the first dose and the first dose with the "
        "stimulus off. libpetab's lint accepts the merged problem.")
def test_condition_named_like_a_dose_condition_stays_its_own_condition(tmp_path):
    conf = _gene(tmp_path, ['condition: dr_0, perturbations: Stimulus_isOn = 0',
                            'experiment: w, condition: dr_0, data: washout.exp',
                            'experiment: dr, data: dose_response.exp'])
    out = _exported_or_refused(conf, tmp_path / 'out')
    if out is None:
        return
    with open(out / 'conditions.tsv') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    # The conf's condition dr_0 sets Stimulus_isOn only; a dose condition sets k_prod only.
    targets = {}
    for row in rows:
        targets.setdefault(row['conditionId'], set()).add(row['targetId'])
    assert all(len(t) == 1 for t in targets.values()), targets


@_xfail(_SAME_TABLE + "A measurement model named obs_A_tot beside a data column of the model "
        "observable A_tot: observables.tsv has two rows with observableId obs_A_tot, which "
        "libpetab-python reports in CheckUniquePrimaryKeys.")
def test_measurement_model_named_like_an_observable_id_is_not_written_twice(tmp_path):
    conf = _gene(tmp_path, [STIM_OFF, 'observable: obs_A_tot, formula: 2 * A_tot',
                            'experiment: w, condition: stim_off, data: both.exp'])
    rows = [r for r in (conf.parent / 'washout.exp').read_text().splitlines()[1:] if r.strip()]
    (conf.parent / 'both.exp').write_text(
        '# time\tA_tot\tobs_A_tot\n'
        + ''.join(f'{r}\t{2 * float(r.split()[1])}\n' for r in rows))
    out = _exported_or_refused(conf, tmp_path / 'out')
    if out is None:
        return
    assert _libpetab_lint_errors(out / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# The round trip
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('problem', [
    'tutorial/12_petab_roundtrip/petab', 'tutorial/13_petab_lint_clinic/clean',
    'tutorial/15_petab_priors', 'tutorial/20_petab_observable_parameters',
    'tutorial/33_sbml_petab', 'tutorial/34_petab_observable_formula'])
def test_shipped_petab_problems_still_round_trip(problem, tmp_path):
    source = EXAMPLES / problem / 'problem.yaml'
    assert _libpetab_lint_errors(source) == []       # the oracle accepts the source
    import_job(source, tmp_path / 'job')
    conf = sorted((tmp_path / 'job').glob('*.conf'))[0]
    out = export_job(conf, tmp_path / 'out')           # not refused
    assert _libpetab_lint_errors(out / 'problem.yaml') == []


@_xfail("FINDING (low; main 50e61336 writes a problem libpetab 0.11.0 refuses instead): a "
        "PEtab problem libpetab accepts, with the condition 'stim' and the experiment "
        "'cond_stim', imports and is then refused on re-export. The importer keeps the "
        "condition's name 'stim' and the exporter writes it back as 'cond_stim', the "
        "experiment's id: the clash is made by the exporter's own prefix, not by the problem.",
        raises=PybnfError)
def test_round_trip_of_a_problem_whose_experiment_is_named_like_a_prefixed_condition(tmp_path):
    first = export_job(PROTOCOLS / 'washout.conf', tmp_path / 'first')
    for table in ('conditions.tsv', 'experiments.tsv', 'measurements.tsv'):
        text = (first / table).read_text()
        (first / table).write_text(
            text.replace('cond_stim_on', 'stim').replace('washout', 'cond_stim'))
    assert set(_column(first / 'experiments.tsv', 'experimentId')) == {'cond_stim'}
    assert 'stim' in _column(first / 'conditions.tsv', 'conditionId')
    assert _libpetab_lint_errors(first / 'problem.yaml') == []   # the oracle accepts it
    import_job(first / 'problem.yaml', tmp_path / 'job')
    conf = sorted((tmp_path / 'job').glob('*.conf'))[0]
    export_job(conf, tmp_path / 'second')


# ---------------------------------------------------------------------------
# The renamed Mitra-2019 jobs
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('folder', ['receptor', 'receptor_nf'])
def test_mitra_jobs_export_a_problem_libpetab_accepts(folder, tmp_path):
    out = export_job(MITRA / folder / f'{folder}.conf', tmp_path / 'out')
    assert set(_column(out / 'experiments.tsv', 'experimentId')) == {'ligand_response'}
    assert set(_column(out / 'measurements.tsv', 'experimentId')) == {'ligand_response'}
    assert _libpetab_lint_errors(out / 'problem.yaml') == []


@pytest.mark.parametrize('folder', ['receptor', 'receptor_nf'])
def test_mitra_jobs_still_load_in_the_fitter(folder, tmp_path):
    """The fitter's own loader accepts the renamed experiment and names its output after it
    (read off the conf: one experiment, ligand_response)."""
    text = (MITRA / folder / f'{folder}.conf').read_text()
    home = os.getcwd()
    os.chdir(MITRA / folder)
    try:
        raw = parse.ploop(text.splitlines(keepends=True))
        raw['output_dir'] = str(tmp_path / 'out')
        raw['verbosity'] = 0
        conf = config.Configuration(raw)
    finally:
        os.chdir(home)
    model = list(conf.models.values())[0]
    assert [suffix[1] for suffix in model.suffixes] == ['ligand_response']
