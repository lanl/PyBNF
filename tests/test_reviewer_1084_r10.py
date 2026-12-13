"""Reviewer tests for the second merge of main (1f365bd7: #1103, #1104, #1111) into the #1084
branch (merge commit b1509a23), from a tenth independent review by a reviewer who did not write
it.

Main's three pull requests add refusals to the PEtab export (a derived parameter as a free
parameter, a condition target or a swept parameter; a compartment as a condition target; a
mapped species that is not a seed species; a line-break character outside a comment), split
BNGL text at line feeds only, and name a mapped species as BNG2.pl names it. The tests check
how those meet the branch's uniqueness check. Each test names its oracle:

- ``test_a_job_that_breaks_a_rule_of_main_and_the_uniqueness_rule_is_refused_for_mains``:
  the words of the refusal against the job's own names, written by hand; the same export with
  the uniqueness check switched off (the check changes no other refusal); for a line-break
  character, the line's number counted by hand at line feeds; and, once main's fault is
  repaired by hand as its message says, libpetab-python 0.11.0's ``CheckGloballyUniqueIds`` on
  the unchecked export (the clash was there all along and is the one reported next).
- ``test_the_ids_the_check_is_given_are_the_ids_the_export_writes``: the written problem read
  back by libpetab-python (``Problem.from_yaml``) and ``mapping.tsv`` read with ``csv``, against
  the rows the check was called with; BNG2.pl's ``.net`` file for the species names (a route
  the exporter does not use: it reads ``writeXML`` and ``setConcentration``); mapping ids
  written by hand; libpetab-python's ``CheckGloballyUniqueIds`` and full lint on the result.
- ``test_a_clash_with_the_id_of_a_mapped_species_is_refused_as_libpetab_reports_it``:
  ``CheckGloballyUniqueIds`` on the unchecked export, and the species name in BNG2.pl's
  ``.net`` file for what the message says the id stands for.
- ``test_the_id_the_species_had_before_1108_is_free``: libpetab-python's full lint on the
  export, and the mapping id written by hand.
- ``test_a_line_break_character_on_a_function_line_is_refused_whatever_the_job_names``:
  BNG2.pl (``writeXML``) for the function on the line; the line's number counted by hand.
- ``test_bng2_reads_no_parameter_after_a_line_break_character_in_a_comment``: BNG2.pl
  (``writeXML``).
- ``test_the_export_refuses_exactly_when_libpetab_reports_a_clash_with_a_comment``:
  ``CheckGloballyUniqueIds`` on the unchecked export of the job as written. Finding F1 of this
  review: its cases with a name after a form feed, a vertical tab, a next-line character or a
  line separator inside a comment fail at b1509a23 and are ``xfail(strict=False)``.

Adapted by the author after review 10, with the code unchanged: finding F1 is stated in
docs/petab.rst, the ADR-0028 addendum and the pull request text, so its cases are strict
``xfail`` and the reason says so first. The line separator in ``_IN_A_COMMENT`` is written as
the escape ``\\u2028`` in place of the character itself.
"""

import csv
import inspect
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from pybnf._bngl_parameters import LineBreakCharacterError
from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

_REAL_CHECK = export_module._refuse_ids_that_are_not_unique

#: kb is defined by kp (a derived parameter); V sizes the compartment cyt; B is a fixed
#: species; A(b,s~p) is made only by the rules.
_MODEL = """begin model
begin parameters
  kp 0.5
  ku 0.1
  A0 100
  B0 50
  V 1
  kb 2*kp
{parameters}end parameters
begin compartments
  cyt 3 V
end compartments
begin molecule types
  A(b,s~u~p)
  B(a)
  X()
end molecule types
begin seed species
  A(s~u,b)@cyt A0
  $B(a)@cyt B0
  X()@cyt 1
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin functions
  {function}
end functions
begin reaction rules
  A(s~u)@cyt -> A(s~p)@cyt kp
  A(s~p)@cyt -> A(s~u)@cyt ku
  A(b)@cyt + B(a)@cyt <-> A(b!1)@cyt.B(a!1)@cyt kb, ku
end reaction rules
end model
"""
_HEAD = 'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
_EXP = '# time Ap\n0\t1\n1\t2\n10\t3\n'

#: The names BNG2.pl gives the three seed species (checked against its .net file below).
SEED_A, SEED_B, SEED_X = '@cyt::A(b,s~u)', '@cyt::$B(a)', '@cyt::X()'


def _model(parameters='', function='twice() = Ap * 2'):
    return _MODEL.format(parameters=parameters, function=function)


def _job(tmp_path, lines, folder='src', files=None, **model):
    """A job folder with the model, one data file and a conf of ``lines``. The model is written
    byte for byte, so a lone carriage return stays one."""
    src = tmp_path / folder
    src.mkdir()
    (src / 'm.bngl').write_bytes(_model(**model).encode('utf-8'))
    (src / 'e.exp').write_text(_EXP)
    for name, text in (files or {}).items():
        (src / name).write_text(text)
    (src / 'job.conf').write_text(_HEAD + lines)
    return src / 'job.conf'


def _conditioned(perturbation='V = 2', experiment='e1', free='ku'):
    """An experiment that applies a condition, so that it writes an experimentId."""
    return (f'condition: c, perturbations: {perturbation}\n'
            f'experiment: {experiment}, condition: c, data: e.exp\n'
            f'uniform_var = {free} 0.01 10\n')


def _washed(species, experiment='e1', free='ku', more=''):
    """A pre-equilibrated experiment whose wash sets the amount of ``species``."""
    return (f'condition: pre, perturbations: A0 = 100\n'
            f'condition: wash, perturbations: "{species}" = 0\n'
            f'experiment: {experiment}, preequilibrate: pre, condition: wash, data: e.exp\n'
            f'uniform_var = {free} 0.01 10\n' + more)


def _bng2():
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').is_file():
        pytest.skip('needs BNG2.pl (BNGPATH)')
    return str(Path(bngpath) / 'BNG2.pl')


def _bng_run(text, work, action):
    work.mkdir(parents=True, exist_ok=True)
    (work / 'm.bngl').write_bytes((text + '\n' + action + '\n').encode('utf-8'))
    done = subprocess.run(['perl', _bng2(), 'm.bngl'], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-600:]
    return work


def _bng_net_species(text, work):
    """The species names in the .net file BNG2.pl writes for ``text``."""
    net = (_bng_run(text, work, 'generate_network({overwrite=>1})') / 'm.net').read_text()
    block = net.split('begin species')[1].split('end species')[0]
    return [line.split()[1] for line in block.split('\n') if line.split('#')[0].strip()]


def _bng_xml(text, work):
    """``(parameters, functions)``: the ids BNG2.pl writes in its XML for ``text``."""
    root = ET.parse(_bng_run(text, work, 'writeXML()') / 'm.xml').getroot()
    ns = root.tag.split('}')[0] + '}'
    return ({p.get('id') for p in root.iter(ns + 'Parameter')},
            {f.get('id') for f in root.iter(ns + 'Function')})


def _petab():
    lint = pytest.importorskip('petab.v2.lint')
    if getattr(lint, 'CheckGloballyUniqueIds', None) is None:
        pytest.skip('needs libpetab-python >= 0.11.0 (CheckGloballyUniqueIds)')
    from petab.v2 import Problem
    return Problem, lint


def _libpetab_clashes(problem_yaml):
    Problem, lint = _petab()
    issue = lint.CheckGloballyUniqueIds().run(Problem.from_yaml(str(problem_yaml)))
    return set(re.findall(r'`([^`]+)` \(', issue.message)) if issue is not None else set()


def _lint_errors(problem_yaml):
    Problem, _lint = _petab()
    return [issue.message for issue in Problem.from_yaml(str(problem_yaml)).validate()]


def _refused_ids(conf, out):
    """The ids the export refuses for ``conf`` (empty when it exports), and the message; a
    refused export must leave no file."""
    try:
        export_job(conf, out)
    except PybnfError as e:
        assert 'CheckGloballyUniqueIds' in str(e), str(e)
        assert not any(Path(out).iterdir())
        return set(re.findall(r"'([^']+)' for ", str(e))), str(e)
    return set(), None


def _export_unchecked(conf, out, monkeypatch):
    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique',
                        lambda *args, **kw: None)
    try:
        return export_job(conf, out)
    finally:
        monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', _REAL_CHECK)


# ---------------------------------------------------------------------------
# A job that breaks a rule of main's and the uniqueness rule
# ---------------------------------------------------------------------------

_SCAN = ('experiment: kp, condition: c, data: e.exp\ncondition: c, perturbations: V = 2\n'
         'experiment: scan, type: parameter_scan, t_end: 10, data: dose.exp\n'
         'uniform_var = ku 0.01 10\n')

# id -> (the job, its repair by hand, what the refusal must say, the cause's class or None,
#        whether BNG2.pl is needed). Each job names its conditioned experiment 'kp', like the
# parameter kp, and breaks one rule of main's; the repair removes only that fault.
_BOTH = {
    'a derived free parameter': (
        dict(lines=_conditioned(experiment='kp', free='kb')),
        dict(lines=_conditioned(experiment='kp')),
        ["Free parameter 'kb'", "model 'm.bngl'", "('kb 2*kp')"], None, False),
    'a derived condition target': (
        dict(lines=_conditioned('kb = 1', experiment='kp')),
        dict(lines=_conditioned(experiment='kp')),
        ["Condition 'c' sets 'kb'", "model 'm.bngl'", "('kb 2*kp')"], None, False),
    'a compartment as a condition target': (
        dict(lines=_conditioned('cyt = 2', experiment='kp')),
        dict(lines=_conditioned(experiment='kp')),
        ["Condition 'c' sets the size of the compartment 'cyt' of model 'm.bngl'"], None,
        False),
    'a derived swept parameter': (
        dict(lines=_SCAN, files={'dose.exp': '# kb Ap\n1\t1\n2\t2\n'}),
        dict(lines=_SCAN, files={'dose.exp': '# A0 Ap\n1\t1\n2\t2\n'}),
        ["Experiment 'scan' sweeps 'kb'", "model 'm.bngl'", "('kb 2*kp')"], None, False),
    'a mapped species that only the rules make': (
        dict(lines=_washed('A(b,s~p)@cyt', experiment='kp')),
        dict(lines=_washed('A(b,s~u)@cyt', experiment='kp')),
        ["Model m.bngl: the species 'A(b,s~p)@cyt'", 'is not a seed species'], None, True),
    'a form feed outside a comment': (
        dict(lines=_conditioned(experiment='kp'), parameters='  zz\x0c 1\n'),
        dict(lines=_conditioned(experiment='kp'), parameters='  zz 1\n'),
        ["Model 'm.bngl' could not be read as BNGL.", 'holds a form feed'],
        LineBreakCharacterError, False),
    'a lone carriage return': (
        dict(lines=_conditioned(experiment='kp'), parameters='  zz 1\rqq 2\n'),
        dict(lines=_conditioned(experiment='kp'), parameters='  zz 1\n  qq 2\n'),
        ["Model 'm.bngl' could not be read as BNGL.", 'holds a carriage return'],
        LineBreakCharacterError, False),
}


@pytest.mark.parametrize('fault', sorted(_BOTH))
def test_a_job_that_breaks_a_rule_of_main_and_the_uniqueness_rule_is_refused_for_mains(
        fault, tmp_path, monkeypatch):
    job, repaired, says, cause, needs_bng = _BOTH[fault]
    if needs_bng:
        _bng2()
    conf = _job(tmp_path, **job)
    with pytest.raises(PybnfError) as checked:
        export_job(conf, tmp_path / 'checked')
    with pytest.raises(PybnfError) as unchecked:
        _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    message = str(checked.value)
    for part in says:
        assert part in message, (part, message)
    # The uniqueness check changes nothing of main's refusal and is not the one reported.
    assert message == str(unchecked.value)
    assert 'CheckGloballyUniqueIds' not in message
    assert not any((tmp_path / 'checked').iterdir())
    assert not any((tmp_path / 'unchecked').iterdir())
    if cause is not None:
        read = checked.value.__cause__
        assert isinstance(read, cause)
        text = (conf.parent / 'm.bngl').read_bytes().decode('utf-8')
        number = [n for n, line in enumerate(text.split('\n'), 1) if line.startswith('  zz')]
        assert [read.line_number] == number
        assert f'Line {number[0]} of the model' in message
    # With main's fault repaired by hand, the clash is what is left, as libpetab reports it.
    conf = _job(tmp_path, folder='repaired', **repaired)
    refused, message = _refused_ids(conf, tmp_path / 'repaired_checked')
    out = _export_unchecked(conf, tmp_path / 'repaired_unchecked', monkeypatch)
    assert refused == _libpetab_clashes(out / 'problem.yaml') == {'kp'}
    assert "the experimentId of experiment 'kp'" in message
    assert "the parameter 'kp' declared in m.bngl" in message


# ---------------------------------------------------------------------------
# The species mapping, named since #1108 as BNG2.pl names the seed species
# ---------------------------------------------------------------------------

def test_the_seed_species_names_are_bng2pls(tmp_path):
    assert _bng_net_species(_model(), tmp_path / 'net')[:3] == [SEED_A, SEED_B, SEED_X]


def _export_recording(conf, out, monkeypatch):
    """Export with the real check, and return what the check was called with, by name."""
    given = {}
    names = list(inspect.signature(_REAL_CHECK).parameters)

    def check(*args, **kw):
        given.update(zip(names, args))
        given.update(kw)
        return _REAL_CHECK(*args, **kw)

    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', check)
    try:
        export_job(conf, out)
    finally:
        monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', _REAL_CHECK)
    return given


# The species as the conf writes it -> (the id written by hand, BNG2.pl's name).
_SPELLINGS = {
    'A(s~u,b)@cyt': ('species_cyt_A_b_s_u', SEED_A),
    '@cyt:A(b,s~u)': ('species_cyt_A_b_s_u', SEED_A),
    'B(a)@cyt': ('species_cyt_B_a', SEED_B),
    '$B(a)@cyt': ('species_cyt_B_a', SEED_B),
    'X()@cyt': ('species_cyt_X', SEED_X),
}


@pytest.mark.parametrize('species', sorted(_SPELLINGS))
def test_the_ids_the_check_is_given_are_the_ids_the_export_writes(
        species, tmp_path, monkeypatch):
    Problem, lint = _petab()
    petab_id, name = _SPELLINGS[species]
    assert name in _bng_net_species(_model(), tmp_path / 'net')
    out = tmp_path / 'out'
    given = _export_recording(_job(tmp_path, _washed(species)), out, monkeypatch)
    # mapping.tsv as written, read without the exporter or libpetab.
    with open(out / 'mapping.tsv', newline='') as f:
        written = [(r['petabEntityId'], r['modelEntityId']) for r in csv.DictReader(f, delimiter='\t')]
    assert written == [(petab_id, name)]
    assert [(r.petab_id, r.model_id) for r in given['mapping_rows']] == written
    # Every other id, as libpetab-python reads the written problem.
    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    assert {r.condition_id for r in given['condition_rows']} == {c.id for c in problem.conditions}
    assert {r.experiment_id for r in given['experiment_rows']} == {
        e.id for e in problem.experiments} == {'e1'}
    assert {r.observable_id for r in given['observable_rows']} == {
        o.id for o in problem.observables}
    assert {r.parameter_id for r in given['parameter_rows']} == {p.id for p in problem.parameters}
    assert [Path(mf).stem for mf in given['models']] == [m.model_id for m in problem.models]
    # The model text the check read is the file a PEtab reader loads.
    assert given['model_texts'] == {'m.bngl': (out / 'm.bngl').read_text()}
    assert lint.CheckGloballyUniqueIds().run(problem) is None
    assert problem.validate() == []
    # The condition sets the species by its mapping id.
    assert petab_id in {change.target_id for c in problem.conditions for change in c.changes}


# What clashes with species_cyt_B_a, the id written for the fixed species B(a)@cyt.
_SPECIES_CLASHES = {
    'a model parameter': dict(lines=_washed('B(a)@cyt'), parameters='  species_cyt_B_a 1\n'),
    'a fitted model parameter': dict(lines=_washed('B(a)@cyt', free='species_cyt_B_a'),
                                     parameters='  species_cyt_B_a 1\n'),
    'an experiment': dict(lines=_washed('B(a)@cyt', experiment='species_cyt_B_a')),
    'a model function': dict(lines=_washed('B(a)@cyt'), function='species_cyt_B_a() = Ap * 2'),
}


@pytest.mark.parametrize('other', sorted(_SPECIES_CLASHES))
def test_a_clash_with_the_id_of_a_mapped_species_is_refused_as_libpetab_reports_it(
        other, tmp_path, monkeypatch):
    assert SEED_B in _bng_net_species(_model(), tmp_path / 'net')
    conf = _job(tmp_path, **_SPECIES_CLASHES[other])
    refused, message = _refused_ids(conf, tmp_path / 'checked')
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _libpetab_clashes(out / 'problem.yaml') == {'species_cyt_B_a'}
    # The message names the species as BNG2.pl names it, which is what mapping.tsv holds.
    assert f"the petabEntityId of the species '{SEED_B}'" in message
    assert f'species_cyt_B_a\t{SEED_B}\n' in (out / 'mapping.tsv').read_text()


def test_the_id_the_species_had_before_1108_is_free(tmp_path):
    # Before #1108 the id was made from the species as the conf writes it; a model parameter of
    # that name is no clash now. Oracle: libpetab-python's lint on the export.
    _bng2()
    conf = _job(tmp_path, _washed('B(a)@cyt'), parameters='  species_B_a_cyt 1\n')
    refused, _message = _refused_ids(conf, tmp_path / 'out')
    assert refused == set()
    assert _lint_errors(tmp_path / 'out' / 'problem.yaml') == []
    assert f'species_cyt_B_a\t{SEED_B}\n' in (tmp_path / 'out' / 'mapping.tsv').read_text()


# ---------------------------------------------------------------------------
# The adapted findings of reviews 4, 7 and 8, at the export
# ---------------------------------------------------------------------------

# A label or an index with a line-break character before, after or behind its space: the lines
# the reader took for a function named 'lab' (or '1') before #1097.
_BROKEN_LABELS = ['lab\x0c: ', 'lab\x0b: ', 'lab:\x0c', 'lab:\r', 'lab: \x0b', '1\x0c', '1 \r']


@pytest.mark.parametrize('experiment', ['e1', 'lab', 'twice'])
@pytest.mark.parametrize('label', _BROKEN_LABELS, ids=repr)
def test_a_line_break_character_on_a_function_line_is_refused_whatever_the_job_names(
        label, experiment, tmp_path, monkeypatch):
    # Oracles: BNG2.pl reads the function 'twice' on the line and none named by the label; the
    # line's number is counted by hand at line feeds. An experiment named like the label is
    # no clash to report (before #1097 the label was read as a function's name): the line is.
    function = label + 'twice() = Ap * 2'
    _parameters, functions = _bng_xml(_model(function=function), tmp_path / 'bng')
    assert 'twice' in functions and 'lab' not in functions
    conf = _job(tmp_path, _conditioned(experiment=experiment), function=function)
    text = (conf.parent / 'm.bngl').read_bytes().decode('utf-8')
    number = text.split('\n').index('  ' + function) + 1
    with pytest.raises(PybnfError) as checked:
        export_job(conf, tmp_path / 'checked')
    with pytest.raises(PybnfError) as unchecked:
        _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert str(checked.value) == str(unchecked.value)
    read = checked.value.__cause__
    assert isinstance(read, LineBreakCharacterError)
    assert read.line_number == number and read.character in label
    assert "Model 'm.bngl' could not be read as BNGL." in str(checked.value)
    assert f'Line {number} of the model' in str(checked.value)
    assert 'CheckGloballyUniqueIds' not in str(checked.value)
    assert not any((tmp_path / 'checked').iterdir())


# ---------------------------------------------------------------------------
# Finding F1: a line-break character inside a comment
# ---------------------------------------------------------------------------

_F1 = (
    "Documented, not fixed here: docs/petab.rst, the ADR-0028 addendum and the "
    "pull request text state it; libpetab-python reads the comment otherwise than BioNetGen. "
    "As found at b1509a23: Review 10, F1 (low; from main's #1097, met by this branch's check at the merge b1509a23): "
    "since #1097 the export reads the text after a form feed, a vertical tab, U+0085 or U+2028 "
    "inside a comment as the rest of the comment, as BNG2.pl does, and writes the model with "
    "the character kept. libpetab-python 0.11.0's BNGL reader splits the model with "
    "str.splitlines(), so it reads that text as a line of the model: after "
    "'zz 1 # note<form feed>hidden 2' it finds a parameter 'hidden'. A job whose experiment is "
    "named 'hidden' is exported, and libpetab-python 0.11.0 refuses the problem with "
    "CheckGloballyUniqueIds. At the branch's tip d7cb9650 the export refused that job, naming "
    "'hidden'. The pull request text does not state it.")

_IN_A_COMMENT = {'form feed': '\x0c', 'vertical tab': '\x0b', 'next line': '\x85',
                 'line separator': '\u2028'}


def test_bng2_reads_no_parameter_after_a_line_break_character_in_a_comment(tmp_path):
    # Oracle: BNG2.pl. Main's reading (#1097) is BioNetGen's; libpetab-python's is not.
    for n, character in enumerate(_IN_A_COMMENT.values()):
        parameters, _functions = _bng_xml(
            _model(parameters=f'  zz 1 # note{character}hidden 2\n'), tmp_path / f'bng{n}')
        assert 'zz' in parameters and 'hidden' not in parameters


def _f1(character, experiment):
    marks = [pytest.mark.xfail(strict=True, raises=AssertionError, reason=_F1)] \
        if experiment == 'hidden' else []
    return pytest.param(_IN_A_COMMENT[character], experiment, id=f'{character}-{experiment}',
                        marks=marks)


@pytest.mark.parametrize('character, experiment', [
    _f1(character, experiment) for character in _IN_A_COMMENT
    for experiment in ['e1', 'zz', 'hidden']])
def test_the_export_refuses_exactly_when_libpetab_reports_a_clash_with_a_comment(
        character, experiment, tmp_path, monkeypatch):
    # Oracle: CheckGloballyUniqueIds on the unchecked export of the job as written.
    conf = _job(tmp_path, _conditioned(experiment=experiment),
                parameters=f'  zz 1 # note{character}hidden 2\n')
    refused, _message = _refused_ids(conf, tmp_path / 'checked')
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    expected = _libpetab_clashes(out / 'problem.yaml')
    assert expected == ({experiment} if experiment in ('zz', 'hidden') else set())
    assert refused == expected
