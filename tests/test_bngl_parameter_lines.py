"""The one BNGL parameters-block reader (#1095): what it accepts, what it refuses, and that
every PyBNF path that reads the block uses it.

The oracle for what a line means is BNG2.pl itself: a model is written with the line in its
parameters block and BNG2.pl's ``writeXML`` says which parameters it defined, with what value.
Those tests skip where BNG2.pl is not available (CI installs BioNetGen and sets ``BNGPATH``).
"""

import re
import subprocess
from pathlib import Path

import pytest

from pybnf._bngl_parameters import (ParameterLineError, parameter_definitions,
                                    read_parameter_line)
from pybnf.bngsim_model.expressions import _evaluate_bngl_params, _parse_bngl_param_block
from pybnf.petab import _bngl
from pybnf.pset import BNGLModel, ModelError

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

_REST_OF_MODEL = """\
begin molecule types
  A()
end molecule types
begin seed species
  A()  100
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0  k1
end reaction rules
end model
"""


def _model(parameter_lines):
    """A small model whose parameters block holds ``k1 1.0`` and then ``parameter_lines``."""
    body = ''.join(f'  {line}\n' for line in parameter_lines)
    return f'begin model\nbegin parameters\n  k1 1.0\n{body}end parameters\n{_REST_OF_MODEL}'


def _run_bng2(text, tmp_path):
    """Run BNG2.pl on ``text`` with a ``writeXML()`` action; the finished process."""
    (tmp_path / 'oracle.xml').unlink(missing_ok=True)
    (tmp_path / 'oracle.bngl').write_text(text + 'writeXML()\n')
    return subprocess.run(['perl', _BNG2, 'oracle.bngl'], cwd=tmp_path, capture_output=True,
                          text=True)


def _bng2_parameters(text, tmp_path, run=None):
    """``{name: value}`` for the parameters BNG2.pl defines when it reads ``text``."""
    run = run or _run_bng2(text, tmp_path)
    xml = tmp_path / 'oracle.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return {m.group(1): float(m.group(2)) for m in re.finditer(
        r'<Parameter id="([^"]+)" type="Constant" value="([^"]+)"', xml.read_text())}


# --------------------------------------------------------------------------------------
# Accepted lines

ACCEPTED = [
    ('k 1', ('k', '1')),
    ('k=1', ('k', '1')),
    ('k = 1', ('k', '1')),
    ('k\t1', ('k', '1')),
    ('k =\t1', ('k', '1')),
    ('7 k 1', ('k', '1')),             # a line index
    ('lbl: k 1', ('k', '1')),          # a label
    ('lbl : k 1', ('k', '1')),         # BNG2.pl allows whitespace before the label's colon
    ('7 lbl: k 1', ('k', '1')),        # an index and a label
    ('k 2*k1', ('k', '2*k1')),
    ('k = -2', ('k', '-2')),
    ('_k 3', ('_k', '3')),
    ('k k__FREE', ('k', 'k__FREE')),   # a legacy free-parameter marker as the value
]


@pytest.mark.parametrize('line, expected', ACCEPTED)
def test_reader_accepts_bng2_line_shapes(line, expected):
    assert read_parameter_line(line) == expected


@needs_bng2
@pytest.mark.parametrize('line, expected', [a for a in ACCEPTED if 'FREE' not in a[0]])
def test_accepted_lines_mean_what_bng2_reads(line, expected, tmp_path):
    # BNG2.pl defines the same parameter, with the value the right-hand side evaluates to.
    name, rhs = expected
    bng = _bng2_parameters(_model([line]), tmp_path)
    ours = _evaluate_bngl_params([('k1', '1.0'), (name, rhs)])
    assert bng == ours


# --------------------------------------------------------------------------------------
# Refused lines

REFUSED = [
    ('kon12', 'gives the name kon12 but no value'),
    ('k_3', 'gives the name k_3 but no value'),
    ('kfoo', 'gives the name kfoo but no value'),
    ('k1 =', 'gives the name k1 and = but no value'),
    ('k1-2', 'neither whitespace nor = between the name k1 and the rest of the line, -2'),
    ('k1(2)', 'neither whitespace nor = between the name k1 and the rest of the line, (2)'),
    ('1k 5', 'does not begin with a parameter name'),
    ('=5', 'does not begin with a parameter name'),
    ('1a: k 1', 'has a label, 1a, that begins with a digit'),
    ('k2 == 5', 'has == after the name k2'),
    ('k2 = =5', 'has a second = after the name k2'),
    ('k\u00a01', 'neither whitespace nor = between the name k'),    # a non-breaking space
    ('k\u03b1 1', 'neither whitespace nor = between the name k'),   # a non-ASCII letter
]


@pytest.mark.parametrize('line, cause', REFUSED)
def test_reader_refuses_a_line_that_defines_no_parameter(line, cause):
    with pytest.raises(ParameterLineError) as exc:
        read_parameter_line(line)
    assert exc.value.message.startswith(f'The parameters-block line {line} ')
    assert cause in exc.value.message
    assert 'k1 0.5 or k1 = 0.5' in exc.value.message     # the fix, as a hint


@pytest.mark.parametrize('line, cause', REFUSED)
def test_every_reader_refuses_the_line(line, cause, tmp_path):
    text = _model([line])
    lines = text.splitlines()

    # The PEtab reader and writer, with the line number in the file (line 4).
    with pytest.raises(ParameterLineError, match=rf'^Line 4 of the model, {re.escape(line)}, '):
        _bngl.parse_model(text)
    with pytest.raises(ParameterLineError, match=re.escape(cause)):
        _bngl.set_parameter_values(text, {'k1': 2.0}, lambda name, old: 'set')

    # The model loader, naming the line (its callers add the file name).
    path = tmp_path / 'bad.bngl'
    path.write_text(text)
    with pytest.raises(ModelError) as exc:
        BNGLModel(str(path), suppress_free_param_error=True)
    assert exc.value.message.startswith(f'Line 4 of the model, {line}, ')
    assert cause in exc.value.message

    # The network-free backend's reader and the bind-by-id rewrite, which read the loader's
    # model_lines (not the file's own lines, so without a line number).
    with pytest.raises(ParameterLineError, match=re.escape(cause)):
        _parse_bngl_param_block(lines)
    with pytest.raises(ParameterLineError, match=re.escape(cause)):
        BNGLModel._override_param_block_values(lines, {'k1': 2.0})


@pytest.mark.parametrize('line, bng_name, bng_value', [('kon12', 'kon1', 2.0),
                                                       ('k_3', 'k_', 3.0)])
def test_message_says_how_bng2_misreads_a_valueless_line(line, bng_name, bng_value):
    with pytest.raises(ParameterLineError) as exc:
        read_parameter_line(line)
    assert (f'reads this line as a parameter {bng_name} with the value {bng_value:g}'
            in exc.value.message)


@needs_bng2
@pytest.mark.parametrize('line, bng_name, bng_value', [('kon12', 'kon1', 2.0),
                                                       ('k_3', 'k_', 3.0),
                                                       ('k1-2', 'k1', -2.0)])
def test_bng2_misreads_the_lines_the_message_says_it_misreads(line, bng_name, bng_value,
                                                              tmp_path):
    # The refusal message makes a claim about BNG2.pl; this holds it to BNG2.pl. If BioNetGen
    # starts refusing these lines (RuleWorld/bionetgen#380), the claim must come out of the
    # message, and this test says so rather than passing.
    run = _run_bng2(_model([line]), tmp_path)
    assert run.returncode == 0, (
        f'BNG2.pl now refuses {line!r}; remove the claim about how it reads the line from '
        f'the refusal in pybnf/_bngl_parameters.py.\n{run.stdout}{run.stderr}')
    assert _bng2_parameters(None, tmp_path, run)[bng_name] == bng_value


# --------------------------------------------------------------------------------------
# The block's own structure: a misspelled or missing end parameters

_REST_LINES = _REST_OF_MODEL.splitlines()
BROKEN_BLOCKS = [
    # The next block's header, read as a parameter named "begin" before #1095.
    ('missing-end', ['begin model', 'begin parameters', '  k1 1.0'] + _REST_LINES,
     4, 'begin molecule types', 'starts a block before end parameters closes'),
    ('misspelled-end', ['begin model', 'begin parameters', '  k1 1.0', 'end paramters']
     + _REST_LINES, 4, 'end paramters', 'does not close the parameters block'),
    ('end-of-file', ['begin parameters', '  k1 1.0'], 1, 'begin parameters',
     'has no matching end parameters'),
]


@pytest.mark.parametrize('lines, number, shown, cause',
                         [b[1:] for b in BROKEN_BLOCKS], ids=[b[0] for b in BROKEN_BLOCKS])
def test_a_block_without_its_end_is_refused(lines, number, shown, cause):
    text = '\n'.join(lines) + '\n'
    with pytest.raises(ParameterLineError,
                       match=rf'^Line {number} of the model, {re.escape(shown)}, {cause}'):
        _bngl.parse_model(text)


@needs_bng2
@pytest.mark.parametrize('lines', [b[1] for b in BROKEN_BLOCKS[:2]],
                         ids=[b[0] for b in BROKEN_BLOCKS[:2]])
def test_bng2_refuses_the_blocks_pybnf_refuses(lines, tmp_path):
    run = _run_bng2('\n'.join(lines) + '\n', tmp_path)
    assert run.returncode != 0
    assert 'begin block before end of previous block' in run.stdout + run.stderr \
        or 'does not match begin parameters' in run.stdout + run.stderr


def test_a_block_opened_without_a_space_is_refused_on_every_path(tmp_path):
    # BNG2.pl opens a block with s/^begin\s*//, so "beginparameters" is a parameters block to
    # it, but the loader's block scan files the block under actions. Reading it in one reader
    # and not the others would disagree with BNG2.pl somewhere, so every path refuses it.
    text = _model([]).replace('end parameters\n',
                              'end parameters\nbeginparameters\n  k2 5\nend parameters\n', 1)
    cause = 'opens a parameters block with no space after begin'
    with pytest.raises(ParameterLineError, match=rf'^Line 5 of the model, beginparameters, {cause}'):
        _bngl.parse_model(text)
    path = tmp_path / 'm.bngl'
    path.write_text(text)
    with pytest.raises(ModelError, match=cause):
        BNGLModel(str(path), suppress_free_param_error=True)
    if _BNG2 is not None:
        assert _bng2_parameters(text, tmp_path) == {'k1': 1.0, 'k2': 5.0}


@pytest.mark.parametrize('line, cause', [
    ('begin_rate 5', 'starts with begin. BNG2.pl reads any line that starts with begin'),
    ('beginTime 5', 'starts with begin. BNG2.pl reads any line that starts with begin'),
    ('end 5', 'does not close the parameters block'),
])
def test_a_parameter_named_like_a_block_delimiter_is_refused_as_bng2_refuses_it(line, cause):
    # BNG2.pl's read_block_array takes any line starting with "begin", and "end" followed by
    # whitespace, as a block delimiter, not as a parameter.
    with pytest.raises(ParameterLineError, match=re.escape(cause)):
        _bngl.parse_model(_model([line]))


@needs_bng2
@pytest.mark.parametrize('line', ['begin_rate 5', 'beginTime 5', 'end 5'])
def test_bng2_refuses_a_parameter_named_like_a_block_delimiter(line, tmp_path):
    assert _run_bng2(_model([line]), tmp_path).returncode != 0


# --------------------------------------------------------------------------------------
# One reading on every path: continuations, indices, labels, a second block

_SHAPES = """\
begin model
begin parameters
  k1 1.0
  k2=2
  k3 = 3   # a comment
  k4\t4
  7 k5 5
  lbl: k6 6
  8 lbl2 : k7 7
  k8 2*k1
  kc = 1 + \\
       2*k1
  _u 0.5
end parameters
begin parameters
  k9 9
end parameters
""" + _REST_OF_MODEL

_SHAPE_NAMES = ('k1', 'k2', 'k3', 'k4', 'k5', 'k6', 'k7', 'k8', 'kc', '_u', 'k9')


def test_all_readers_agree_on_every_line_shape(tmp_path):
    path = tmp_path / 'shapes.bngl'
    path.write_text(_SHAPES)
    model = BNGLModel(str(path), suppress_free_param_error=True)

    assert model.model_param_names == _SHAPE_NAMES
    assert tuple(n for n, _ in _parse_bngl_param_block(model.model_lines)) == _SHAPE_NAMES
    assert tuple(_bngl.parse_model(_SHAPES).parameters) == _SHAPE_NAMES


@needs_bng2
def test_readers_give_the_parameters_bng2_defines(tmp_path):
    # The continued kc, the indexed k5, the labelled k6 and k7, and k9 in a second block were
    # all skipped or misread by the loader and the network-free backend before #1095.
    bng = _bng2_parameters(_SHAPES, tmp_path)
    model = BNGLModel(str(_write(tmp_path / 'shapes.bngl', _SHAPES)),
                      suppress_free_param_error=True)
    nf = _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines))
    petab = _evaluate_bngl_params(list(_bngl.parse_model(_SHAPES).parameters.items()))
    assert nf == bng
    assert petab == bng
    assert bng['kc'] == 3.0     # 1 + 2*k1, read across the continuation


@needs_bng2
def test_bind_by_id_rewrite_replaces_a_continued_definition_whole(tmp_path):
    # The rewrite used to replace only the first physical line of kc, leaving "2*k1" behind as
    # a line of its own. BNG2.pl, reading the rewritten model, must see the fitted values and
    # nothing else changed.
    model = BNGLModel(str(_write(tmp_path / 'shapes.bngl', _SHAPES)),
                      suppress_free_param_error=True)
    rewritten = BNGLModel._override_param_block_values(
        model.model_lines, {'kc': 5.0, 'k6': 60.0, 'k5': 50.0})
    assert '2*k1' not in rewritten
    bng = _bng2_parameters('\n'.join(rewritten) + '\n', tmp_path)
    expected = _bng2_parameters(_SHAPES, tmp_path)
    expected.update(kc=5.0, k6=60.0, k5=50.0)
    assert bng == expected


def test_parameter_definitions_report_physical_spans():
    defs = {d.name: d for d in parameter_definitions(_SHAPES.splitlines())}
    lines = _SHAPES.splitlines()
    assert lines[defs['kc'].first].strip().startswith('kc = 1 +')
    assert defs['kc'].last == defs['kc'].first + 1
    assert defs['k1'].first == defs['k1'].last


def test_block_name_is_case_sensitive_as_in_bng2():
    # BNG2.pl does not read "Begin Parameters" as a parameters block, so neither does PyBNF.
    text = _SHAPES.replace('begin parameters', 'Begin Parameters', 1).replace(
        'end parameters', 'End Parameters', 1)
    assert [d.name for d in parameter_definitions(text.splitlines())] == ['k9']


def _write(path, text):
    Path(path).write_text(text)
    return path
