"""Independent-review tests for the shared BNGL parameters-block reader (#1095).

Written by the reviewer, not the author of the change. The oracle for what a parameters block
means is BNG2.pl's ``writeXML`` where it is available (``BNGPATH``), and otherwise a value
computed by hand from BNG2.pl's documented rule (the last definition of a name wins; an
expression is evaluated after the whole block is read).

The ``xfail(strict=True)`` tests record defects the review found. Each states what BNG2.pl
does with the input and what PyBNF does instead; when the defect is fixed the test starts to
pass and the strict marker turns that into a failure, so the marker must then come off.
"""

import pickle
import re
import subprocess

import pytest

from pybnf import pset
from pybnf._bngl_parameters import ParameterLineError, parameter_definitions
from pybnf.bngsim_model.expressions import _evaluate_bngl_params, _parse_bngl_param_block
from pybnf.petab import _bngl
from pybnf.pset import BNGLModel

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

_REST = """\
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


def _model(block):
    """A small model whose parameters block is ``k1 1.0`` followed by ``block``."""
    return 'begin model\nbegin parameters\n  k1 1.0\n' + block + 'end parameters\n' + _REST


def _bng2_parameters(text, tmp_path, newline='\n'):
    """``{name: value}`` for the parameters BNG2.pl defines when it reads ``text``."""
    (tmp_path / 'oracle.xml').unlink(missing_ok=True)
    with open(tmp_path / 'oracle.bngl', 'w', newline='') as f:
        f.write(text + 'writeXML()' + newline)
    run = subprocess.run(['perl', _BNG2, 'oracle.bngl'], cwd=tmp_path, capture_output=True,
                         text=True)
    xml = tmp_path / 'oracle.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return {m.group(1): float(m.group(2)) for m in re.finditer(
        r'<Parameter id="([^"]+)" type="Constant" value="([^"]+)"', xml.read_text())}


def _write(path, text):
    with open(path, 'w', newline='') as f:     # keep the line endings exactly as given
        f.write(text)
    return str(path)


# --------------------------------------------------------------------------------------
# Passing: Windows line endings, and the PEtab writer held to BNG2.pl

# Every line shape the reader accepts, in one block: an index, a label, tabs, '=' without
# spaces, a continuation whose second line is indented and carries a comment, a number split
# across a continuation, and a name defined twice (BNG2.pl keeps the second, with a warning).
_MIXED = (
    '  7 k2 2   # indexed\n'
    '  lbl: k3=3\n'
    '\tk4\t=\t2.5e-1\t# tabbed\n'
    '  kc = 2 *\\\n'
    '      k1 \\  # a comment inside the continuation\n'
    '      + 1e\\\n'
    '3\n'
    '  kd 5\n'
    '  kd 6\n'
    '  kder 10*k3\n'
)


@needs_bng2
def test_crlf_file_reads_as_bng2_reads_it_on_every_path(tmp_path):
    # A model saved with Windows line endings. BNG2.pl's chomp leaves the \r on each line and
    # its continuation and expression readers absorb it; PyBNF must read the same names and
    # values on the loader, the network-free backend and the PEtab reader.
    text = _model(_MIXED).replace('\n', '\r\n')
    bng = _bng2_parameters(text, tmp_path, newline='\r\n')
    assert bng == {'k1': 1.0, 'k2': 2.0, 'k3': 3.0, 'k4': 0.25, 'kc': 1002.0, 'kd': 6.0,
                   'kder': 30.0}          # by hand: kc = 2*1 + 1e3, kder = 10*3

    model = BNGLModel(_write(tmp_path / 'crlf.bngl', text), suppress_free_param_error=True)
    assert set(model.model_param_names) == set(bng)
    assert _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines)) == bng
    assert _evaluate_bngl_params(list(_bngl.parse_model(text).parameters.items())) == bng


@needs_bng2
@pytest.mark.parametrize('newline', ['\n', '\r\n'])
def test_petab_set_parameter_values_gives_bng2_exactly_the_new_values(newline, tmp_path):
    # The PEtab importer writes a fixed value into the model with set_parameter_values. BNG2.pl,
    # reading the rewritten file, must define exactly those values -- for an indexed, a labelled,
    # a tabbed, a continued and a twice-defined parameter -- and a parameter that depends on a
    # rewritten one must follow it. Every line ending must survive.
    text = _model(_MIXED).replace('\n', newline)
    values = {'k2': 20.0, 'k3': 0.125, 'k4': 7e-300, 'kc': 1.5, 'kd': 60.0}
    new, changed = _bngl.set_parameter_values(text, values, lambda name, old: f'was {old}')

    assert set(changed) == set(values)
    assert new.count('\r\n') == (new.count('\n') if newline == '\r\n' else 0)
    expected = {'k1': 1.0, **values, 'kder': 10 * values['k3']}
    assert _bng2_parameters(new, tmp_path, newline=newline) == expected


def test_located_refusal_survives_a_pickle_round_trip():
    # A refusal raised on a dask worker reaches the client by pickle; it must arrive as the
    # same class with the same message and location.
    lines = ['begin parameters', '  k1 1', '  kon12', 'end parameters']
    with pytest.raises(ParameterLineError) as exc:
        parameter_definitions(lines)
    back = pickle.loads(pickle.dumps(exc.value))
    assert type(back) is ParameterLineError
    assert (back.line_number, back.message) == (3, exc.value.message)
    assert str(back) == exc.value.message


# --------------------------------------------------------------------------------------
# Defects found in review. The plain tests cover defects fixed in #1095; the strict xfails
# are older defects, filed as #1096, #1097 and #1098, and must pass once those are fixed.

def test_continuation_separated_only_by_indentation_reads_alike_on_every_path(tmp_path):
    text = _model('  K\\\n      100\n')
    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert model.model_param_names == ('k1', 'K')        # as BNG2.pl 2.9.5 reads the file
    assert _parse_bngl_param_block(model.model_lines) == [('k1', '1.0'), ('K', '100')]
    rewritten = BNGLModel._override_param_block_values(model.model_lines, {'K': 150.0})
    assert 'K 150.0' in rewritten


# Continued lines in every block BNGLModel keeps in model_lines. Where the indentation of a
# continuation line is the only whitespace between two tokens, joining the stripped lines
# (as model_lines did before #1095) gives BNG2.pl a different model: "K100", "A()K",
# "MoleculesAtot". BNG2.pl refuses that text ("Species A()K is not connected").
_CONTINUED = """\
begin model
begin parameters
  k1 0.5
  K\\
      100
  kc = 2 *\\
       k1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()\\
     K
end seed species
begin observables
  Molecules\\
     Atot A()
end observables
begin functions
  f() = K *\\
        Atot
end functions
begin reaction rules
  R1: A()\\
      -> B() kc
  R2: B() -> 0\\
      f()
end reaction rules
end model
begin actions
writeXML()
end actions
"""


def _bng2_xml(text, tmp_path, stem):
    """The XML BNG2.pl writes for ``text``, with the model id (the file name) removed."""
    (tmp_path / f'{stem}.bngl').write_text(text)
    run = subprocess.run(['perl', _BNG2, f'{stem}.bngl'], cwd=tmp_path, capture_output=True,
                         text=True)
    xml = tmp_path / f'{stem}.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return re.sub(r'<model id="[^"]*"', '<model', xml.read_text())


@needs_bng2
def test_model_text_gives_bng2_the_model_the_file_defines_across_continued_blocks(tmp_path):
    # The text PyBNF hands BNG2.pl must define the model BNG2.pl reads from the user's file:
    # the same parameters, species, observable, function and rules, for continued lines in
    # every block, with no free parameter and with one bound by id at its own value.
    model = BNGLModel(_write(tmp_path / 'continued.bngl', _CONTINUED),
                      suppress_free_param_error=True)
    original = _bng2_xml(_CONTINUED, tmp_path, 'original')
    assert re.search(r'<Parameter id="K" type="Constant" value="100"', original)
    assert re.search(r'<Parameter id="kc" type="Constant" value="1"', original)   # 2*k1

    plain = model.copy_with_param_set(pset.PSet([])).model_text()
    assert _bng2_xml(plain, tmp_path, 'plain') == original

    by_id = model.copy_with_param_set(
        pset.PSet([pset.FreeParameter('K', 'uniform_var', 0, 1000, value=100.0)])).model_text()
    assert 'K 100.0' in by_id.splitlines()
    rebound = _bng2_xml(by_id, tmp_path, 'by_id')
    # The rewrite turns K's definition into "K 100.0"; everything else is unchanged.
    assert re.sub(r'<Parameter id="K"[^>]*>', '', rebound) == re.sub(
        r'<Parameter id="K"[^>]*>', '', original)


def test_a_parameters_block_opened_without_a_space_is_read_or_refused(tmp_path):
    text = ('begin model\nbegin parameters\n  k1 1.0\nend parameters\n'
            'beginparameters\n  k2 5\nend parameters\n' + _REST)
    # BNG2.pl 2.9.5 writeXML: k1 = 1 and k2 = 5. Either reading k2 or refusing the model at
    # load would do; skipping k2 silently does not.
    try:
        model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    except pset.ModelError:
        return
    assert 'k2' in model.model_param_names
    assert 'k2' in _bngl.parse_model(text).parameters


@pytest.mark.xfail(strict=True, reason=(
    '#1097: Every caller splits the model with str.splitlines(), which also breaks a line at \\v, '
    '\\f, \\x1c-\\x1e, \\x85, U+2028 and U+2029. BNG2.pl breaks lines only at \\n, so a '
    'comment holding one of these stays a comment there; PyBNF reads the rest of the comment '
    'as a parameter line, refusing a valid model or inventing a parameter.'))
@pytest.mark.parametrize('separator, tail', [('\v', 'foo'), (' ', 'see table 2')],
                         ids=['vertical-tab', 'line-separator'])
def test_a_unicode_line_break_inside_a_comment_stays_in_the_comment(separator, tail,
                                                                    tmp_path):
    text = _model(f'  k2 5   # from the paper{separator}{tail}\n')
    # BNG2.pl 2.9.5 reads this model as k1 = 1 and k2 = 5, and nothing else.
    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert model.model_param_names == ('k1', 'k2')
    assert _bngl.parse_model(text).parameters == {'k1': '1.0', 'k2': '5'}


@pytest.mark.xfail(strict=True, reason=(
    '#1096: Pre-existing, not introduced by #1095: the network-free backend evaluates the block top '
    'to bottom, so a parameter that reads a name before that name is redefined keeps the old '
    'value. BNG2.pl evaluates after the whole block is read, and the backend pushes its own '
    'value into NFsim over the one BNG2.pl wrote into the XML.'))
def test_network_free_evaluation_of_a_redefined_parameter_matches_bng2():
    defs = parameter_definitions(
        ['begin parameters', '  kd 5', '  kx 2*kd', '  kd 6', 'end parameters'])
    values = _evaluate_bngl_params([(d.name, d.rhs) for d in defs])
    # BNG2.pl 2.9.5 writeXML: kd = 6, kx = 12 (with "Changing value of previously defined
    # variable 'kd'").
    assert values == {'kd': 6.0, 'kx': 12.0}


@pytest.mark.xfail(strict=True, reason=(
    '#1098: Pre-existing sibling of the bind-by-id rewrite: BngsimNfModel._saved_bngl_text, which '
    'writes the best-fit BNGL into Results/ for the network-free bngsim backend, inserts only '
    'the legacy __FREE values and never applies _override_param_block_values, so an edition-2 '
    'fit saves the nominal value of a parameter bound by id instead of the fitted one.'))
def test_network_free_saved_bngl_carries_the_fitted_bind_by_id_value(tmp_path):
    from pybnf.bngsim_model.nf_model import BngsimNfModel

    text = _model('  k2 2\n') + 'begin actions\nsimulate({method=>"nf",t_end=>1,n_steps=>1})\nend actions\n'
    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    fitted = pset.PSet([pset.FreeParameter('k2', 'uniform_var', 0, 100, value=20.0)])

    # The subprocess path writes the fitted value.
    assert 'k2 20.0' in model.copy_with_param_set(fitted).model_text().splitlines()

    # The network-free path's saved copy, built from the same loader state without bngsim.
    nf = object.__new__(BngsimNfModel)
    nf._bngl_model_lines = list(model.model_lines)
    nf._split_line_index = model.split_line_index
    nf.param_names = model.param_names
    nf.actions = model.actions
    nf._protocol = []
    nf.param_set = fitted
    saved = nf._saved_bngl_text().splitlines()
    assert 'k2 20.0' in saved and not any(re.match(r'\s*k2\s+2\s*$', ln) for ln in saved)
