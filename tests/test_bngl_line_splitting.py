"""BNGL text is split into lines as BNG2.pl splits it (#1097).

BNG2.pl ends a line only at a line feed. ``str.splitlines()``, and Python's default newline
translation when it reads a file, also end a line at a lone ``\\r``, ``\\v``, ``\\f``,
``\\x1c``-``\\x1e``, ``\\x85``, U+2028 and U+2029. PyBNF used to split a model with them, so text
after one of these characters inside a comment became a line of the model: a parameter, an
observable, a rule or an action BNG2.pl never sees. Now every reader splits at ``\\n`` only
(:func:`pybnf._bngl_parameters.split_lines`), keeps the characters inside a comment, and refuses
them outside one, naming the line. A lone ``\\r`` is refused in a comment too, as it is a line
ending (classic Mac) that an editor shows as one.

The oracle for what a model file means is BNG2.pl's ``writeXML``: the file is handed to BNG2.pl
as written (bytes, line endings included), and the XML says which parameters, observables,
functions and rules it defined. The tests that need it skip where BNG2.pl is not available (CI
installs BioNetGen and sets ``BNGPATH``).
"""

import pickle
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from hypothesis import given, strategies as st

from pybnf import pset
from pybnf._bngl_parameters import LineBreakCharacterError, read_bngl_file, split_lines
from pybnf.bngsim_model.expressions import _evaluate_bngl_params, _parse_bngl_param_block
from pybnf.petab import _bngl
from pybnf.petab.export import clean_model_for_petab
from pybnf.pset import BNGLModel, ModelError

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

DEMO = Path(__file__).resolve().parent.parent / 'examples' / 'demo'

# Every character other than \n at which str.splitlines() ends a line, with the words the
# refusal uses for it. test_these_are_all_the_line_breaks_python_knows checks the list.
CHARACTERS = {
    '\r': 'a carriage return (\\r)',
    '\v': 'a vertical tab (\\v)',
    '\f': 'a form feed (\\f)',
    '\x1c': 'a file separator (U+001C)',
    '\x1d': 'a group separator (U+001D)',
    '\x1e': 'a record separator (U+001E)',
    '\x85': 'a next-line character (U+0085)',
    '\u2028': 'a line separator (U+2028)',
    '\u2029': 'a paragraph separator (U+2029)',
}
IDS = ['CR', 'VT', 'FF', 'FS', 'GS', 'RS', 'NEL', 'LS', 'PS']
each_character = pytest.mark.parametrize('c', list(CHARACTERS), ids=IDS)
# The characters a comment may hold: all but a lone \r.
each_kept_character = pytest.mark.parametrize('c', list(CHARACTERS)[1:], ids=IDS[1:])


def _write(path, text):
    """Write ``text`` to ``path`` exactly: UTF-8, line endings as given."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode('utf-8'))
    return str(path)


def _bng2_reads(text, folder):
    """What BNG2.pl defines when it reads ``text`` (which runs ``writeXML()``): the parameters
    with their values, the observable and function names, and the number of rules."""
    _write(folder / 'm.bngl', text)
    run = subprocess.run(['perl', _BNG2, 'm.bngl'], cwd=folder, capture_output=True, text=True)
    xml = folder / 'm.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    xml = xml.read_text()
    return {
        'parameters': {m.group(1): float(m.group(2)) for m in re.finditer(
            r'<Parameter id="([^"]+)" type="Constant" value="([^"]+)"', xml)},
        'observables': sorted(re.findall(r'<Observable id="[^"]+" name="([^"]+)"', xml)),
        'functions': sorted(re.findall(r'<Function id="([^"]+)"', xml)),
        'rules': len(re.findall(r'<ReactionRule id=', xml)),
    }


def _commented_model(c, newline='\n'):
    """A model in which a comment in each block, and a comment outside every block, holds
    ``c`` followed by text that reads as one more line of that block: a parameter ``k3``, an
    observable ``Btot``, a function ``gtot``, a rule, and an action that sets ``k2``."""
    text = (
        'begin model\n'
        'begin parameters\n'
        '  k1 1.0\n'
        f'  k2 5   # from the paper{c}k3 6\n'
        'end parameters\n'
        'begin molecule types\n'
        '  A()\n'
        'end molecule types\n'
        'begin seed species\n'
        '  A()  100\n'
        'end seed species\n'
        'begin observables\n'
        f'  Molecules Atot A()   # total{c}Molecules Btot A()\n'
        'end observables\n'
        'begin functions\n'
        f'  ftot() = 2*Atot   # twice{c}gtot() = 3*Atot\n'
        'end functions\n'
        'begin reaction rules\n'
        f'  A() -> 0  k1   # decay{c}A() -> 0  k2\n'
        'end reaction rules\n'
        'end model\n'
        f'# then{c}setParameter("k2", 50)\n'
        'writeXML()\n')
    return text.replace('\n', newline)


# By hand: the model without anything after a comment's #.
_AS_WRITTEN = {'parameters': {'k1': 1.0, 'k2': 5.0}, 'observables': ['Atot'],
               'functions': ['ftot'], 'rules': 1}


def test_these_are_all_the_line_breaks_python_knows():
    # The oracle is Python itself: every code point at which str.splitlines() ends a line.
    breaks = {chr(i) for i in range(0x110000) if len(f'a{chr(i)}b'.splitlines()) > 1}
    assert breaks == set(CHARACTERS) | {'\n'}


# --------------------------------------------------------------------------------------
# In a comment: kept, as BNG2.pl keeps it

@needs_bng2
@each_kept_character
@pytest.mark.parametrize('newline', ['\n', '\r\n'], ids=['LF', 'CRLF'])
def test_text_after_the_character_in_a_comment_stays_in_the_comment(c, newline, tmp_path):
    text = _commented_model(c, newline)
    bng = _bng2_reads(text, tmp_path / 'oracle')
    assert bng == _AS_WRITTEN

    # The loader, from the file: the namespace a free parameter binds to, and no action.
    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert model.model_param_names == tuple(bng['parameters'])
    assert model.actions == ['writeXML()']
    assert model.hand_written_actions == [(23, 'writeXML()')]

    # The model text PyBNF writes for BNG2.pl defines what the file defines.
    written = model.copy_with_param_set(pset.PSet([])).model_text()
    assert _bng2_reads(written, tmp_path / 'written') == bng

    # The network-free backend's evaluation of the block, from the loader's lines.
    assert _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines)) == bng['parameters']

    # The PEtab reader.
    ent = _bngl.parse_model(text)
    assert _evaluate_bngl_params(list(ent.parameters.items())) == bng['parameters']
    assert sorted(ent.observable_names) == bng['observables']
    assert sorted(ent.function_names) == bng['functions']
    assert _bngl.parameters_set_by_actions(text) == set()


@needs_bng2
@each_kept_character
@pytest.mark.parametrize('newline', ['\n', '\r\n'], ids=['LF', 'CRLF'])
def test_petab_writer_sets_values_bng2_reads_and_keeps_the_comment(c, newline, tmp_path):
    # The importer writes a table's fixed value into the model. k3 is not a parameter of
    # this model, so it is not written; the comment it sits in survives byte for byte.
    text = _commented_model(c, newline)
    new, changed = _bngl.set_parameter_values(text, {'k2': 20.0, 'k3': 7.0},
                                              lambda name, old: f'was {old}')
    assert changed == {'k2': '5'}
    assert f'from the paper{c}k3 6{newline}' in new
    assert new.count('\r\n') == (new.count('\n') if newline == '\r\n' else 0)
    assert _bng2_reads(new, tmp_path / 'new')['parameters'] == {'k1': 1.0, 'k2': 20.0}


@needs_bng2
@each_kept_character
def test_petab_export_removes_exactly_the_actions_the_loader_read(c, tmp_path):
    # The exporter drops the lines the loader read as actions, by their indices, so it must
    # split the text the way the loader split it. Here a comment with the character comes
    # before the actions block; an index off by one would drop or keep the wrong lines.
    model_part = _commented_model(c).replace('writeXML()\n', '')
    text = model_part + 'begin actions\ngenerate_network({overwrite=>1})\nend actions\n'
    out = clean_model_for_petab(text, 'm.bngl')
    assert out == model_part + 'begin actions\ngenerate_network({overwrite=>1})\nend actions\n'
    assert _bng2_reads(out + 'writeXML()\n', tmp_path / 'exported') == _AS_WRITTEN


# --------------------------------------------------------------------------------------
# Outside a comment: refused, naming the line

@needs_bng2
@each_character
def test_bng2_does_not_end_a_parameter_line_at_the_character(c, tmp_path):
    # The ground for refusing rather than reading: BNG2.pl does not read k3 as a parameter.
    # It refuses the line, as it reads the character as part of k2's value.
    text = ('begin model\nbegin parameters\n  k1 1.0\n'
            f'  k2 5{c}k3 6\n'
            'end parameters\nend model\nwriteXML()\n')
    _write(tmp_path / 'm.bngl', text)
    run = subprocess.run(['perl', _BNG2, 'm.bngl'], cwd=tmp_path, capture_output=True,
                         text=True)
    assert run.returncode != 0
    assert 'Syntax error (invalid trailing characters) in k2=5' in run.stdout + run.stderr


# A model whose lines 4, 10 and 13 are a parameter, an observable and a rule.
_REFUSAL_MODEL = '\n'.join([
    'begin model', 'begin parameters', '  k1 1.0', '{parameter}', 'end parameters',
    'begin molecule types', '  A()', 'end molecule types',
    'begin observables', '{observable}', 'end observables',
    'begin reaction rules', '{rule}', 'end reaction rules', 'end model']) + '\n'
_ORDINARY = {'parameter': '  k2 5', 'observable': '  Molecules Atot A()  # total',
             'rule': '  A() -> 0  k1'}


@each_character
@pytest.mark.parametrize('where, number, line', [
    ('parameter', 4, '  k2 5{c}k3 6'),
    ('observable', 10, '  Molecules Atot A(){c}  # total'),     # before the line's comment
    ('rule', 13, '  A() -> 0 {c} k1'),
])
def test_the_character_outside_a_comment_is_refused_by_every_reader(c, where, number, line,
                                                                     tmp_path):
    text = _REFUSAL_MODEL.format(**{**_ORDINARY, where: line.format(c=c)})
    assert text.split('\n')[number - 1] == line.format(c=c)

    # The loader, naming the line and the character (its callers add the file name).
    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'bad.bngl', text), suppress_free_param_error=True)
    # The line is quoted with the character shown, as repr shows it.
    assert exc.value.message.startswith(
        f'Line {number} of the model, {line.format(c=c).strip()!r}, holds {CHARACTERS[c]}')
    assert (('Save the file with \\n or \\r\\n line endings' if c == '\r'
             else 'In a comment (after #) it is allowed.') in exc.value.message)

    # The PEtab reader and writer, and the other PEtab scans of the model text.
    for read in (_bngl.parse_model,
                 _bngl.parameters_set_by_actions,
                 lambda t: _bngl._block_lines(t, 'reaction rules'),
                 lambda t: _bngl.set_parameter_values(t, {'k1': 2.0}, lambda n, o: 'set')):
        with pytest.raises(LineBreakCharacterError) as exc:
            read(text)
        assert (exc.value.line_number, exc.value.character) == (number, c)

    # The same model without the character loads.
    BNGLModel(_write(tmp_path / 'good.bngl', _REFUSAL_MODEL.format(**_ORDINARY)),
              suppress_free_param_error=True)


@needs_bng2
def test_a_lone_carriage_return_is_refused_in_a_comment_too(tmp_path):
    # A lone \r is a line ending, so an editor shows "k3 6" as a line of its own. BNG2.pl
    # reads it as part of the comment. PyBNF cannot tell which was meant, and refuses.
    text = _commented_model('\r')
    assert _bng2_reads(text, tmp_path / 'oracle') == _AS_WRITTEN
    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert exc.value.message.startswith("Line 4 of the model, 'k2 5   # from the paper\\rk3 6', "
                                        'holds a carriage return (\\r) that is not part of a '
                                        '\\r\\n line ending.')
    assert 'Save the file with \\n or \\r\\n line endings' in exc.value.message
    for read in (_bngl.parse_model,
                 lambda t: _bngl.set_parameter_values(t, {'k1': 2.0}, lambda n, o: 'set')):
        with pytest.raises(LineBreakCharacterError) as exc:
            read(text)
        assert (exc.value.line_number, exc.value.character) == (4, '\r')


@needs_bng2
@pytest.mark.parametrize('first', ['# A model saved with classic Mac line endings', 'begin model'])
def test_a_file_with_classic_mac_line_endings_is_refused_naming_them(first, tmp_path):
    # BNG2.pl reads such a file as one line. If it starts with a comment, BNG2.pl defines
    # nothing at all and says nothing.
    text = (first + '\n' + _commented_model('').split('\n', 1)[1]).replace('\n', '\r')
    _write(tmp_path / 'oracle' / 'm.bngl', text)
    run = subprocess.run(['perl', _BNG2, 'm.bngl'], cwd=tmp_path / 'oracle',
                         capture_output=True, text=True)
    assert not (tmp_path / 'oracle' / 'm.xml').exists()
    assert (run.returncode == 0) == first.startswith('#'), run.stdout + run.stderr

    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    message = exc.value.message
    assert message.startswith('Line 1 of the model, ')
    assert 'classic Mac line endings' in message
    assert len(message) < 600         # the file is one line; the message quotes a little of it


def test_the_refusal_survives_a_pickle_round_trip():
    # A refusal raised on a dask worker reaches the client by pickle.
    with pytest.raises(LineBreakCharacterError) as exc:
        split_lines('begin parameters\n  k2 5\u2028k3 6\nend parameters\n')
    back = pickle.loads(pickle.dumps(exc.value))
    assert type(back) is LineBreakCharacterError
    assert (back.line_number, back.character, str(back)) == (2, '\u2028', str(exc.value))


# --------------------------------------------------------------------------------------
# The split itself

# Text made of the pieces a model file is made of, with only \n and \r\n line endings.
_ordinary_text = st.lists(st.sampled_from(
    ['k1', ' ', '\t', '1.0', '#', '\\', '\n', '\r\n', 'begin parameters', 'µ'])).map(''.join)


@given(_ordinary_text)
def test_without_the_characters_the_split_is_str_splitlines(text):
    # So a model without them reads exactly as it did before #1097.
    assert split_lines(text) == text.splitlines()
    assert split_lines(text, keepends=True) == text.splitlines(keepends=True)


@given(st.lists(st.sampled_from(['k1 1', ' ', '\n', '\r\n', '#'] + [f'#{c}' for c in CHARACTERS]))
       .map(''.join))
def test_the_split_is_at_line_feeds_only_and_loses_nothing(text):
    bare, ended = split_lines(text, check=False), split_lines(text, keepends=True, check=False)
    assert ''.join(ended) == text
    assert len(bare) == len(ended) == text.count('\n') + (not text.endswith('\n') and text != '')
    # Each line loses its \n and the \r of a \r\n ending, and nothing else.
    assert bare == [line.removesuffix('\n').removesuffix('\r') for line in ended]
    assert all('\n' not in line for line in bare)


@each_kept_character
def test_the_scans_of_written_model_text_read_no_code_from_a_comment(c):
    # Two scans read the model text PyBNF writes, where a comment now keeps the character:
    # the search for tfun data files to copy beside a saved model (which would fail on a file
    # named only in a comment), and the exporter's test for a model's own network definition.
    from pybnf.petab._bng_species import _NETWORK_DEFINITION, _without_comments

    text = (f'  k1 1   # see{c}tfun("comment.dat")\n'
            '  f() = tfun("used.dat", time)\n'
            f'# old{c}generate_network({{overwrite=>1}})\n')
    assert pset._extract_tfun_file_refs(text) == ['used.dat']
    assert _NETWORK_DEFINITION.search(_without_comments(text)) is None


# --------------------------------------------------------------------------------------
# Reading the file: a lone \r is not a line break

def test_read_bngl_file_keeps_a_lone_carriage_return(tmp_path):
    # Python's default newline translation turns a lone \r into \n; BNG2.pl does not.
    path = _write(tmp_path / 'm.bngl', 'a\r\nb # c\rd\ne\r')
    assert read_bngl_file(path) == 'a\nb # c\rd\ne\r'


@pytest.mark.petab
@each_kept_character
def test_a_formula_cannot_bind_a_name_inside_a_comment(c, tmp_path, monkeypatch):
    # The configuration reads every model's names (for a measurement formula) from the file.
    # A name in a comment is not one: with the old split, the formula c2 * y bound c2 to the
    # value 2 from the comment and silently doubled the observable.
    from .context import config, parse
    from pybnf.printing import PybnfError

    source = (DEMO / 'parabola_v2.bngl').read_text()
    assert '    v3 3\n' in source
    _write(tmp_path / 'parabola_v2.bngl',
           source.replace('    v3 3\n', f'    v3 3   # from the fit{c}c2 2\n'))
    shutil.copy(DEMO / 'par1.exp', tmp_path / 'par1.exp')
    lines = ['edition = 2', 'model: parabola_v2.bngl', 'experiment: par1, data: par1.exp',
             'uniform_var = v1 0 10', 'uniform_var = v2 0 10', 'uniform_var = v3 0 10',
             'job_type = de', 'objective = chi_sq', 'population_size = 4',
             'max_iterations = 2', 'verbosity = 0', 'observable: y, formula: c2 * y']
    monkeypatch.chdir(tmp_path)
    with pytest.raises(PybnfError, match='c2'):
        config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


@needs_bng2
@pytest.mark.petab
@each_kept_character
def test_petab_export_and_import_carry_the_comment_and_read_no_name_from_it(c, tmp_path):
    # The exporter and importer read the model file themselves. Through both, the comment
    # stays as written, and no reader takes a parameter from it.
    from pybnf.petab.export import export_job
    from pybnf.petab.import_ import import_job

    src = tmp_path / 'src'
    source = (DEMO / 'parabola_v2.bngl').read_text()
    model = source.replace('    v3 3\n', f'    v3 3   # from the fit{c}c2 2\n')
    _write(src / 'parabola_v2.bngl', model)
    shutil.copy(DEMO / 'par1.exp', src / 'par1.exp')
    (src / 'job.conf').write_text(
        'edition = 2\njob_type = de\nobjective = chi_sq\nmodel: parabola_v2.bngl\n'
        'experiment: par1, data: par1.exp\n'
        'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
    exported = export_job(src / 'job.conf', tmp_path / 'petab')
    exported_model = (exported / 'parabola_v2.bngl').read_bytes().decode('utf-8')
    assert f'# from the fit{c}c2 2\n' in exported_model

    imported = import_job(exported / 'problem.yaml', tmp_path / 'imported')
    imported_model = (imported / 'parabola_v2.bngl').read_bytes().decode('utf-8')
    assert imported_model == exported_model
    assert set(_bngl.parse_model(imported_model).parameters) == {'v1', 'v2', 'v3'}

    # BNG2.pl reads the imported copy as it reads the demo model without the comment.
    assert (_bng2_reads(imported_model + 'writeXML()\n', tmp_path / 'imported_oracle')
            == _bng2_reads(source + 'writeXML()\n', tmp_path / 'source_oracle'))
