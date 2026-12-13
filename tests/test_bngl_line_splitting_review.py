"""Independent reviewer's tests for #1097 (BNGL text split into lines as BNG2.pl splits it).

Written by the reviewer, not the author of the change. The oracle for what a model file means
is BNG2.pl 2.9.5: its ``writeXML`` for the parameters a file defines, the line number in its
refusal, and the ``run_network`` command it prints for a ``simulate`` action. Every test that
needs it skips where BNG2.pl is not available (``BNGPATH``). Where a value is also computed by
hand, the comment says how.

The ``xfail(strict=True)`` tests record defects the review found. Each reason says what BNG2.pl
does with the input and what PyBNF does instead. When the defect is fixed the test starts to
pass, and the strict marker turns that into a failure, so the marker must then come off.
"""

import re
import shutil
import subprocess
from pathlib import Path

import pytest

from pybnf import pset
from pybnf._bngl_parameters import (LineBreakCharacterError, ParameterLineError,
                                    read_bngl_file)
from pybnf.bngsim_model.expressions import _evaluate_bngl_params, _parse_bngl_param_block
from pybnf.petab import _bngl
from pybnf.pset import BNGLModel, ModelError

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

DEMO = Path(__file__).resolve().parent.parent / 'examples' / 'demo'

# Every character other than \n at which str.splitlines() ends a line.
_CHARACTERS = ['\r', '\v', '\f', '\x1c', '\x1d', '\x1e', '\x85', '\u2028', '\u2029']
each_character = pytest.mark.parametrize(
    'c', _CHARACTERS, ids=['CR', 'VT', 'FF', 'FS', 'GS', 'RS', 'NEL', 'LS', 'PS'])
# The characters a comment may hold. A lone \r is refused in a comment too (a change made after
# this review's first finding), so it is left out where a comment must stay a comment.
each_kept_character = pytest.mark.parametrize(
    'c', _CHARACTERS[1:], ids=['VT', 'FF', 'FS', 'GS', 'RS', 'NEL', 'LS', 'PS'])

# The model after its parameters block.
_REST = (
    'begin molecule types\n  A()\nend molecule types\n'
    'begin seed species\n  A()  100\nend seed species\n'
    'begin observables\n  Molecules Atot A()\nend observables\n'
    'begin reaction rules\n  A() -> 0  k1\nend reaction rules\n'
    'end model\n')


def _write(path, text):
    """Write ``text`` to ``path`` as UTF-8 bytes, line endings exactly as given."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode('utf-8'))
    return str(path)


def _run_bng2(text, folder):
    """Run BNG2.pl on ``text`` (written as bytes) in ``folder``; return the run and the XML
    path."""
    _write(folder / 'm.bngl', text)
    xml = folder / 'm.xml'
    xml.unlink(missing_ok=True)
    run = subprocess.run(['perl', _BNG2, 'm.bngl'], cwd=folder, capture_output=True,
                         text=True, errors='replace')
    return run, xml


def _bng2_parameters(text, folder):
    """``{name: value}`` for the parameters BNG2.pl defines when it reads ``text``, which must
    end with a ``writeXML()`` action."""
    run, xml = _run_bng2(text, folder)
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return {m.group(1): float(m.group(2)) for m in re.finditer(
        r'<Parameter id="([^"]+)" type="Constant" value="([^"]+)"', xml.read_text())}


def _bng2_refusal_line(text, folder):
    """The line number in BNG2.pl's refusal of ``text`` (it must refuse it)."""
    run, _ = _run_bng2(text, folder)
    out = run.stdout + run.stderr
    assert run.returncode != 0, out
    found = re.search(r'at line (\d+)', out)
    assert found, out
    return int(found.group(1))


# --------------------------------------------------------------------------------------
# Passing: what the change fixes, checked against BNG2.pl

@needs_bng2
@each_kept_character
def test_a_refusal_counts_lines_as_bng2_does_after_a_comment_holding_the_character(c,
                                                                                   tmp_path):
    # Line 3 holds the character in a comment. BNG2.pl counts lines at \n only, so the bad
    # line below is its line 5; str.splitlines() made it line 6.
    head = f'begin model\nbegin parameters\n  k1 1.0  # note{c}k9 9\n  k2 2\n'

    # A parameter line BNG2.pl refuses on its own terms (a name that begins with a digit).
    bad_name = head + '  1x 5\nend parameters\n' + _REST + 'writeXML()\n'
    assert _bng2_refusal_line(bad_name, tmp_path / 'name') == 5
    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'name.bngl', bad_name), suppress_free_param_error=True)
    assert exc.value.message.startswith('Line 5 of the model, ')
    with pytest.raises(ParameterLineError) as exc:
        _bngl.parse_model(bad_name)
    assert exc.value.line_number == 5

    # The character itself outside a comment, which BNG2.pl refuses too.
    bad_char = head + f'  k3 5{c}k4 6\nend parameters\n' + _REST + 'writeXML()\n'
    assert _bng2_refusal_line(bad_char, tmp_path / 'char') == 5
    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'char.bngl', bad_char), suppress_free_param_error=True)
    assert exc.value.message.startswith('Line 5 of the model, ')
    with pytest.raises(LineBreakCharacterError) as exc:
        _bngl.parse_model(bad_char)
    assert (exc.value.line_number, exc.value.character) == (5, c)


@needs_bng2
@each_kept_character
def test_a_parameter_bound_by_id_next_to_comments_holding_the_character(c, tmp_path):
    # Each comment holds the character followed by text that, read as a line of its own, would
    # define the parameter again: k2 a second time, k3 as a constant in place of 2*k2, k4 in the
    # comment on the first line of its \ continuation.
    text = ('begin model\nbegin parameters\n  k1 1.0\n'
            f'  k2 5   # was 5{c}k2 50\n'
            f'  k3 2*k2   # derived{c}k3 7\n'
            f'  k4 1 + \\ # continued{c}k4 99\n'
            '     3\n'
            'end parameters\n' + _REST + 'writeXML()\n')
    # By hand: k3 = 2*5, k4 = 1 + 3.
    assert _bng2_parameters(text, tmp_path / 'file') == {'k1': 1.0, 'k2': 5.0, 'k3': 10.0,
                                                         'k4': 4.0}

    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert model.model_param_names == ('k1', 'k2', 'k3', 'k4')

    # An edition-2 fit binds k2 and k4 by id. By hand: k3 = 2*20 follows k2.
    fitted = {'k1': 1.0, 'k2': 20.0, 'k3': 40.0, 'k4': 11.0}
    point = pset.PSet([pset.FreeParameter('k2', 'uniform_var', 0, 100, value=20.0),
                       pset.FreeParameter('k4', 'uniform_var', 0, 100, value=11.0)])
    written = model.copy_with_param_set(point).model_text()
    assert _bng2_parameters(written, tmp_path / 'written') == fitted

    # The network-free bngsim backend evaluates the block from the loader's lines.
    assert _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines),
                                 {'k2': 20.0, 'k4': 11.0}) == fitted


@needs_bng2
def test_double_carriage_returns_and_a_final_lone_carriage_return(tmp_path):
    # Every line ends \r\r\n, and the last line ends with a lone \r and no \n. BNG2.pl reads
    # the \r left over after its chomp as trailing whitespace.
    model_text = ('begin model\nbegin parameters\n  k1 1.0\n  k2 = 2*k1  # twice\n'
                  'end parameters\n' + _REST)
    text = model_text.replace('\n', '\r\r\n') + 'writeXML()\r'
    bng = _bng2_parameters(text, tmp_path / 'oracle')
    assert bng == {'k1': 1.0, 'k2': 2.0}

    path = _write(tmp_path / 'm.bngl', text)
    model = BNGLModel(path, suppress_free_param_error=True)
    assert model.model_param_names == tuple(bng)
    assert model.actions == ['writeXML()']
    written = model.copy_with_param_set(pset.PSet([])).model_text()
    assert _bng2_parameters(written, tmp_path / 'written') == bng
    assert _evaluate_bngl_params(list(_bngl.parse_model(read_bngl_file(path))
                                      .parameters.items())) == bng


# --------------------------------------------------------------------------------------
# Defects found in review

@needs_bng2
def test_a_file_with_only_carriage_return_line_endings_is_refused_naming_them(tmp_path):
    # Found in review: BNG2.pl reads a file whose only line endings are lone \r (classic Mac)
    # as a single line; when that line starts with #, the whole file is a comment, and BNG2.pl
    # defines nothing and exits 0. The refusal must name the carriage returns, not say that
    # 'begin parameters' was not found.
    lines = ('# A model saved with classic Mac line endings\nbegin model\nbegin parameters\n'
             '  k1 1.0\nend parameters\n' + _REST + 'writeXML()\n')
    text = lines.replace('\n', '\r')
    run, xml = _run_bng2(text, tmp_path / 'oracle')
    assert run.returncode == 0 and not xml.exists(), run.stdout + run.stderr

    with pytest.raises(ModelError) as exc:
        BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert 'carriage return' in exc.value.message


@pytest.mark.petab
def test_the_exporter_names_the_model_file_when_it_refuses_a_line(tmp_path):
    # Found in review: the PEtab exporter reads the model with _read_model -> parse_model, and
    # its refusal reached the user as "Line 12 of the model, ..." with no model file name; the
    # configuration loader and the importer both add it. Older for ParameterLineError (#1095),
    # new for this refusal.
    from pybnf.petab.export import export_job
    from pybnf.printing import PybnfError

    src = tmp_path / 'src'
    source = (DEMO / 'parabola_v2.bngl').read_text()
    assert '    v3 3\n' in source
    _write(src / 'parabola_v2.bngl', source.replace('    v3 3\n', '    v3 3\v\n'))
    shutil.copy(DEMO / 'par1.exp', src / 'par1.exp')
    (src / 'job.conf').write_text(
        'edition = 2\njob_type = de\nobjective = chi_sq\nmodel: parabola_v2.bngl\n'
        'experiment: par1, data: par1.exp\n'
        'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
    with pytest.raises(PybnfError) as exc:
        export_job(src / 'job.conf', tmp_path / 'petab')
    assert 'parabola_v2.bngl' in str(exc.value)
    assert 'Line 12 of the model' in str(exc.value)


@needs_bng2
@pytest.mark.xfail(strict=True, reason=(
    'Pre-existing, found in the #1097 review (not caused by it): BNG2.pl removes a line\'s # '
    'comment before it looks for a trailing \\ continuation, so "...,n_steps=>10,\\ # tight '
    'tolerances" continues onto "atol=>1e-12,rtol=>1e-10})" and BNG2.pl runs run_network with '
    '-a 1e-12. The loader keeps the comment inside the action string, and the bngsim bridge '
    '(_collapse_action_line_continuations, then split at #) collapses continuations first, '
    'so the \\ is not at the end of its line, nothing is joined, and the option is parsed '
    'under the key "\\ # tight tolerances\\natol". The action is still classified as one the '
    'bridge runs, so an edition-1 fit on the bngsim backend silently drops atol. '
    'pset._extract_tfun_file_refs has the same order and misses a tfun file named on the line '
    'after a comment that ends in \\.'))
def test_the_bngsim_bridge_reads_a_simulate_option_after_a_commented_continuation(tmp_path):
    from pybnf.bngsim_model.parsing import (_collapse_action_line_continuations,
                                            _parse_simulate_action)

    text = ('begin model\nbegin parameters\n  k1 1.0\nend parameters\n' + _REST +
            'generate_network({overwrite=>1})\n'
            'simulate({method=>"ode",suffix=>"a",t_end=>10,n_steps=>10,\\ # tight tolerances\n'
            '   atol=>1e-12,rtol=>1e-10})\n')
    run, _ = _run_bng2(text, tmp_path / 'oracle')
    command = re.search(r'full command: (.*)', run.stdout)
    assert run.returncode == 0 and command, run.stdout + run.stderr
    assert re.search(r' -a 1e-12 -r 1e-10 ', command.group(1))

    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    (action,) = [a for a in model.actions if a.startswith('simulate')]
    options = _parse_simulate_action(_collapse_action_line_continuations(action).strip())
    assert (options.get('atol'), options.get('rtol')) == ('1e-12', '1e-10')
