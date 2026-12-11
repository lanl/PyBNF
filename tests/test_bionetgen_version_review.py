"""Review additions for the move from BioNetGen 2.9.3 to 2.9.5.

Two things the change relies on and did not test:

* ``tests/_bionetgen.py`` decides which answer eight oracle tests check, so a wrong version is
  a wrong oracle. These tests check it on the layouts it meets: a BNG2.pl reached through a
  symlink (a ``PATH`` entry), a release with a two-digit part, a tree with no VERSION file,
  and, live, against what the installed ``BNG2.pl -v`` prints.
* BioNetGen 2.9.4 stopped running arbitrary Perl in an action's options, but it still
  evaluates them as Perl arithmetic (in a ``Safe`` compartment), so an unquoted ``^`` is still
  bitwise XOR under 2.9.5. That is the oracle for PyBNF's refusal of an unquoted ``^``
  (``test_action_math_bng2pl_does_not_read_as_bngl_is_refused``), which had no live test, and
  it must hold on both releases for the refusal to stay justified. Likewise the value 1 that
  PyBNF's evaluator gives ``2&&3`` is checked against run_network, which gives 1 on both
  releases, where BNG2.pl's own arithmetic gives 3 from 2.9.4 on (RuleWorld/bionetgen#377).
"""

import re
import shutil
import subprocess

import numpy as np
import pytest

from pybnf._bngl_expr import evaluate_expression
from pybnf.pset import BNGLModel, ModelError

from ._bionetgen import BIONETGEN_2_9_4, bionetgen_version
from ._bngl_differential import _locate_bng2


# ------------------------------------------------------------------ version detection
def _fake_release(root, version_text):
    root.mkdir()
    (root / 'BNG2.pl').write_text('#!/usr/bin/perl\nprint "BioNetGen version UNKNOWN\\n";\n')
    if version_text is not None:
        (root / 'VERSION').write_text(version_text)
    return root / 'BNG2.pl'


@pytest.mark.parametrize('text, expected', [
    ('2.9.3', (2, 9, 3)),
    ('2.9.5\n', (2, 9, 5)),
    ('2.10.0\n', (2, 10, 0)),          # compared as numbers, so 2.10.0 is after 2.9.4
    ('2.9.12 codename\n', (2, 9, 12)),
])
def test_the_version_is_read_from_the_file_beside_bng2(tmp_path, text, expected):
    bng2 = _fake_release(tmp_path / 'BioNetGen', text)
    assert bionetgen_version(bng2) == expected
    assert bionetgen_version(str(bng2)) == expected
    assert (expected >= BIONETGEN_2_9_4) == (expected != (2, 9, 3))


def test_a_symlink_on_path_is_followed_to_the_release_it_points_at(tmp_path):
    # A BNG2.pl on PATH is often a link in a bin directory. The directory the link is in may
    # hold another VERSION file; the release is the one the link points at.
    bng2 = _fake_release(tmp_path / 'BioNetGen-2.9.5', '2.9.5')
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    (bin_dir / 'VERSION').write_text('2.9.3')
    (bin_dir / 'BNG2.pl').symlink_to(bng2)
    assert bionetgen_version(bin_dir / 'BNG2.pl') == (2, 9, 5)


def test_a_tree_whose_version_cannot_be_told_is_an_error_not_a_guess(tmp_path):
    # With no VERSION file BNG2.pl reports UNKNOWN. Picking either set of answers for it
    # would make the oracle tests check the wrong release without saying so.
    if shutil.which('perl') is None:
        pytest.skip('perl not found')
    bng2 = _fake_release(tmp_path / 'BioNetGen', None)
    with pytest.raises(RuntimeError, match='cannot tell the BioNetGen version'):
        bionetgen_version(bng2)


def test_the_version_read_is_the_one_the_installed_bng2_reports(tmp_path):
    bng2 = _locate_bng2()
    if bng2 is None:
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    said = subprocess.run(['perl', bng2, '-v'], capture_output=True, text=True, check=True,
                          timeout=60).stdout
    reported = tuple(int(part) for part in
                     re.search(r'BioNetGen version (\d+)\.(\d+)\.(\d+)', said).groups())
    assert bionetgen_version(bng2) == reported


# ----------------------------------------------- what BNG2.pl still does on both releases
_DECAY = """\
begin model
begin parameters
  k 0.1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  both() = 2&&3
end functions
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""


def _run(bng2, tmp_path, name, actions):
    (tmp_path / f'{name}.bngl').write_text(_DECAY + actions + '\n')
    subprocess.run(['perl', bng2, f'{name}.bngl'], cwd=tmp_path, check=True,
                   capture_output=True, text=True, timeout=120)
    return np.loadtxt(tmp_path / f'{name}.gdat', ndmin=2)


def test_bng2_still_reads_an_unquoted_caret_as_xor(tmp_path):
    """BNG2.pl 2.9.3 runs an action's options as Perl; 2.9.4 and later evaluate them in a
    restricted Perl compartment. Either way an unquoted ``^`` is Perl's bitwise XOR:
    ``t_end=>10^1`` ends the run at 11, not 10, and ``setConcentration("A()", 10^3)`` sets 9
    molecules, not 1000. PyBNF refuses both spellings, and must on every release."""
    bng2 = _locate_bng2()
    if bng2 is None:
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    rows = _run(bng2, tmp_path, 't_end',
                'generate_network({overwrite=>1})\n'
                'simulate({method=>"ode",t_end=>10^1,n_steps=>1})')
    assert rows[-1, 0] == 11.0
    rows = _run(bng2, tmp_path, 'conc',
                'generate_network({overwrite=>1})\n'
                'setConcentration("A()", 10^3)\n'
                'simulate({method=>"ode",t_end=>1,n_steps=>1})')
    assert rows[0, 1] == 9.0
    # The quoted spelling is the BNGL one, and the one PyBNF accepts.
    rows = _run(bng2, tmp_path, 'quoted',
                'generate_network({overwrite=>1})\n'
                'setConcentration("A()", "10^3")\n'
                'simulate({method=>"ode",t_end=>"10^1",n_steps=>1})')
    assert (rows[0, 1], rows[-1, 0]) == (1000.0, 10.0)
    for action in ('simulate({method=>"ode",t_end=>10^1,n_steps=>1})',
                   'setConcentration("A()", 10^3)'):
        path = tmp_path / 'refused.bngl'
        path.write_text(_DECAY + 'begin actions\ngenerate_network({overwrite=>1})\n'
                        + action + '\nend actions\n')
        with pytest.raises(ModelError, match='quote'):
            BNGLModel(str(path), suppress_free_param_error=True)


def test_what_bng2_stopped_doing_with_an_actions_options_in_2_9_4(tmp_path):
    """The exact change, so no later edit takes "2.9.4 runs no Perl" further than it goes.
    Perl operators in an option are still evaluated on every release (``"x".("y" x 2)`` is
    the suffix ``xyy``). What 2.9.4 took away is the model object: a call on ``$model`` set a
    parameter under 2.9.3, and stops BNG2.pl, naming the undefined value, from 2.9.4 on."""
    bng2 = _locate_bng2()
    if bng2 is None:
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    _run(bng2, tmp_path, 'ops',
         'generate_network({overwrite=>1})\n'
         'simulate({method=>"ode",t_end=>1,n_steps=>1,suffix=>"x".("y" x 2)})\n'
         'simulate({method=>"ode",t_end=>1,n_steps=>1})')
    assert (tmp_path / 'ops_xyy.gdat').is_file()
    (tmp_path / 'call.bngl').write_text(
        _DECAY + 'generate_network({overwrite=>1, ($model->setParameter("k",5)) x 0})\n'
        'writeNET({evaluate_expressions=>1,prefix=>"after"})\n')
    done = subprocess.run(['perl', bng2, 'call.bngl'], cwd=tmp_path, capture_output=True,
                          text=True, timeout=120)
    if bionetgen_version(bng2) >= BIONETGEN_2_9_4:
        assert done.returncode != 0
        assert ('Can\'t call method "setParameter" on an undefined value'
                in done.stdout + done.stderr)
        assert not (tmp_path / 'after.net').exists()
    else:
        assert done.returncode == 0, done.stdout[-2000:]
        assert re.search(r'^\s*\d+\s+k\s+5\b', (tmp_path / 'after.net').read_text(), re.M)


def test_run_network_gives_a_logical_and_as_one_on_every_release(tmp_path):
    """PyBNF's evaluator gives ``2&&3`` as 1. BNG2.pl's own arithmetic gives 3 from 2.9.4 on
    (RuleWorld/bionetgen#377), so it is no longer the oracle for that row; run_network, which
    simulates the network, is, and gives 1 on 2.9.3 and 2.9.5 alike."""
    bng2 = _locate_bng2()
    if bng2 is None:
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    rows = _run(bng2, tmp_path, 'both',
                'generate_network({overwrite=>1})\n'
                'simulate({method=>"ode",t_end=>1,n_steps=>1,print_functions=>1})')
    assert rows[0, 2] == 1.0 == evaluate_expression('2&&3', {}, source='bngl')
