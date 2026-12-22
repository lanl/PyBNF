"""The PEtab mapping table names each species the way BioNetGen writes it in the network.

A condition can set a species amount (a wash or a bolus, ADR-0062). The exported problem
refers to that species through the mapping table, and the PEtab v2 specification says the
``modelEntityId`` must match the species name in the BNGL-generated network file exactly,
with no pattern matching. BioNetGen rewrites the name a user types: it sorts components and
molecules, moves a compartment to the front (``A(b)@c`` becomes ``@c::A(b)``), and writes
``$`` before a fixed species. The exporter used to copy the user's text, so a job that wrote
``Lig(s~u,b)@c`` exported a problem that named no species of the model.

Only a seed species can be named. A species that only the reaction rules make is known only
once the network is generated, which can be slow or never finish, so the exporter refuses it
and says to add it to the seed species with an amount of 0. It used to generate the network
to find the name.

The oracle in these tests is the network file BNG2.pl writes for the exported model, read
directly. The exporter gets its names a different way (BNG2.pl's setConcentration lookup on
the seed species), so the two agreeing is a check, not a restatement.
"""

import os
import subprocess
from pathlib import Path

import pytest

from pybnf.petab._bng_species import network_species_names
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

pytestmark = pytest.mark.bionetgen


def _bng2():
    path = Path(os.environ.get('BNGPATH', '')) / 'BNG2.pl'
    if not os.environ.get('BNGPATH') or not path.is_file():
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    return str(path)


def _tsv_rows(path):
    import csv
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def _network_species(model_text, workdir):
    """The species names in the network BNG2.pl generates for ``model_text``."""
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / 'net.bngl').write_text(model_text + '\ngenerate_network({overwrite=>1})\n')
    subprocess.run([_bng2(), 'net.bngl'], cwd=workdir, check=True, capture_output=True,
                   text=True)
    names, inside = [], False
    for line in (workdir / 'net.net').read_text().splitlines():
        line = line.split('#', 1)[0].strip()
        if line == 'begin species':
            inside = True
        elif line == 'end species':
            break
        elif inside and line:
            names.append(line.split()[1])
    return names


# A ligand that binds a receptor in compartment c, plus a fixed buffer. The complex
# Lig.R is made only by the binding rule, so it is not a seed species.
MODEL = """begin model
begin parameters
  kon   1.0
  koff  0.5
  L0    5
end parameters
begin compartments
  c  3  1
end compartments
begin molecule types
  Lig(s~u~p,b)
  R(l)
  Buf()
end molecule types
begin seed species
  Lig(s~u,b)@c  L0
  R(l)@c        3
  $Buf()@c      1
end seed species
begin observables
  Molecules Lig_free Lig(b)
end observables
begin reaction rules
  Lig(b,s~u) + R(l) <-> Lig(b!1,s~u).R(l!1)  kon, koff
end reaction rules
end model
"""


# MODEL with the complex added to the seed species with an amount of 0: the remedy the
# refusal of a species that only the rules make gives. The complex is written with its
# molecules in another order than BioNetGen's.
SEEDED_MODEL = MODEL.replace('  $Buf()@c      1\n',
                             '  $Buf()@c      1\n  R(l!1)@c.Lig(s~u,b!1)@c  0\n')

# A polymer: every A binds two more A's, so the network has no bound, and generating it
# never finishes (BNG2.pl stops at max_iter).
POLYMER_MODEL = """begin model
begin parameters
  k 1
end parameters
begin molecule types
  A(l,r)
end molecule types
begin seed species
  A(l,r) 10
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A(r) + A(l) -> A(r!1).A(l!1)  k
end reaction rules
end model
"""


class TestNetworkSpeciesNames:

    def test_each_name_is_the_network_files_name(self, tmp_path):
        patterns = ['Lig(s~u,b)@c',              # components out of order, suffix compartment
                    '@c::R(l)',                   # already as BioNetGen writes it
                    'Buf()@c',                    # a fixed species, typed without its $
                    'R(l!1)@c.Lig(s~u,b!1)@c']    # a seed complex; molecules out of order
        model = SEEDED_MODEL + 'begin actions\n  generate_network({overwrite=>1})\nend actions\n'
        names = network_species_names(model, patterns, _bng2(), 'm.bngl')
        assert names == {'Lig(s~u,b)@c': '@c::Lig(b,s~u)',
                         '@c::R(l)': '@c::R(l)',
                         'Buf()@c': '@c::$Buf()',
                         'R(l!1)@c.Lig(s~u,b!1)@c': '@c::Lig(b!1,s~u).R(l!1)'}
        network = _network_species(SEEDED_MODEL, tmp_path / 'oracle')
        assert set(names.values()) <= set(network), network

    def test_a_species_only_the_rules_make_is_refused(self, tmp_path):
        # The oracle: the complex is a species of the network a fit generates, so the name is
        # valid there. It is refused because it is not a seed species.
        assert '@c::Lig(b!1,s~u).R(l!1)' in _network_species(MODEL, tmp_path / 'oracle')
        with pytest.raises(PybnfError) as err:
            network_species_names(MODEL, ['R(l!1)@c.Lig(s~u,b!1)@c'], _bng2(), 'm.bngl')
        message = err.value.message     # what the user sees: the message and its hint
        assert "the species 'R(l!1)@c.Lig(s~u,b!1)@c' that a condition sets is not a seed " \
               "species of the model" in message
        assert 'add it to the seed species of the model with an amount of 0' in message

    def test_the_models_own_network_definition_is_not_run(self):
        # The model's actions generate the network, and the complex is a species of it. The
        # lookup still reads only the seed species, so the complex is refused.
        model = MODEL + 'begin actions\n  generate_network({overwrite=>1})\nend actions\n'
        with pytest.raises(PybnfError, match='is not a seed species of the model'):
            network_species_names(model, ['R(l!1)@c.Lig(s~u,b!1)@c'], _bng2(), 'm.bngl')

    def test_a_network_without_bound_is_never_generated(self, monkeypatch):
        # Generating the network of POLYMER_MODEL never finishes. With a short timeout, a
        # lookup that generated it would fail with a timeout instead of this refusal.
        from pybnf.petab import _bng_species
        monkeypatch.setattr(_bng_species, '_TIMEOUT', 60)
        names = network_species_names(POLYMER_MODEL, ['A(l,r)'], _bng2(), 'p.bngl')
        assert names == {'A(l,r)': 'A(l,r)'}
        with pytest.raises(PybnfError, match='is not a seed species of the model'):
            network_species_names(POLYMER_MODEL, ['A(l,r!1).A(l!1,r)'], _bng2(), 'p.bngl')

    def test_an_incomplete_species_is_refused_with_bng2pls_reason(self):
        # A species must list every component; BNG2.pl's own setConcentration refuses this.
        with pytest.raises(PybnfError) as err:
            network_species_names(MODEL, ['Lig()@c'], _bng2(), 'm.bngl')
        assert "'Lig()@c'" in str(err.value)
        assert 'missing from molecule' in str(err.value)


# A job that pre-equilibrates, then washes the free ligand out. The wash is written two ways
# in two conditions, neither of them the way BioNetGen writes the species.
JOB = """edition = 2
job_type = de
objective = sos
model: m.bngl
condition: pre,   perturbations: koff = 0.5
condition: wash,  perturbations: "Lig(s~u,b)@c" = 0
condition: wash2, perturbations: "Lig(b,s~u)@c" = 0, "R(l!1)@c.Lig(s~u,b!1)@c" = 1
experiment: e1, preequilibrate: pre, condition: wash, data: e.exp
experiment: e2, preequilibrate: pre, condition: wash2, data: e.exp
uniform_var = kon 0.1 10
"""


def _write_job(src, job=JOB, model=SEEDED_MODEL):
    src.mkdir(parents=True, exist_ok=True)
    (src / 'm.bngl').write_text(model)
    (src / 'e.exp').write_text('# time Lig_free\n0\t5\n1\t4\n2\t3\n')
    (src / 'job.conf').write_text(job)
    return src / 'job.conf'


@pytest.fixture(scope='module')
def exported(tmp_path_factory):
    _bng2()
    src = tmp_path_factory.mktemp('species_names')
    out = src / 'petab'
    export_job(_write_job(src), out)
    return out


class TestExportNamesSpeciesAsTheNetworkDoes:

    def test_the_mapping_table_holds_network_names(self, exported, tmp_path):
        rows = [(r['petabEntityId'], r['modelEntityId'])
                for r in _tsv_rows(exported / 'mapping.tsv')]
        # Two spellings of the free ligand share one row; the complex has its own.
        assert rows == [('species_c_Lig_b_s_u', '@c::Lig(b,s~u)'),
                        ('species_c_Lig_b_1_s_u_R_l_1', '@c::Lig(b!1,s~u).R(l!1)')]
        network = _network_species((exported / 'm.bngl').read_text(), tmp_path / 'oracle')
        assert {name for _pid, name in rows} <= set(network), network

    def test_the_conditions_target_the_shared_ids(self, exported):
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(exported / 'conditions.tsv')}
        assert ('cond_wash', 'species_c_Lig_b_s_u', '0') in conds
        assert ('cond_wash2', 'species_c_Lig_b_s_u', '0') in conds
        assert ('cond_wash2', 'species_c_Lig_b_1_s_u_R_l_1', '1') in conds

    def test_libpetab_accepts_the_problem(self, exported):
        pytest.importorskip('petab.v2')
        from petab.v2 import Problem
        from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks
        problem = Problem.from_yaml(exported / 'problem.yaml')
        errors = [(type(t).__name__, issue.message) for t in default_validation_tasks
                  if (issue := t.run(problem)) is not None
                  and issue.level >= ValidationIssueSeverity.ERROR]
        assert errors == []

    def test_import_then_export_gives_the_same_mapping_table(self, exported, tmp_path):
        from pybnf.petab.import_ import import_job
        imported = import_job(exported / 'problem.yaml', tmp_path / 'imported')
        confs = sorted(Path(imported).glob('*.conf'))
        assert confs and '"@c::Lig(b,s~u)"' in confs[0].read_text()
        again = tmp_path / 'again'
        export_job(confs[0], again)
        assert (again / 'mapping.tsv').read_text() == (exported / 'mapping.tsv').read_text()


def test_export_refuses_a_species_bng2pl_cannot_read(tmp_path):
    _bng2()
    conf = _write_job(tmp_path / 'src', JOB.replace('"Lig(s~u,b)@c" = 0', '"Lig()@c" = 0'))
    with pytest.raises(PybnfError, match=r"BNG2.pl cannot read the species 'Lig\(\)@c'"):
        export_job(conf, tmp_path / 'out')
    assert not (tmp_path / 'out' / 'mapping.tsv').exists()


def test_export_refuses_a_species_only_the_rules_make(tmp_path):
    # JOB's wash2 sets the complex, which MODEL makes only by its binding rule. Nothing is
    # written, and the message gives the remedy that SEEDED_MODEL applies.
    _bng2()
    conf = _write_job(tmp_path / 'src', model=MODEL)
    with pytest.raises(PybnfError) as err:
        export_job(conf, tmp_path / 'out')
    assert "'R(l!1)@c.Lig(s~u,b!1)@c' that a condition sets is not a seed species" in err.value.message
    assert 'with an amount of 0' in err.value.message
    assert not (tmp_path / 'out' / 'mapping.tsv').exists()


@pytest.mark.makes_bng2_error
def test_export_without_bionetgen_says_how_to_point_at_it(tmp_path, monkeypatch):
    conf = _write_job(tmp_path / 'src')
    monkeypatch.delenv('BNGPATH', raising=False)
    with pytest.raises(PybnfError, match='BNGPATH'):
        export_job(conf, tmp_path / 'out')


def test_one_pattern_that_two_models_name_differently_is_refused(tmp_path):
    # The mapping table has no per-model namespace. In m.bngl the buffer is fixed, so BioNetGen
    # writes it as $Buf(); in m2.bngl it is not. One alias cannot name both species.
    _bng2()
    src = tmp_path / 'src'
    _write_job(src)
    (src / 'm2.bngl').write_text(MODEL.replace('$Buf()@c', 'Buf()@c'))
    (src / 'job.conf').write_text(
        'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\nmodel: m2.bngl\n'
        'condition: pre1, model: m.bngl, perturbations: koff = 0.5\n'
        'condition: pre2, model: m2.bngl, perturbations: koff = 0.5\n'
        'condition: buf1, model: m.bngl, perturbations: "Buf()@c" = 2\n'
        'condition: buf2, model: m2.bngl, perturbations: "Buf()@c" = 2\n'
        'experiment: e1, model: m.bngl, preequilibrate: pre1, condition: buf1, data: e.exp\n'
        'experiment: e2, model: m2.bngl, preequilibrate: pre2, condition: buf2, data: e.exp\n'
        'uniform_var = kon 0.1 10\n')
    with pytest.raises(PybnfError, match=r"BioNetGen names it '@c::\$Buf\(\)' in model "
                                         r"'m\.bngl' but '@c::Buf\(\)' in model 'm2\.bngl'"):
        export_job(src / 'job.conf', tmp_path / 'out')
