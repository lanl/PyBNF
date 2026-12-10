from ._bionetgen import BIONETGEN_2_9_4, bionetgen_version
from .context import pset, raises
from os import environ
from os import mkdir
from os.path import exists
from shutil import rmtree
from pybnf.printing import PybnfError

import pytest
import re


class TestModel:
    @classmethod
    def setup_class(cls):
        """Define constants to be used in tests"""
        cls.output_root = f"test_model_class_{environ.get('PYTEST_XDIST_WORKER', 'local')}"
        rmtree(cls.output_root, ignore_errors=True)
        mkdir(cls.output_root)
        cls.file1 = 'bngl_files/Simple.bngl'
        cls.file2 = 'bngl_files/ParamsEverywhere.bngl'
        cls.file3 = 'bngl_files/Tricky.bngl'
        cls.file4 = 'bngl_files/NFmodel.bngl'
        cls.file5 = 'bngl_files/TrickyWP_p1_5.net'
        cls.file6 = 'bngl_files/Simple_nogen.bngl'
        cls.file7 = 'bngl_files/Simple_SampleTimes.bngl'

        cls.file1a = 'bngl_files/Simple_Answer.bngl'
        cls.file1b = 'bngl_files/Simple_GenOnly.bngl'
        cls.file1c = 'bngl_files/Simple_AddActions.bngl'

        cls.savefile_prefix = f'{cls.output_root}/NoseTest_Save'
        cls.savefile2_prefix = f'{cls.output_root}/NoseTest_Save2'
        cls.savefile3_prefix = f'{cls.output_root}/NoseTest_Save3'
        cls.savefile4_prefix = f'{cls.output_root}/NoseTest_Save4'
        cls.savefile5_prefix = f'{cls.output_root}/NoseTest_Save5'

        cls.params1 = [
            pset.FreeParameter('kase__FREE', 'normal_var', 0, 1, value=3.8),
            pset.FreeParameter('pase__FREE', 'normal_var', 0, 1, value=0.16),
            pset.FreeParameter('koff__FREE', 'normal_var', 0, 1, value=4.4e-3)
        ]
        cls.params2 = [
            pset.FreeParameter('kase__FREE', 'normal_var', 0, 1, value=3.8),
            pset.FreeParameter('pase__FREE', 'normal_var', 0, 1, value=0.16),
            pset.FreeParameter('wrongname__FREE', 'normal_var', 0, 1, value=4.4e-3)
        ]

    @classmethod
    def teardown_class(cls):
        rmtree(cls.output_root, ignore_errors=True)

    def test_no_gen_command(self):
        model = pset.BNGLModel(self.file6)
        assert model.generates_network
        assert model.generate_network_line == 'generate_network({overwrite=>1})'

    def test_generate_network_option_augments_default(self):
        """#473: the model-scoped ``generate_network`` conf option is injected into the
        synthesized default line when the model carries no explicit ``generate_network``
        (the edition-2 stripped-actions case). Simple_nogen has a simulate but no
        generate_network line, so the option supplies the cap the actions block would
        have carried -- without it a crosslinking model synthesizes an unbounded network."""
        model = pset.BNGLModel(self.file6, generate_network_options='max_stoich=>{EGF=>4,EGFR=>4}')
        assert model.generates_network
        assert model.generate_network_line == 'generate_network({overwrite=>1,max_stoich=>{EGF=>4,EGFR=>4}})'

    def test_generate_network_option_none_is_bare_default(self):
        """#473: with no option (None -- the default for every job that does not set the
        key), the synthesized line is byte-identical to the pre-#473 bare default."""
        model = pset.BNGLModel(self.file6, generate_network_options=None)
        assert model.generate_network_line == 'generate_network({overwrite=>1})'

    def test_generate_network_option_normalizes_leading_comma(self):
        """#473: the injected fragment is forgiving of surrounding whitespace and a stray
        leading/trailing comma, so ``, max_iter=>3 `` still yields a clean single-comma join."""
        model = pset.BNGLModel(self.file6, generate_network_options=' , max_iter=>3 ')
        assert model.generate_network_line == 'generate_network({overwrite=>1,max_iter=>3})'

    def test_generate_network_option_model_line_wins(self):
        """#473 precedence: an explicit ``generate_network`` line in the model always wins
        over the conf option (it is captured in __init__ before any default fires). Simple
        carries ``generate_network({overwrite=>1})``, so the option is ignored."""
        model = pset.BNGLModel(self.file1, generate_network_options='max_stoich=>{EGF=>4,EGFR=>4}')
        assert model.generate_network_line == 'generate_network({overwrite=>1})'

    def test_initialize(self):
        model1 = pset.BNGLModel(self.file1)
        assert model1.param_names == ('kase__FREE', 'koff__FREE', 'pase__FREE')

        model2 = pset.BNGLModel(self.file2)
        assert model2.param_names == (
            'Ag_tot_1__FREE', 'kase__FREE', 'koff__FREE', 'kon__FREE', 'pase__FREE', 't_end__FREE')

        model3 = pset.BNGLModel(self.file3)
        assert model3.param_names == ('__koff2__FREE', 'kase__FREE', 'koff__FREE', 'pase__FREE')

    def test_model_param_names_is_the_full_namespace(self):
        """ADR-0034: ``model_param_names`` is every ``begin parameters`` id (in source
        order), the new-era bind-by-id namespace -- distinct from ``param_names`` (the
        legacy ``__FREE`` tokens). Tricky declares its fit knobs through *expressions*
        (``koff koff__FREE+__koff2__FREE*T``), so the two sets share no member: the
        parameter ids are ``koff``/``kase``/``pase``..., never the ``*__FREE`` tokens."""
        model3 = pset.BNGLModel(self.file3)  # Tricky.bngl
        assert model3.model_param_names == (
            'f', 'NA', 'T', 'Vchannel', 'Nchannel', 'Vecf', 'Vcyt', 'Ag_conc1',
            'Ag_tot_1', 'R_tot', 'kon', 'koff', 'kase', 'pase', 'H_tot', 'kdegran')
        # No __FREE token is a parameter id, and every fit knob's *host* parameter is.
        assert set(model3.model_param_names).isdisjoint(model3.param_names)
        assert {'koff', 'kase', 'pase'} <= set(model3.model_param_names)

        # ParamsEverywhere: a __FREE token (t_end__FREE, an action arg) need not be a
        # parameter id, so param_names and model_param_names are genuinely independent.
        model2 = pset.BNGLModel(self.file2)
        assert 't_end__FREE' in model2.param_names
        assert 't_end' not in model2.model_param_names
        assert 'kase' in model2.model_param_names

    def test_model_param_names_matches_bngsim_param_block_parser(self):
        """The advertised namespace must equal what the in-process bngsim NF backend
        binds: both parse the same ``model_lines`` (ADR-0034 keeps them in step)."""
        from pybnf.bngsim_model.expressions import _parse_bngl_param_block
        for f in (self.file1, self.file2, self.file3):
            model = pset.BNGLModel(f)
            expected = tuple(name for name, _expr in _parse_bngl_param_block(model.model_lines))
            assert model.model_param_names == expected

    def test_no_free_marker_required_when_suppressed(self):
        """A new-era model carries no ``__FREE`` markers (ADR-0034). The legacy load
        still errors on a marker-free model (the historical contract); passing
        ``suppress_free_param_error`` -- the seam config flips under edition >= 2 --
        loads it and still exposes the full bind-by-id namespace."""
        from pybnf.pset import ModelError
        with pytest.raises(ModelError):
            pset.BNGLModel('bngl_files/e2e_ode_decay.bngl')
        model = pset.BNGLModel('bngl_files/e2e_ode_decay.bngl', suppress_free_param_error=True)
        assert model.param_names == ()                       # no __FREE tokens
        assert model.model_param_names == ('S0', 'k')        # full bind-by-id namespace

    def test_model_text_overrides_bare_param_id_in_place(self):
        """ADR-0034: for the file+subprocess backend, a new-era free parameter (a bare
        parameter id, no marker) overrides its parameters-block value *in place* with the
        fit value -- the same value the in-process set_param would apply -- instead of
        running the model at its nominal value (a silent wrong fit)."""
        model = pset.BNGLModel('bngl_files/e2e_ode_decay.bngl', suppress_free_param_error=True)
        ps = pset.PSet([pset.FreeParameter('k', 'uniform_var', 0, 10, value=0.5),
                        pset.FreeParameter('S0', 'uniform_var', 0, 200, value=42.0)])
        text = model.copy_with_param_set(ps).model_text()
        assert '\nk 0.5\n' in text and '\nS0 42.0\n' in text   # fit values applied
        assert '0.3' not in text and '100' not in text          # nominal values gone

    def test_model_text_legacy_free_injection_unchanged(self):
        """The legacy __FREE path is byte-for-byte unchanged: marker values are injected
        and the original parameter lines are carried verbatim (markers are disjoint from
        the parameter ids, so the new bind-by-id branch never fires)."""
        model = pset.BNGLModel(self.file1)  # Simple.bngl
        ps = pset.PSet([pset.FreeParameter('kase__FREE', 'uniform_var', 0, 10, value=3.8),
                        pset.FreeParameter('koff__FREE', 'uniform_var', 0, 10, value=1.1),
                        pset.FreeParameter('pase__FREE', 'uniform_var', 0, 10, value=2.2)])
        text = model.copy_with_param_set(ps).model_text()
        assert 'kase__FREE 3.8' in text                         # marker injected
        assert 'kon 1e7*T/(NA*Vecf)' in text                    # model carried verbatim

    def test_init_with_pset(self):
        ps1 = pset.PSet(self.params1)
        model1 = pset.BNGLModel(self.file1, ps1)
        assert model1.param_set['kase__FREE'] == 3.8

    @raises(ValueError)
    def test_init_with_pset_error(self):
        ps1 = pset.PSet(self.params2)
        model1 = pset.BNGLModel(self.file1, ps1)
        assert model1.param_set['kase__FREE'] == 3.8

    def test_copy_with_param_set(self):
        model1 = pset.BNGLModel(self.file1)
        ps1 = pset.PSet(self.params1)
        model1b = model1.copy_with_param_set(ps1)
        assert model1b.param_set['kase__FREE'] == 3.8

        nmodel1 = pset.NetModel('TrickyWP_p1_5', [], [], [], nf=self.file5)
        ps1 = pset.PSet([pset.FreeParameter('Nchannel', 'normal_var', 0, 1, value=20)])
        nmodel1b = nmodel1.copy_with_param_set(ps1)
        nmodel1b.save(self.savefile4_prefix)

        with open(self.savefile4_prefix + '.net') as f:
            nmodel1b_lines = f.readlines()

        assert re.search(r'Nchannel\s+20\s',nmodel1b_lines[6])

    @raises(PybnfError)
    def test_set_param_set_error(self):
        model1 = pset.BNGLModel(self.file1)
        ps2 = pset.PSet(self.params2)
        model1.copy_with_param_set(ps2)

    def test_model_text(self):
        ps1 = pset.PSet(self.params1)
        model1 = pset.BNGLModel(self.file1, ps1)

        f_answer = open(self.file1a)  # File containing the correct output for model_text()
        answer = f_answer.read()
        f_answer.close()
        assert model1.model_text() == answer

    def test_bnglmodel_save(self):
        ps1 = pset.PSet(self.params1)
        model1 = pset.BNGLModel(self.file1, ps1)

        model1.save(self.savefile_prefix)

        f_myguess = open(self.savefile_prefix + '.bngl')
        myguess = f_myguess.read()
        f_myguess.close()

        f_answer = open(self.file1a)  # File containing the correct output for model_text()
        answer = f_answer.read()
        f_answer.close()

        assert myguess == answer

        model1 = pset.BNGLModel(self.file1, ps1)

        model1.save(self.savefile2_prefix, gen_only=True)
        f_myguess2 = open(self.savefile2_prefix + '.bngl')
        myguess2 = f_myguess2.read()
        f_myguess2.close()

        f_answer2 = open(self.file1b)
        answer2 = f_answer2.read()
        f_answer2.close()

        assert myguess2 == answer2

    def test_bngl_config_actions(self):
        ps1 = pset.PSet(self.params1)
        model1 = pset.BNGLModel(self.file1, ps1)
        a1 = pset.TimeCourse({'time': 50, 'step': 10, 'model': 'Simple', 'suffix': 's2'})
        model1.add_action(a1)
        a2 = pset.ParamScan({'min': 10, 'max': 60, 'step': 10, 'time': 5, 'suffix': 's3', 'model': 'Simple',
                             'param': 'kon'})
        model1.add_action(a2)
        model1.save(self.savefile5_prefix)

        f_myguess = open(self.savefile5_prefix + '.bngl')
        myguess = f_myguess.read()
        f_myguess.close()

        f_answer = open(self.file1c)
        answer = f_answer.read()
        f_answer.close()

        assert myguess == answer

    def test_config_action_sets_stochastic_flag(self):
        # #471: on the edition-2 surface a model carries no `begin actions` block, so the
        # parse-time regex never runs; the simulate/parameter_scan is synthesized from the
        # experiment line via add_action. A stochastic method must set model.stochastic so
        # the `smoothing` misuse check doesn't false-alarm. (Simple.bngl's own actions are
        # ODE, so the flag starts False.)
        for method in ('ssa', 'pla', 'nf', 'rm', 'rulemonkey'):
            model = pset.BNGLModel(self.file1, suppress_free_param_error=True)
            assert not model.stochastic
            model.add_action(pset.TimeCourse({'time': 5, 'suffix': 's', 'method': method}))
            assert model.stochastic, method

    def test_config_action_ode_leaves_stochastic_false(self):
        # Regression companion to the above: a deterministic config action must NOT flip the
        # flag, so an all-ODE edition-2 fit still gets the smoothing warning it deserves.
        model = pset.BNGLModel(self.file1, suppress_free_param_error=True)
        model.add_action(pset.TimeCourse({'time': 5, 'suffix': 's', 'method': 'ode'}))
        model.add_action(pset.ParamScan({'min': 1, 'max': 2, 'step': 1, 'time': 5,
                                         'suffix': 'sc', 'param': 'kon', 'method': 'ode'}))
        assert not model.stochastic

    def test_config_param_scan_sets_stochastic_flag(self):
        # The scan synthesis path (add_action, ParamScan branch) must set the flag too:
        # a network-free dose-response (examples/real-world/Monine-2010/tlbr) uses method: nf.
        model = pset.BNGLModel(self.file1, suppress_free_param_error=True)
        model.add_action(pset.ParamScan({'min': 1, 'max': 2, 'step': 1, 'time': 5,
                                         'suffix': 'sc', 'param': 'kon', 'method': 'nf'}))
        assert model.stochastic

    def test_action_suffixes(self):
        m0 = pset.BNGLModel(self.file1)
        assert len(m0.suffixes) == 1
        assert m0.suffixes[0] == ('simulate', 'p1_5')

        m1 = pset.BNGLModel(self.file3)
        assert len(m1.suffixes) == 2
        assert m1.suffixes[1] == ('parameter_scan', 'thing')

    def test_actions(self):
        m0 = pset.BNGLModel(self.file1)
        assert len([a for a in m0.actions if len(a) > 0 and a[0] != '#']) == 2
        for a in m0.actions:
            assert re.search('setOption', a) is None

    def test_network_check(self):
        model0 = pset.BNGLModel(self.file1)
        assert model0.generates_network
        model1 = pset.BNGLModel(self.file4)
        assert not model1.generates_network

    def test_has_observables(self):
        model = pset.BNGLModel(self.file1)
        assert model.has_observables

    def test_no_observables(self):
        """Model with empty observables block should have has_observables=False"""
        import tempfile
        import os
        bngl_content = """begin model
  begin parameters
    v1 v1__FREE
  end parameters
  begin molecule types
    A()
  end molecule types
  begin seed species
    A() 100
  end seed species
  begin observables
  end observables
  begin reaction rules
    0->A() 1
  end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc"})
end actions
"""
        fd, path = tempfile.mkstemp(suffix='.bngl')
        try:
            with os.fdopen(fd, 'w') as f:
                f.write(bngl_content)
            model = pset.BNGLModel(path)
            assert not model.has_observables
        finally:
            os.remove(path)

    def test_netfile_read(self):
        netmodel = pset.NetModel('TrickyWP_p1_5', [], [], [], nf=self.file5)
        assert len(netmodel.netfile_lines) == 48

    def test_netfile_pcopy_and_save(self):
        netmodel = pset.NetModel('TrickyWP_p1_5', [], [], [], nf=self.file5)
        params = [pset.FreeParameter('Vchannel', 'normal_var', 0, 1, value=1e-5),
                  pset.FreeParameter('H_tot', 'normal_var', 0, 1, value=3.4)]
        ps = pset.PSet(params)
        new_netmodel = netmodel.copy_with_param_set(ps)
        pl0 = new_netmodel.netfile_lines[5]
        pl1 = new_netmodel.netfile_lines[16]
        assert re.search('Vchannel.*1e-05', pl0)
        assert re.search('H_tot.*3.4', pl1)
        for i in range(len(new_netmodel.netfile_lines)):
            if i == 5 or i == 16:
                continue
            else:
                assert new_netmodel.netfile_lines[i] == netmodel.netfile_lines[i]
        new_netmodel.save(self.savefile3_prefix)
        assert exists(self.savefile3_prefix + '.net')
        assert exists(self.savefile3_prefix + '.bngl')

        with open(self.savefile3_prefix + '.bngl') as bf:
            bf_lines = bf.readlines()

        assert re.match('readFile', bf_lines[0])

    def test_base_model_abstract_methods_raise(self):
        """ROB-6: the abstract Model.copy_with_param_set / save build a
        NotImplementedError but must actually raise it -- otherwise a subclass
        that forgets to override silently returns None instead of erroring."""
        m = pset.Model()
        with pytest.raises(NotImplementedError):
            m.copy_with_param_set(None)
        with pytest.raises(NotImplementedError):
            m.save('some_prefix')


_ACTIONS_MODEL = """\
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  1 A() 100
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  1 A() -> 0 k
end reaction rules
end model
"""


def _plain_values_reason(numbers):
    """The reason ``require_no_protocol_actions`` gives for directive lines ``numbers`` whose
    arguments are not plain values."""
    return (f"A directive's arguments must be plain values -- numbers and quoted text with no "
            f"quote or backslash inside, separated by ',' or '=>' and grouped in {{...}} or "
            f"[...], with a name only as a key before '=>': BNG2.pl evaluates them as Perl "
            f"code (line {numbers}).")


def _scan(actions):
    """The scanner's reading of ``_ACTIONS_MODEL`` followed by ``actions``, and the file's own
    1-based line numbers (counted here, not by the scanner) keyed by the stripped line."""
    text = _ACTIONS_MODEL + actions
    numbers = {line.strip(): i + 1 for i, line in enumerate(text.splitlines())}
    return pset.BNGLModel('m.bngl', suppress_free_param_error=True, text=text), numbers


class TestNumberedActionLines:
    """#963 item 3: BNG2.pl removes a leading line index from an action and ignores it
    (``BNGModel.pm``: ``$entry =~ s/^\\d+\\s+//``), so the scanner does too, for every use it
    makes of an action line."""

    def test_a_numbered_block_reads_as_its_unnumbered_twin(self):
        numbered, lines = _scan(
            'begin actions\n'
            '1 generate_network({overwrite=>1,max_iter=>3})\n'
            '2 simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"tc"})\n'
            '  10   parameter_scan({parameter=>"k",par_scan_vals=>[1,2],method=>"ode",'
            't_end=>1,n_steps=>1,suffix=>"sc"})\n'
            'end actions\n')
        plain, _ = _scan(
            'begin actions\n'
            'generate_network({overwrite=>1,max_iter=>3})\n'
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"tc"})\n'
            'parameter_scan({parameter=>"k",par_scan_vals=>[1,2],method=>"ode",'
            't_end=>1,n_steps=>1,suffix=>"sc"})\n'
            'end actions\n')
        assert numbered.generate_network_line == 'generate_network({overwrite=>1,max_iter=>3})'
        for attr in ('generate_network_line', 'actions', 'suffixes', 'generates_network'):
            assert getattr(numbered, attr) == getattr(plain, attr), attr
        assert numbered.suffixes == [('simulate', 'tc'), ('parameter_scan', 'sc')]
        sim = 'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"tc"})'
        assert numbered.hand_written_actions[0] == (lines[f'2 {sim}'], sim)
        assert numbered.generate_network_lines == [
            (lines['1 generate_network({overwrite=>1,max_iter=>3})'],
             'generate_network({overwrite=>1,max_iter=>3})')]

    def test_the_bngsim_classifier_reads_numbered_simulations(self):
        # Before #963 a numbered line matched no action the classifier knows, so the model fell
        # back to BNG2.pl (auto) or was refused (bngl_backend = bngsim).
        from pybnf.bngsim_model import (BNGSIM_BACKEND_NET, BNGSIM_BACKEND_NF,
                                        classify_actions_for_bngsim)
        ode, _ = _scan('begin actions\n1 generate_network({overwrite=>1})\n'
                       '2 simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"tc"})\n'
                       'end actions\n')
        assert classify_actions_for_bngsim(ode.actions) == BNGSIM_BACKEND_NET
        nf, _ = _scan('begin actions\n'
                      '1 simulate({method=>"nf",t_end=>5,n_steps=>5,suffix=>"tc"})\n'
                      'end actions\n')
        if classify_actions_for_bngsim(['simulate({method=>"nf",t_end=>5,n_steps=>5})']) is None:
            pytest.skip('this bngsim has no network-free backend')
        assert classify_actions_for_bngsim(nf.actions) == BNGSIM_BACKEND_NF

    def test_a_numbered_setoption_stays_in_the_model_without_its_index(self):
        # The model text keeps setOption where it stood, which moves it out of the actions
        # block; outside a block BNG2.pl does not strip the index and skips the line.
        m, _ = _scan('begin actions\n3 setOption("NumberPerQuantityUnit",6.0221e23)\n'
                     'end actions\n')
        assert 'setOption("NumberPerQuantityUnit",6.0221e23)' in m.model_lines
        assert not any(line.startswith('3 ') for line in m.model_lines)
        assert m.actions == [] and m.hand_written_actions == []

    def test_a_numbered_protocol_line_is_stored_without_its_index(self):
        m, _ = _scan('begin protocol\n1 setParameter("k",2)\n2 simulate({t_end=>1})\n'
                     'end protocol\n')
        assert m.protocol == ['setParameter("k",2)', 'simulate({t_end=>1})']

    def test_a_number_inside_a_model_block_is_left_alone(self):
        # Species and rules may carry an index of their own, which BNG2.pl reads itself.
        m, _ = _scan('')
        assert '1 A() 100' in m.model_lines and '1 A() -> 0 k' in m.model_lines


class TestRequireNoProtocolActions:
    """#969: the one check the fit, the PEtab export and the PEtab import apply."""

    def test_the_network_definition_passes(self):
        m, _ = _scan('setOption("NumberPerQuantityUnit",6.0221e23)\nbegin actions\n'
                     '# a comment\n\ngenerate_network({overwrite=>1})\nend actions\n')
        m.require_no_protocol_actions()
        m.require_no_protocol_actions(where='petab')

    @pytest.mark.parametrize('where, reason, remedy', [
        ('conf', 'In an edition-2 job the model file defines the model',
         "into a 'condition:' line"),
        ('petab', 'In a PEtab problem the tables define the protocol',
         'into the PEtab condition table'),
    ])
    def test_the_message_names_the_file_and_every_line(self, where, reason, remedy):
        m, lines = _scan('begin actions\ngenerate_network({overwrite=>1})\n'
                         'setParameter("k", 2)\n'
                         'simulate({method=>"ode",\\\n  t_end=>5})  # continued\n'
                         'end actions\nwriteXML()\n')
        set_line = lines['setParameter("k", 2)']
        sim_line = lines['simulate({method=>"ode",\\']
        xml_line = lines['writeXML()']
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('models/m.bngl', where=where)
        message = str(refused.value)
        assert message.startswith(
            "Model file 'models/m.bngl' carries BNGL actions that are not network-definition "
            f'directives -- line {set_line}: setParameter("k", 2); '
            f'line {sim_line}: simulate({{method=>"ode",t_end=>5}}); '
            f'line {xml_line}: writeXML(). {reason}')
        assert remedy in message and message.endswith('(#969).')

    def test_a_long_list_is_cut_after_ten_lines(self):
        m, _ = _scan('begin actions\n' + ''.join(f'writeXML({{suffix=>"s{i}"}})\n'
                                                   for i in range(13)) + 'end actions\n')
        with pytest.raises(PybnfError, match=r's9"\}\); and 3 more\. In an edition-2'):
            m.require_no_protocol_actions()

    def test_a_note_ends_the_message(self):
        m, _ = _scan('simulate({t_end=>1})\n')
        with pytest.raises(PybnfError, match=r'\(#969\)\. Look here\.$'):
            m.require_no_protocol_actions(note='Look here.')

    def test_a_directive_line_cannot_carry_a_second_statement(self):
        # Review addition. BNG2.pl runs a setOption line outside a block by evaluating
        # "$model->" + the line as Perl, so a second statement after a semicolon runs too. Run
        # through the fit (the line loose after `end model`, the model's rate made to depend on
        # a fixed kb), this one changed the objective on both BNG2.pl and bngsim. The plain
        # form, "; setParameter(...)", is an error under BNG2.pl, so only this spelling slips
        # through.
        m, _ = _scan('setOption("NumberPerQuantityUnit",1); $model->setParameter("k",5)\n')
        with pytest.raises(PybnfError, match='setParameter'):
            m.require_no_protocol_actions()

    @pytest.mark.parametrize('line', [
        # BNG2.pl evaluates a directive's arguments as Perl, so code there runs (#969 review).
        'generate_network({overwrite=>1, ($model->simulate_protocol({})) x 0})',
        'generate_network({overwrite=>1, ($model->setParameter("v"."3", 3)) x 0})',
        'setOption("NumberPerQuantityUnit", ($model->setParameter("k",5)) || 1)',
        'setOption("SpeciesLabel","@{[ $model->setParameter(1,5) ]}")',   # interpolated
        'generate_network({overwrite=>1, x=>system "ls"})',               # a bare-word call
        'setOption("NumberPerQuantityUnit",6.0221e23*1e-6)',              # an expression
    ])
    def test_a_directive_whose_arguments_are_not_plain_values_is_refused(self, line):
        m, lines = _scan(f'begin actions\n{line}\nend actions\n')
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        assert _plain_values_reason(lines[line]) in str(refused.value)

    @pytest.mark.parametrize('line', [
        'generate_network({overwrite=>1,check_iso=>1,max_iter=>25,'
        'max_stoich=>{Protein=>"unlimited",Ligand=>"unlimited"}});',      # MWC.bngl, quoted
        'generate_network({overwrite=>1, max_stoich=>{EGF=>4,EGFR=>4}, TextReaction=>1})',
        'generate_network({prefix=>"a_b", max_agg=>8, max_iter=>3})',
        'setOption("SpeciesLabel","HNauty")',
        "setOption('NumberPerQuantityUnit',6.0221e23)",
        'version("2.9.3")',
        'substanceUnits("Number")',
        'generate_network()',
    ])
    def test_a_directive_with_plain_arguments_is_accepted(self, line):
        m, _ = _scan(f'begin actions\n{line}\nend actions\n')
        m.require_no_protocol_actions('m.bngl')

    @pytest.mark.parametrize('line', [
        # Review addition: arguments the token check accepted, which Perl does not read as the
        # values they look like.
        'generate_network({overwrite=>1,max_stoich=>{A=>unlimited}})',  # a bareword: strict
        'setOption("SpeciesLabel",HNauty)',                              # aborts, or a call
        'generate_network({overwrite=>1,max_agg=>4 -2})',               # Perl subtracts: 2
        'generate_network({overwrite=>1,max_agg=>010})',                # octal: 8
        'setOption("SpeciesLabel","H\'Nauty")',     # BNG2.pl's " -> ' swap ends the string
        'setOption("X","a\\"b")',                    # an escape reads differently per place
        "setOption('X','a\"b')",
        'generate_network({overwrite=>})',
        'generate_network({overwrite=>1,,max_agg=>2})',
        'generate_network({overwrite=>1}{max_agg=>2})',
    ])
    def test_arguments_perl_reads_differently_are_refused(self, line):
        m, lines = _scan(f'begin actions\n{line}\nend actions\n')
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        assert _plain_values_reason(lines[line]) in str(refused.value)

    @pytest.mark.parametrize('line', [
        # Review addition: shapes from the 4,604 directive lines of the maintainer's model trees,
        # and number forms Perl reads as written.
        'generate_network({overwrite=>1,check_iso=>1,max_iter=>150,max_stoich=>{PrP=>120}})',
        'generate_network({overwrite=>1, max_stoich=>{"A"=>1}, max_agg=>8,})',
        'generate_network({overwrite=>1,max_iter=>-1})',
        'setOption("NumberPerQuantityUnit",6.0221e23)',
        "setOption('NumberPerQuantityUnit',.5e3)",
        'setOption("NumberPerQuantityUnit",1.e5)',
        'generate_network({overwrite=>1,q=>1})',      # Perl's => quotes any name on its left
    ])
    def test_real_argument_shapes_are_accepted(self, line):
        m, _ = _scan(f'begin actions\n{line}\nend actions\n')
        m.require_no_protocol_actions('m.bngl')

    @pytest.mark.parametrize('actions, first', [
        # Review addition: BNG2.pl appends a continued line as it stands, and ends the
        # statement at a blank or comment line, where the scanner strips each line and
        # continues past both. Each of these is one plain call to the scanner, not to BNG2.pl.
        ('begin actions\ngenerate_network({overwrite=>1,max_\\\n    agg=>2})\nend actions\n',
         'generate_network({overwrite=>1,max_\\'),                    # Perl: max_    agg
        ('setOption("SpeciesLabel",\\\n# the canonical labels\n"HNauty")\n',
         'setOption("SpeciesLabel",\\'),                              # skipped as unidentified
        ('setOption("SpeciesLabel",\\\n\n"HNauty")\n', 'setOption("SpeciesLabel",\\'),
    ])
    def test_a_directive_bng2_joins_differently_is_refused(self, actions, first):
        m, lines = _scan(actions)
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        assert (f"BNG2.pl joins a line continued with '\\' to the next line as it stands, "
                f"indentation included, and ends the directive at a blank or comment line, so "
                f"it does not read this directive as the call shown: continue a directive only "
                f"between its arguments, with no blank or comment line inside it (line "
                f"{lines[first]}).") in str(refused.value)
        assert "must be plain values" not in str(refused.value)

    @pytest.mark.parametrize('actions', [
        # The shape of the seven continued directives in the maintainer's model trees, and a
        # name split with nothing in front of its second half, which BNG2.pl joins the same.
        'begin actions\n  generate_network({overwrite=>1,\\\n    max_stoich=>{PrP=>120}})  \n'
        'end actions\n',
        'begin actions\ngenerate_network({overwrite=>1,max_\\\nagg=>2})\nend actions\n',
        'setOption("SpeciesLabel", \\\n   "HNauty")  # continued\n',
    ])
    def test_a_directive_continued_between_arguments_is_accepted(self, actions):
        m, _ = _scan(actions)
        m.require_no_protocol_actions('m.bngl')

    @pytest.mark.parametrize('actions, first', [
        # Second review: the two readings can each be one plain call and still differ, when a
        # continued line's indentation lands inside a quoted string. The fit writes the
        # scanner's stripped lines (the first reading); the export keeps the lines as written,
        # and BNG2.pl reads them with the indentation (the second).
        ('setOption("MoleculesObs\\\n    ervables","CountUnique")\n',
         'setOption("MoleculesObs\\'),                    # "MoleculesObs    ervables"
        ('begin actions\nsetOption("SpeciesLabel","HNa\\\n\tuty")\nend actions\n',
         'setOption("SpeciesLabel","HNa\\'),              # "HNa\tuty"
        ('begin actions\ngenerate_network({overwrite=>1,max_stoich=>{"A\\\n  "=>2}})\n'
         'end actions\n', 'generate_network({overwrite=>1,max_stoich=>{"A\\'),   # "A  "
    ])
    def test_a_directive_bng2_reads_as_a_different_plain_call_is_refused(self, actions, first):
        m, lines = _scan(actions)
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        assert ("it does not read this directive as the call shown: continue a directive only "
                f"between its arguments, with no blank or comment line inside it (line "
                f"{lines[first]}).") in str(refused.value)

    @pytest.mark.parametrize('actions', [
        # The same splits with nothing in front of the second half, and a split between the
        # directive's name and its parenthesis: BNG2.pl reads each as the scanner does.
        'setOption("MoleculesObs\\\nervables","CountUnique")\n',
        'begin actions\nsetOption("SpeciesLabel","HNa\\\nuty")\nend actions\n',
        'setOption\\\n   ("SpeciesLabel","HNauty")\n',
    ])
    def test_a_directive_bng2_reads_as_the_same_call_is_accepted(self, actions):
        m, _ = _scan(actions)
        m.require_no_protocol_actions('m.bngl')

    @pytest.mark.parametrize('tail, first', [
        # Second review: the scan never reads a statement still continued when the file ends,
        # so the rule could not see it, while BNG2.pl removes the '\' and runs it. A protocol
        # action passed the rule this way, and the export kept it.
        ('setParameter("k",5)\\\n', 'setParameter("k",5)\\'),
        ('setOption("SpeciesLabel",\\\n"HNauty")\\  \n\n# the end\n', 'setOption("SpeciesLabel",\\'),
        ('begin actions\ngenerate_network({overwrite=>1})\nend actions\n'
         'simulate({method=>"ode",t_end=>1,n_steps=>1})\\', 'simulate({method=>"ode",t_end=>1,n_steps=>1})\\'),
    ])
    def test_a_statement_continued_into_the_end_of_the_file_is_refused(self, tail, first):
        m, lines = _scan(tail)
        number = lines[first]
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        message = str(refused.value)
        code = first.removesuffix('\\').removesuffix(',\\')
        assert f'-- line {number}: {code}' in message, message
        assert ("The file ends while a line continued with '\\' is still continued: BNG2.pl "
                "removes the '\\' and runs the statement, but PyBNF does not read it, so this "
                f"check cannot see it and the fit would not run it. Delete the '\\' (line "
                f"{number}).") in message, message

    @pytest.mark.bionetgen
    def test_bng2_runs_a_statement_continued_into_the_end_of_the_file(self, tmp_path):
        # The oracle for the refusal above: BNG2.pl sets k to 5, which the XML it writes after
        # reading the file shows. The scan reads no action at all.
        import shutil
        import subprocess
        (tmp_path / 'eof.bngl').write_text(_ACTIONS_MODEL + 'setParameter("k",5)\\\n')
        run = subprocess.run([shutil.which('BNG2.pl'), '--xml', 'eof.bngl'], cwd=tmp_path,
                             capture_output=True, text=True)
        assert run.returncode == 0, run.stdout
        assert 'id="k" type="Constant" value="5"' in (tmp_path / 'eof.xml').read_text()
        m, _ = _scan('setParameter("k",5)\\\n')
        assert m.hand_written_actions == [] and m.actions == []

    @pytest.mark.bionetgen
    def test_bng2_reads_a_bare_value_or_a_quote_inside_a_string_as_code(self, tmp_path):
        # Review addition, the oracle for refusing these two shapes: BNG2.pl 2.9.3 does not
        # read either as the data it looks like. A bare value aborts under `use strict` (so a
        # bare value it does accept is a call), and the " -> ' swap of an action-block line
        # makes Perl parse a string's text. The quoted value is the one it reads. BioNetGen
        # 2.9.4 reads a bare word as the string it spells and refuses the quote. The refusal
        # stays, since 2.9.3 reads the bare value otherwise.
        import shutil
        import subprocess
        bng2 = shutil.which('BNG2.pl')
        runs = {}
        for name, line in [
                ('bare', 'generate_network({overwrite=>1,max_stoich=>{A=>unlimited}})'),
                ('quote', 'setOption("SpeciesLabel","H\'Nauty")\ngenerate_network({overwrite=>1})'),
                ('quoted', 'generate_network({overwrite=>1,max_stoich=>{A=>"unlimited"}})')]:
            (tmp_path / f'{name}.bngl').write_text(
                _ACTIONS_MODEL + f'begin actions\n{line}\nend actions\n')
            runs[name] = subprocess.run([bng2, f'{name}.bngl'], cwd=tmp_path,
                                        capture_output=True, text=True)
        assert runs['quoted'].returncode == 0 and (tmp_path / 'quoted.net').exists()
        assert runs['quote'].returncode != 0
        if bionetgen_version(bng2) >= BIONETGEN_2_9_4:
            assert runs['bare'].returncode == 0, runs['bare'].stdout
            assert ((tmp_path / 'bare.net').read_text().split('begin species')[1]
                    == (tmp_path / 'quoted.net').read_text().split('begin species')[1])
            assert 'Unterminated quoted string' in runs['quote'].stdout + runs['quote'].stderr
        else:
            assert runs['bare'].returncode != 0
            assert 'Bareword "unlimited" not allowed' in runs['bare'].stdout + runs['bare'].stderr
            assert "Nauty'" in runs['quote'].stdout + runs['quote'].stderr

    @pytest.mark.parametrize('line', [
        'generate_network({overwrite=>1}); $model->setParameter("k",5)',
        '1 generate_network({overwrite=>1}) setParameter("k",5)',
        'setOption("NumberPerQuantityUnit",1) $model->setParameter("k",5)',
        'substanceUnits("Number"); $model->setParameter("k",5)',
        'version("2.9.3");;',
        'setOption("NumberPerQuantityUnit",1',          # unclosed: never a single call
    ])
    def test_any_directive_holding_more_than_its_call_is_refused_by_line(self, line):
        m, lines = _scan(f'begin actions\n{line}\nend actions\n')
        code = ' '.join(line.split()).removeprefix('1 ')
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        message = str(refused.value)
        assert f'-- line {lines[line]}: {code}. In an edition-2' in message
        assert (f'A directive must be the only statement on its line, with nothing after its '
                f'call but a comment: BNG2.pl runs the rest of the line as code (line '
                f'{lines[line]}).') in message

    @pytest.mark.parametrize('line', [
        'generate_network({overwrite=>1,max_stoich=>{A=>2}});',
        'setOption("SpeciesLabel","HNauty")  # a comment after the call',
        '2\tsetOption("NumberPerQuantityUnit", 6.0221e23 )',
        'substanceUnits("Number")',
        "version('2.9.3')",
        'setOption("x",")(;")',                        # parentheses inside a quoted string
        'generate_network({overwrite=>1,\\\n  max_iter=>3})  # continued',
    ])
    def test_a_single_directive_call_passes(self, line):
        m, _ = _scan(f'begin actions\n{line}\nend actions\n')
        m.require_no_protocol_actions()

    def test_a_directive_name_inside_a_model_block_is_not_a_directive(self):
        # The scan keeps a setOption-family *prefix* anywhere, so a parameter called
        # ``version_x`` passes through that branch; only a line where an action can stand is
        # held to the one-call rule.
        text = _ACTIONS_MODEL.replace('  k 0.5\n', '  k 0.5\n  version_x 3\n')
        m = pset.BNGLModel('m.bngl', suppress_free_param_error=True, text=text)
        assert 'version_x 3' in m.model_lines and 'version_x' in m.model_param_names
        m.require_no_protocol_actions()

    def test_setmodelname_is_refused_with_its_reason(self):
        m, lines = _scan('setModelName("renamed")\nbegin actions\n'
                         'generate_network({overwrite=>1})\nend actions\n')
        number = lines['setModelName("renamed")']
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl', where='petab')
        message = str(refused.value)
        assert f'-- line {number}: setModelName("renamed"). In a PEtab problem' in message
        assert (f"setModelName is refused too (line {number}): PyBNF names the model's output "
                'files itself, and a renamed model writes them where PyBNF does not look. '
                'Delete it.') in message

    @pytest.mark.parametrize('line, code', [
        ('setOption("NumberPerQuantityUnit",1) ;', 'setOption("NumberPerQuantityUnit",1) ;'),
        ('generate_network({overwrite=>1})\t;', 'generate_network({overwrite=>1}) ;'),
        ('2 version("2.9.3")  ;  # numbered, with a comment', 'version("2.9.3") ;'),
    ])
    def test_a_semicolon_set_apart_from_its_call_is_refused_by_line(self, line, code):
        # Review of the #969 follow-up. BNG2.pl reads a line as a call only when it matches
        # `^\s*(\w+)\s*\((.*)\);?\s*$`: a `;` separated from the closing parenthesis is not
        # read, so BNG2.pl skips the line outside every block (where a setOption stays) and
        # aborts on it inside one. Nothing runs after the call, so the message says that, and
        # not that the rest of the line runs as code.
        m, lines = _scan(f'begin actions\n{line}\nend actions\n')
        number = lines[line.strip()]
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        message = str(refused.value)
        assert f'-- line {number}: {code}. In an edition-2' in message
        assert (f"BNG2.pl reads a directive as a call only when a ';' after it follows its "
                f"closing parenthesis directly: it skips any other such line outside every "
                f"block, where the setOption family stays, and aborts on it inside one (line "
                f"{number}).") in message
        assert 'runs the rest of the line as code' not in message

    def test_each_kind_of_directive_line_is_given_its_own_reason(self):
        # A second statement that happens to end in ") ;" is still a second statement.
        m, lines = _scan('setOption("NumberPerQuantityUnit",1) ;\n'
                         'setOption("x",1); $model->setParameter("k",5) ;\n'
                         'substanceUnits("Number");\n')
        spaced = lines['setOption("NumberPerQuantityUnit",1) ;']
        compound = lines['setOption("x",1); $model->setParameter("k",5) ;']
        plain = lines['substanceUnits("Number");']
        with pytest.raises(PybnfError) as refused:
            m.require_no_protocol_actions('m.bngl')
        message = str(refused.value)
        assert f'runs the rest of the line as code (line {compound}).' in message
        assert f'aborts on it inside one (line {spaced}).' in message
        assert f'line {plain}:' not in message
