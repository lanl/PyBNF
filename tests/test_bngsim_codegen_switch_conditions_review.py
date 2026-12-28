"""Independent review of "read a .net model's compiled code off the Simulator".

The branch's own tests use models without a switch. The held engine exists for switches: it
works on a copy of the model whose switches read slots, and it is that copy's compiled code a
clone inherits. So the case the branch could have got wrong, and does not test, is a model
*with* a switch, evaluated several times from one base model with different fitted values,
under conditions that move the switch's threshold and override the rate on either side of it.
If a condition or a later evaluation ran on code (or on a crossing plan) made for another one,
the numbers here would be wrong.

The model is S -> 0 at rate ``if(time() > Tsw, kfast, k1)``, with ``Tsw = 2*T0`` and
``kfast = 3*k1`` derived. The oracle is the closed form, written out by hand:

    S(t) = S0 * exp(-k1 * min(t, Tsw) - kfast * max(t - Tsw, 0))

and its derivative in ``k1``, in which ``k1`` reaches ``kfast`` only while no condition pins it.
Every test runs on both of bngsim's engines.
"""

import shutil

import numpy as np
import pytest

import pybnf.bngsim_model as bngsim_model
from pybnf import pset
from pybnf.bngsim_model import _runtime

pytestmark = [
    pytest.mark.bngsim,
    pytest.mark.skipif(
        not (shutil.which('cc') or shutil.which('gcc') or shutil.which('clang')),
        reason='codegen needs a C compiler on PATH',
    ),
]

SWITCH_NET = '''# Created by BioNetGen 2.9.3
begin parameters
    1 S0      100  # Constant
    2 k1      0.3  # Constant
    3 T0      0.5  # Constant
    4 Tsw     2*T0  # ConstantExpression
    5 kfast   3*k1  # ConstantExpression
end parameters
begin functions
    1 rate() if((time()>Tsw),kfast,k1)
end functions
begin species
    1 S() S0
end species
begin reactions
    1 1 0 rate #R1
end reactions
begin groups
    1 Stot                 1
end groups
'''
ACTIONS = [('simulate({method=>"ode",t_start=>0,t_end=>3,n_steps=>12,suffix=>"tc",'
            'atol=>1e-12,rtol=>1e-10})')]
T = np.linspace(0.0, 3.0, 13)
CONDITIONS = {
    '': {},
    '_T': {'Tsw': 1.7},       # pins the derived threshold of the switch
    '_kf': {'kfast': 0.05},   # pins the derived rate the switch turns to
    '_S0': {'S0': 50.0},
}
# (k1, T0) of successive evaluations of one base model. No threshold falls on an output time,
# and the third repeats the first, after another's values went through the same base model.
EVALUATIONS = ((0.7, 0.45), (0.2, 0.8), (0.7, 0.45))


def _closed_form(k1, T0, Tsw=None, kfast=None, S0=100.0):
    """``(S, dS/dk1)`` on ``T``. An override is a pin: a pinned ``kfast`` no longer reads k1."""
    Tsw = 2.0 * T0 if Tsw is None else Tsw
    pinned = kfast is not None
    kfast = 3.0 * k1 if kfast is None else kfast
    before, after = np.minimum(T, Tsw), np.maximum(T - Tsw, 0.0)
    S = S0 * np.exp(-k1 * before - kfast * after)
    return S, S * (-before - (0.0 if pinned else 3.0 * after))


def _model(tmp_path):
    net = tmp_path / 'switch.net'
    net.write_text(SWITCH_NET)
    mutants = [pset.MutationSet([pset.Mutation(name, '=', value)], suffix=suffix)
               for suffix, over in CONDITIONS.items() for name, value in over.items()]
    return bngsim_model.BngsimModel('switch', list(ACTIONS), [('simulate', 'tc')], mutants,
                                    nf=str(net))


def _pset(k1, T0):
    return pset.PSet([pset.FreeParameter('k1', 'uniform_var', 0.0, 10.0, value=k1),
                      pset.FreeParameter('T0', 'uniform_var', 0.0, 10.0, value=T0)])


@pytest.fixture
def simulators(bngsim_engine, monkeypatch):
    """Every ``Simulator`` PyBNF builds, as ``(codegen it asked for, the Simulator)``, with the
    codegen environment switches cleared. Wraps the ``bngsim_engine`` fixture's wrapper."""
    for name in ('PYBNF_NO_CODEGEN', 'BNGSIM_NO_CODEGEN', 'BNGSIM_CODEGEN_JIT'):
        monkeypatch.delenv(name, raising=False)
    inner = _runtime.bngsim.Simulator
    built = []

    def spy(model, **kwargs):
        sim = inner(model, **kwargs)
        built.append((kwargs.get('codegen', 'not asked'), sim))
        return sim

    monkeypatch.setattr(_runtime.bngsim, 'Simulator', spy)
    return built


def test_conditions_that_move_a_switch_run_compiled_and_match_the_closed_form(
        tmp_path, simulators, bngsim_engine):
    model = _model(tmp_path)
    assert model._codegen_so, 'no compiled code was found for the model'
    for rep, (k1, T0) in enumerate(EVALUATIONS):
        del simulators[:]
        ds = model.copy_with_param_set(_pset(k1, T0)).execute(str(tmp_path), f'e{rep}', 60)
        # One Simulator per condition, each on the engine under test, none asked to build or
        # told to go without, and each one running compiled code.
        assert len(simulators) == len(CONDITIONS)
        for asked, sim in simulators:
            assert getattr(sim, '_SWITCHES', bngsim_engine) == bngsim_engine
            assert asked == 'not asked', f'a plain run passed codegen={asked!r}'
            assert sim.codegen_backend in ('cc', 'mir'), (
                f'evaluation {rep} ran a condition on {sim.codegen_backend!r}')
        for suffix, over in CONDITIONS.items():
            data = ds['tc' + suffix]
            expected, _ = _closed_form(k1, T0, **over)
            np.testing.assert_allclose(
                data.data[:, data.cols['Stot']], expected, rtol=1e-6, atol=0,
                err_msg=f"evaluation {rep} (k1={k1}, T0={T0}), condition {suffix or 'base'!r}")


def test_gradient_in_a_rate_on_both_sides_of_a_switch_follows_each_conditions_pins(
        tmp_path, simulators):
    """d(Stot)/dk1 under each condition, after a probe on the base engine model as a gradient
    fit makes one. Under ``_kf`` the rate past the switch is pinned, so k1 must not reach it:
    a chain rule compiled for the base condition gives -(before + 3*after)*S there."""
    if not _runtime.BNGSIM_HAS_OUTPUT_SENS:
        pytest.skip('this bngsim has no forward output sensitivities')
    if not _runtime.sensitivity_follows_derived_overrides():
        pytest.skip('this bngsim keeps an overridden chain rule; PyBNF refuses the run')
    model = _model(tmp_path)
    model.enable_output_sensitivities(params=['k1'])
    model.analytic_sens_rhs_status()
    for rep, (k1, T0) in enumerate(EVALUATIONS):
        ds = model.copy_with_param_set(_pset(k1, T0)).execute(str(tmp_path), f'g{rep}', 60)
        for suffix, over in CONDITIONS.items():
            data = ds['tc' + suffix]
            expected, d_k1 = _closed_form(k1, T0, **over)
            label = f"evaluation {rep}, condition {suffix or 'base'!r}"
            np.testing.assert_allclose(data.data[:, data.cols['Stot']], expected, rtol=1e-6,
                                       atol=0, err_msg=label)
            sens = data.output_sensitivities
            row = list(sens.selectors).index('observable:Stot')
            col = list(sens.param_names).index('k1')
            got = np.asarray(sens.d_param)[:, row, col]
            assert np.abs(got - d_k1).max() <= 1e-5 * np.abs(d_k1).max(), (
                f'{label}: d(Stot)/dk1 = {got}, closed form {d_k1}')
