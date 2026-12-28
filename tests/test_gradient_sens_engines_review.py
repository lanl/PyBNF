"""Independent review of the tests that run the sensitivity checks on both of bngsim's ODE engines.

The branch's own tests show that the *refusal* follows the engine: an initial value of the step
model ``k*S*floor(Km)`` is refused on today's engine and fitted on the held one. They do not show
it for the *warning*. A PyBNF that decided from the rate law's text that a step is declined, in a
fit of parameters only, passed every test, though it warned about a difference quotient that the
held engine never uses. These ask bngsim directly, through no PyBNF code, and hold the setup
report to its answer.
"""

import pytest

from pybnf import _bngsim_caps

from .test_gradient_sens_fallback import _ANALYTIC_LAW, _DECLINED_LAW, _SBML
from .test_gradient_sens_refusal import _K, _STEP_LAW, _fit_config, _needs_sens


def _bngsim_declines(law, engine):
    """bngsim's own verdict on the ``k`` column of ``law``, on the engine that is the default."""
    bngsim = _bngsim_caps.bngsim
    sim = bngsim.Simulator(bngsim.Model.from_sbml_string(_SBML % law), method='ode',
                           sensitivity_params=['k'])
    assert type(sim)._SWITCHES == engine, 'the fixture did not make this engine the default'
    assert sim.has_analytic_sens_rhs in (True, False)
    return not sim.has_analytic_sens_rhs


@pytest.mark.bngsim_sbml
@_needs_sens
@pytest.mark.parametrize('law', [_ANALYTIC_LAW, _DECLINED_LAW, _STEP_LAW],
                         ids=['analytic', 'declined', 'step'])
def test_the_setup_warning_is_the_engines_own_verdict(tmp_path, capsys, bngsim_engine, law):
    """A fit on parameters only is warned about the difference quotient exactly when the engine
    it will run on declines the model, and is told nothing when that engine differentiates it."""
    from . import recovery_harness as H

    declined = _bngsim_declines(law, bngsim_engine)
    # What these three laws are in the file for. If bngsim moves one of them, the tests that
    # take it for a declined (or a differentiable) law no longer test what they say.
    assert declined == {_ANALYTIC_LAW: False, _DECLINED_LAW: True,
                        _STEP_LAW: bngsim_engine == 'live'}[law]

    alg = H.build(_fit_config(tmp_path, law, _K), 'trf')
    capsys.readouterr()
    alg._setup_gradient_path()
    assert ('difference quotient' in capsys.readouterr().out) == declined


@pytest.mark.bngsim_sbml
@_needs_sens
@pytest.mark.parametrize('law', [_DECLINED_LAW, _STEP_LAW], ids=['declined', 'step'])
def test_sensitivity_fallback_error_stops_the_fit_only_on_the_engine_that_falls_back(
        tmp_path, bngsim_engine, law):
    """``sensitivity_fallback = error`` is a user asking not to run on the difference quotient.
    The step model runs on it on today's engine only, so only there is the fit stopped."""
    from pybnf.printing import PybnfError

    from . import recovery_harness as H

    alg = H.build(_fit_config(tmp_path, law, _K, sensitivity_fallback='error'), 'trf')
    if _bngsim_declines(law, bngsim_engine):
        with pytest.raises(PybnfError, match='sensitivity_fallback'):
            alg._setup_gradient_path()
    else:
        alg._setup_gradient_path()
