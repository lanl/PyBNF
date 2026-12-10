"""Independent-review tests for the RoadRunner initial-value change (#829, #837, #924; ADR-0154).

Written by the reviewer, not the author. Every expected value is a closed form given in the
comment above the test; none comes from PyBNF or from RoadRunner. Every model sits in a
compartment of size 2 with the compartment factor in each kinetic law, so a concentration obeys
the textbook ODE.

Tolerance: ``rtol=1e-4``. CVODE at RoadRunner's default tolerances differs from these closed
forms by about 1e-5 relative; the defects these tests catch are off by tens of percent or more.
"""
import os

import numpy as np
import pytest

from .context import pset

pytestmark = pytest.mark.roadrunner

RTOL = 1e-4
ATOL = 1e-9
T = np.arange(7.0)   # time 6, step 1

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')


def _product(*ids):
    return '<apply><times/>' + ''.join(f'<ci>{i}</ci>' for i in ids) + '</apply>'


def _species(sid, conc):
    return (f'<species id="{sid}" compartment="c" initialConcentration="{conc}" '
            'hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>')


def _reaction(rid, reactants, products, law):
    def refs(tag, ids):
        if not ids:
            return ''
        return f'<{tag}>' + ''.join(
            f'<speciesReference species="{i}" stoichiometry="1" constant="true"/>'
            for i in ids) + f'</{tag}>'
    return (f'<reaction id="{rid}" reversible="false" fast="false">'
            + refs('listOfReactants', reactants) + refs('listOfProducts', products)
            + f'<kineticLaw><math {_MATH}>{law}</math></kineticLaw></reaction>')


def _sbml(species, parameters, reactions, extra='', size=2):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            '<model id="m"><listOfCompartments>'
            f'<compartment id="c" size="{size}" constant="true"/></listOfCompartments>'
            f'<listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>{extra}'
            f'<listOfReactions>{"".join(reactions)}</listOfReactions></model></sbml>')


def _initial_assignment(symbol, law):
    return (f'<listOfInitialAssignments><initialAssignment symbol="{symbol}"><math {_MATH}>'
            f'{law}</math></initialAssignment></listOfInitialAssignments>')


def _event_after(time, variable, value):
    return ('<listOfEvents><event id="ev" useValuesFromTriggerTime="true">'
            f'<trigger initialValue="false" persistent="true"><math {_MATH}>'
            f'<apply><gt/>{_TIME}<cn>{time}</cn></apply></math></trigger>'
            f'<listOfEventAssignments><eventAssignment variable="{variable}"><math {_MATH}>'
            f'<cn>{value}</cn></math></eventAssignment></listOfEventAssignments></event>'
            '</listOfEvents>')


# X' = -P*X with P = 3*k by initialAssignment, X(0) = 10; Z' = -kz*Z, independent of X, k and P.
# File values: k = 1, kz = 0.2, Z(0) = 5.
DERIVED_AND_INDEPENDENT = _sbml(
    [_species('X', 10), _species('Z', 5)],
    [('k', 1, 'true'), ('kz', 0.2, 'true'), ('P', 0, 'true')],
    [_reaction('rx', ['X'], [], _product('c', 'P', 'X')),
     _reaction('rz', ['Z'], [], _product('c', 'kz', 'Z'))],
    _initial_assignment('P', '<apply><times/><cn>3</cn><ci>k</ci></apply>'))

# X' = -kdeg*X, X(0) = 10; an event sets kdeg = 1 when time > 5. File value: kdeg = 0.1.
EVENT = _sbml(
    [_species('X', 10)], [('kdeg', 0.1, 'false')],
    [_reaction('deg', ['X'], [], _product('c', 'kdeg', 'X'))],
    _event_after(5, 'kdeg', 1))

# A <-> B with forward kf*A and reverse kr*B, so A + B is conserved. File: A(0) = 2, B(0) = 0,
# kf = kr = 1. The event never fires (time > 1e9); it is there because RoadRunner refuses
# steadyState() for any model that has an event, which sends PyBNF to its integrate-to-`time`
# fallback.
REVERSIBLE_WITH_EVENT = _sbml(
    [_species('A', 2), _species('B', 0)],
    [('kf', 1, 'true'), ('kr', 1, 'true'), ('z', 0, 'false')],
    [_reaction('fwd', ['A'], ['B'], _product('c', 'kf', 'A')),
     _reaction('rev', ['B'], ['A'], _product('c', 'kr', 'B'))],
    _event_after(1e9, 'z', 1))


@pytest.fixture(autouse=True)
def _cold_cache():
    # A fresh worker process: no cached runner and no record about one.
    def clear():
        pset._RUNNER_CACHE.clear()
        getattr(pset, '_RUNNER_PINS', {}).clear()
    clear()
    yield
    clear()


@pytest.fixture
def write_model(tmp_path):
    def write(name, text):
        path = tmp_path / f'{name}.xml'
        path.write_text(text)
        return str(path)
    return write


def _model(path, values, actions, mutants=(), cls=pset.SbmlModelNoTimeout):
    params = pset.PSet([pset.FreeParameter(name, 'uniform_var', 0.0, 1e9, value)
                        for name, value in values.items()])
    model = cls(os.path.basename(path), path, pset=params, actions=actions)
    for mutant in mutants:
        model.add_mutant(mutant)
    return model


def _time_course(suffix, **keys):
    return pset.TimeCourse({'time': '6', 'step': '1', 'suffix': suffix, **keys})


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=RTOL, atol=ATOL)


def test_reviewer_837_a_condition_or_scan_on_an_initial_assignment_target_keeps_the_fitted_values(
        write_model, tmp_path):
    # Fitted: kz = 0.7 and Z(0) = 3. The condition sets P = 0.2 and the scan sweeps P; P is
    # what the initialAssignment P = 3k defines. Neither touches Z, so in every run
    #     Z(t) = 3 exp(-0.7 t)      and      X(t) = 10 exp(-P t)        (closed forms).
    # With the change under review on RoadRunner 2.9.2, 2.10.0 and 2.12.0, the write of P
    # goes through the runner itself, which rebuilds the model and discards the fitted values
    # written before it, so Z ran at the file's kz = 0.2 and Z(0) = 5 in the conditioned run
    # and at every scan point. lanl main eedf5b01 passes this test.
    path = write_model('derived', DERIVED_AND_INDEPENDENT)
    pin = pset.MutationSet((pset.Mutation('P', '=', 0.2),), suffix='_pin')
    scan = pset.ParamScan({'param': 'P', 'min': '0.1', 'max': '0.3', 'step': '0.1',
                           'time': '2', 'suffix': 'scan'})
    result = _model(path, {'kz': 0.7, 'Z': 3.0}, (_time_course('tc'), scan), (pin,)).execute(
        str(tmp_path), 'x', 100)
    _close(result['tc']['Z'], 3 * np.exp(-0.7 * T))
    _close(result['tc_pin']['X'], 10 * np.exp(-0.2 * T))
    _close(result['tc_pin']['Z'], 3 * np.exp(-0.7 * T))
    _close(result['scan']['X'], 10 * np.exp(-2 * np.array([0.1, 0.2, 0.3])))
    _close(result['scan']['Z'], np.full(3, 3 * np.exp(-0.7 * 2)))


@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel])
def test_reviewer_837_fitting_an_initial_assignment_target_keeps_the_other_fitted_values(
        write_model, tmp_path, cls):
    # Fitted, in this order: Z(0) = 3, kz = 0.7 and P = 0.25, where P is what the
    # initialAssignment defines. Closed forms: X(t) = 10 exp(-0.25 t), Z(t) = 3 exp(-0.7 t).
    # With the change under review the first evaluation on a new runner (every evaluation for
    # SbmlModel, which runs each one in a new process) wrote P through the runner after Z and
    # kz, which discarded them. lanl main eedf5b01 passes this test.
    path = write_model('derived', DERIVED_AND_INDEPENDENT)
    result = _model(path, {'Z': 3.0, 'kz': 0.7, 'P': 0.25}, (_time_course('tc'),),
                    cls=cls).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['X'], 10 * np.exp(-0.25 * T))
    _close(result['tc']['Z'], 3 * np.exp(-0.7 * T))


def test_reviewer_837_the_steady_state_fallback_integrates_the_fitted_model(write_model, tmp_path):
    # Fitted: kf = 3, kr = 1. A + B = 2 is conserved, so the equilibrium is
    #     B(inf) = 2 * kf / (kf + kr) = 1.5                               (closed form),
    # and by t = 200 the integration is there to 1e-12 (relaxation rate kf + kr = 4).
    # RoadRunner refuses steadyState() for a model with an event, so PyBNF integrates to
    # `time`. On RoadRunner 2.12.0 the failed steadyState() call had already switched on
    # conserved-moiety analysis, which rebuilds the model and discards the written initial
    # values; the fallback's resetAll() then started from the file's kf = 1, giving B = 1.0.
    # lanl main eedf5b01 passes this test (its reset() left the parameters alone).
    path = write_model('reversible', REVERSIBLE_WITH_EVENT)
    steady = pset.TimeCourse({'time': '200', 'step': '1', 'steady_state': '1', 'suffix': 'ss'})
    result = _model(path, {'kf': 3.0, 'kr': 1.0}, (steady,)).execute(str(tmp_path), 'x', 100)
    _close(result['ss']['B'][-1], 1.5)


def test_reviewer_837_every_kind_of_time_course_after_an_event_starts_from_the_fitted_values(
        write_model, tmp_path):
    # Fitted: kdeg = 0.2 and X(0) = 6. The first time course runs to t = 6, past the event
    # that sets kdeg = 1 at t = 5. Every later action must start again from kdeg = 0.2, and
    # none of them reaches t = 5, so for each
    #     X(t) = 6 exp(-0.2 (t - t_start))                               (closed form).
    # The author's tests cover a uniform grid and a scan after the event; these are the
    # other kinds: explicit output points, the t = 0-only observation, a later t_start, and
    # a second evaluation on the cached runner with other values.
    # lanl main eedf5b01 fails this test: it restores kdeg with reset(), which leaves an
    # event-changed parameter at 1, so the explicit-point run gives X(1) = 6 exp(-1).
    path = write_model('event', EVENT)
    actions = (
        _time_course('first'),
        pset.TimeCourse({'time': '4', 'suffix': 'points'}, explicit_points=[1.0, 2.5, 4.0]),
        pset.TimeCourse({'time': '6', 'suffix': 'start'}, explicit_points=[0.0]),
        pset.TimeCourse({'time': '4', 'step': '1', 't_start': '2', 'suffix': 'late'}),
    )
    for kdeg, x0 in ((0.2, 6.0), (0.05, 9.0)):
        result = _model(path, {'kdeg': kdeg, 'X': x0}, actions).execute(str(tmp_path), 'x', 100)
        _close(result['first']['X'][:6], x0 * np.exp(-kdeg * T[:6]))
        _close(result['points']['X'], x0 * np.exp(-kdeg * np.array([0.0, 1.0, 2.5, 4.0])))
        _close(result['start']['X'], [x0])
        _close(result['late']['X'], x0 * np.exp(-kdeg * np.array([0.0, 1.0, 2.0])))
