"""Second independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154).

Written by the round-2 reviewer, not the author. Every expected value is a closed form given
in the comment above the model or the test; none comes from PyBNF or from RoadRunner.

Tolerance: ``rtol=1e-4`` for ODE runs (CVODE at RoadRunner's default tolerances differs from
these closed forms by about 1e-5 relative; the defects these tests catch are off by tens of
percent or more). The one stochastic test states its own tolerance.
"""
import os

import numpy as np
import pytest

from .context import pset

pytestmark = pytest.mark.roadrunner
roadrunner = pytest.importorskip('roadrunner')
_RR_VERSION = tuple(int(part) for part in roadrunner.__version__.split('.')[:2])

RTOL = 1e-4
ATOL = 1e-9
T = np.arange(7.0)   # time 6, step 1

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')


def _product(*factors):
    return '<apply><times/>' + ''.join(
        f if f.startswith('<') else f'<ci>{f}</ci>' for f in factors) + '</apply>'


def _species(sid, conc=None, amount=None, boundary=False, substance_only=False):
    initial = (f'initialConcentration="{conc}"' if amount is None
               else f'initialAmount="{amount}"')
    return (f'<species id="{sid}" compartment="c" {initial} '
            f'hasOnlySubstanceUnits="{str(substance_only).lower()}" '
            f'boundaryCondition="{str(boundary).lower()}" constant="false"/>')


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


def _sbml(species, parameters, reactions, extra='', compartment='size="2" constant="true"'):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            '<model id="m"><listOfCompartments>'
            f'<compartment id="c" {compartment}/></listOfCompartments>'
            f'<listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>{extra}'
            f'<listOfReactions>{"".join(reactions)}</listOfReactions></model></sbml>')


def _initial_assignments(*pairs):
    return '<listOfInitialAssignments>' + ''.join(
        f'<initialAssignment symbol="{symbol}"><math {_MATH}>{law}</math></initialAssignment>'
        for symbol, law in pairs) + '</listOfInitialAssignments>'


def _assignment_rule(variable, law):
    return (f'<listOfRules><assignmentRule variable="{variable}"><math {_MATH}>{law}</math>'
            '</assignmentRule></listOfRules>')


def _event_that_never_fires():
    # RoadRunner refuses steadyState() for any model that has an event, which sends PyBNF to
    # its integrate-to-`time` fallback. The parameter z appears nowhere else.
    return ('<listOfEvents><event id="ev" useValuesFromTriggerTime="true">'
            f'<trigger initialValue="false" persistent="true"><math {_MATH}>'
            f'<apply><gt/>{_TIME}<cn>1e9</cn></apply></math></trigger>'
            f'<listOfEventAssignments><eventAssignment variable="z"><math {_MATH}>'
            '<cn>1</cn></math></eventAssignment></listOfEventAssignments></event>'
            '</listOfEvents>')


_REVERSIBLE = [_reaction('fwd', ['A'], ['B'], _product('c', 'kf', 'A')),
               _reaction('rev', ['B'], ['A'], _product('c', 'kr', 'B'))]


def _b(a0, kf, kr, t=T):
    """B(t) for A <-> B (forward kf*A, reverse kr*B), B(0) = 0, both as concentrations."""
    return a0 * kf / (kf + kr) * (1 - np.exp(-(kf + kr) * t))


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


def _steady_state(suffix, time='300'):
    return pset.TimeCourse({'time': time, 'step': '1', 'suffix': suffix, 'steady_state': '1'})


def _scan(param, low, high, step, suffix, time='6', **keys):
    return pset.ParamScan({'param': param, 'min': str(low), 'max': str(high), 'step': str(step),
                           'time': time, 'suffix': suffix, **keys})


def _mutant(suffix, *mutations):
    return pset.MutationSet(tuple(pset.Mutation(*m) for m in mutations), suffix=suffix)


def _close(actual, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(actual, float), expected, rtol=rtol, atol=ATOL)


# Compartment c sized by the initialAssignment c = V (V = 2 in the file). A <-> B with rates
# c*kf*[A] and c*kr*[B], so the concentrations obey A' = -kf*A + kr*B whatever V is.
# A(0) = 4, B(0) = 0, kf = kr = 1 in the file. AR is defined by the assignment rule AR = 2*A and
# carries an initialConcentration attribute, as SBML allows and exporters write.
#   B(t) = A0*kf/(kf+kr) * (1 - exp(-(kf+kr)*t)),  A = A0 - B,  AR = 2*A.
SIZED_WITH_RULE_SPECIES = _sbml(
    [_species('A', 4), _species('B', 0), _species('AR', 1)],
    [('V', 2, 'true'), ('kf', 1, 'true'), ('kr', 1, 'true')],
    _REVERSIBLE,
    _initial_assignments(('c', '<ci>V</ci>')) + _assignment_rule('AR', _product('<cn>2</cn>', 'A')),
    compartment='size="1" constant="true"')


@pytest.mark.parametrize('values', [{'kf': 3.0}, {'kf': 3.0, 'V': 5.0}, {'A': 8.0, 'kf': 0.5}])
def test_reviewer2_837_a_rule_defined_species_in_a_compartment_an_initial_assignment_sizes(
        write_model, tmp_path, values):
    path = write_model('sized_rule_species', SIZED_WITH_RULE_SPECIES)
    result = _model(path, values, (_time_course('t'),)).execute(str(tmp_path), 'x', 100)
    a0, kf = values.get('A', 4.0), values['kf']
    _close(result['t']['B'], _b(a0, kf, 1.0))
    _close(result['t']['A'], a0 - _b(a0, kf, 1.0))
    _close(result['t']['AR'], 2 * (a0 - _b(a0, kf, 1.0)))


# Compartment c (constant="false") sized by the assignment RULE c = V (V = 2 in the file).
# A is given by initialConcentration = 4 and made at a constant amount rate k0 = 1, so
#   [A](t) = A0 + k0*t/V.
RULE_SIZED = _sbml(
    [_species('A', 4)], [('V', 2, 'true'), ('k0', 1, 'true')],
    [_reaction('make', [], ['A'], '<ci>k0</ci>')],
    _assignment_rule('c', '<ci>V</ci>'), compartment='size="1" constant="false"')


def test_reviewer2_837_a_compartment_an_assignment_rule_sizes_keeps_the_concentration(
        write_model, tmp_path):
    path = write_model('rule_sized', RULE_SIZED)
    result = _model(path, {'V': 5.0}, (_time_course('t'),),
                    (_mutant('_v', ('V', '=', 0.5)),)).execute(str(tmp_path), 'x', 100)
    _close(result['t']['A'], 4 + T / 5.0)
    _close(result['t_v']['A'], 4 + T / 0.5)


# Compartment c sized by the initialAssignment c = V (V = 2 in the file; the compartment has no
# size attribute of its own). Species, each with the compartment factor in its law where the law
# is in concentration:
#   A  initialConcentration 4, made at a constant amount rate k0 = 1:   [A](t) = A0 + k0*t/V
#   Bd initialConcentration 3, boundary:                                [Bd] = Bd0
#   H  initialAmount 6, hasOnlySubstanceUnits:                          [H] = 6/V
#   D  initialAmount 8, removed at c*kd*[D], kd = 0.3:                  [D](t) = (8/V)*exp(-kd*t)
SIZED = _sbml(
    [_species('A', 4), _species('Bd', 3, boundary=True),
     _species('H', amount=6, substance_only=True), _species('D', amount=8)],
    [('V', 2, 'true'), ('k0', 1, 'true'), ('kd', 0.3, 'true')],
    [_reaction('make', [], ['A'], '<ci>k0</ci>'),
     _reaction('deg', ['D'], [], _product('c', 'kd', 'D'))],
    _initial_assignments(('c', '<ci>V</ci>')), compartment='constant="true"')


def _check_sized(data, v, a0=4.0, bd0=3.0, t=T):
    _close(data['A'], a0 + t / v)
    _close(data['Bd'], bd0 + 0 * t)
    _close(data['H'], 6.0 / v + 0 * t)
    _close(data['D'], 8.0 / v * np.exp(-0.3 * t))


@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel])
def test_reviewer2_837_every_kind_of_species_in_a_compartment_an_initial_assignment_sizes(
        write_model, tmp_path, cls):
    path = write_model('sized', SIZED)
    folder = str(tmp_path)
    # Nothing written: the file's model.
    _check_sized(_model(path, {'k0': 1.0}, (_time_course('t'),), cls=cls)
                 .execute(folder, 'x', 100)['t'], 2.0)
    # Fitted size, species and boundary species, in an order that writes the species before
    # the size; a relative condition on the size; a second action; a scan of the size.
    model = _model(path, {'A': 3.0, 'Bd': 1.5, 'V': 5.0},
                   (_time_course('t'), _scan('V', 1, 4, 1.5, 's'), _time_course('u')),
                   (_mutant('_w', ('V', '*', 2.0), ('A', '*', 3.0)),), cls=cls)
    result = model.execute(folder, 'x', 100)
    _check_sized(result['t'], 5.0, a0=3.0, bd0=1.5)
    _check_sized(result['u'], 5.0, a0=3.0, bd0=1.5)
    _check_sized(result['t_w'], 10.0, a0=9.0, bd0=1.5)
    for i, v in enumerate((1.0, 2.5, 4.0)):
        _check_sized({s: result['s'][s][i] for s in ('A', 'Bd', 'H', 'D')}, v,
                     a0=3.0, bd0=1.5, t=6.0)


# A <-> B (kf, kr) so A + B is conserved; Y' = -kz*Y, independent. Compartment of size 2.
# File: A(0) = 2, B(0) = 0, Y(0) = 5, kf = kr = 1, kz = 0.2. No event, so RoadRunner's own
# steady-state solver runs (and switches on conserved-moiety analysis to do it).
#   B(inf) = A0*kf/(kf+kr);  B(t) as _b;  Y(t) = Y0*exp(-kz*t).
REVERSIBLE = _sbml(
    [_species('A', 2), _species('B', 0), _species('Y', 5)],
    [('kf', 1, 'true'), ('kr', 1, 'true'), ('kz', 0.2, 'true')],
    _REVERSIBLE + [_reaction('decay', ['Y'], [], _product('c', 'kz', 'Y'))])


@pytest.mark.xfail(_RR_VERSION < (2, 10), strict=False,
                   reason='RoadRunner 2.7.0: a steady state that converges uses conserved-moiety '
                          'totals that do not follow the run\'s species values (ADR-0154, '
                          '"Not fixed here"); 2.10.0 and 2.12.0 are right')
def test_reviewer2_837_a_steady_state_leaves_nothing_for_the_next_action_or_evaluation(
        write_model, tmp_path):
    path = write_model('reversible', REVERSIBLE)
    actions = (_steady_state('ss'), _time_course('t'), _steady_state('ss2'))
    mutants = (_mutant('_m', ('kf', '*', 2.0), ('A', '=', 4.0)),)
    # (free parameters, A0, Y0, kz); the same worker process runs them one after another.
    evaluations = [({'kf': 3.0, 'kr': 1.0}, 2.0, 5.0, 0.2),
                   ({'kf': 3.0, 'kr': 1.0, 'A': 8.0, 'Y': 3.0, 'kz': 0.7}, 8.0, 3.0, 0.7),
                   ({'A': 6.0, 'kf': 0.5, 'kr': 1.0}, 6.0, 5.0, 0.2)]
    for values, a0, y0, kz in evaluations:
        result = _model(path, values, actions, mutants).execute(str(tmp_path), 'x', 100)
        kf, kr = values['kf'], values['kr']
        _close(result['ss']['B'][-1], a0 * kf / (kf + kr))
        _close(result['ss2']['B'][-1], a0 * kf / (kf + kr))
        _close(result['t']['B'], _b(a0, kf, kr))
        _close(result['t']['Y'], y0 * np.exp(-kz * T))
        _close(result['ss_m']['B'][-1], 4.0 * 2 * kf / (2 * kf + kr))
        _close(result['t_m']['B'], _b(4.0, 2 * kf, kr))
        _close(result['t_m']['Y'], y0 * np.exp(-kz * T))


# The same A <-> B, A(0) = 4, with an event that never fires, so every steady-state action takes
# the integrate-to-`time` fallback. P is defined by the initialAssignment P = k and is listed
# BEFORE kf; nothing reads P. Fitted kf = 3, kr = 1:  B(300) = B(inf) = 4*3/4 = 3.
# (On RoadRunner 2.7.0 a resetAll() after the failed steadyState() ran a parameter listed
# after an initialAssignment target at the file's value until the fallback called
# resetToOrigin() first.)
FALLBACK_AFTER_ASSIGNED_PARAMETER = _sbml(
    [_species('A', 4), _species('B', 0)],
    [('k', 1, 'true'), ('P', 0, 'true'), ('kf', 1, 'true'), ('kr', 1, 'true'), ('z', 0, 'false')],
    _REVERSIBLE, _initial_assignments(('P', '<ci>k</ci>')) + _event_that_never_fires())


def test_reviewer2_837_the_steady_state_fallback_keeps_a_parameter_listed_after_an_assignment_target(
        write_model, tmp_path):
    path = write_model('fallback', FALLBACK_AFTER_ASSIGNED_PARAMETER)
    result = _model(path, {'kf': 3.0}, (_steady_state('ss'), _time_course('t', time='300', step='300'))
                    ).execute(str(tmp_path), 'x', 100)
    _close(result['t']['B'][-1], 3.0)
    _close(result['ss']['B'][-1], 3.0)


# X' = -P*X with P = 3*k by initialAssignment, in molecules (compartment of size 1),
# X(0) = 20000. A stochastic scan of P, the assignment's target: X(2) is binomial with mean
# 20000*exp(-2P) and standard deviation below 71, so 3% of the mean is more than 4 standard
# deviations at every point. (The first write to P compiles the model again, which resets the
# Gillespie integrator's settings; the scan must still report the state at t = 2.)
STOCHASTIC = _sbml(
    [_species('X', 20000)], [('k', 1, 'true'), ('P', 0, 'true')],
    [_reaction('deg', ['X'], [], _product('c', 'P', 'X'))],
    _initial_assignments(('P', _product('<cn>3</cn>', 'k'))), compartment='size="1" constant="true"')


def test_reviewer2_837_a_stochastic_scan_of_an_initial_assignment_target(write_model, tmp_path):
    path = write_model('stochastic', STOCHASTIC)
    model = _model(path, {'k': 1.0}, (_scan('P', 0.1, 0.3, 0.1, 's', time='2', method='ssa'),))
    for _ in range(2):   # a new runner, then a rebuilt one
        result = model.execute(str(tmp_path), 'x', 100)
        _close(result['s']['X'], 20000 * np.exp(-2 * np.array([0.1, 0.2, 0.3])), rtol=0.03)


# X' = -P*X, W' = -Q*W, Z' = -kz*Z; P = 3*k and Q = 2*P by initialAssignment; ar = 5*k by
# assignment rule. File: k = 0.1, kz = 0.2, X(0) = W(0) = 10, Z(0) = 5.
#   X = 10*exp(-P*t), W = 10*exp(-Q*t), Z = Z0*exp(-kz*t); P = 3k and Q = 2P unless written.
CHAIN = _sbml(
    [_species('X', 10), _species('W', 10), _species('Z', 5)],
    [('kz', 0.2, 'true'), ('P', 0, 'true'), ('k', 0.1, 'true'), ('Q', 0, 'true'),
     ('ar', 0, 'false')],
    [_reaction('rx', ['X'], [], _product('c', 'P', 'X')),
     _reaction('rw', ['W'], [], _product('c', 'Q', 'W')),
     _reaction('rz', ['Z'], [], _product('c', 'kz', 'Z'))],
    _initial_assignments(('P', _product('<cn>3</cn>', 'k')), ('Q', _product('<cn>2</cn>', 'P')))
    + _assignment_rule('ar', _product('<cn>5</cn>', 'k')))


def _check_chain(data, p, q, z0=5.0, kz=0.2):
    _close(data['X'], 10 * np.exp(-p * T))
    _close(data['W'], 10 * np.exp(-q * T))
    _close(data['Z'], z0 * np.exp(-kz * T))


def test_reviewer2_837_different_models_of_one_file_share_a_worker(write_model, tmp_path):
    path = write_model('chain', CHAIN)
    folder = str(tmp_path)
    for _ in range(2):
        # Conditions that replace P, and Q, on a model that fits neither.
        result = _model(path, {'k': 0.2, 'kz': 0.7, 'Z': 3.0}, (_time_course('t'),),
                        (_mutant('_p', ('P', '=', 0.05)),
                         _mutant('_q', ('Q', '*', 0.5), ('k', '*', 0.5)),
                         _mutant('_k', ('k', '/', 2.0)))).execute(folder, 'x', 100)
        _check_chain(result['t'], 0.6, 1.2, 3.0, 0.7)
        _check_chain(result['t_p'], 0.05, 0.1, 3.0, 0.7)
        _check_chain(result['t_q'], 0.3, 0.6, 3.0, 0.7)    # Q = 0.5*1.2 written, then k halved
        _check_chain(result['t_k'], 0.3, 0.6, 3.0, 0.7)
        # A model that fits P, with a condition on P's input and a scan of Q.
        result = _model(path, {'Z': 4.0, 'P': 0.15, 'kz': 0.5},
                        (_time_course('t'), _scan('Q', 0.1, 0.3, 0.2, 's')),
                        (_mutant('_k', ('k', '=', 9.0)),)).execute(folder, 'x', 100)
        _check_chain(result['t'], 0.15, 0.3, 4.0, 0.5)
        _check_chain(result['t_k'], 0.15, 0.3, 4.0, 0.5)
        _close(result['s']['W'], 10 * np.exp(-6 * np.array([0.1, 0.3])))
        _close(result['s']['X'], [10 * np.exp(-0.9)] * 2)
        _close(result['s']['Z'], [4 * np.exp(-3.0)] * 2)
        # A model that writes nothing about P: the assignments are back.
        result = _model(path, {'kz': 0.3}, (_time_course('t'),)).execute(folder, 'x', 100)
        _check_chain(result['t'], 0.3, 0.6, 5.0, 0.3)
        # A preparation that replaces P and then fails on the assignment-rule target.
        with pytest.raises(Exception):
            _model(path, {'k': 0.2}, (_time_course('t'),),
                   (_mutant('_bad', ('P', '=', 0.05), ('ar', '=', 1.0)),)).execute(folder, 'x', 100)
        result = _model(path, {'k': 0.2}, (_time_course('t'),)).execute(folder, 'x', 100)
        _check_chain(result['t'], 0.6, 1.2)
