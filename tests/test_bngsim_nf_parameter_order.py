"""The network-free bngsim backend gives each parameter the value BNG2.pl gives it (#1096).

BNG2.pl reads a whole parameters block before it evaluates it. The last definition of a name
counts everywhere in the block, and a definition may read a name defined below it, in which case
BNG2.pl writes the parameter into the XML as a global function instead of a parameter
(``ParamList::set``). The backend used to evaluate the block from top to bottom and push every
value into NFsim over the one in the XML. So ``kd 5`` / ``kx 2*kd`` / ``kd 6`` ran with ``kx`` =
10 where BNG2.pl has 12, ``kd 5`` / ``kd 2*kd`` ran with ``kd`` = 10 where BNG2.pl refuses the
model, and ``kx 2*kd`` / ``kd 5`` was refused.

The oracle is BNG2.pl's ``writeXML``. A parameter's value is the XML's ``value``. A function's
value is its XML expression evaluated by Python arithmetic over the XML's own numbers (the
expressions here use only ``+``, ``*`` and names, which Python and BNGL read alike), not by
PyBNF's evaluator. Each case also gives its values worked out by hand. Skipped where BNG2.pl is
not available (``BNGPATH``); the simulation tests also need bngsim.
"""

import copy
import math
import subprocess
import xml.etree.ElementTree as ElementTree

import pytest

from pybnf import pset
from pybnf.bngsim_model import expressions
from pybnf.bngsim_model.expressions import _evaluate_bngl_params, _parse_bngl_param_block
from pybnf.petab import _bngl
from pybnf.printing import PybnfError
from pybnf.pset import BNGLModel, Mutation, MutationSet

from ._bngl_differential import _locate_bng2

_BNG2 = _locate_bng2()
needs_bng2 = pytest.mark.skipif(_BNG2 is None, reason='BNG2.pl not available (set BNGPATH)')

_REST = """\
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()  A0
  B()  A0
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
end observables
begin reaction rules
  A() -> 0  {ka}
  B() -> 0  {kb}
end reaction rules
end model
"""


def _model(block, ka='A0', kb='A0'):
    """A model whose parameters block is ``A0 20000`` and then ``block``; A decays at ``ka``
    and B at ``kb``."""
    return ('begin model\nbegin parameters\n  A0 20000\n' + block + 'end parameters\n'
            + _REST.format(ka=ka, kb=kb))


def _local(element):
    return element.tag.rsplit('}', 1)[-1]


def _run_bng2(text, folder, name='oracle'):
    """Run BNG2.pl on the BNGL ``text`` (which carries its own actions); the finished run."""
    (folder / f'{name}.xml').unlink(missing_ok=True)
    (folder / f'{name}.bngl').write_text(text)
    return subprocess.run(['perl', _BNG2, f'{name}.bngl'], cwd=folder, capture_output=True,
                          text=True)


def _bng2_xml(text, folder, name='oracle'):
    """The path of the XML BNG2.pl's ``writeXML`` writes for ``text``."""
    run = _run_bng2(text, folder, name)
    xml = folder / f'{name}.xml'
    assert run.returncode == 0 and xml.exists(), run.stdout + run.stderr
    return xml


def _bng2_values(xml):
    """``{name: value}`` for each parameter and each global function in BNG2.pl's XML, with a
    function evaluated by Python arithmetic over the XML's numbers, and the names of the
    functions."""
    root = ElementTree.parse(xml).getroot()
    values = {e.get('id'): float(e.get('value')) for e in root.iter() if _local(e) == 'Parameter'}
    pending = {e.get('id'): next(c for c in e if _local(c) == 'Expression').text.strip()
               for e in root.iter() if _local(e) == 'Function'}
    functions = set(pending)
    while pending:                      # a function may read another function
        ready = {n: x for n, x in pending.items()
                 if all(t in values for t in expressions._bngl_expression_reads(x))}
        assert ready, pending
        for name, expr in ready.items():
            assert set(expr) <= set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'
                                    '_0123456789.+* '), expr
            values[name] = float(eval(expr, {'__builtins__': {}}, dict(values)))
            del pending[name]
    return values, functions


def _xml_text(model, pset_):
    """The BNGL the subprocess path gives BNG2.pl for ``model`` at ``pset_``, with ``writeXML()``
    as its only action: the text the backend's XML is written from (``algorithms/base.py``)."""
    staged = copy.deepcopy(model)
    staged.actions = ['writeXML()']
    return staged.copy_with_param_set(pset_).model_text()


def _write(path, text):
    path.write_text(text)
    return str(path)


def _free(name, value, upper=100):
    return pset.FreeParameter(name, 'uniform_var', 0, upper, value=value)


# --------------------------------------------------------------------------------------
# The evaluator against BNG2.pl

CASES = [
    # name, parameters block (after A0 20000), values worked out by hand, BNG2.pl functions
    ('redefined', 'kd 5\nkx 2*kd\nkd 6\n', {'kd': 6, 'kx': 12}, set()),
    ('forward', 'kx 2*kd\nkd 5\n', {'kx': 10, 'kd': 5}, {'kx'}),
    ('forward_chain', 'ky kx*3\nkx 2*kd\nkd 5\nkz ky+1\n',
     {'ky': 30, 'kx': 10, 'kd': 5, 'kz': 31}, {'kx', 'ky', 'kz'}),
    ('forward_then_a_number', 'kx 2*kd\nkd 5\nkx 3\n', {'kx': 3, 'kd': 5}, set()),
    # ky reads kx while kx is still a function, so ky stays one; kx is a number by the end.
    ('reader_of_a_redefined_function', 'kx 2*kd\nky kx+1\nkd 5\nkx 3\n',
     {'kx': 3, 'ky': 4, 'kd': 5}, {'ky'}),
    ('redefined_twice', 'a 1\nb a+1\na 2\nc b*a\na 3\n', {'a': 3, 'b': 4, 'c': 12}, set()),
    ('forward_and_redefined', 'kx kd*kf\nkf 2\nkd 5\nkf 3\n',
     {'kx': 15, 'kf': 3, 'kd': 5}, {'kx'}),
]


@needs_bng2
@pytest.mark.parametrize('name, block, by_hand, functions', CASES, ids=[c[0] for c in CASES])
def test_the_backend_evaluates_the_block_as_bng2_does(name, block, by_hand, functions, tmp_path):
    text = _model(block)
    bng, bng_functions = _bng2_values(_bng2_xml(text + 'writeXML()\n', tmp_path))
    expected = {'A0': 20000.0, **{k: float(v) for k, v in by_hand.items()}}
    assert bng == expected and bng_functions == functions

    model = BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=True)
    assert _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines)) == expected
    # The PEtab reader's view of the block (the last definition kept) reads the same.
    assert _evaluate_bngl_params(list(_bngl.parse_model(text).parameters.items())) == expected


@needs_bng2
@pytest.mark.parametrize('block, bng2_says, ours_says', [
    ('kd 5\nkd 2*kd\nkx kd\n', 'Parameter kd is defined recursively',
     r'parameter kd is defined in terms of itself \(kd -> kd\)'),
    ('kx ka\nka kb\nkb ka\n', 'Function dependency cycle',
     r'parameter (ka|kb) is defined in terms of itself'),
], ids=['self', 'cycle'])
def test_a_parameter_defined_in_terms_of_itself_is_refused_as_bng2_refuses_it(
        block, bng2_says, ours_says, tmp_path):
    run = _run_bng2(_model(block) + 'writeXML()\n', tmp_path)
    assert run.returncode != 0 and bng2_says in run.stdout + run.stderr
    model = BNGLModel(_write(tmp_path / 'm.bngl', _model(block)), suppress_free_param_error=True)
    # Top to bottom, the first used to give kd = 10.
    with pytest.raises(PybnfError, match=ours_says):
        _evaluate_bngl_params(_parse_bngl_param_block(model.model_lines))


# --------------------------------------------------------------------------------------
# Fitted parameters

# Legacy: kd is set from a free parameter, and read above its definition; kf is redefined
# after ky reads it; kz reads a free token inside arithmetic.
_LEGACY = ('kx 2*kd\n'
           'kd kd__FREE\n'
           'kf 5\n'
           'ky kf*kd\n'
           'kf 7\n'
           'kz kaf__FREE/2+kd\n')
_LEGACY_DEFAULT = [('kd__FREE', 0.02), ('kaf__FREE', 1.0)]
_LEGACY_FITTED = [('kd__FREE', 0.1), ('kaf__FREE', 4.0)]
# kd = 0.1, kx = 2*kd, kf = 7, ky = kf*kd, kz = 4/2 + kd
_LEGACY_BY_HAND = {'kx': 0.2, 'kd': 0.1, 'kf': 7.0, 'ky': 0.7, 'kz': 2.1}

# Edition 2: kd and kb are bound by id. kd is read above its definition; kb is defined twice,
# and kc reads it between the two (and reads the function kx, so it is a function too).
_BY_ID = ('kx 2*kd\n'
          'kd 5\n'
          'kf 5\n'
          'ky kf*kd\n'
          'kf 7\n'
          'kb 3\n'
          'kc kb+kx\n'
          'kb 4\n')
_BY_ID_DEFAULT = [('kd', 0.02), ('kb', 1.0)]
_BY_ID_FITTED = [('kd', 0.1), ('kb', 10.0)]
_BY_ID_BY_HAND = {'kx': 0.2, 'kd': 0.1, 'kf': 7.0, 'ky': 0.7, 'kb': 10.0, 'kc': 10.2}

FITS = [
    ('legacy', _LEGACY, _LEGACY_DEFAULT, _LEGACY_FITTED, _LEGACY_BY_HAND, {'kx'}),
    ('by_id', _BY_ID, _BY_ID_DEFAULT, _BY_ID_FITTED, _BY_ID_BY_HAND, {'kx', 'kc'}),
]


def _loaded(block, tmp_path, actions='', ka='kx', kb='ky'):
    """The loader's model of ``_model(block)`` with ``actions`` (an actions block's lines)."""
    text = _model(block, ka, kb)
    if actions:
        text += 'begin actions\n' + actions + 'end actions\n'
    legacy = '__FREE' in block
    return BNGLModel(_write(tmp_path / 'm.bngl', text), suppress_free_param_error=not legacy)


def _backend(model, default, tmp_path, monkeypatch):
    """The network-free backend for ``model``, built as ``algorithms/base.py`` builds it: from
    the XML BNG2.pl writes at the ``default`` parameter values."""
    import pybnf.bngsim_model as bngsim_model
    monkeypatch.setattr(bngsim_model._runtime, 'BNGSIM_AVAILABLE', True)
    xml = _bng2_xml(_xml_text(model, pset.PSet([_free(n, v) for n, v in default])), tmp_path,
                    'backend')
    return bngsim_model.BngsimNfModel(
        model.name, model.actions, model.suffixes, model.mutants, str(xml),
        bngl_model_lines=model.model_lines, split_line_index=model.split_line_index,
        param_names=model.param_names)


class _RecordingSession:
    def __init__(self):
        self.set = {}

    def clear_param_overrides(self):
        self.set.clear()

    def set_param(self, name, value):
        self.set[name] = value


@needs_bng2
@pytest.mark.parametrize('name, block, default, fitted, by_hand, functions', FITS,
                         ids=[f[0] for f in FITS])
def test_fitted_parameters_reach_every_parameter_as_bng2_gives_it(
        name, block, default, fitted, by_hand, functions, tmp_path, monkeypatch):
    model = _loaded(block, tmp_path)
    fitted_pset = pset.PSet([_free(n, v) for n, v in fitted])

    # BNG2.pl, given the text the subprocess path gives it for the fitted values.
    bng, bng_functions = _bng2_values(_bng2_xml(_xml_text(model, fitted_pset), tmp_path))
    names = {n for n, _ in _parse_bngl_param_block(model.model_lines)}
    assert {n: bng[n] for n in names} == pytest.approx({'A0': 20000.0, **by_hand}, rel=1e-12)
    assert bng_functions == functions

    # The backend, built from the XML for the default values, given the fitted ones.
    backend = _backend(model, default, tmp_path, monkeypatch)
    assert backend._function_params == functions
    overrides = backend.copy_with_param_set(fitted_pset)._build_nf_param_overrides()
    # The legacy __FREE tokens are parameters of the XML too, set to the fitted values (#874).
    names |= set(model.param_names)
    assert overrides == pytest.approx({n: bng[n] for n in names}, rel=1e-12)

    # What reaches the session: every parameter but the functions, which the session
    # evaluates from the parameters they read.
    session = _RecordingSession()
    backend._apply_param_overrides(session, overrides)
    assert session.set == pytest.approx({n: bng[n] for n in names - functions}, rel=1e-12)


@needs_bng2
def test_set_parameter_on_a_name_a_function_reads_moves_the_function(tmp_path, monkeypatch):
    model = _loaded(_BY_ID, tmp_path)
    backend = _backend(model, _BY_ID_DEFAULT, tmp_path, monkeypatch).copy_with_param_set(
        pset.PSet([_free(n, v) for n, v in _BY_ID_FITTED]))
    inputs = backend._initial_param_inputs()
    inputs['kf'] = 2.0                          # as setParameter("kf", 2) does
    overrides = backend._build_nf_param_overrides(inputs)
    assert overrides['ky'] == pytest.approx(2.0 * 0.1, rel=1e-12)
    inputs['kd'] = 3.0
    overrides = backend._build_nf_param_overrides(inputs)
    assert (overrides['kx'], overrides['ky']) == pytest.approx((6.0, 6.0), rel=1e-12)


# --------------------------------------------------------------------------------------
# Setting a parameter BNG2.pl wrote as a function is refused

@needs_bng2
def test_set_parameter_on_a_function_is_refused_at_load(tmp_path, monkeypatch):
    actions = 'setParameter("kx", 3)\n'
    model = _loaded(_BY_ID, tmp_path, actions)
    with pytest.raises(PybnfError, match=r'setParameter\("kx", 3\) sets kx, which BNG2.pl '
                                         r'wrote into the network-free XML as a function'):
        _backend(model, _BY_ID_DEFAULT, tmp_path, monkeypatch)


@needs_bng2
def test_a_condition_on_a_function_is_refused_at_load(tmp_path, monkeypatch):
    model = _loaded(_BY_ID, tmp_path)
    model.mutants = [MutationSet([Mutation('kx', '=', 3.0)], suffix='_x3')]
    with pytest.raises(PybnfError, match="condition with suffix '_x3' sets kx"):
        _backend(model, _BY_ID_DEFAULT, tmp_path, monkeypatch)


@needs_bng2
def test_any_other_value_for_a_function_is_refused_when_it_is_given(tmp_path, monkeypatch):
    backend = _backend(_loaded(_BY_ID, tmp_path), _BY_ID_DEFAULT, tmp_path, monkeypatch)
    with pytest.raises(PybnfError, match='sets kx, which BNG2.pl wrote'):
        backend._build_nf_param_overrides({'kd': 0.1, 'kb': 1.0, 'kx': 3.0})


def test_a_forward_reference_reads_the_xml_and_an_unreadable_one_is_an_error(monkeypatch):
    import pybnf.bngsim_model as bngsim_model
    monkeypatch.setattr(bngsim_model._runtime, 'BNGSIM_AVAILABLE', True)
    lines = ['begin parameters\n', 'kx 2*kd\n', 'kd 5\n', 'end parameters\n']
    with pytest.raises(FileNotFoundError):
        bngsim_model.BngsimNfModel('m', [], [], [], '/nonexistent/m.xml', bngl_model_lines=lines)
    # Without a forward reference there are no functions, and the XML is not read.
    lines = ['begin parameters\n', 'kd 5\n', 'kx 2*kd\n', 'kd 6\n', 'end parameters\n']
    model = bngsim_model.BngsimNfModel('m', [], [], [], '/nonexistent/m.xml',
                                       bngl_model_lines=lines)
    assert model._function_params == frozenset()


# --------------------------------------------------------------------------------------
# End to end: what NFsim and RuleMonkey simulate

# #874: a __FREE token read outside the parameters block (here the seed count and the rate
# law), in a model whose block has another entry, kept its value in the XML for every
# candidate. kz reads a token and a name defined below it, so BNG2.pl writes it as a function
# of the token (#1096 review): the backend computed it and then, as a function, never set it.
_TOKENS_OUTSIDE = ('kx 1.0\n'
                   'kz kz__FREE*kq\n'
                   'kq 0.5\n')
_TOKENS_TEXT = ('begin model\n'
                'begin parameters\n'
                '{block}'
                'end parameters\n'
                'begin molecule types\n  A()\n  B()\nend molecule types\n'
                'begin seed species\n  A()  A0__FREE\n  B()  20000\nend seed species\n'
                'begin observables\n  Molecules Atot A()\n  Molecules Btot B()\n'
                'end observables\n'
                'begin reaction rules\n  A() -> 0  kdeg__FREE\n  B() -> 0  kz\n'
                'end reaction rules\n'
                'end model\n'
                'begin actions\n'
                'simulate({{method=>"{method}",t_start=>0,t_end=>2,n_steps=>1,suffix=>"tc"}})\n'
                'end actions\n')


@needs_bng2
@pytest.mark.bngsim
@pytest.mark.parametrize('method', [
    pytest.param('nf', marks=pytest.mark.bngsim_nfsim),
    pytest.param('rm', marks=pytest.mark.bngsim_rulemonkey),
])
def test_a_free_token_read_outside_the_block_or_by_a_function_is_set(method, tmp_path,
                                                                      monkeypatch):
    model = BNGLModel(_write(tmp_path / 'm.bngl',
                             _TOKENS_TEXT.format(block=_TOKENS_OUTSIDE, method=method)))
    assert model.param_names == ('A0__FREE', 'kdeg__FREE', 'kz__FREE')
    default = [('A0__FREE', 100.0), ('kdeg__FREE', 0.01), ('kz__FREE', 1.0)]
    fitted = [('A0__FREE', 20000.0), ('kdeg__FREE', 0.5), ('kz__FREE', 2.0)]
    backend = _backend(model, default, tmp_path, monkeypatch)
    assert backend._function_params == {'kz'}
    fitted_pset = pset.PSet([_free(n, v, upper=1e5) for n, v in fitted])
    out = backend.copy_with_param_set(fitted_pset).execute(str(tmp_path), 'job', 60)['tc']
    # By hand: A starts at 20000 and decays at 0.5; B decays at kz = 2*0.5 = 1. At the
    # defaults, A would start at 100 and B decay at 0.5.
    assert out['Atot'][0] == 20000
    for observable, rate in (('Atot', 0.5), ('Btot', 1.0)):
        p = math.exp(-rate * 2.0)
        assert abs(out[observable][-1] - 20000 * p) < 5 * math.sqrt(20000 * p * (1 - p)), (
            observable, out[observable][-1], 20000 * p)

@needs_bng2
@pytest.mark.bngsim
@pytest.mark.parametrize('method', [
    pytest.param('nf', marks=pytest.mark.bngsim_nfsim),
    pytest.param('rm', marks=pytest.mark.bngsim_rulemonkey),
])
@pytest.mark.parametrize('name, block, default, fitted, by_hand, functions', FITS,
                         ids=[f[0] for f in FITS])
def test_the_simulator_decays_at_the_rates_bng2_gives(name, block, default, fitted, by_hand,
                                                      functions, method, tmp_path, monkeypatch):
    # A decays at kx, a function of the fitted kd defined below it; B at ky, which reads kf
    # before kf is redefined. Top to bottom, ky was 0.5 where BNG2.pl has 0.7.
    t_end = 2.0
    actions = (f'simulate({{method=>"{method}",t_start=>0,t_end=>{t_end},n_steps=>1,'
               f'suffix=>"tc"}})\n')
    model = _loaded(block, tmp_path, actions)
    backend = _backend(model, default, tmp_path, monkeypatch)
    fitted_pset = pset.PSet([_free(n, v) for n, v in fitted])
    out = backend.copy_with_param_set(fitted_pset).execute(str(tmp_path), 'job', 60)['tc']
    n0 = 20000
    for observable, rate in (('Atot', by_hand['kx']), ('Btot', by_hand['ky'])):
        p = math.exp(-rate * t_end)
        sd = math.sqrt(n0 * p * (1 - p))
        assert out[observable][0] == n0
        assert abs(out[observable][-1] - n0 * p) < 5 * sd, (observable, out[observable][-1],
                                                             n0 * p)
