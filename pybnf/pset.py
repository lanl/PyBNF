"""Classes for storing models, parameter sets, and the fitting trajectory"""


from .printing import print0, print1, PybnfError
from ._bngl_parameters import (LineBreakCharacterError, ParameterLineError, logical_line_spans,
                               parameter_definitions, read_bngl_file, split_lines)

import hashlib
import logging
import numpy as np
import re
import copy
import signal
from subprocess import Popen, STDOUT, PIPE, CalledProcessError
from .data import Data
from .priors import TruncatedPrior, build_prior
import heapq
import time
import traceback
from xml.etree import ElementTree
import roadrunner as rr
import pickle
import os
import shutil
import tempfile
from sys import executable

rr.Logger.disableLogging()

logger = logging.getLogger(__name__)

INITIALIZATION_PRIOR = 'prior'
INITIALIZATION_BOUNDS = 'bounds'
INITIALIZATION_DISTRIBUTIONS = frozenset({
    INITIALIZATION_PRIOR,
    INITIALIZATION_BOUNDS,
})


_TFUN_FILE_REF_RE = re.compile(
    r'(?P<prefix>\btfun\s*\(\s*)(?P<quote>[\'"])(?P<path>[^\'"]+)(?P=quote)'
)


# Simulation-method tokens that select a stochastic engine (network-free NFsim/RuleMonkey
# or the network-based SSA/PLA solvers). Mirrors the ``method=>"..."`` alternatives in the
# parse-time ``begin actions`` regex (see BNGLModel.__init__). Used to re-derive
# ``BNGLModel.stochastic`` for edition-2 (new-era) experiments, whose ``simulate`` /
# ``parameter_scan`` action is synthesized from the config ``experiment:`` line
# (BNGLModel.add_action / _append_preequilibration_actions) rather than parsed from a
# ``begin actions`` block -- so the ``smoothing`` misuse check does not false-alarm and its
# replicates are correctly understood as averaging independent stochastic trajectories (#471).
STOCHASTIC_METHODS = frozenset({
    'ssa', 'pla', 'nf', 'nf_reject', 'nfsim', 'nf_exact', 'rm', 'rulemonkey',
})

# The label under which a BNGL model's synthesized experiments save the parameter values they
# all start from (#830, #831, ADR-0151). ``BNGLModel.add_action`` writes
# ``saveParameters("<label>")`` before the first experiment it synthesizes and
# ``resetParameters("<label>")`` before every later one, so no experiment runs under a
# parameter value an earlier one set: a pre-equilibration's inline condition, or the last dose
# of a BNG2.pl ``parameter_scan``. A label rather than the default slot keeps these lines apart
# from any ``saveParameters()`` / ``resetParameters()`` in the model's own actions block.
EXPERIMENT_START_LABEL = 'pybnf_experiment_start'

# A line index in front of an action (``1 generate_network({overwrite=>1})``), which BNG2.pl
# removes and ignores (``BNGModel.pm``'s actions and protocol readers: ``s/^\d+\s+//``).
# ``BNGLModel`` removes it the same way before it reads an action, so a numbered line is
# recognised as the action it is: a numbered ``generate_network`` as the network definition
# rather than an action run against the ``.net`` file already generated, a numbered
# ``simulate`` for its suffix and by the bngsim classifier (#963). BNG2.pl is narrower: it
# strips the index only inside a block, and only from a line that starts with it (an indented
# numbered line aborts the run), and it skips a numbered line outside every block
# ("Unidentified input"). ``BNGLModel`` strips the index after removing the line's
# indentation, and from a loose line as well, because it writes every action it reads into
# its own ``begin actions`` block, where BNG2.pl would strip it anyway (ADR-0152).
_ACTION_LINE_INDEX = re.compile(r'^\d+\s+')


def _strip_action_line_index(text):
    """``text`` without a leading BNGL action line index (see ``_ACTION_LINE_INDEX``)."""
    return _ACTION_LINE_INDEX.sub('', text, count=1)


# A quoted string in an action statement.
_QUOTED_TEXT = re.compile(r'"[^"]*"|\'[^\']*\'')
# A function call where an argument stands: after ``=>``, a comma, an opening parenthesis or an
# arithmetic operator, in a statement whose quoted strings have been blanked.
_UNQUOTED_CALL = re.compile(r'(?:=>|[,(+\-*/])\s*([A-Za-z_]\w*)\s*\(')
# What precedes a quoted string that BNG2.pl evaluates as BNGL arithmetic: the value of
# setParameter, setConcentration or addConcentration, or a t_start or t_end setting. BNG2.pl
# hands every other quoted setting on as text (#1051).
_EVALUATED_SLOT = re.compile(
    r'(?:^\s*(?:setParameter|setConcentration|addConcentration)\s*\(\s*'
    r'(?:"[^"]*"|\'[^\']*\')\s*,\s*|\b["\']?t_(?:start|end)["\']?\s*=>\s*)$')
# What precedes a quoted string that is a name rather than a number: a suffix, prefix, method
# or file setting, or the label of a save or reset action. A ^ there is only a character.
_TEXT_SLOT = re.compile(
    r'(?:\b["\']?(?:suffix|prefix|method|file)["\']?\s*=>\s*'
    r'|^\s*(?:save|reset)(?:Concentrations|Parameters)\s*\(\s*)$')
# A stop_if setting, which run_network reads as an expression and bngsim does not (#1051).
_STOP_IF_SLOT = re.compile(r'\b["\']?stop_if["\']?\s*=>\s*$')


def _refuse_unreadable_action_math(statement, line_number, model_file):
    """Refuse action arithmetic that BNG2.pl does not read as BNGL arithmetic.

    BNG2.pl runs an action as Perl. It evaluates a quoted string as BNGL arithmetic in the
    value of ``setParameter``, ``setConcentration`` and ``addConcentration`` and in ``t_start``
    and ``t_end``, so ``"10^3"`` is 1000 there. Everything else is read differently, with no
    error, on BNG2.pl and on any backend that copies it:

    * an unquoted argument is Perl arithmetic, where ``^`` is bitwise exclusive or (``10^3``
      is 9) and ``log`` and ``int`` are Perl's functions;
    * a quoted setting such as ``atol=>"10^-10"`` is passed to run_network as text, which reads
      it only up to the ``^``, as 10;
    * ``**`` is a power to BNG2.pl's arithmetic, but run_network and bngsim reject it in the
      network file BNG2.pl writes.

    No author means any of these, and none occurs in the 1,420 models of the test corpora, so
    the model is refused, on every backend, with the fix in the message.
    """
    if '^' not in statement and '*' not in statement and '(' not in statement:
        return
    bare = _QUOTED_TEXT.sub('""', statement)
    call = _UNQUOTED_CALL.search(bare)
    problem = None
    if '**' in statement:
        problem = ('uses **, which BNG2.pl reads as a power but run_network and bngsim reject '
                   'in the network file BNG2.pl writes. Write ^, inside quotes')
    elif '^' in bare:
        problem = ('has an unquoted ^. BNG2.pl runs an unquoted argument as Perl, where ^ is '
                   'bitwise exclusive or, so 10^3 is 9 there')
    elif call is not None:
        problem = ('calls %s() in an unquoted argument. BNG2.pl runs that as Perl, whose '
                   'functions are not BNGL\'s (log is the natural logarithm, int truncates)'
                   % call.group(1))
    else:
        for quoted in _QUOTED_TEXT.finditer(statement):
            before = statement[:quoted.start()]
            if '^' not in quoted.group() or _EVALUATED_SLOT.search(before) \
                    or _TEXT_SLOT.search(before):
                continue
            if _STOP_IF_SLOT.search(before):
                problem = ('has a ^ in stop_if. run_network reads the condition as an '
                           'expression, where ^ is a power, but the bngsim bridge hands it to '
                           'bngsim, whose stop condition reads ^ as exclusive or')
            else:
                problem = ('has a ^ in a quoted setting that BNG2.pl does not evaluate. It '
                           'hands the text to run_network, which reads "10^-10" as 10')
            break
    if problem is not None:
        raise ModelError(
            "The action on line %d of %s, %s, %s. Quote a BNGL expression only in the value of "
            "setParameter, setConcentration or addConcentration, or in t_start or t_end, where "
            "BNG2.pl evaluates it, or write the number, as in 1e3."
            % (line_number, model_file, ' '.join(statement.split()), problem))


# The directives an edition-2 model may carry, as the one call a line holds (#969).
_DIRECTIVE_CALL = re.compile(r'(generate_network|setOption|substanceUnits|version)\s*\(')


def _is_single_directive_call(statement):
    """Whether ``statement`` (comment removed, continuations joined) is one allowed directive
    call with plain-value arguments, and nothing else but an optional ``;``.

    BNG2.pl runs an action line by evaluating ``$model->`` + the line as Perl, so whatever
    follows the call's closing parenthesis runs too: ``setOption(...); $model->setParameter(...)``
    sets a parameter (#969 review). The parentheses are matched outside quoted strings. The
    ``;`` must follow the parenthesis directly, as BNG2.pl's reader (``\\);?\\s*$``) requires:
    it skips ``setOption(...) ;`` outside every block, so the option would not apply. The
    arguments are Perl too, so they must be plain values (:func:`_directive_arguments_are_plain`):
    ``generate_network({overwrite=>1, ($model->setParameter("k",5)) x 0})`` sets ``k``."""
    split = _split_directive_call(statement)
    if split is None:
        return False
    arguments, tail = split
    return (re.fullmatch(r';?\s*', tail) is not None
            and _directive_arguments_are_plain(arguments))


def _bng2_statement(raw_lines, indices):
    """The statement BNG2.pl's reader (``BNGModel.pm``'s ``get_line``) makes of the physical
    lines ``indices`` of ``raw_lines`` that the scanner joined into one, with its line index
    removed as the scanner removes it, or ``None`` if BNG2.pl does not read them as one
    statement. BNG2.pl removes each line's comment and the ``\\`` that continues it, and
    appends the next line as it stands, indentation included, where the scanner strips each
    line first: ``max_\\`` then ``    agg=>2`` is ``max_    agg=>2`` to Perl. And it ends the
    statement at a blank or comment-only line, where the scanner continues past it, so a
    ``setOption`` continued across a comment is two lines BNG2.pl skips outside every block
    as unidentified input (#969 review)."""
    indices = sorted(indices)
    if indices != list(range(indices[0], indices[-1] + 1)):
        return None
    text = ''
    for i in indices:
        text = re.sub(r'\\\s*$', '', text) + raw_lines[i].split('#', 1)[0]
    return _strip_action_line_index(text.strip())


def _is_single_directive_call_as_read(statement, raw_lines, indices):
    """Whether ``statement``, which the scanner joined from the physical lines ``indices`` of
    ``raw_lines``, is one allowed directive call (:func:`_is_single_directive_call`) both as
    the scanner reads it and as BNG2.pl reads it (:func:`_bng2_statement`), and the same call
    both ways: the same directive with the same argument tokens (:func:`_directive_tokens`).

    Both readings can be plain and still differ, when the indentation of a continued line
    lands inside a quoted string: ``setOption("MoleculesObs\\`` then
    ``    ervables","CountUnique")`` is ``"MoleculesObservables"`` to the scanner and
    ``"MoleculesObs    ervables"`` to BNG2.pl, which stores that unknown option and counts
    under CountAll. The fit writes the scanner's stripped lines and so applies CountUnique,
    while the PEtab export keeps the lines as written, so the two would disagree (#969
    review)."""
    as_bng2 = _bng2_statement(raw_lines, indices)
    return (_is_single_directive_call(statement) and as_bng2 is not None
            and _is_single_directive_call(as_bng2)
            and _directive_tokens(as_bng2) == _directive_tokens(statement))


def _directive_tokens(statement):
    """The allowed directive call ``statement`` starts with, as its name and the tokens of its
    arguments (:func:`_plain_argument_tokens`, the space between tokens dropped), or ``None``
    if it does not start with one or its arguments do not tokenize."""
    split = _split_directive_call(statement)
    if split is None:
        return None
    tokens = _plain_argument_tokens(split[0])
    return None if tokens is None else (_DIRECTIVE_CALL.match(statement).group(1), tokens)


def _directive_call_tail(statement):
    """What follows the closing parenthesis of the allowed directive call ``statement`` starts
    with, or ``None`` if it does not start with one or never closes it."""
    split = _split_directive_call(statement)
    return None if split is None else split[1]


def _split_directive_call(statement):
    """``(arguments, tail)`` of the allowed directive call ``statement`` starts with -- the
    text between its parentheses and what follows the closing one -- or ``None`` if it does
    not start with one or never closes it."""
    match = _DIRECTIVE_CALL.match(statement)
    if not match:
        return None
    depth, quote, i = 1, None, match.end()
    while i < len(statement):
        ch = statement[i]
        if quote:
            if ch == '\\':
                i += 1
            elif ch == quote:
                quote = None
        elif ch in '"\'':
            quote = ch
        elif ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
            if depth == 0:
                return statement[match.end():i], statement[i + 1:]
        i += 1
    return None


# One token of a plain-value directive argument list, by kind. A name is kept only as a hash
# key (``_directive_arguments_are_plain``). A number has no leading zero: Perl reads ``010`` as
# octal 8. A quoted string holds no backslash and no quote character of either kind, and a
# double-quoted one no ``$`` or ``@`` (Perl interpolates both, and ``"@{[ ... ]}"`` runs
# code): BNG2.pl turns every ``"`` of an action-block line into ``'`` before it evaluates the
# line, so a string holding a quote or an escape is not the string Perl reads (``"a'b"``
# becomes ``'a'b'``), while one holding neither reads the same either way. Nothing else -- a
# parenthesis, ``$``, ``->``, an operator -- can appear in a plain value.
_PLAIN_ARGUMENT_TOKEN = re.compile(
    r'(?P<space>\s+)|(?P<punct>=>|[{}\[\],])|(?P<name>[A-Za-z_]\w*)'
    r'|(?P<value>[+-]?(?:(?:0|[1-9]\d*)(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'   # a number
    r"""|'[^'"\\]*'|"[^'"\\$@]*")""")                                   # a string

_CLOSER = {'{': '}', '[': ']'}


def _directive_arguments_are_plain(arguments):
    """Whether a directive's ``arguments`` are plain values only: a list of numbers, quoted
    text, ``{...}`` and ``[...]`` of them, each element separated from the next by ``,`` or
    ``=>``, with a name allowed only as a hash key, directly before ``=>``. BNG2.pl evaluates
    the arguments as Perl, so anything else could run code (#969 review). The list is parsed,
    not only tokenized: two values with nothing between them are Perl operator syntax
    (``max_agg=>4 -2`` is 2). A name in any other place is a bareword, which BNG2.pl's
    ``use strict`` refuses unless Perl reads it as a call, so no bare value is data
    (``max_stoich=>{A=>unlimited}`` aborts BNG2.pl; ``"unlimited"`` is the value it reads);
    Perl's ``=>`` quotes any name on its left, ``q``, ``s`` and ``sub`` included."""
    tokens = _plain_argument_tokens(arguments)
    return tokens is not None and _plain_list_end(tokens, 0, None) == len(tokens)


def _plain_argument_tokens(arguments):
    """The tokens of a directive's ``arguments`` as ``(kind, text)`` pairs, whitespace between
    them dropped (``_PLAIN_ARGUMENT_TOKEN``), or ``None`` if some text is not a token."""
    tokens = []
    i = 0
    while i < len(arguments):
        match = _PLAIN_ARGUMENT_TOKEN.match(arguments, i)
        if not match:
            return None
        if match.lastgroup != 'space':
            tokens.append((match.lastgroup, match.group()))
        i = match.end()
    return tokens


def _plain_list_end(tokens, k, closer):
    """The index of ``closer`` (or of the end, for ``None``) that ends the plain list starting at
    ``tokens[k]``, or ``None`` if the list is not plain (:func:`_directive_arguments_are_plain`).
    An element is a value, a name directly before ``=>``, or a nested ``{...}`` / ``[...]``; a
    ``,`` or ``=>`` must separate it from the next, and only a ``,`` may end the list."""
    expect_element = True
    while k < len(tokens):
        kind, text = tokens[k]
        if text == closer and (expect_element is False or tokens[k - 1][1] != '=>'):
            return k
        if expect_element:
            if kind == 'value':
                k += 1
            elif kind == 'name' and tokens[k + 1:k + 2] == [('punct', '=>')]:
                k += 1
            elif text in _CLOSER:
                end = _plain_list_end(tokens, k + 1, _CLOSER[text])
                if end is None:
                    return None
                k = end + 1
            else:
                return None
            expect_element = False
        elif text in (',', '=>'):
            k += 1
            expect_element = True
        else:
            return None
    if closer is not None or (k and tokens[k - 1][1] == '=>'):
        return None
    return k


def _format_bngl_number(x):
    """Format a float for a BNGL ``sample_times`` / ``par_scan_vals`` list (ADR-0028).

    ``repr`` gives the shortest string that round-trips back to the same float, so a
    data point like ``0.0065`` stays ``0.0065`` (not ``0.006500000000001``) when it is
    re-parsed by BNG2.pl or bngsim. BioNetGen and bngsim both accept
    decimal and scientific notation.
    """
    return repr(float(x))


def _nf_action_opts(action):
    """Trailing BNGL option string for an NF action's ``gml``/``complex`` settings (edition-2
    ``method: nf``), e.g. ``,gml=>1000000,complex=>1`` -- or ``''`` when unset or off the NF
    path. Inserted before the closing ``}})`` of a synthesized NFsim simulate/parameter_scan so
    a large aggregating model can raise its molecule limit and track complexes, as its classic
    hand-written action did."""
    if getattr(action, 'method', None) != 'nf':
        return ''
    opts = ''
    gml = getattr(action, 'gml', None)
    if gml is not None:
        opts += f',gml=>{int(float(gml))}'
    cx = getattr(action, 'complex', None)
    if cx is not None:
        opts += f',complex=>{int(float(cx))}'
    return opts


def _collapse_line_continuations(text):
    """Collapse BNGL-style trailing backslash continuations."""
    return re.sub(r'\\\s*\n\s*', '', text)


def _strip_hash_comments(text):
    """Remove # comments line by line for lightweight tfun path discovery."""
    stripped = []
    # Split at \n only, as BNG2.pl does (#1097): a U+2028 inside a comment leaves the rest of
    # the comment a comment. ``check=False``: the text is a model the loader has already read
    # (or a .net BNG2.pl wrote), and this runs when a model is saved, too late to refuse it.
    for line in split_lines(text, check=False):
        comment_index = line.find('#')
        stripped.append(line if comment_index < 0 else line[:comment_index])
    return '\n'.join(stripped)


def _extract_tfun_file_refs(text):
    """
    Return the ordered list of file-based lowercase tfun() path arguments.

    Inline tfun([..], [..], ..) calls are ignored because there is no external
    file dependency to stage.
    """
    refs = []
    collapsed = _collapse_line_continuations(text)
    uncommented = _strip_hash_comments(collapsed)
    for match in _TFUN_FILE_REF_RE.finditer(uncommented):
        path_ref = match.group('path').strip()
        if path_ref not in refs:
            refs.append(path_ref)
    return refs


def _rewrite_tfun_file_refs(text, path_map):
    """Rewrite lowercase file-based tfun() paths according to path_map."""

    def repl(match):
        path_ref = match.group('path')
        if path_ref not in path_map:
            return match.group(0)
        return '{}{}{}{}'.format(
            match.group('prefix'),
            match.group('quote'),
            path_map[path_ref],
            match.group('quote'),
        )

    return _TFUN_FILE_REF_RE.sub(repl, text)


def _stage_and_rewrite_tfun_files(text, source_dir, dest_dir):
    """
    Copy relative .tfun dependencies into dest_dir and rewrite tfun() paths.

    This keeps BNGL and .net files runnable after PyBNF stages them into a
    different working directory.
    """
    if source_dir is None:
        return text

    refs = _extract_tfun_file_refs(text)
    if len(refs) == 0:
        return text

    source_dir = os.path.abspath(source_dir if source_dir else os.curdir)
    dest_dir = os.path.abspath(dest_dir if dest_dir else os.curdir)
    path_map = {}

    for path_ref in refs:
        if os.path.isabs(path_ref):
            continue

        source_path = os.path.abspath(os.path.join(source_dir, path_ref))
        if not os.path.isfile(source_path):
            raise FileNotFoundError(
                f"Required tfun file '{path_ref}' referenced from '{source_dir}' was not found at '{source_path}'"
            )

        staged_name = '{}_{}'.format(
            hashlib.sha1(path_ref.encode('utf-8')).hexdigest()[:12],
            os.path.basename(path_ref),
        )
        staged_rel = os.path.join('__pybnf_tfun__', staged_name)
        staged_path = os.path.join(dest_dir, staged_rel)
        staged_parent = os.path.dirname(staged_path)
        if staged_parent and not os.path.isdir(staged_parent):
            os.makedirs(staged_parent)
        shutil.copy2(source_path, staged_path)
        path_map[path_ref] = staged_rel.replace(os.sep, '/')

    if len(path_map) == 0:
        return text

    return _rewrite_tfun_file_refs(text, path_map)


def _subprocess_env(cmd, env=None):
    """
    Return an environment for cmd, aligning BioNetGen scripts with their Perl2 root.

    BioNetGen's BNG2.pl prefers $BNGPATH/$BioNetGenRoot over its own location when
    resolving Perl modules. If the user's shell exports an older BNGPATH, invoking a
    newer checkout via an absolute bng_command path can silently load mismatched Perl2
    modules. When cmd includes BNG2.pl, force those variables to the script's parent
    directory so the command uses a self-consistent BioNetGen tree.
    """
    bng_root = None
    for token in cmd:
        if not isinstance(token, str):
            continue
        expanded = os.path.expanduser(token)
        if os.path.basename(expanded) == 'BNG2.pl':
            bng_root = os.path.dirname(os.path.abspath(expanded))
            break

    if bng_root is None:
        return env

    resolved_env = dict(os.environ)
    if env is not None:
        resolved_env.update(env)
    resolved_env['BNGPATH'] = bng_root
    resolved_env['BioNetGenRoot'] = bng_root
    return resolved_env


# --------------------------------------------------------------------------- #
# Live-simulation registry (node-local) for aborting a fit cleanly.
#
# Simulation subprocesses are launched with start_new_session=True (see
# run_subprocess), which detaches each into its own session/process group. That
# is needed so a timeout can killpg the sim's whole tree without touching PyBNF
# -- but it also means a terminal Ctrl-C (delivered only to PyBNF's foreground
# process group) never reaches a running sim. And on abort the dask worker that
# launched the sim is SIGKILLed by its nanny, so no in-worker cleanup runs; the
# sim re-parents to init and orphans (the "Ctrl-C does nothing; kill -9 needed"
# problem). To kill in-flight sims reliably, run_subprocess records each sim's
# process-group id (PGID) as an empty file named by the PGID under a node-local
# directory, and pybnf.main() reaps that directory on *any* exit (Ctrl-C, crash,
# or normal completion) by SIGKILL-ing each recorded group -- see
# reap_active_sims(). The directory is node-local (each host's own tempdir), so
# its PGIDs are only ever killed by a process on the same host, because killpg is
# host-local. Remote cluster worker nodes get no registry (the env var below is
# inherited by neither an ssh login nor an srun task); their orphans are cleaned by
# SLURM's cgroup tracking at step/job teardown.
#
# Storage is bounded: the files are empty (the PGID *is* the filename) and are
# removed when their sim finishes, so the live count tracks the number of
# concurrent sims (~= the worker count), never the total number of evaluations.
# The whole directory is rmtree'd at run end (clear_sim_registry); a startup
# sweep (set_sim_registry) clears any directory orphaned by a prior `kill -9`.
# --------------------------------------------------------------------------- #
_REGISTRY_ENV_VAR = 'PYBNF_SIM_REGISTRY'


def _registry_path(run_id):
    """Node-local registry directory path for ``run_id`` (sanitised to a safe
    path component). Uses this host's own tempdir, so the same run_id resolves to
    a distinct, node-local directory on every machine."""
    safe = re.sub(r'[^A-Za-z0-9._-]', '_', str(run_id))
    return os.path.join(tempfile.gettempdir(), f'pybnf_sims_{safe}')


def _registry_dir():
    """This process's node-local registry directory (created on demand), or None
    if the registry is disabled (``PYBNF_SIM_REGISTRY`` unset). The env var is the
    single source of truth -- set by pybnf.main() and inherited by locally-spawned
    dask workers -- so workers need no broadcast to find the same directory."""
    run_id = os.environ.get(_REGISTRY_ENV_VAR)
    if not run_id:
        return None
    path = _registry_path(run_id)
    try:
        os.makedirs(path, exist_ok=True)
    except OSError:
        logger.debug('Could not create sim registry %s', path, exc_info=True)
        return None
    return path


def set_sim_registry(run_id):
    """Enable the live-sim registry for this run (called once by pybnf.main()).

    Sets ``PYBNF_SIM_REGISTRY`` so locally-spawned dask workers inherit it, sweeps
    stale registry directories from previous ``kill -9``'d runs, and creates this
    run's directory up front.
    """
    os.environ[_REGISTRY_ENV_VAR] = str(run_id)
    _sweep_stale_sim_registries()
    _registry_dir()


def _register_sim(pgid):
    """Record a running sim's process group; best-effort, never blocks the sim."""
    d = _registry_dir()
    if d:
        try:
            # 'x': the PGID is the filename, and concurrent workers can't clobber.
            open(os.path.join(d, str(pgid)), 'x').close()
        except OSError:
            pass


def _deregister_sim(pgid):
    """Drop a finished sim's process group from the registry; best-effort."""
    d = _registry_dir()
    if d:
        try:
            os.remove(os.path.join(d, str(pgid)))
        except OSError:
            pass


def reap_active_sims():
    """SIGKILL every process group recorded in this node's registry, returning the
    PGIDs killed. Called from pybnf.main()'s finally on every exit -- a no-op on
    normal completion (finished sims have deregistered). Already-dead groups
    (ProcessLookupError) and non-PGID filenames are skipped."""
    d = _registry_dir()
    if not d:
        return []
    reaped = []
    for name in os.listdir(d):
        try:
            pgid = int(name)
        except ValueError:
            continue  # not a PGID entry
        try:
            os.killpg(pgid, signal.SIGKILL)
            reaped.append(pgid)
        except ProcessLookupError:
            pass  # already gone
        except OSError:
            logger.debug('Could not kill sim process group %d', pgid, exc_info=True)
        try:
            os.remove(os.path.join(d, name))
        except OSError:
            pass
    return reaped


def clear_sim_registry():
    """Remove this run's registry directory and disable the registry (called at
    normal run end so the directory does not linger in tempdir)."""
    d = _registry_dir()
    if d:
        shutil.rmtree(d, ignore_errors=True)
    os.environ.pop(_REGISTRY_ENV_VAR, None)


def _sweep_stale_sim_registries(max_age_seconds=86400):
    """Remove ``pybnf_sims_*`` directories older than ``max_age_seconds`` (default
    1 day) -- registries orphaned by a previous ``kill -9`` that bypassed
    clear_sim_registry. The age guard ensures a concurrent run's registry is never
    touched. Best-effort housekeeping; failures are ignored."""
    tmp = tempfile.gettempdir()
    try:
        entries = os.listdir(tmp)
    except OSError:
        return
    now = time.time()
    for name in entries:
        if not name.startswith('pybnf_sims_'):
            continue
        path = os.path.join(tmp, name)
        try:
            if os.path.isdir(path) and now - os.path.getmtime(path) > max_age_seconds:
                shutil.rmtree(path, ignore_errors=True)
        except OSError:
            pass


def run_subprocess(cmd, timeout, stdout=None, stderr=None, input=None, env=None):
    """
    Run a subprocess with process-group-based cleanup on timeout.

    Uses start_new_session=True so that on timeout, the entire process group
    (including any grandchild processes) is killed via os.killpg(). This prevents
    zombie processes when e.g. run_network spawns children that outlive the parent.

    On Windows, falls back to proc.kill() (no process group support).

    :param cmd: Command to run (list of strings)
    :param timeout: Timeout in seconds, or None for no timeout
    :param stdout: File object or subprocess constant for stdout
    :param stderr: File object or subprocess constant for stderr
    :param input: Bytes to send to stdin, or None
    :param env: Optional environment overrides
    :raises CalledProcessError: If the subprocess exits with non-zero return code
    :raises TimeoutExpired: If the subprocess exceeds the timeout
    :return: stdout bytes if stdout=PIPE, else None
    """
    use_pgid = (os.name != 'nt')
    proc = Popen(cmd, stdout=stdout, stderr=stderr,
                 stdin=PIPE if input is not None else None,
                 start_new_session=use_pgid,
                 env=_subprocess_env(cmd, env))
    # Record the sim's process group so an aborting fit can reap it (see the
    # registry block above). getpgid can race a sim that exits immediately.
    pgid = None
    if use_pgid:
        try:
            pgid = os.getpgid(proc.pid)
        except ProcessLookupError:
            pgid = None
    if pgid is not None:
        _register_sim(pgid)
    try:
        try:
            stdout_data, _ = proc.communicate(input=input, timeout=timeout)
        except BaseException:
            # Any interruption -- TimeoutExpired, KeyboardInterrupt, task
            # cancellation -- must take the whole detached sim process group down
            # with it, so a sim never outlives the call that launched it.
            # (Previously only TimeoutExpired was handled, orphaning the sim on
            # every other interruption.)
            if pgid is not None:
                try:
                    os.killpg(pgid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            else:
                proc.kill()
            proc.wait()
            raise
    finally:
        if pgid is not None:
            _deregister_sim(pgid)
    if proc.returncode != 0:
        raise CalledProcessError(proc.returncode, cmd)
    return stdout_data


class Model:
    """
    An abstract class representing an executable model
    """

    #: Off-diagonal cross-product pruning (#484, ADR-0069): the set of *full*
    #: output suffixes (``action suffix + condition suffix``) that some consumer --
    #: the scored objective, a constraint, or a postprocessing script -- actually
    #: reads, or ``None`` to disable pruning. Under edition-2 Mechanism A (ONE model
    #: + ``condition:`` perturbations) a model runs every action under every condition
    #: mutant, but only the diagonal ``(action, its own condition)`` pairs are scored;
    #: when this set is populated (by :meth:`Configuration._compute_emit_suffixes`,
    #: attached to the runtime models in ``algorithms.base._initialize_models``), the
    #: backend ``execute`` skips any pair not in it, so N experiments × M conditions
    #: cost N simulations instead of N×(M+1). ``None`` (the default -- legacy jobs,
    #: non-edition-2, or a model whose actions are not cleanly separable) is a no-op:
    #: :meth:`_emit_skip` never skips, so behaviour is byte-identical. A superset of the
    #: gradient path's ``_scored_suffixes`` (which gates *sensitivity computation*, not
    #: whether a simulation runs at all): a constraint-home suffix must be simulated but
    #: is not a scored gradient target.
    emit_suffixes = None

    #: The condition suffix the current ``execute`` is running under ('' for the base
    #: wildtype run; a mutant's suffix on its copy). Folded onto each action's own suffix
    #: to key :attr:`emit_suffixes`. A class attribute so an ``object.__new__`` instance
    #: (test fakes, pickling) is safe. Mirrors ``_sensitivity_offset``.
    _emit_context_suffix = ''

    def _emit_skip(self, action_suffix):
        """Whether this ``(action, condition)`` pair is off every consumer's emit-set
        and can be skipped (#484). ``False`` (never skip) when :attr:`emit_suffixes` is
        unset -- the byte-identical legacy default -- so only an explicitly pruned model
        drops any pair.

        Only a **registered** action suffix (an experiment's own output, in
        ``self.suffixes``) is prunable. An intermediate phase of a multi-phase
        pre-equilibration block emits its own ``simulate`` line under an *unregistered*
        suffix (``<name>_preequil``, ADR-0052); that phase carries state into the measured
        phase and must always run, so it is never skipped -- the measured phase's own
        (registered) suffix is what the emit-set gates."""
        if self.emit_suffixes is None:
            return False
        if action_suffix not in {s[1] for s in getattr(self, 'suffixes', ())}:
            return False
        return (action_suffix + self._emit_context_suffix) not in self.emit_suffixes

    def copy_with_param_set(self, pset):
        """Returns a copy of the model with a new parameter set

        :param pset: A new parameter set
        :type pset: PSet
        :return: Model
        """
        raise NotImplementedError("copy_with_param_set is not implemented")

    def save(self, file_prefix, **kwargs):
        """
        Saves the model to file

        :return:
        """
        raise NotImplementedError("save is not implemented")

    def save_all(self, file_prefix):
        logger.warning(f'Model of type {type(self)} does not implement save_all(). Falling back to save()')
        self.save(file_prefix)

    def execute(self, folder, filename, timeout):
        """
        Executes the model, working in folder/filename, with a max runtime of timeout.
        Loads the resulting data, and returns a dictionary mapping suffixes to data objects. For model types without a
        notion of suffixes, the dictionary will contain one key mapping to one Data object

        :param folder: The folder to save to, eg 'Simulations/init22'
        :param filename: The name of the model file to create, not including the extension, eg 'init22'
        :param timeout: Maximum runtime in seconds
        :return: dict of Data
        """
        raise NotImplementedError("Subclasses of Model must override execute()")

    def add_action(self, action):
        raise PybnfError(f'Model type {type(self)} does not support adding actions')

    def get_suffixes(self):
        """
        Return a list of valid data suffixes to use in this model, including all combinations of action suffix +
        mutation name
        """
        raise NotImplementedError('Subclasses of Model must implement get_suffixes()')

    def add_mutant(self, mut_set):
        """
        Add a mutant to run along with this model
        :param mut_set: MutationSet that should be applied to this mutant
        :type mut_set: MutationSet
        :return:
        """
        try:
            self.mutants.append(mut_set)
        except AttributeError:
            raise PybnfError(f'Model type {type(self)} does not support adding mutations')


class BNGLModel(Model):
    """
    Class representing a BNGL model


    """

    def __init__(self, bngl_file, pset=None, suppress_free_param_error=False,
                 generate_network_options=None, text=None):
        """
        Loads the model from the given .bngl file

        :param bngl_file: str address of the bngl file
        :param pset: PSet to initialize the model with. Defaults to None
        :param suppress_free_param_error: If True, suppress the error that would occur if the model has no free
        parameters declared
        :param generate_network_options: Optional free-form BNGL options fragment (the
        ``generate_network`` conf key, #473) appended to the synthesized
        ``generate_network({overwrite=>1, <opts>})`` when the model carries no explicit
        ``generate_network`` line. None (default) yields the bare line.
        :param text: The model text, when the caller already holds it (the PEtab exporter).
        None (default) reads ``bngl_file``.
        """
        self.file_path = bngl_file
        # Model-scoped network-generation options (#473): read by
        # _synthesized_generate_network_line at every default site (__init__ here, and the
        # edition-2 add_action / pre-equilibration synthesis). An explicit model
        # generate_network line, captured below, always wins over this default.
        self.generate_network_options = generate_network_options
        self.name = re.sub(".bngl", "", self.file_path[self.file_path.rfind("/")+1:])
        self.suffixes = []  # list of 2-tuples (sim_type, prefix)
        self.bng_command = ''

        # Read the file, keeping a lone \r, which BNG2.pl does not read as a line break (#1097)
        if text is None:
            self.bngl_file_text = read_bngl_file(self.file_path)
        else:
            self.bngl_file_text = text

        # Scan the file's lines
        # Check for various things to fill out all of the following attributes needed for model writing
        self.generates_network = False
        self.generate_network_line = None
        self.seeded = False
        self.actions = []
        self.protocol = []
        self.mutants = []
        self.stochastic = False  # Update during parsing. Used to warn about misuse of 'smoothing'
        self.has_observables = False
        # Every action this scan reads from the model file, as ``(line number, code)``: the
        # 1-based number of its first physical line, and the statement with its comment,
        # continuations and line index removed and its whitespace collapsed. ``hand_written_actions``
        # holds what ``self.actions`` holds (every action but the directives below);
        # ``generate_network_lines`` the ``generate_network`` lines. Read by the edition-2 rule
        # (require_no_protocol_actions, #969) and by the PEtab exporter.
        self.hand_written_actions = []
        self.generate_network_lines = []
        # Two kinds of directive line the edition-2 rule refuses although the scan keeps them as
        # directives, in the same ``(line number, code)`` form: a directive line that holds more
        # than its one call (BNG2.pl runs the rest as code), and ``setModelName``, which renames
        # the files BioNetGen writes, so PyBNF cannot find them.
        self.compound_directive_lines = []
        self.set_model_name_lines = []
        # A statement still continued with a ``\`` when the file ends, as ``(line number, code)``:
        # the scan never reads it, while BNG2.pl's reader removes the ``\`` and runs the
        # statement. The edition-2 rule refuses it, since it could not otherwise check it (#969
        # review).
        self.unterminated_continuation_lines = []
        # The indices of the ``setOption``-family lines that carry a line index, which the model
        # text keeps with the index removed: outside a block BNG2.pl does not strip it, and
        # would skip the line (#963).
        self.indexed_directive_line_indices = set()
        param_names_set = set()
        self.split_line_index = None  # for insertion of free parameters
        # The physical lines as BNG2.pl reads them: split at \n only, so a U+2028, \v or other
        # character str.splitlines() breaks at stays in its comment, and refused outside one
        # (#1097).
        try:
            raw_lines = split_lines(self.bngl_file_text)
        except LineBreakCharacterError as exc:
            raise ModelError(exc.message) from None
        all_lines = [x.strip() for x in raw_lines]
        skip_lines = set()  # Indices of lines that should not go into self.model_lines
        protocol_lines = set()  # The subset of skip_lines that belongs to a protocol block

        in_action_block = False
        in_protocol_block = False
        in_no_block = True
        in_observables_block = False
        continuation = ''
        continuation_raw = ''
        continuation_indices = set()
        for i, rawline in enumerate(all_lines):
            commenti = rawline.find('#')
            line = rawline if commenti == -1 else rawline[:commenti]

            if re.match(r'^\s*$', line):
                # Blank or comment. Handle before continuation
                if in_action_block:
                    # Keep it in the actions block
                    self.actions.append(rawline)
                    skip_lines.add(i)
                elif in_protocol_block:
                    self.protocol.append(rawline)
                    skip_lines.add(i)
                    protocol_lines.add(i)
                continue

            # Handle case where '\' is used to continue on the next line
            line = continuation + line
            rawline = continuation_raw + rawline
            indices = continuation_indices.union({i})  # The set of indices that are all part of this line due to continuation
            continuation = ''
            continuation_raw = ''
            continuation_indices = set()
            continue_match = re.search(r'\\\s*$', line)
            if continue_match:
                # This line continues on the next line
                continuation = line[:continue_match.start()]
                continuation_raw = rawline + '\n'
                continuation_indices = indices
                continue

            # Find every item matching [alphanumeric]__FREE
            params = re.findall(r'[A-Za-z_]\w*__FREE', line)
            for p in params:
                param_names_set.add(p)

            # The line as a statement: where an action can stand (an actions or protocol block,
            # or outside every block), with its line index removed, as BNG2.pl removes it (#963).
            # Inside any other block a leading number belongs to that block (a numbered
            # reaction rule or species), so it is left alone there.
            statement = line.strip()
            if in_action_block or in_no_block or in_protocol_block:
                statement = _strip_action_line_index(statement)
                _refuse_unreadable_action_math(statement, min(indices) + 1, bngl_file)

            # Make sure setOption (if present) doesn't get passed to the actions block
            if re.match(r'(setOption|setModelName|substanceUnits|version)', statement):
                if statement != line.strip():
                    self.indexed_directive_line_indices.add(min(indices))
                if in_action_block or in_no_block:
                    read_as = (min(indices) + 1, ' '.join(statement.split()))
                    if re.match(r'setModelName\b', statement):
                        self.set_model_name_lines.append(read_as)
                    elif not _is_single_directive_call_as_read(statement, raw_lines, indices):
                        self.compound_directive_lines.append(read_as)
                continue

            # Check if this is the 'begin parameters' line
            if re.match(r'begin\s+parameters', line.strip()):
                # Generate index into self.model_lines based on i and number of skipped lines (probably 0 at this point)
                self.split_line_index = i + 1 - len(skip_lines)

            # "begin model" doesn't work like a regular block, so escape before we start handling blocks.
            if re.match(r'(begin|end)\s+model', line.strip()):
                continue

            if re.match(r'begin\s+actions', line.strip()):
                in_action_block = True
                in_no_block = False
                skip_lines.update(indices)
                continue
            elif re.match(r'end\s+actions', line.strip()):
                in_action_block = False
                in_no_block = True
                skip_lines.update(indices)
                continue

            if re.match(r'begin\s+protocol', line.strip()):
                in_protocol_block = True
                in_no_block = False
                skip_lines.update(indices)
                protocol_lines.update(indices)
                continue
            elif re.match(r'end\s+protocol', line.strip()):
                in_protocol_block = False
                in_no_block = True
                skip_lines.update(indices)
                protocol_lines.update(indices)
                continue

            if in_protocol_block:
                skip_lines.update(indices)
                protocol_lines.update(indices)
                self.protocol.append(_strip_action_line_index(rawline))
                continue

            # To keep track of whether we're in no block, which counts as an action block, check for
            # begin and end keywords
            if re.match(r'begin\s+[a-z][a-z\s]*', line.strip()):
                in_no_block = False
                if re.match(r'begin\s+observables', line.strip()):
                    in_observables_block = True
            elif in_observables_block:
                if re.match(r'end\s+observables', line.strip()):
                    in_observables_block = False
                else:
                    self.has_observables = True

            if in_action_block or in_no_block:
                skip_lines.update(indices)
                action_suffix = self._get_action_suffix(statement)
                if action_suffix is not None:
                    self.suffixes.append(action_suffix)
                # The statement as a message shows it: first line number, whitespace collapsed.
                read_as = (min(indices) + 1, ' '.join(statement.split()))

                if re.match('generate_network', statement):
                    self.generates_network = True
                    self.generate_network_line = statement
                    self.generate_network_lines.append(read_as)
                    if not _is_single_directive_call_as_read(statement, raw_lines, indices):
                        self.compound_directive_lines.append(read_as)
                    continue
                if re.search('simulate_((ode)|(ssa)|(pla))', line) or re.search(
                        '(simulate|parameter_scan|bifurcate).*method=>(\'|")((ode)|(ssa)|(pla)|(protocol))("|\')', line):
                    self.generates_network = True  # in case there is no "generate_network" command present
                if re.search('simulate_((nf)|(ssa)|(pla))', line) or re.search(
                        '(simulate|parameter_scan|bifurcate).*method=>(\'|")'
                        '((nf)|(nf_reject)|(nfsim)|(rm)|(rulemonkey)|(nf_exact)|(ssa)|(pla))("|\')', line):
                    self.stochastic = True
                if re.search(r'seed=>\d+', line):
                    self.seeded = True
                self.actions.append(_strip_action_line_index(rawline))
                self.hand_written_actions.append(read_as)

            if re.match(r'end\s+[a-z][a-z\s]*', line.strip()):
                in_no_block = True

        if continuation_indices:
            self.unterminated_continuation_lines.append(
                (min(continuation_indices) + 1, ' '.join(continuation.split())))
        if self.split_line_index is None:
            raise ModelError("'begin parameters' not found in BNGL file")
        # A line that continues the one above it (after a trailing \) keeps its leading
        # whitespace. BNG2.pl appends it as written, so "K\" then "   100" is K = 100 while
        # "K\" then "100" is K100. The model text written for a simulator, and the parameters
        # block that the network-free backend and the bind-by-id rewrite read from these lines,
        # must join the way the file does (#1095).
        continuation_lines = {j for _, first, last in logical_line_spans(raw_lines)
                              for j in range(first + 1, last + 1)}
        self.model_lines = [
            _strip_action_line_index(all_lines[i]) if i in self.indexed_directive_line_indices
            else raw_lines[i].rstrip() if i in continuation_lines
            else all_lines[i]
            for i in range(len(all_lines)) if i not in skip_lines]
        # The indices (into ``split_lines(bngl_file_text)``) of every line this scan read as
        # an action or as an actions-block delimiter -- the ``begin actions`` block and the
        # loose lines outside any block alike, ``generate_network`` included, ``setOption``
        # and its siblings excluded (those stay in ``model_lines``). The PEtab exporter
        # removes exactly these lines, so it drops what the fitter reads as actions and
        # nothing else (#900); under edition 2 that is at most the network definition, which it
        # writes back (#969). Protocol lines are not actions and are left out.
        self.action_line_indices = frozenset(skip_lines - protocol_lines)
        # How many of ``self.suffixes`` the model file itself registers; the configuration's
        # actions (an experiment, a time_course / param_scan key) are appended after them. Two
        # file actions that share a suffix are BNG2.pl's own business -- the last one written is
        # the output, on every backend -- while a configuration action that reuses a suffix is
        # refused (pybnf.output_keys.refuse_duplicate_action_suffixes, #850).
        self.file_suffix_count = len(self.suffixes)
        if self.generates_network and self.generate_network_line is None:
            self.generate_network_line = self._synthesized_generate_network_line()

        # The full ``begin parameters`` namespace: every parameter id, in source
        # order. Distinct from ``param_names`` (the legacy ``__FREE`` tokens scanned
        # above): a new-era (edition >= 2) config free parameter binds to a model
        # parameter *by id* (ADR-0034), the same contract the SBML backend uses
        # (``param_names`` = species + globals), so bind-by-id and its typo check
        # resolve against this set rather than the marker tokens. Read with the one
        # parameters-block reader (pybnf._bngl_parameters) that the in-process bngsim NF
        # backend also uses, so the exposed namespace is exactly what the engine binds; a
        # test pins the two together. It is read here from the file's own lines, so a line
        # that defines no parameter is refused with its line number (#1095).
        try:
            self.model_param_names = tuple(d.name for d in parameter_definitions(raw_lines))
        except ParameterLineError as exc:
            raise ModelError(exc.message) from None

        if len(param_names_set) == 0 and not suppress_free_param_error:
            raise ModelError(f"No free parameters found in model {bngl_file}. Your model file needs to include variable names "
                             "that end in '__FREE' to tell BioNetFit which parameters to fit.")

        # Save model_params as a sorted tuple
        param_names_list = list(param_names_set)
        param_names_list.sort()
        self.param_names = tuple(param_names_list)

        if pset:
            # If this model is to be initialized with a PSet, check that it has the correct parameter names
            if pset.keys_to_string() != '\t'.join(self.param_names):
                raise ValueError('Parameter names in the PSet do not match those in the Model')

        self.param_set = pset

    # Why a model may carry no protocol, by where the model is being read (#969, ADR-0152).
    _PROTOCOL_ACTION_REASONS = {
        'conf': (
            "In an edition-2 job the model file defines the model and the conf defines the "
            "protocol, so a BNGL model's actions may be only the model declarations "
            "generate_network, setOption, substanceUnits and version. PyBNF would run any other "
            "action ahead of every "
            "experiment, where what it does depends on the action, the experiment's method and "
            "the backend."),
        'petab': (
            "In a PEtab problem the tables define the protocol and the model file only the "
            "model, so an imported BNGL model's actions may be only the model declarations "
            "generate_network, setOption, substanceUnits and version. The imported job would run "
            "any other "
            "action ahead of every experiment."),
    }
    _PROTOCOL_ACTION_REMEDIES = {
        'conf': "Move a setParameter or setConcentration into a 'condition:' line",
        'petab': "Move a setParameter or setConcentration into the PEtab condition table",
    }

    def require_no_protocol_actions(self, model_file=None, where='conf', note=None):
        """Refuse a model file whose actions are more than a network definition (#969).

        The edition-2 rule, shared by the fit (``config._load_experiments``, for a model that
        ``experiment:`` lines simulate), the PEtab export (``clean_model_for_petab``) and the
        PEtab import (``import_job``): of the actions this scan read from the file -- in
        ``begin actions`` or loose outside every block -- only ``generate_network``,
        ``setOption``, ``substanceUnits`` and ``version`` may remain, each as the one call on
        its line. Anything else raises a :class:`PybnfError` naming the file and each offending
        line: a protocol action, a directive line that carries more than its call (BNG2.pl runs
        the rest as code), ``setModelName`` (it renames the files BioNetGen writes), and a
        statement still continued with ``\\`` when the file ends (BNG2.pl runs it; the scan
        never reads it).
        ``where`` is ``'conf'`` (a job's conf defines the protocol) or ``'petab'`` (a PEtab
        problem's tables do); ``model_file`` defaults to ``file_path``; ``note``, if given, ends
        the message.
        """
        offending = sorted(self.hand_written_actions + self.compound_directive_lines
                           + self.set_model_name_lines + self.unterminated_continuation_lines)
        if not offending:
            return
        shown = offending[:10]
        lines = '; '.join(f'line {number}: {code}' for number, code in shown)
        if len(offending) > len(shown):
            lines += f'; and {len(offending) - len(shown)} more'
        why = []
        # A continued directive that is one plain call as the scanner joins it, but not as
        # BNG2.pl's reader joins it (``_bng2_statement``): it gets that reason alone.
        rejoined = [number for number, code in self.compound_directive_lines
                    if _is_single_directive_call(code)]
        # A directive whose only fault is a space before its ``;`` runs nothing after the call:
        # BNG2.pl does not read the line as a call at all, so it gets that reason instead.
        spaced = [number for number, code in self.compound_directive_lines
                  if re.fullmatch(r'\s+;', _directive_call_tail(code) or '')]
        # A directive that is one call, correctly ended, but whose arguments are not plain
        # values: BNG2.pl evaluates them as Perl, so they can run code.
        coded = [number for number, code in self.compound_directive_lines
                 if number not in spaced and number not in rejoined
                 and _directive_call_tail(code) is not None
                 and re.fullmatch(r';?\s*', _directive_call_tail(code))]
        compound = [number for number, _ in self.compound_directive_lines
                    if number not in spaced and number not in coded and number not in rejoined]
        if compound:
            numbers = ', '.join(str(number) for number in compound)
            why.append(
                f"A directive must be the only statement on its line, with nothing after its "
                f"call but a comment: BNG2.pl runs the rest of the line as code (line "
                f"{numbers}).")
        if coded:
            numbers = ', '.join(str(number) for number in coded)
            why.append(
                f"A directive's arguments must be plain values -- numbers and quoted text with no "
                f"quote or backslash inside, separated by ',' or '=>' and grouped in {{...}} or "
                f"[...], with a name only as a key before '=>': BNG2.pl evaluates them as Perl "
                f"code (line {numbers}).")
        if spaced:
            numbers = ', '.join(str(number) for number in spaced)
            why.append(
                f"BNG2.pl reads a directive as a call only when a ';' after it follows its "
                f"closing parenthesis directly: it skips any other such line outside every "
                f"block, where the setOption family stays, and aborts on it inside one (line "
                f"{numbers}).")
        if rejoined:
            numbers = ', '.join(str(number) for number in rejoined)
            why.append(
                f"BNG2.pl joins a line continued with '\\' to the next line as it stands, "
                f"indentation included, and ends the directive at a blank or comment line, so "
                f"it does not read this directive as the call shown: continue a directive only "
                f"between its arguments, with no blank or comment line inside it (line "
                f"{numbers}).")
        if self.unterminated_continuation_lines:
            numbers = ', '.join(str(number) for number, _ in self.unterminated_continuation_lines)
            why.append(
                f"The file ends while a line continued with '\\' is still continued: BNG2.pl "
                f"removes the '\\' and runs the statement, but PyBNF does not read it, so this "
                f"check cannot see it and the fit would not run it. Delete the '\\' (line "
                f"{numbers}).")
        if self.set_model_name_lines:
            numbers = ', '.join(str(number) for number, _ in self.set_model_name_lines)
            why.append(
                f"setModelName is refused too (line {numbers}): PyBNF names the model's output "
                f"files itself, and a renamed model writes them where PyBNF does not look. "
                f"Delete it.")
        raise PybnfError(
            f"Model file '{model_file or self.file_path}' carries BNGL actions that are not "
            f"network-definition directives -- {lines}. {self._PROTOCOL_ACTION_REASONS[where]} "
            + ''.join(f'{sentence} ' for sentence in why)
            + f"{self._PROTOCOL_ACTION_REMEDIES[where]} (or into the model's parameters or seed "
            f"species), and delete leftover simulate, parameter_scan, write* and other actions "
            f"(#969)." + (f' {note}' if note else ''))

    @staticmethod
    def _get_action_suffix(line):
        sim_match = re.match("(simulate|parameter_scan)", line.strip())
        if sim_match:
            act_type = sim_match.group(1)
            match = re.search(r"""suffix\s*=>\s*['"](.*?)['"]\s*[,}]""", line)
            if match is not None:
                return act_type, match.group(1)
        return None

    def copy_with_param_set(self, pset):
        """
        Returns a copy of this model containing the specified parameter set.

        :param pset: A PSet object containing the parameters for the new instance
        :type pset: PSet
        :return: BNGLModel
        """
        # Check that the PSet has definitions for the right parameters for this model
        if not set(pset.keys()) >= set(self.param_names):
            raise PybnfError(f'Parameter names in the PSet do not match those in the Model\n{pset.keys()}\n{self.param_names}')

        # Legacy must-fit completeness check: every declared __FREE token should be in
        # the pset (a shared multi-model pset legitimately carries more). A new-era
        # model (ADR-0034) declares no __FREE markers -- its free parameters bind by id
        # and come from the conf -- so there is no must-fit set to be missing, and this
        # warning would fire on every evaluation; gate it on param_names being present.
        if self.param_names and set(pset.keys()) != set(self.param_names):
            logger.warning(f'Model {self.name} does not contain all defined free parameters')

        newmodel = copy.deepcopy(self)
        newmodel.param_set = pset
        return newmodel

    def model_text(self, gen_only=False):
        """
        Returns the text of a runnable BNGL file, which includes the contents of the original BNGL file, and also values
        assigned to each __FREE parameter, as determined by this model's PSet

        :return: str
        """

        # Check that the model has an associated PSet
        if self.param_set is None:
            raise ModelError('Must assign a PSet to the model before calling model_text()')

        if len(self.actions) == 0:
            raise ModelError("No actions found in model")

        # Generate the text associated with defining __FREE parameter values
        param_text_lines = [f'{k} {str(self.param_set[k])}' for k in self.param_names]

        # New-era bind-by-id (ADR-0034): a free parameter named like a real parameter id
        # (no __FREE marker) overrides that parameter's value *in place* in the
        # parameters block -- the same value the in-process backend would set via
        # set_param -- rather than injecting a duplicate definition. A legacy pset holds
        # only __FREE tokens, which are disjoint from the parameter ids
        # (model_param_names), so this branch never fires for a legacy job and leaves its
        # output byte-identical.
        model_param_names = getattr(self, 'model_param_names', ())
        bind_by_id = {k: self.param_set[k] for k in self.param_set.keys()
                      if k in model_param_names and k not in self.param_names}
        source_lines = (self._override_param_block_values(self.model_lines, bind_by_id)
                        if bind_by_id else self.model_lines)

        # Insert the generated text at the correct point within the text of the model
        if gen_only:
            action_lines = [
                'begin actions\n',
                self.generate_network_line + '\n',
                'end actions'
            ]
        else:
            action_lines = ['begin actions\n']
            if self.generates_network:
                action_lines.append(self.generate_network_line)
            action_lines += self.actions + ['end actions']

        protocol_lines = []
        if self.protocol:
            protocol_lines = ['begin protocol\n'] + self.protocol + ['end protocol\n']

        all_lines = \
            source_lines[:self.split_line_index] + \
            param_text_lines + \
            source_lines[self.split_line_index:] + \
            protocol_lines + \
            action_lines

        return '\n'.join(all_lines) + '\n'

    @staticmethod
    def _override_param_block_values(model_lines, overrides):
        """A copy of ``model_lines`` with each ``begin parameters`` definition whose id
        is in ``overrides`` rewritten to ``<id> <value>`` (new-era bind-by-id, ADR-0034).

        Only the parameters block is touched; every other line passes verbatim. The
        definitions are found with the one parameters-block reader
        (:func:`pybnf._bngl_parameters.parameter_definitions`) that gives
        ``model_param_names``, so an override keyed by one of those ids rewrites the
        definition that declares it. The rewritten line replaces the whole definition:
        its index, label, expression or nominal value and comment, and the physical lines
        a ``\\`` continued it onto, which would otherwise be left behind as lines of their
        own (#1095)."""
        rewrite = {d.first: d for d in parameter_definitions(model_lines, numbered=False)
                   if d.name in overrides}
        out = []
        i = 0
        while i < len(model_lines):
            d = rewrite.get(i)
            if d is None:
                out.append(model_lines[i])
                i += 1
            else:
                out.append(f'{d.name} {str(overrides[d.name])}')
                i = d.last + 1
        return out

    def save(self, file_prefix, gen_only=False, pset=None):
        """
        Saves a runnable BNGL file of the model, including definitions of the __FREE parameter values that are defined
        by this model's pset, to the specified location.

        :param file_prefix: str, path where the file should be saved
        :param gen_only: bool, output model with only generate_network action if True
        """

        # Call model_text(), then write the output to the file.
        if self.param_set is None:
            self.param_set = pset

        text = self.model_text(gen_only)
        text = _stage_and_rewrite_tfun_files(
            text,
            os.path.dirname(self.file_path),
            os.path.dirname(file_prefix),
        )
        with open(file_prefix + '.bngl', 'w') as f:
            f.write(text)

    def save_all(self, file_prefix):
        """
        Saves BNGL files of the original model and all mutants
        :param file_prefix:
        """
        self.save(file_prefix)
        for mut in self.mutants:
            mut_model = self._get_mutant_model(mut)
            mut_model.save(file_prefix+mut.suffix)

    def execute(self, folder, filename, timeout, with_mutants=True):
        """

        :param folder: Folder in which to do all the file creation
        :return: Data object
        """
        # Create the modified BNGL file
        file = f'{folder}/{filename}'
        self.save(file)

        # Run BioNetGen
        cmd = [self.bng_command, f'{file}.bngl', '--outdir', folder]
        log_file = f'{file}.log'
        if os.name == 'nt':  # Windows
            # Explicitly call perl because the #! line in BNG2.pl is not supported.
            cmd = ['perl'] + cmd
        with open(log_file, 'w') as lf:
            run_subprocess(cmd, timeout=timeout, stdout=lf, stderr=STDOUT)

        # Load the data file(s)
        ds = self._load_simdata(folder, filename)

        if with_mutants:
            for mut in self.mutants:
                # Inefficient iteration over PSet to build the mutant one, but hopefully not performance-critical
                logger.debug(f'Working on mutant {mut.suffix}')
                mut_model = self._get_mutant_model(mut)
                mut_data = mut_model.execute(folder, filename+mut.suffix, timeout, with_mutants=False)
                for suff in mut_data:
                    ds[suff + mut.suffix] = mut_data[suff]
                logger.debug(f'Finished mutant {mut.suffix}')
        return ds

    def _get_mutant_model(self, mut):
        """
        Creates a copy of the model, with the parameter set changed as specified by MutationSet mut
        :param mut: The MutationSet to apply

        A ``condition:`` may perturb a **fixed** model parameter, not only a fit-vector
        (free) one (ADR-0027) -- e.g. a knockout ``MEK1_0 = 0`` or an isoform-ablation
        ``b2 = 0`` on a parameter held at its nominal. ``param_set`` carries only the free
        parameters, so a fixed target is seeded here and written into the emitted mutant
        BNGL by :meth:`copy_with_param_set` -> ``model_text`` (``_override_param_block_values``
        rewrites its line by id). An absolute ``=`` needs no base; a relative op on a fixed
        param is refused here (this text-emitting path does not resolve the nominal -- use an
        absolute value or declare the parameter free; the bngsim execute path resolves it).
        """
        # The original PSet fit-vector snapshot, kept distinct from ``params`` (which
        # accumulates the mutations + any fixed-target seed below): a parameter-reference
        # perturbation (ADR-0076) resolves against the fit vector, not an intermediate
        # mutated model value, so it reads this snapshot, not ``params``.
        param_values = {p.name: p.value for p in self.param_set}
        params = dict(param_values)
        settable = self._settable_names()
        for mi in mut:
            if not (mi.name in settable or mi.name in param_values
                    or getattr(mi, 'is_species', False)):
                raise unmatched_target_error(mut, mi, self.name, 'parameter')
            if mi.name in params:
                base = params[mi.name]
            elif getattr(mi, 'is_species', False):
                base = None  # mutate() raises the species-inline-only error (ADR-0052)
            elif mi.operation == '=':
                base = None  # absolute set ignores the base -- no nominal needed
            else:
                raise PybnfError(
                    f"Condition perturbs fixed parameter '{mi.name}' with relative operator "
                    f"'{mi.operation}'; the BNGL-emit path cannot resolve its nominal. Use an "
                    f"absolute '=' value, or declare '{mi.name}' as a free parameter.")
            params[mi.name] = mi.mutate(base, param_values)
        mut_param_list = [FreeParameter(pname, 'var', params[pname], None, value=params[pname], bounded=False)
                          for pname in params]
        mut_pset = PSet(mut_param_list)
        mut_model = self.copy_with_param_set(mut_pset)
        return mut_model

    def _settable_names(self):
        """The names a mutation of this model can set."""
        return set(getattr(self, 'model_param_names', ())) | set(getattr(self, 'param_names', ()))

    def _load_simdata(self, folder, filename):
        """
        Function to load simulation data after executing all simulations for an evaluation

        Returns a nested dictionary structure.  Top-level keys are model names and values are
        dictionaries whose keys are action suffixes and values are Data instances

        :return: dict of Data
        """
        ds = {}
        for suff in self.suffixes:
            if suff[0] == 'simulate':
                data_file = f'{folder}/{filename}_{suff[1]}.gdat'
                data = Data(file_name=data_file)
            else:  # suff[0] == 'parameter_scan'
                data_file = f'{folder}/{filename}_{suff[1]}.scan'
                data = Data(file_name=data_file)
            ds[suff[1]] = data
        return ds

    def _synthesized_generate_network_line(self):
        """The default ``generate_network`` action synthesized when the model carries no
        explicit one (the edition-2 surface strips the ``begin actions`` block).

        Bare ``generate_network({overwrite=>1})`` unless a model-scoped ``generate_network``
        conf option (#473) supplies caps -- ``max_stoich`` / ``max_agg`` / ``max_iter`` ... --
        which are injected inside the braces as ``generate_network({overwrite=>1, <opts>})``.
        Without the option a model whose reaction network is finite only under a stoichiometry
        cap would synthesize an *unbounded* network (a silent hang); with it, the job config
        expresses the cap that the stripped actions block used to carry. An explicit
        ``generate_network`` line in the model always wins -- it is captured in ``__init__``
        before any default fires, so this is only ever the fill-in for a model that has none."""
        opts = (self.generate_network_options or '').strip().strip(',').strip()
        if opts:
            return 'generate_network({overwrite=>1,%s})' % opts
        return 'generate_network({overwrite=>1})'

    def add_action(self, action):
        """Append a config-file action as a BNGL action string.

        Translates a :class:`TimeCourse` or :class:`ParamScan` object into a
        BNGL action line and appends it to the model's action list.  Only a
        subset of BioNetGen arguments are supported here; for full control,
        write actions in the BNGL file's ``begin actions`` block instead.
        """
        if isinstance(action, (TimeCourse, ParamScan)) and getattr(action, 'preequilibrate', False):
            # New-era pre-equilibration (ADR-0052, #440; #474): this is the MEASURED phase of a
            # two-phase protocol. Emit the whole block (reset -> pre-equil perturbations ->
            # unmeasured equilibration -> intervention perturbations -> measurement), registering
            # ONLY the measurement suffix, then return -- the standard reset+line+suffix tail
            # below does not apply (it would inject a reset BETWEEN the phases, breaking
            # carry-over). The measured phase is a time course OR a dose-response scan (#474).
            self._append_preequilibration_actions(action)
            return
        if isinstance(action, TimeCourse):
            line = self._timecourse_line(action)
        elif isinstance(action, ParamScan):
            line = self._paramscan_line(action)
        else:
            raise RuntimeError(f'Unknown action type {type(action)}')
        # Each config action is an experiment of its own, so it starts from the model as written
        # (#830, #831, #875) -- see _append_experiment_start. An NF model must still not force
        # network generation (its reaction network is unbounded and cannot be generated), which
        # routes an NF experiment to the pure network-free bridge (writeXML -> BngsimNfModel).
        is_nf = getattr(action, 'method', None) == 'nf'
        self._append_experiment_start()
        self.actions.append(line)
        if not is_nf:
            self.generates_network = True
            if self.generate_network_line is None:
                self.generate_network_line = self._synthesized_generate_network_line()
        # Re-derive the stochastic flag from the synthesized action's method (#471): the
        # edition-2 surface has no ``begin actions`` block for __init__ to scan, so a
        # ``method: ssa``/``nf`` experiment would otherwise leave the model flagged
        # non-stochastic and trip a spurious ``smoothing`` warning.
        if getattr(action, 'method', None) in STOCHASTIC_METHODS:
            self.stochastic = True
        self.suffixes.append((action.bng_codeword, action.suffix))

    def _append_experiment_start(self):
        """Emit the lines that make the next synthesized experiment start from the model as
        written, whatever the experiments before it did (#830, #831, #875; ADR-0151).

        PyBNF writes every experiment of a model into one action list, and BNGL actions carry
        their effects forward, so each experiment needs both halves of its state put back:

        * **Parameters.** ``saveParameters("<EXPERIMENT_START_LABEL>")`` before the first
          experiment records the parameters as the model file (and, for a condition run, its
          mutation) left them, the trial point's free parameters included;
          ``resetParameters("<EXPERIMENT_START_LABEL>")`` before every later experiment puts them
          back. Without it a pre-equilibration's inline condition, or the last dose of a
          BNG2.pl ``parameter_scan`` (which never restores the scanned parameter), stayed in
          force for every experiment written after it, so the order of the ``experiment:``
          lines changed the fit.
        * **Species.** ``resetConcentrations()`` returns to the seed species. No synthesized
          action redefines what it restores: a pre-equilibrated scan records its own snapshot
          under a label (:meth:`_append_preequilibration_actions`). It is emitted on the
          network-free path too: BioNetGen's ``simulate_nf`` reads its final state back into the
          model, and the bngsim network-free bridge keeps one live session, so without it an NF
          experiment continued from where the previous one stopped (#875).

        The first experiment's save comes after any hand-written action, so an edition-1
        ``begin actions`` block that sets a parameter before a legacy ``time_course`` still sets
        it for every synthesized experiment, as before. ``resetParameters`` precedes
        ``resetConcentrations`` so a seed species whose amount names a parameter is reseeded at
        the restored value."""
        save = f'saveParameters("{EXPERIMENT_START_LABEL}")'
        if save in self.actions:
            self.actions.append(f'resetParameters("{EXPERIMENT_START_LABEL}")')
        else:
            self.actions.append(save)
        self.actions.append('resetConcentrations()')

    @staticmethod
    def _timecourse_line(action):
        """The BNGL ``simulate(...)`` line for a :class:`TimeCourse` (shared by the ordinary
        and the pre-equilibration emission paths).

        A steady-state time course (ADR-0086, #521) emits ``steady_state=>1`` -- the same
        early-stop-on-``||dx/dt||`` primitive the unmeasured pre-equilibration phase uses
        (ADR-0052) -- with ``t_end`` as the max-time bound and a single output step, so the
        final row is the equilibrium the datum at ``time = inf`` is scored against."""
        # t_start renders as a bare int when integral (so the default 0 stays ``t_start=>0``),
        # else full precision; shared by the steady-state and fixed-endpoint forms below.
        _ts = float(action.t_start)
        ts_str = str(int(_ts)) if _ts.is_integer() else repr(_ts)
        if getattr(action, 'steady_state', 0):
            _te = float(action.time)
            te_str = str(int(_te)) if _te.is_integer() else repr(_te)
            return (f'simulate({{method=>"{action.method}",steady_state=>1,t_start=>{ts_str},'
                    f't_end=>{te_str},n_steps=>1,suffix=>"{action.suffix}",print_functions=>1'
                    f'{_nf_action_opts(action)}}})')
        if action.explicit_points is not None:
            # New-era explicit output points (ADR-0028): emit BioNetGen sample_times
            # so the gdat lands on exactly the data's time points. Covers BNG2.pl
            # (BNGAction.pm) and bngsim (parses the bracket list out of the action
            # text). BNG requires 3 or more sample times; explicit_points already
            # includes t=0, so a single positive data time still yields 2 -- guard
            # for the (rare) too-short grid with a clear message.
            if len(action.explicit_points) < 3:
                raise PybnfError(
                    f'The time_course action with suffix "{action.suffix}" has only '
                    f'{len(action.explicit_points)} explicit output time point(s) (including t=0), but '
                    "BioNetGen's sample_times requires 3 or more. Provide a data set with at least two "
                    'positive time points.')
            sample_times = ','.join(_format_bngl_number(p) for p in action.explicit_points)
            return (f'simulate({{method=>"{action.method}",t_start=>0,sample_times=>[{sample_times}],'
                    f'suffix=>"{action.suffix}",print_functions=>1{_nf_action_opts(action)}}})')
        # A non-zero t_start shifts the integration window (ADR-0028).
        return (f'simulate({{method=>"{action.method}",t_start=>{ts_str},t_end=>{action.time},'
                f'n_steps=>{action.stepnumber},suffix=>"{action.suffix}",print_functions=>1'
                f'{_nf_action_opts(action)}}})')

    @staticmethod
    def _paramscan_line(action, reset_conc=None):
        """The BNGL ``parameter_scan(...)`` line for a :class:`ParamScan` (shared by the ordinary
        and the pre-equilibration emission paths).

        ``reset_conc`` (when given) emits ``reset_conc=>N`` -- the pre-equilibration scan (#474)
        passes ``reset_conc=>1`` so each dose resets to the carried post-intervention state (the
        bngsim carried-state scan; the ordinary dose-response omits it and relies on BNG's
        default). A steady-state scan (ADR-0046) requests bngsim's KINSOL solve per dose via
        ``steady_state=>1``; ``ss_method=>"newton"`` is the only exposed method (KINSOL + parity
        fallback) and ``t_end`` is the max-time bound for that fallback."""
        rc = f'reset_conc=>{reset_conc},' if reset_conc is not None else ''
        if action.explicit_points is not None:
            # New-era explicit scan values (ADR-0028): emit par_scan_vals so the scan samples
            # exactly the data's swept-parameter values. par_min/par_max/n_scan_pts are
            # deliberately omitted -- when present BioNetGen ignores par_scan_vals (BNGAction.pm:
            # "defined min/max takes precedence").
            par_scan_vals = ','.join(_format_bngl_number(p) for p in action.explicit_points)
            ss = 'steady_state=>1,ss_method=>"newton",' if action.steady_state else ''
            return (f'parameter_scan({{parameter=>"{action.param}",method=>"{action.method}",'
                    f't_start=>0,t_end=>{action.time},{ss}{rc}par_scan_vals=>[{par_scan_vals}],'
                    f'log_scale=>{action.logspace},suffix=>"{action.suffix}",print_functions=>1'
                    f'{_nf_action_opts(action)}}})')
        return (f'parameter_scan({{parameter=>"{action.param}",method=>"{action.method}",'
                f't_start=>0,t_end=>{action.time},par_min=>{action.min},par_max=>{action.max},'
                f'n_scan_pts=>{action.stepnumber + 1},{rc}log_scale=>{action.logspace},'
                f'suffix=>"{action.suffix}",print_functions=>1{_nf_action_opts(action)}}})')

    @staticmethod
    def _preequilibration_perturbation_line(pert):
        """One inline BNGL perturbation line for a pre-equilibration phase (#474).

        ``pert`` is a ``(kind, name, value)`` tuple. A ``'param'`` target emits
        ``setParameter("<name>", <value>)`` (an integral value renders bare, e.g.
        ``Ligand_isPresent`` -> ``1``); a ``'species'`` target emits
        ``setConcentration("<pattern>", <value>)`` -- a numeric amount renders bare
        (a wash to ``0``), and a param-EXPRESSION renders quoted
        (``"IGF1_cold_conc*(NA*Vecf)"``, re-evaluated per scan dose by the backend)."""
        kind, name, value = pert
        if kind == 'species':
            try:
                fv = float(value)
            except (TypeError, ValueError):
                # A param-expression (e.g. IGF1_cold_conc*(NA*Vecf)) -- emit it quoted so the
                # backend keeps it live and re-evaluates it per scan dose (issue #46 / #474).
                return f'setConcentration("{name}","{value}")'
            num = str(int(fv)) if fv.is_integer() else repr(fv)
            return f'setConcentration("{name}",{num})'
        fv = float(value)
        num = str(int(fv)) if fv.is_integer() else repr(fv)
        return f'setParameter("{name}",{num})'

    def _append_preequilibration_actions(self, action):
        """Emit the new-era pre-equilibration action block for a measurement ``TimeCourse`` or
        ``ParamScan`` (ADR-0052, #440; #474): a single simulation in two (or three) phases.

        The experiment start (:meth:`_append_experiment_start`: the parameters and seed species
        the model was written with -- independence from any other experiment's simulation) ->
        the pre-equilibration condition inline (``setParameter`` / ``setConcentration``) -> an
        UNMEASURED equilibration ``simulate`` (``steady_state=>1``, early-stops on ``||dx/dt||``,
        ``t_end`` its max-time bound -- or a fixed ``equil_t_end``) -> the intervention
        (measurement ``condition:``) inline -> the measured phase. There is deliberately NO
        ``resetConcentrations()`` between the phases: the equilibrated species state carries into
        the measurement (verified on bngsim).

        For a **time course** the measured phase is the ``simulate`` over the data grid. For a
        **parameter_scan** (#474, the preincubate->wash->dose-scan protocol) the intervention is
        followed by ``saveConcentrations("<name>_scan_start")`` and a
        ``parameter_scan(..., reset_conc=>1)``: each dose resets to the carried
        post-intervention state, and a species ``setConcentration`` expression that tracks the
        scanned parameter (the titrated competitor) is replayed per dose. The scan takes that
        state itself, at its invocation, on both backends (BNG2.pl saves it under its own
        ``SCAN`` label; bngsim's native scan, lanl/bngsim#11, captures its live state), so the
        labelled save is a record of it, not an input. It is labelled so it cannot become what a
        later experiment's ``resetConcentrations()`` restores (#830), and it keeps a
        network-free pre-equilibrated scan off the network-free bridge, which has no snapshot
        store and would start every dose from the seed (``saveConcentrations`` is classified
        network-only). Only the measurement suffix is registered, so the equilibration phase
        runs but is never scored."""
        is_scan = isinstance(action, ParamScan)
        _mt = float(action.equil_max_time)
        max_time = str(int(_mt)) if _mt.is_integer() else repr(_mt)
        equil_suffix = f'{action.suffix}_preequil'
        # The phase is not registered, but the bngsim backends still store its output under
        # this suffix, so the configuration's output-key check counts it, and names it by its
        # experiment (pybnf.output_keys, #850).
        self.phase_outputs = {**(getattr(self, 'phase_outputs', None) or {}),
                              equil_suffix: action.suffix}
        is_nf = getattr(action, 'method', None) == 'nf'
        self._append_experiment_start()
        for pert in action.equil_perturbations:
            self.actions.append(self._preequilibration_perturbation_line(pert))
        # The equilibration phase relaxes to STEADY STATE (steady_state=>1; t_end is only the
        # max-time bound) -- EXCEPT when a fixed equilibration duration is given (required for NF,
        # which has no steady-state solve; the preincubate protocols use it too -- #474): then it
        # integrates to that fixed t_end, no steady_state.
        opts = _nf_action_opts(action)
        if action.equil_fixed_time is not None:
            _ft = action.equil_fixed_time
            ft = str(int(_ft)) if float(_ft).is_integer() else repr(_ft)
            self.actions.append(
                f'simulate({{method=>"{action.method}",t_start=>0,'
                f't_end=>{ft},n_steps=>1,suffix=>"{equil_suffix}",print_functions=>1{opts}}})')
        else:
            self.actions.append(
                f'simulate({{method=>"{action.method}",steady_state=>1,t_start=>0,'
                f't_end=>{max_time},n_steps=>1,suffix=>"{equil_suffix}",print_functions=>1{opts}}})')
        for pert in action.measure_perturbations:
            self.actions.append(self._preequilibration_perturbation_line(pert))
        if is_scan:
            # Sweep the dose from the post-intervention state: each scan point resets to the
            # state at the scan's invocation (reset_conc=>1) rather than re-deriving from the
            # seed (which would discard the pre-equilibration). The labelled save records that
            # state without redefining the default snapshot every later experiment's
            # resetConcentrations() restores (#830); see the docstring.
            self.actions.append(f'saveConcentrations("{action.suffix}_scan_start")')
            self.actions.append(self._paramscan_line(action, reset_conc=1))
        else:
            self.actions.append(self._timecourse_line(action))
        # NF experiments are network-free: do not force network generation (see add_action).
        if not is_nf:
            self.generates_network = True
            if self.generate_network_line is None:
                self.generate_network_line = self._synthesized_generate_network_line()
        # Re-derive the stochastic flag from the synthesized action's method (#471): both the
        # unmeasured equilibration and the measured phase use ``action.method``, so a stochastic
        # engine makes the whole model stochastic for the ``smoothing`` check.
        if getattr(action, 'method', None) in STOCHASTIC_METHODS:
            self.stochastic = True
        # Register ONLY the measurement suffix: the equilibration phase is unmeasured, so its
        # gdat is never read (BNG2.pl) / its ds entry never scored (bngsim).
        self.suffixes.append((action.bng_codeword, action.suffix))

    def get_suffixes(self):
        """
        Return a list of valid data suffixes to use in this model, including all combinations of action suffix +
        mutation name
        """
        result = []
        for s in self.suffixes:
            result.append(s[1])
            for mut in self.mutants:
                result.append(s[1]+mut.suffix)
        return result



class NetModel(BNGLModel):
    def __init__(self, name, acts, suffs, mutants, ls=None, nf=None, source_dir=None):
        self.name = name
        self.actions = acts
        self.config_actions = []
        self.suffixes = suffs
        self.mutants = mutants
        self.param_set = None
        self.bng_command = ''
        self.net_file_dir = None

        if not (ls or nf):
            raise ModelError("Must specify a file name or a list of strings corresponding to the .net file's lines")
        elif ls:
            self.netfile_lines = ls
            if source_dir is not None:
                self.net_file_dir = os.path.abspath(source_dir)
        else:
            self.file_name = nf
            self.net_file_dir = os.path.dirname(os.path.abspath(nf))
            with open(self.file_name, encoding='utf-8', errors='replace') as f:
                self.netfile_lines = f.readlines()

    def copy_with_param_set(self, pset):
        """
        Returns a copy of the model in .net format, but with a new parameter set

        :param pset: A set of new parameters for the model
        :type pset: PSet
        :return: NetModel
        """
        lines_copy = copy.deepcopy(self.netfile_lines)
        in_params_block = False
        for i, l in enumerate(lines_copy):
            if re.match(r'begin\s+parameters', l.strip()):
                in_params_block = True
            elif re.match(r'end\s+parameters', l.strip()):
                in_params_block = False
            elif in_params_block:
                # The value may be a number or an expression (`4 Btot  Atot*2  # ConstantExpression`).
                # Only numbers were replaced, so a mutant or condition on such a parameter was
                # dropped (#832).
                m = re.match(r'(\s+)(\d+)\s+([A-Za-z_]\w*)(\s+)\S', l)
                if m:
                    if m.group(3) in pset.keys():
                        lines_copy[i] = f'{m.group(1)}{m.group(2)} {m.group(3)}{m.group(4)}{str(pset[m.group(3)])}\n'

        newmodel = NetModel(self.name, self.actions, self.suffixes, self.mutants, ls=lines_copy,
                            source_dir=self.net_file_dir)
        newmodel.bng_command = self.bng_command
        newmodel.param_set = pset
        return newmodel

    def _settable_names(self):
        """The names in the ``.net`` file's parameters block."""
        names, in_params_block = set(), False
        for line in self.netfile_lines:
            if re.match(r'\s*begin\s+parameters', line):
                in_params_block = True
            elif in_params_block:
                if re.match(r'\s*end\s+parameters', line):
                    break
                m = re.match(r'\s*\d+\s+([A-Za-z_]\w*)', line)
                if m:
                    names.add(m.group(1))
        return names

    def save(self, file_prefix):
        net_text = ''.join(self.netfile_lines)
        net_text = _stage_and_rewrite_tfun_files(
            net_text,
            self.net_file_dir,
            os.path.dirname(file_prefix),
        )
        with open(file_prefix + '.net', 'w') as wf:
            wf.write(net_text)
        with open(file_prefix + '.bngl', 'w') as wf:
            wf.write('readFile({file=>"%s"})\n' % (file_prefix + '.net'))
            wf.write('begin actions\n\n{}\n\nend actions\n'.format('\n'.join(self.actions)))


# Process-level cache of compiled RoadRunner instances, keyed by the model's
# absolute file path. A RoadRunner depends only on the model *structure* (the
# compiled SBML), not on FreeParameter values -- those are applied per
# evaluation by SbmlModelNoTimeout._modify_params. Compiling one from XML
# costs ~3.8 ms on raf.xml; reusing one and re-applying parameters as the
# model's initial values + resetAll is ~0.01 ms (a ~400x per-evaluation saving
# on the default SBML backend). Those writes go through ``runner.model``, which
# ``resetToOrigin()`` discards; a write through the runner itself (the one a
# symbol defined by an initialAssignment needs) survives ``resetToOrigin()``,
# so a runner that took one is dropped from the cache (#829, #837, #924).
# The runner is not picklable and the model is
# unpickled fresh in each dask worker per evaluation, so an instance attribute
# would rebuild the runner every evaluation; the cache lives at module scope
# (one per worker process) to amortize across the fit -- mirroring the
# engine-template cache added for issue #415 in bngsim_sbml_model.py. See
# SbmlModelNoTimeout._load_runner.
#
# WARNING: do NOT introduce any in-process RoadRunner ``loadState`` call while
# a runner is cached here. RoadRunner 2.9.2's ``loadState`` has a global side
# effect that silently disables ``setattr``-based global-parameter writes on
# every *previously built* runner (verified: a fresh ``RoadRunner(xml)`` is
# unaffected, but a cached one is poisoned). That is why the cached runner is
# always compiled from XML rather than restored from a saved ``.rr`` state --
# the per-evaluation reload that state caching used to optimize no longer
# exists once the runner is reused, so loadState would buy nothing and risk
# corrupting results.
_RUNNER_CACHE = {}
# For each cached runner, the initial-value keys of the initialAssignments a write through
# the runner itself has removed from it; ``resetToOrigin()`` does not restore them
# (SbmlModelNoTimeout._write_initial_value).
_RUNNER_PINS = {}


def _holds_other_integrator(runner):
    """Whether ``runner`` holds an integrator other than CVODE, which an earlier run on it
    selected. A write through the runner itself (SbmlModelNoTimeout._write_initial_value)
    then crashes the process on RoadRunner 2.7.0 and 2.10.0 if one is Euler, whichever is
    selected, and raises on 2.5.0 while Gillespie is selected."""
    existing = getattr(runner, 'getExistingIntegratorNames', None)
    return existing is None or any(name != 'cvode' for name in existing())


def _species_in_assigned_compartments(runner):
    """``{species: initial concentration or None}`` for every species in a compartment whose
    size an initialAssignment or an assignment rule sets (SbmlModelNoTimeout._reset), read
    from a freshly loaded ``runner``. The concentration is the model file's, for a species
    the file gives by ``initialConcentration``; None for one given by ``initialAmount`` or by
    an initialAssignment of its own, whose amount RoadRunner keeps. A species an assignment
    rule defines is left out: the rule gives its value at every time, and RoadRunner refuses
    a write to its initial value. Empty when no compartment's size is assigned, which is the
    common case and costs nothing per run."""
    elements = [(element.tag.rsplit('}', 1)[-1], element)
                for element in ElementTree.fromstring(runner.getSBML()).iter()]
    assigned = set(runner.getInitialAssignmentIds())
    ruled = {element.get('variable') for tag, element in elements if tag == 'assignmentRule'}
    compartments = set(runner.model.getCompartmentIds()) & (assigned | ruled)
    if not compartments:
        return {}
    sized = {}
    for tag, element in elements:
        if tag != 'species' or element.get('compartment') not in compartments:
            continue
        species = element.get('id')
        if species is None or species in ruled:
            continue
        given_as_concentration = element.get('initialConcentration') is not None and species not in assigned
        sized[species] = runner.model[f'init([{species}])'] if given_as_concentration else None
    return sized


_MATHML = '{http://www.w3.org/1998/Math/MathML}'


def _is_literal_zero(math):
    """Whether the MathML element ``math`` is the number 0 written as a single ``<cn>``
    (any type: for ``e-notation`` and ``rational`` the text before ``<sep/>`` is the
    mantissa or the numerator)."""
    nodes = list(math)
    if len(nodes) != 1 or nodes[0].tag != f'{_MATHML}cn':
        return False
    try:
        return float((nodes[0].text or '').strip()) == 0.0
    except ValueError:
        return False


def _events_that_can_start_a_delay_at_time_zero(sbml):
    """``(starters, delayed)`` for the SBML text ``sbml``: the events whose trigger has
    ``initialValue="false"``, and the events that have an execution delay, each named by its
    id. A starter fires at t = 0 when its trigger is true then, and it can trigger a delayed
    event at t = 0, itself or through a value it assigns. RoadRunner fires a delayed event
    triggered at t = 0 from the model file's values, or from an earlier run's, in some runs and
    not in others, instead of from the values written for the run (ADR-0154). Under the CVODE
    integrator nothing else fires at t = 0: a trigger with ``initialValue="true"`` fires only
    when it turns true, and only an assignment at t = 0 can turn it true then. A Level 2
    trigger has no initialValue attribute and behaves as ``initialValue="true"``. RoadRunner
    fires an event without a delay at t = 0 from the written values, and runs a delay that is
    the number 0 as no delay, so neither counts as delayed. A delayed event is also the one
    RoadRunner can leave pending when a run ends (:meth:`SbmlModelNoTimeout._load_runner`)."""
    root = ElementTree.fromstring(sbml)
    ns = root.tag[:root.tag.index('}') + 1] if root.tag.startswith('{') else ''
    starters, delayed = [], []
    events = root.iterfind(f'{ns}model/{ns}listOfEvents/{ns}event')
    for position, event in enumerate(events, 1):
        name = event.get('id') or f'the event at position {position} in listOfEvents'
        trigger = event.find(f'{ns}trigger')
        delay = event.find(f'{ns}delay')
        if trigger is not None and trigger.get('initialValue') in ('false', '0'):
            starters.append(name)
        # A Level 3 Version 2 delay may leave out its math, which means no delay.
        math = delay.find(f'{_MATHML}math') if delay is not None else None
        if math is not None and not _is_literal_zero(math):
            delayed.append(name)
    return starters, delayed


class SbmlModelNoTimeout(Model):

    def __init__(self, file, abs_file, pset=None, actions=(), save_files=False, integrator='cvode'):
        """
        :param file: The file path to the model as it was defined in the config. Used when indexing into the config dict
        :param abs_file: The absolute file path to the model. Used to actually load the model
        :param pset: The parameter set for the model
        :param actions: Iterable of actions to run on the model
        :param save_files: Whether to save the simulation output to file each time the model is run
        """

        self.file_path = file
        self.abs_file_path = abs_file
        self.param_set = pset
        self.name = re.sub(".xml", "", self.file_path[self.file_path.rfind("/") + 1:])
        self.save_files = save_files
        self.actions = list(actions)
        self.integrator = integrator
        self.suffixes = [a.suffix for a in actions]
        self.stochastic = True if integrator == 'gillespie' else False
        self.mutants = [MutationSet()]  # Start with one MutationSet containing no mutations (ie the model as is)

        try:
            rr.Logger.enableConsoleLogging()
            runner = rr.RoadRunner(self.abs_file_path)
            rr.Logger.disableLogging()
        except RuntimeError:
            # XML was not found, or had a bug in it, or some other problem in RoadRunner
            logger.exception(f'Failed to load model {self.name} in Roadrunner')
            exceptiondata = traceback.format_exc().splitlines()
            if f'could not open {file} as a file' in exceptiondata[-1]:
                message = f'File {file} was not found'
            else:
                message = 'There were errors in parsing this SBML file. See log for details.'
            raise PybnfError(f'Failed to load model {self.name}.xml - {message}')

        starters, delayed = _events_that_can_start_a_delay_at_time_zero(runner.getSBML())
        self._refuse_events(starters, delayed)

        self.species_names = set(runner.model.getFloatingSpeciesIds()).union(set(runner.model.getBoundarySpeciesIds()))
        self.global_param_names = tuple(runner.model.getGlobalParameterIds())
        self.param_names = self.species_names.union(set(self.global_param_names))
        self._initial_assignment_ids = frozenset(runner.getInitialAssignmentIds())
        self._sized_species = _species_in_assigned_compartments(runner)
        self._run_pins = None  # keys whose assignment this run removed; None between runs
        self._run_values = None  # every initial value this run wrote; None between runs
        # A delayed event can still be pending when a run ends; see _load_runner.
        self._delayed_events = tuple(delayed)

        logger.debug(f'Loaded model {self.name} with Roadrunner')

    def __setstate__(self, state):
        """Restore a pickled model. A model pickled before the records a load makes existed
        (a fit resumed with ``pybnf -r`` from an older backup) gets them here, from one fresh
        build of its file, so the copies each evaluation makes inherit them instead of each
        reading them from fresh builds, and it is checked as a load checks it
        (:meth:`_refuse_events`), so a model this backend now refuses stops the resumed fit
        while its backup loads, before any simulation. If the file cannot be loaded now, the
        records are left for the readers that need them (:meth:`_delayed_event_names`,
        :meth:`_initial_assignment_targets`, :meth:`_species_sized_by_assignment`), which
        raise RoadRunner's error at the first run as before."""
        self.__dict__.update(state)
        if all(state.get(name) is not None
               for name in ('_delayed_events', '_initial_assignment_ids', '_sized_species')):
            return
        try:
            runner = self._build_runner()
        except RuntimeError:
            return
        if state.get('_initial_assignment_ids') is None:
            self._initial_assignment_ids = frozenset(runner.getInitialAssignmentIds())
        if state.get('_sized_species') is None:
            self._sized_species = _species_in_assigned_compartments(runner)
        if state.get('_delayed_events') is None:
            starters, delayed = _events_that_can_start_a_delay_at_time_zero(runner.getSBML())
            try:
                self._refuse_events(starters, delayed)
            except PybnfError as refusal:
                raise PybnfError(refusal.log_message, hint=refusal.hints + [
                    'This model comes from a saved fit, which keeps the settings of the '
                    'configuration file it started with: editing that file does not change '
                    'them, so a remedy that changes a setting needs a new fit. An edit to the '
                    'model file does take effect when the fit resumes.']) from None
            self._delayed_events = tuple(delayed)

    def copy_with_param_set(self, pset):

        newmodel = copy.deepcopy(self)
        newmodel.param_set = pset
        return newmodel

    def _build_runner(self):
        """Compile a fresh RoadRunner from the model's XML.

        Always loads from XML (never ``loadState``): the runner is built once
        per process and reused, so the per-evaluation reload that a saved
        compiled state would speed up no longer happens, and ``loadState``
        would poison other cached runners (see the ``_RUNNER_CACHE`` note).
        Parameters are then written as initial values
        (:meth:`_write_initial_value`).
        """
        return rr.RoadRunner(self.abs_file_path)

    def _load_runner(self):
        """Return a RoadRunner ready for this evaluation, reusing one per process.

        The runner is parameter-independent (FreeParameter values are applied
        per evaluation by :meth:`_modify_params`), so it is built once per
        worker process and reused across evaluations via ``_RUNNER_CACHE``.
        Before each reuse it is restored to its freshly-loaded baseline with
        ``resetToOrigin()``, which discards every initial value written through
        ``runner.model`` -- making a reused runner bit-identical to a fresh load
        (verified on raf.xml) while skipping the ~3.8 ms rebuild. An
        initialAssignment that a write through the runner itself removed stays
        removed (#829), so such a runner is reused only by a model whose every
        run writes that symbol again first (:meth:`_rewritten_keys`); otherwise
        it is rebuilt. A runner that holds an integrator other than CVODE is also
        rebuilt unless every such symbol a run of mine may write is already removed
        from it (:meth:`_written_targets`), so that no write through the runner itself
        reaches it (:func:`_holds_other_integrator`). RoadRunner builds that predate
        ``resetToOrigin()`` are never cached, so they fall back to rebuilding a fresh
        runner each call (prior behavior).

        A model with an event that has an execution delay gets a fresh runner for every
        run, never a cached one, and so does each point of a scan (:meth:`_run_action`).
        RoadRunner keeps a delayed event that is still pending when a run ends, and no
        reset removes it (``reset``, ``resetAll``, ``resetToOrigin`` and
        ``reset(SelectionRecord.ALL)`` alike), so on a reused runner it would fire in the
        next run with the earlier run's values (ADR-0154). A fresh build has none pending.
        """
        if self._delayed_event_names():
            return self._build_runner()
        key = self.abs_file_path
        runner = _RUNNER_CACHE.get(key)
        pins = _RUNNER_PINS.get(key, frozenset())
        if runner is not None and pins <= self._rewritten_keys() and (
                not _holds_other_integrator(runner) or pins >= self._written_targets()):
            runner.resetToOrigin()
            return runner
        _RUNNER_CACHE.pop(key, None)
        _RUNNER_PINS.pop(key, None)
        runner = self._build_runner()
        if hasattr(runner, 'resetToOrigin'):
            _RUNNER_CACHE[key] = runner
        return runner

    def model_text(self, mut=None):
        """
        Generates the XML text of the model, optionally applying the MutationSet mut
        Should only be used when saving the model to disk, which is not often done.
        :return:
        """
        logger.info(f'Generating model text for {self.name}')
        runner = self._prepare_runner(mut)
        try:
            return runner.getCurrentSBML()
        finally:
            self._release_runner(runner)

    def save(self, file_prefix):
        with open(f'{file_prefix}.xml', 'w') as out:
            out.write(self.model_text())

    def save_all(self, file_prefix):
        for mut in self.mutants:
            with open(f'{file_prefix}{mut.suffix}.xml', 'w') as out:
                out.write(self.model_text(mut=mut))

    def _refuse_events(self, starters, delayed):
        """Refuse, at load, a model whose events the RoadRunner backend cannot run right
        (ADR-0154 decisions 6 and 7): ``starters`` and ``delayed`` are
        :func:`_events_that_can_start_a_delay_at_time_zero`'s lists for this model."""
        if starters and delayed:
            raise PybnfError(
                f'Model {self.name}.xml has events with a trigger whose initialValue is false: '
                f'{", ".join(starters)}. It also has events with an execution delay: '
                f'{", ".join(delayed)}. An event of the first kind fires at t = 0 when its '
                'trigger is true then, and it can trigger a delayed event at t = 0, itself or '
                'through a value it assigns. The RoadRunner backend cannot run such a model: '
                "RoadRunner fires a delayed event triggered at t = 0 from the model file's "
                "values, or from an earlier run's, in some runs and not in others, instead of "
                'from the values written for the run.',
                hint=["Set 'sbml_backend = bngsim', which fires these events from the run's "
                      "values.",
                      'Or, if no trigger whose initialValue is false can be true at t = 0 for '
                      'any parameter values the fit tries, set initialValue="true" on those '
                      'events: they then behave the same, and the RoadRunner backend accepts '
                      'the model.'])
        if self.integrator in ('euler', 'gillespie'):
            self._refuse_delays_off_cvode(delayed, f'sbml_integrator = {self.integrator}')
        for act in self.actions:
            if act.method == 'ssa':
                self._refuse_delays_off_cvode(delayed, f"the '{act.suffix}' action's method ssa")

    def _refuse_delays_off_cvode(self, delayed, what):
        """Refuse to run a model with the delayed events ``delayed`` under an integrator other
        than CVODE.

        A fresh runner for every run (:meth:`_load_runner`) keeps a pending delayed event out
        of the next run under CVODE. Under the Euler and Gillespie integrators RoadRunner
        fires, on a freshly built runner, an event whose trigger is true at t = 0 even when
        its initialValue is true, so with a fresh runner for every run a delayed event of
        that kind would fire wrongly in every run, and a reused runner carries a pending
        delayed event into the next run (ADR-0154)."""
        if not delayed:
            return
        raise PybnfError(
            f'Model {self.name}.xml has events with an execution delay: '
            f'{", ".join(delayed)}, and {what} runs it with an integrator other '
            'than CVODE. The RoadRunner backend runs a model with a delayed event only with '
            'CVODE: under the Euler and Gillespie integrators RoadRunner fires an event '
            'whose trigger is true at t = 0 on a freshly built model even when its trigger\'s '
            'initialValue is true, and on a reused model a delayed event still pending when a '
            'run ends fires in the next run.',
            hint=["Use 'sbml_integrator = cvode' and method ode for this model's actions."])

    def _delayed_event_names(self):
        """The events of the model that have an execution delay (as
        :func:`_events_that_can_start_a_delay_at_time_zero` counts one), read when the model
        loads, or, for a model pickled before this attribute existed (a fit resumed from an
        older backup), when it is unpickled (:meth:`__setstate__`). Only if the file could not
        be loaded then are they read here, from a fresh build of the same file, and the model
        checked as a load checks it (:meth:`_refuse_events`), so a model this backend now
        refuses raises before its first run."""
        delayed = getattr(self, '_delayed_events', None)
        if delayed is None:
            starters, found = _events_that_can_start_a_delay_at_time_zero(
                self._build_runner().getSBML())
            self._refuse_events(starters, found)
            delayed = self._delayed_events = tuple(found)
        return delayed

    def add_action(self, action):
        if action.method not in ('ode', 'ssa'):
            raise PybnfError(f'time_course or param_scan method {action.method} is not possible with an SBML model. Options are '
                             'ode or ssa.')
        if action.method == 'ssa':
            self._refuse_delays_off_cvode(self._delayed_event_names(),
                                          f"the '{action.suffix}' action's method ssa")
        if getattr(action, 'preequilibrate', False):
            # New-era pre-equilibration (ADR-0052, #440) needs state carried over between the
            # equilibration and measurement phases. The RoadRunner/SBML backend resets every
            # action (no carry-over), so a pre-equilibration protocol cannot be expressed here.
            # The bngsim SBML backend can (ADR-0104, #547) -- its persistent Simulator carries
            # the state across runs -- so this refusal now has a same-model remedy.
            raise PybnfError(
                f"Experiment '{action.suffix}' uses pre-equilibration (preequilibrate:), which "
                "is not supported on the SBML/RoadRunner backend (it has no state carry-over "
                "between simulation phases).",
                hint=["Set 'sbml_backend = bngsim', which runs a pre-equilibration protocol on "
                      "this same SBML model (ADR-0104).",
                      "Or use a BNGL model."])
        self.actions.append(action)
        self.suffixes.append((action.bng_codeword, action.suffix))
        if action.method == 'ssa':
            self.stochastic = True

    def get_suffixes(self):
        """
        Return a list of valid data suffixes to use in this model, including all combinations of action suffix +
        mutation name
        """
        result = []
        for s in self.suffixes:
            for mut in self.mutants:
                result.append(s[1]+mut.suffix)
        return result

    def _initial_value_key(self, name):
        """RoadRunner's selector for the initial value of ``name``: a species' initial
        concentration, or a global parameter's initial value."""
        return f'init([{name}])' if name in self.species_names else f'init({name})'

    def _write_initial_value(self, runner, name, value):
        """Make ``value`` the value ``name`` takes at the start of every later run.

        Every run starts from ``resetAll()``, which sets each species, parameter and
        compartment to its initial value and evaluates the initialAssignments again. So a
        value is written as the initial value, never as the current one (#829, #837,
        #924): a current value is lost by the next reset for a rate-rule parameter or a
        boundary species, is not passed on to the initialAssignments that read it, and,
        once an event changes it, is not restored for the next run.

        The write goes through ``runner.model``, which ``resetToOrigin()`` discards, so
        the cached runner carries none of it into the next evaluation. RoadRunner refuses
        that write for a symbol an initialAssignment still defines; for one, the value is
        written through the runner itself, which removes the assignment from this runner,
        as a PEtab v2 condition replaces it (#865). ``resetToOrigin()`` does not put the
        assignment back, so the key is recorded for :meth:`_release_runner`, and later
        writes to the symbol on this runner take the ``runner.model`` route, which costs
        about 1 µs against about 270 µs. The write through the runner edits the model's
        SBML and, on RoadRunner 2.9.2 and later, compiles it again, which discards every
        value written through ``runner.model`` before it; those are written again
        (:meth:`_rewrite_run_values`) after a ``resetToOrigin()``, which keeps the
        assignment removed and clears what the write leaves wrong on RoadRunner 2.7.0."""
        key = self._initial_value_key(name)
        self._run_values[key] = value
        if name in runner.getInitialAssignmentIds():
            runner[key] = value
            self._run_pins.add(key)
            # On RoadRunner 2.7.0 this write leaves the parameters listed after another
            # initialAssignment target reading and running shifted values.
            if hasattr(runner, 'resetToOrigin'):
                runner.resetToOrigin()
            self._rewrite_run_values(runner)
        else:
            runner.model[key] = value

    def _rewrite_run_values(self, runner):
        """Write every initial value this run has written again, through ``runner.model``.

        For use after RoadRunner compiled the model again from its SBML (a write through the
        runner itself, or a failed ``steadyState()``), which keeps the SBML's edits and
        discards the values written through ``runner.model``."""
        for key, value in self._run_values.items():
            runner.model[key] = value

    def _reset(self, runner):
        """``resetAll()``, and put each species in a compartment an initialAssignment sizes
        at its intended initial concentration.

        ``resetAll()`` evaluates a compartment's initialAssignment again but keeps each
        species' initial amount, fixed from its concentration at the size the compartment had
        when the model loaded or the value was written. So with ``c = V`` and V written, a
        species given by ``initialConcentration`` would start at the file's concentration
        scaled by old size / new size. Its concentration (written this run, or the file's) is
        written again at the new size and the model reset once more. A species given by
        ``initialAmount``, or by an initialAssignment of its own, keeps the amount, as SBML
        says, unless this run wrote its concentration."""
        runner.resetAll()
        sized = self._species_sized_by_assignment()
        if not sized:
            return
        for species, file_concentration in sized.items():
            key = f'init([{species}])'
            value = self._run_values.get(key, file_concentration)
            if value is not None:
                runner.model[key] = value
        runner.resetAll()

    def _species_sized_by_assignment(self):
        """:func:`_species_in_assigned_compartments` of my model, read when it loaded or, for a
        model pickled before this attribute existed, when it was unpickled
        (:meth:`__setstate__`); read here from a fresh build only if the file could not be
        loaded then."""
        sized = getattr(self, '_sized_species', None)
        if sized is None:
            sized = _species_in_assigned_compartments(self._build_runner())
            self._sized_species = sized
        return sized

    def _read_initial_value(self, runner, name):
        """The value ``name`` starts every run from: its written or model-file initial value,
        or what its initialAssignment gives after the last ``resetAll()``. Not the current
        value, which an event may have changed (#837)."""
        return runner.model[self._initial_value_key(name)]

    def _initial_assignment_targets(self):
        """The ids an initialAssignment in the model file defines.

        Read when the model loads or, for a model pickled before this attribute existed, when
        it is unpickled (:meth:`__setstate__`); read here from a fresh build of the same file
        only if the file could not be loaded then."""
        targets = getattr(self, '_initial_assignment_ids', None)
        if targets is None:
            targets = frozenset(self._build_runner().getInitialAssignmentIds())
            self._initial_assignment_ids = targets
        return targets

    def _modify_params(self, runner):
        """Write my current PSet into this runner as initial values"""
        for p in self.param_set.keys():
            if p in self.param_names:
                self._write_initial_value(runner, p, self.param_set[p])
            # else The parameter does not appear in this model (might appear in another model, so not an error)

    def _apply_mutant(self, mut, runner):
        """Write the MutationSet mut into this runner as initial values.

        A relative operator (``*``, ``+``, ...) acts on the value the run would otherwise
        start from (:meth:`_read_initial_value`). The ``resetAll()`` after each write
        evaluates the initialAssignments again, so a later mutation in the set that reads a
        value derived from an earlier one reads it updated."""
        param_values = {p: self.param_set[p] for p in self.param_set.keys()}
        for mi in mut:
            if mi.name not in self.param_names:
                raise unmatched_target_error(mut, mi, self.name)
            self._write_initial_value(
                runner, mi.name, mi.mutate(self._read_initial_value(runner, mi.name), param_values))
            self._reset(runner)

    def _prepare_runner(self, mut=None):
        """A runner holding my PSet and, if given, the MutationSet mut, reset to start a run.

        Each mutant starts from :meth:`_load_runner` again rather than undoing the previous
        mutant's writes, because undoing a write to a symbol an initialAssignment defines
        would fix that symbol at its old value instead of restoring the assignment."""
        if getattr(self, '_run_pins', None) is not None:
            raise RuntimeError('SbmlModelNoTimeout._prepare_runner called before the '
                               'previous runner was released')
        runner = self._load_runner()
        self._run_pins = set()
        self._run_values = {}
        try:
            self._modify_params(runner)
            self._reset(runner)
            if mut:
                self._apply_mutant(mut, runner)
        except BaseException:
            # Record what the writes so far removed before raising, so the next evaluation
            # in this process does not start from a value written in place of an assignment.
            self._release_runner(runner)
            raise
        return runner

    def _release_runner(self, runner):
        """End the run on ``runner`` and record, for the cached runner, the initialAssignments
        this run removed from it (:meth:`_write_initial_value`). :meth:`_load_runner` reads
        the record, so no later run or evaluation starts from the value written in place of
        an assignment unless that run writes the symbol again first."""
        run_pins, self._run_pins = self._run_pins, None
        self._run_values = None
        key = self.abs_file_path
        if run_pins and _RUNNER_CACHE.get(key) is runner:
            _RUNNER_PINS[key] = _RUNNER_PINS.get(key, frozenset()) | frozenset(run_pins)

    def _rewritten_keys(self):
        """The initial-value keys every run of mine writes through the runner before anything
        reads them: my free parameters that an initialAssignment defines, which
        :meth:`_modify_params` writes first in every run."""
        if self.param_set is None:
            return frozenset()
        targets = self._initial_assignment_targets()
        return frozenset(self._initial_value_key(p) for p in self.param_set.keys()
                         if p in self.param_names and p in targets)

    def _written_targets(self):
        """The initial-value keys of every symbol an initialAssignment defines that a run of
        mine may write: my free parameters, the symbols my conditions change and the
        parameters my scans sweep."""
        names = set(self.param_set.keys()) if self.param_set is not None else set()
        for mut in self.mutants:
            names.update(mi.name for mi in mut)
        names.update(act.param for act in self.actions if isinstance(act, ParamScan))
        targets = self._initial_assignment_targets()
        return frozenset(self._initial_value_key(n) for n in names
                         if n in self.param_names and n in targets)

    def _steady_state_data(self, act, runner, selection):
        """The equilibrium of an SBML model as a baseline + steady-state :class:`~pybnf.data.Data`
        (ADR-0086, #521) -- the RoadRunner peer of the BNGL ``steady_state=>1`` simulate.

        RoadRunner's own steady-state solver is the primary route; when it does not
        converge, fall back to integrating to ``act.time`` (the max-time bound) and take
        the final row. That is the warn-and-score-last-value policy the bngsim
        steady-state paths already use (ADR-0046): a point the solver cannot equilibrate
        is still scored -- at the furthest relaxation reached -- rather than failing the
        whole evaluation, so the optimizer can walk out of it.

        Two rows, matching what every other backend's steady-state run emits (``n_steps=>1``:
        the baseline the run starts from, then the state it settles in) so the output row
        count is the one ``Action.output_length`` predicts. The final row is labelled
        ``time = inf``: a steady state is the t -> infinity limit, the same label the
        measurement carries in the ``.exp`` (and in PEtab), and the row
        ``Objective._sim_row_for`` matches an infinite measurement time against.
        """
        headers = [s.strip('[]') for s in selection]
        baseline = [float(runner.getValue(s)) for s in selection]
        try:
            runner.steadyState()
        except Exception as exc:
            logger.warning(
                'SBML model %s: the RoadRunner steady-state solver did not converge for '
                'action %s (%s); scoring the state reached by integrating to t=%s instead.',
                self.name, act.suffix, exc, act.time)
            # A failed steadyState() can switch on conserved-moiety analysis, which compiles
            # the model again and discards the values written through runner.model. On
            # RoadRunner 2.7.0 a value written into that model afterwards reads back but is
            # not integrated when a parameter an initialAssignment defines comes before it in
            # the file. resetToOrigin(), as at the start of every evaluation, clears that
            # without compiling again; then the run's values are written again and reset.
            if hasattr(runner, 'resetToOrigin'):
                runner.resetToOrigin()
            self._rewrite_run_values(runner)
            self._reset(runner)
            res_array = runner.simulate(act.t_start, act.time, steps=1, selections=selection)
            equilibrium = list(np.asarray(res_array)[-1, :])
        else:
            equilibrium = [float(runner.getValue(s)) for s in selection]
        baseline[0] = float(act.t_start)   # column 0 is 'time'
        equilibrium[0] = float('inf')
        return Data.from_columns(np.asarray([baseline, equilibrium], dtype=float), headers)

    def execute(self, folder, filename, timeout):
        result_dict = dict()
        selection = ['time'] + [f'[{s}]' for s in self.species_names]
        for mut in self.mutants:
            for act in self.actions:
                # Every action of every mutant starts from the model file with my PSet and
                # the mutant written in, so nothing one run changes (an event, a scan
                # value) reaches the next (#837; ADR-0151).
                runner = self._prepare_runner(mut)
                try:
                    result_dict[act.suffix + mut.suffix] = self._run_action(
                        runner, act, mut, selection, folder, filename)
                finally:
                    self._release_runner(runner)
        return result_dict

    def _select_integrator(self, runner, act):
        """Select the integrator ``act`` runs with.

        Called only after the run's last write through the runner itself
        (:meth:`_write_initial_value`): on RoadRunner 2.7.0 and 2.10.0 that write crashes the
        process once the runner holds an Euler integrator, and on 2.5.0 it raises while
        Gillespie is selected. :meth:`_load_runner` keeps such writes off a cached runner
        that already holds one (:func:`_holds_other_integrator`)."""
        if act.method == 'ssa' or self.integrator == 'gillespie':
            runner.setIntegrator('gillespie')
            runner.getIntegrator().setValue('variable_step_size', False)
        else:
            runner.setIntegrator(self.integrator)
            if self.integrator == 'euler':
                runner.integrator.subdivision_steps = act.subdivisions

    def _run_action(self, runner, act, mut, selection, folder, filename):
        """Run the action ``act`` on ``runner``, which :meth:`_prepare_runner` set up for
        the MutationSet ``mut``, and return its result."""
        if isinstance(act, TimeCourse):
            self._select_integrator(runner, act)
            # Set when this branch builds its own Data (rather than wrapping a
            # RoadRunner NamedArray below): the t=0-only observation and the
            # steady state both read model state directly.
            res = None
            try:
                if act.initial_state_only:
                    # A PEtab condition may legitimately measure only the initialized
                    # state at t=0 (#510). RoadRunner requires simulate(times=...) to
                    # contain at least two values, so read the already-reset model state
                    # directly instead of inventing a positive integration endpoint.
                    headers = [s.strip('[]') for s in selection]
                    values = [float(runner.getValue(s)) for s in selection]
                    res = Data.from_columns(
                        np.asarray([values], dtype=float), headers)
                    res_array = res.data
                elif act.steady_state:
                    # A steady-state measurement (ADR-0086, #521): the datum is at
                    # PEtab time=inf, so score the equilibrium rather than a point on
                    # a time grid.
                    res = self._steady_state_data(act, runner, selection)
                    res_array = res.data
                elif act.explicit_points is not None:
                    # New-era explicit output points (ADR-0028): output at exactly
                    # the data's time points. RoadRunner's times= overrides
                    # start/end/points and integrates from the first listed time --
                    # explicit_points always includes t=0 (TimeCourse) so this
                    # starts at the model baseline.
                    res_array = runner.simulate(times=act.explicit_points, selections=selection)
                else:
                    t_start = getattr(act, 't_start', 0.)
                    res_array = runner.simulate(t_start, act.time, steps=act.stepnumber, selections=selection)
            except RuntimeError:
                # Rethrow simulation errors as something more specific to be caught
                raise FailedSimulationError
            built_own_data = res is not None
            if not built_own_data:
                res = Data(named_arr=res_array)
            if self.save_files:
                np.savetxt(f'{folder}/{filename}_{act.suffix}{mut.suffix}.gdat', res_array,
                           header=(' '.join(res.headers[i] for i in range(res.data.shape[1]))
                                   if built_own_data
                                   else ' '.join(res_array.colnames)))
            return res
        elif isinstance(act, ParamScan):
            # Manually run parameter scan with several simulate commands
            if act.param not in self.param_names:
                raise PybnfError(f'Parameter_scan parameter {act.param} was not found in model {self.name}')
            icscan = act.param in self.species_names
            # New-era explicit scan values (ADR-0028): sweep exactly the data's
            # swept-parameter values instead of a uniform np.linspace grid.
            if act.explicit_points is not None:
                points = act.explicit_points
            else:
                points = np.linspace(act.min, act.max, act.stepnumber + 1)
            res_array = None
            labels = None
            for i, x in enumerate(points):
                if i > 0 and self._delayed_event_names():
                    # A delayed event still pending when the previous point's run ended
                    # would fire in this one (_load_runner), so each point gets a runner
                    # built for it. Such a runner is never cached, so execute's release of
                    # the runner it passed in only ends this run's record.
                    self._release_runner(runner)
                    runner = self._prepare_runner(mut)
                # Each point starts from the model with the scan value written in; nothing
                # the previous point's run changed carries over (#837).
                self._write_initial_value(runner, act.param, x)
                self._reset(runner)
                if i == 0 or self._delayed_event_names():
                    # After the first point's write, which goes through the runner itself
                    # for a symbol an initialAssignment defines; later points' writes do
                    # not (the assignment is gone), so the integrator is selected once, or
                    # on each point's own runner.
                    self._select_integrator(runner, act)
                try:
                    i_array = runner.simulate(0., act.time, steps=1, selections=selection)
                except RuntimeError:
                    raise FailedSimulationError
                if res_array is None:  # First iteration
                    res_array = np.zeros((len(points), 1+i_array.shape[1]))
                    if icscan:
                        # is an initial condition
                        labels = [act.param + '_0'] + i_array.colnames
                    else:
                        labels = [act.param] + i_array.colnames
                res_array[i, 0] = x
                res_array[i, 1:] = i_array[1, :]
            # The scanned value is not written back: the next action starts from a freshly
            # prepared runner (execute).
            res = Data(arr=res_array)
            res.load_rr_header(labels)
            if self.save_files:
                np.savetxt(f'{folder}/{filename}_{act.suffix}{mut.suffix}.scan', res_array,
                           header=' '.join([act.param] + i_array.colnames))
            return res
        else:
            raise NotImplementedError('Unknown action type')


class SbmlModel(SbmlModelNoTimeout):

    def execute(self, folder, filename, timeout):
        self.curr_folder = folder
        self.curr_file = filename
        arg = pickle.dumps(self)
        with open(f'{folder}/{filename}.log', 'w') as errout:
            stdout_data = run_subprocess([executable, '-m', 'pybnf.sbml_runner'],
                                         timeout=timeout, stdout=PIPE, stderr=errout, input=arg)
        result = pickle.loads(stdout_data)
        return result

    def super_execute(self):
        return super().execute(self.curr_folder, self.curr_file, None)


class FailedSimulationError(Exception):
    """
    Raised when a simulation fails that was not a result of a subprocess.run() call (currently only use with
    SbmlModelNoTimeout)
    """
    pass


class Action:
    """
    Represents a simulation action performed within a model
    """

    # Simulation method tokens a config-constructed action accepts: the network-based
    # methods (ode/ssa/pla) plus the network-free engines NFsim (``nf``) and RuleMonkey
    # (``rm``/``rulemonkey``). ``nf`` runs on both BNG2.pl and bngsim; RuleMonkey is a
    # bngsim-only engine (BNG2.pl has no equivalent), routed to the bngsim NF session
    # bridge. The bridge normalizes every spelling via ``bngsim.normalize_method`` and now
    # honors the data's explicit output points for both NF engines (#427).
    VALID_METHODS = ('ode', 'ssa', 'pla', 'nf', 'rm', 'rulemonkey')

    def output_length(self):
        """Number of output rows this action produces.

        One row per explicit output point when the grid is data-derived (ADR-0028
        ``explicit_points``, which always includes the forced ``t=0`` for a time course),
        else the uniform ``n_steps`` grid's row count (``stepnumber + 1``, including
        ``t_start``). Each backend's output for the action has this many rows; nothing in
        PyBNF sizes an array from it any more (``am`` allocates from the output itself, #990),
        and the tests hold every backend to it."""
        if getattr(self, 'explicit_points', None) is not None:
            return len(self.explicit_points)
        return self.stepnumber + 1


class TimeCourse(Action):
    """A time-course simulation action parsed from the PyBNF configuration file.

    This supports a subset of BioNetGen's ``simulate`` arguments (including
    ``steady_state``, which every backend honors -- ADR-0086).  For BNGL models,
    users should prefer writing actions directly in the BNGL file's ``begin
    actions`` block, which supports the full set of BioNetGen arguments (e.g.,
    ``atol``, ``rtol``, ``continue``, ``stop_if``).  Config-file actions are
    primarily intended for SBML models, which have no native action syntax.
    """

    def __init__(self, d, explicit_points=None):
        """
        :param d: A dict with string:string key-value pairs made up of user-entered data, specifying the attributes
        of this action.
        Valid dict keys are time:number, step:number, model:str (unused here), suffix: str,
        values: list of numbers (not implemented)
        Raises a PyBNF error if anything is wrong with the dict.
        :param explicit_points: Optional iterable of independent-variable (time) values
        at which the simulation should output, derived from an experiment's data (ADR-0028,
        Chunk 3). When given, the action outputs at exactly these time points instead of a
        uniform ``n_steps`` grid (BNGL ``sample_times`` / RoadRunner ``simulate(times=...)``).
        ``t=0`` is always included so integration starts at the model's baseline. A
        singleton ``[0]`` grid is a valid initial-state observation; SBML backends
        return the model's initialized state directly without integrating.
        """
        # Available keys and default values
        num_keys = {'time', 'step', 't_start'}
        str_keys = {'model', 'suffix', 'method'}
        int_keys = {'subdivisions', 'steady_state'}
        # Default values
        self.time = None  # Required (or derived from explicit_points below): the t_end endpoint
        self.t_start = 0.  # Integration start time (BNGL t_start); 0 unless stated (ADR-0028)
        self.step = 1.
        self.subdivisions = 1
        self.model = ''
        self.suffix = 'time_course'
        self.method = 'ode'
        # Steady-state measurement (ADR-0086, #521): the observation is the t -> infinity
        # limit (PEtab time=inf), not a point on a time grid, so the run relaxes to
        # equilibrium and the FINAL row is what gets scored. 0 = an ordinary time course;
        # the new-era loader sets 1 for a data grid whose only time is ``inf``.
        self.steady_state = 0


        # Transfer all the keys in the dict to my attributes of the same name
        for k in d:
            if k in num_keys:
                try:
                    num = float(d[k])
                except ValueError:
                    raise PybnfError(f'For key "time_course", the value of "{k}" must be a number.')
                self.__setattr__(k, num)
            elif k in int_keys:
                try:
                    num = int(d[k])
                except ValueError:
                    raise PybnfError(f'For key "time_course", the value of "{k}" must be an integer.')
                self.__setattr__(k, num)
            elif k in str_keys:
                self.__setattr__(k, d[k])
            else:
                raise PybnfError(f'"{k}" is not a valid attribute for "time_course".',
                                 '"{}" is not a valid attribute for "time_course". Possible attributes are: {}'.format(k, ','.join(num_keys.union(str_keys))))

        # New-era explicit output points (ADR-0028): when an experiment derives its
        # output grid from the data's independent-variable column, the time course
        # outputs at exactly those points rather than a uniform n_steps grid. ``t=0``
        # is forced in so integration always starts at the model's baseline -- BNG2.pl's
        # t_start defaults to 0 (and the bngsim BNGL bridge follows it, #872), but RoadRunner's
        # simulate(times=...) and bngsim's Simulator.run(sample_times=...), which the SBML path
        # calls, both begin integrating at the FIRST listed time (verified:
        # RoadRunner with times=[10,...] returns the initial condition at t=10, not the
        # evolved value), so without a leading 0 a data grid that starts at t>0 would
        # silently produce the wrong trajectory. The extra t=0 output row is harmless to
        # scoring, which matches by independent-variable value and ignores sim rows with
        # no corresponding data point (objective.py). Points are sorted and deduplicated:
        # the simulation outputs one row per distinct time; replicate data with repeated
        # times stacks extra measurement rows that all match that one sim row.
        self.explicit_points = None
        self.initial_state_only = False
        if explicit_points is not None:
            pts = sorted({float(p) for p in explicit_points} | {0.0})
            if pts[0] < 0.0:
                # Every backend starts the simulation at t = 0 (t_start), the clock the data's
                # times are read on: BNG2.pl writes no row before it (and neither does the bngsim
                # BNGL bridge, #872), and RoadRunner and bngsim's SBML path, which start a run at
                # its first listed time, would start it at the negative time instead and score
                # every reading against the model at the wrong time (#952).
                raise PybnfError(
                    f'The time_course with suffix "{self.suffix}" has data at t = {pts[0]:g}, '
                    'before t = 0, where its simulation starts',
                    f'The time_course with suffix "{self.suffix}" has data at t = {pts[0]:g}. '
                    "Its simulation starts at t = 0, and an experiment's times are read on that "
                    'clock, so no simulation can score the datum: BNG2.pl and the bngsim BNGL '
                    'bridge write no row before the start, and RoadRunner and bngsim for SBML '
                    'would start the run at the earliest time instead, scoring every reading at '
                    'the wrong time. A job imported from a PEtab problem whose period starts '
                    "before 0 keeps its times on the period's own clock, which the import does "
                    'not yet shift (lanl/PyBNF#951).')
            self.explicit_points = pts
            self.initial_state_only = pts == [0.0]
            if self.time is None:
                self.time = pts[-1]

        # A steady-state time course (ADR-0086, #521) has no output grid to derive: the
        # measurement is the equilibrium the run relaxes to, so ``time`` is not a readout
        # time the user must supply -- it is only the max-time BOUND on the relaxation
        # (bngsim's own ``steady_state(max_time=1e6)`` bound, matching the steady-state
        # parameter_scan of ADR-0046 and the unmeasured pre-equilibration phase of
        # ADR-0052). One output step spans [t_start, t_end], so the run emits the baseline
        # and the final (steady) row, whatever ``step`` would otherwise have said.
        self.steady_state = int(self.steady_state)
        if self.steady_state not in (0, 1):
            raise PybnfError('For key "time_course", the value for "steady_state" must be 0 or 1')
        if self.steady_state:
            if self.explicit_points is not None:
                raise PybnfError(
                    'A steady-state time_course has no output time grid (its measurement is '
                    'the t -> infinity limit), so it cannot also take explicit output points.')
            if self.time is None:
                self.time = 1e6
            self.step = self.time - self.t_start

        if self.time is None:
            raise PybnfError('For key "time_course" a value for "end" must be specified.')

        if self.method not in self.VALID_METHODS:
            raise PybnfError(
                f'Invalid time course method {self.method}. Options are '
                f'{", ".join(self.VALID_METHODS)}')

        if self.step == 0:
            raise PybnfError('For key "time_course", the value of "step" must be nonzero.')
        # A non-zero t_start (a uniform grid only -- the data-derived explicit_points path
        # forces a leading t=0 baseline, ADR-0028) shifts the integration window: the grid
        # spans [t_start, t_end], so n_steps = (t_end - t_start)/step. t_start defaults to 0,
        # so legacy/data-driven actions are unchanged.
        if self.time <= self.t_start and not self.initial_state_only:
            raise PybnfError(
                f'For key "time_course", t_end ({self.time}) must be greater than t_start '
                f'({self.t_start}).')
        self.stepnumber = int(np.round((self.time - self.t_start) / self.step))
        self.bng_codeword = 'simulate'

        # New-era pre-equilibration (ADR-0052, #440): when set, this time course is the
        # MEASUREMENT phase of a two-phase protocol -- an unmeasured steady-state
        # equilibration runs first, a parameter is perturbed, then this measurement runs
        # with the equilibrated state carried over. ``set_preequilibration`` fills these in;
        # ``BNGLModel.add_action`` reads them to emit the full action block. Default off, so
        # an ordinary time course is unchanged.
        self.preequilibrate = False
        self.equil_perturbations = []     # [(kind, name, value)] applied before equilibration
        self.measure_perturbations = []   # [(kind, name, value)] applied before measurement
        self.equil_max_time = 1e6         # steady-state run's max-time bound (early-stops sooner)
        self.equil_fixed_time = None      # fixed equilibration duration (NF: no steady-state solve)
        # Optional NFsim options (edition-2 method: nf); None => omitted from the emitted action.
        self.gml = None                   # global molecule limit
        self.complex = None               # track molecular complexes (0/1)

    def set_preequilibration(self, equil_perturbations, measure_perturbations,
                             equil_max_time=1e6, equil_fixed_time=None):
        """Mark this time course as the measured phase of a pre-equilibration protocol
        (ADR-0052). ``equil_perturbations`` are applied before the equilibration;
        ``measure_perturbations`` after it, before this measurement. Each is a list of
        ``(kind, name, value)`` tuples (``kind`` in ``{'param', 'species'}`` -- a parameter
        ``setParameter`` or a species ``setConcentration``, #474). The equilibration relaxes to
        STEADY STATE by default; ``equil_fixed_time`` instead runs it for that fixed duration (no
        steady-state solve) -- required for NF, which has no steady-state solve."""
        self.preequilibrate = True
        self.equil_perturbations = list(equil_perturbations)
        self.measure_perturbations = list(measure_perturbations)
        self.equil_max_time = equil_max_time
        self.equil_fixed_time = None if equil_fixed_time is None else float(equil_fixed_time)

class ParamScan(Action):
    """A parameter-scan action parsed from the PyBNF configuration file.

    This supports a subset of BioNetGen's ``parameter_scan`` arguments.  For
    BNGL models, users should prefer writing actions directly in the BNGL
    file's ``begin actions`` block, which supports the full set of BioNetGen
    arguments (e.g., ``steady_state``, ``atol``, ``rtol``).  Config-file
    actions are primarily intended for SBML models, which have no native action
    syntax.
    """

    def __init__(self, d, explicit_points=None):
        """
        :param d: A dict with string:string key-value pairs made up of user-entered data, specifying the attributes
        of this action.
        Valid dict keys are min:number, max:number, step:number, time:number, model:str (unused here), suffix: str,
        logspace: 0 or 1, param: str, values: list of numbers (not implemented)
        Raises a PyBNF error if anything is wrong with the dict.
        :param explicit_points: Optional iterable of scanned-parameter values at which the
        scan should output, derived from an experiment's data (ADR-0028, Chunk 3). When
        given, the scan outputs at exactly these values (BNGL ``par_scan_vals`` / a
        RoadRunner simulate loop over the values) instead of a uniform ``par_min..par_max``
        grid, and ``min``/``max``/``step`` become optional (derived from the values).
        """
        # Available keys and default values
        num_keys = {'min', 'max', 'step', 'time'}
        str_keys = {'model', 'suffix', 'param', 'method'}
        int_keys = {'subdivisions', 'logspace', 'steady_state'}
        required_keys = {'min', 'max', 'step', 'time', 'param'}
        # Default values
        self.min = None
        self.max = None
        self.step = None
        self.time = None
        self.logspace = 0
        self.param = None
        self.model = ''
        self.suffix = 'param_scan'
        self.method = 'ode'
        self.subdivisions = 1000
        # Steady-state default (ADR-0046): a new-era parameter scan runs each dose to
        # steady state (PEtab time=inf) rather than to a fixed endpoint. 0 = the legacy
        # fixed-endpoint behaviour; the new-era loader sets 1 (with no ``time``).
        self.steady_state = 0
        # Optional NFsim options (edition-2 method: nf); None => omitted from the emitted action.
        self.gml = None                   # global molecule limit
        self.complex = None               # track molecular complexes (0/1)

        # ``t_end`` is an accepted alias for ``time`` (the integration end time): for a
        # fixed-endpoint scan it is the readout time, and for a steady-state scan the
        # max-time bound of the parity fallback (ADR-0046). Map it onto ``time`` before the
        # key loop so a single attribute carries both senses; copy the dict so the caller's
        # is not mutated.
        d = dict(d)
        if 't_end' in d:
            d['time'] = d.pop('t_end')

        # Transfer all the keys in the dict to my attributes of the same name
        for k in d:
            if k in num_keys:
                try:
                    num = float(d[k])
                except ValueError:
                    raise PybnfError(f'For key "param_scan", the value of "{k}" must be a number.')
                self.__setattr__(k, num)
            elif k in int_keys:
                try:
                    num = int(d[k])
                except ValueError:
                    raise PybnfError(f'For key "time_course", the value of "{k}" must be an integer.')
                self.__setattr__(k, num)
            elif k in str_keys:
                self.__setattr__(k, d[k])
            else:
                raise PybnfError(f'"{k}" is not a valid attribute for "param_scan".',
                                 '"{}" is not a valid attribute for "param_scan". Possible attributes are: {}'.format(k, ','.join(num_keys.union(str_keys))))

        # New-era explicit scan values (ADR-0028): a parameter scan derives its swept
        # values from the data's independent-variable column (the scanned parameter),
        # outputting at exactly those values rather than a uniform par_min..par_max grid.
        # Unlike a time course, no 0 is forced in -- each scan point is an independent
        # simulation from the baseline, so there is no integration-start point to add and a
        # spurious 0 dose is not wanted. min/max/step are derived so the legacy required-key
        # check below is satisfied; explicit_points takes precedence at emit/run time.
        self.explicit_points = None
        if explicit_points is not None:
            pts = sorted({float(p) for p in explicit_points})
            if len(pts) == 0:
                raise PybnfError('A param_scan with explicit values needs at least one value.')
            self.explicit_points = pts
            if self.min is None:
                self.min = pts[0]
            if self.max is None:
                self.max = pts[-1]
            if self.step is None:
                self.step = (pts[-1] - pts[0]) if pts[-1] != pts[0] else 1.0

        # A steady-state scan (ADR-0046) integrates each dose to steady state, so ``time``
        # (the BNG ``t_end``) is not a readout time the user must supply -- it is only the
        # max-time BOUND used when bngsim's KINSOL solve does not converge and it falls back
        # to a long parity integration (warn-and-score-last-value). Default it to bngsim's
        # own ``steady_state(max_time=1e6)`` bound so that fallback is a genuine long run.
        self.steady_state = int(self.steady_state)
        if self.steady_state not in (0, 1):
            raise PybnfError('For key "param_scan", the value for "steady_state" must be 0 or 1')
        if self.steady_state and self.time is None:
            self.time = 1e6

        for k in required_keys:
            if self.__getattribute__(k) is None:
                raise PybnfError(f'For key "param_scan" a value for "{k}" must be specified.')
        self.logspace = int(self.logspace)
        if self.logspace not in (0, 1):
            raise PybnfError('For key "param_scan", the value for "logspace" must be 0 or 1')
        if self.method not in self.VALID_METHODS:
            raise PybnfError(
                f'Invalid time course method {self.method}. Options are '
                f'{", ".join(self.VALID_METHODS)}')

        if self.step == 0:
            raise PybnfError('For key "param_scan", the value of "step" must be nonzero.')
        self.stepnumber = int(np.round((self.max - self.min) / self.step))
        self.bng_codeword = 'parameter_scan'

        # New-era pre-equilibration (ADR-0052; #474): when set, this scan is the MEASURED phase
        # of a pre-equilibration protocol -- an unmeasured equilibration runs first, an
        # intervention (wash/bolus) perturbs, then this dose-response scan runs, each dose reset
        # to the carried post-intervention state (the preincubate->wash->dose-scan protocol).
        # ``set_preequilibration`` fills these in; ``BNGLModel.add_action`` reads them to emit the
        # full block. Default off, so an ordinary parameter scan is unchanged.
        self.preequilibrate = False
        self.equil_perturbations = []     # [(kind, name, value)] applied before equilibration
        self.measure_perturbations = []   # [(kind, name, value)] the intervention, before the scan
        self.equil_max_time = 1e6         # steady-state run's max-time bound (early-stops sooner)
        self.equil_fixed_time = None      # fixed equilibration duration (NF / fixed-time incubation)

    def set_preequilibration(self, equil_perturbations, measure_perturbations,
                             equil_max_time=1e6, equil_fixed_time=None):
        """Mark this parameter scan as the measured phase of a pre-equilibration protocol
        (ADR-0052; #474, the preincubate->wash->dose-scan protocol). ``equil_perturbations`` are
        applied before the equilibration; ``measure_perturbations`` (the intervention) after it,
        before the scan. Each is a list of ``(kind, name, value)`` tuples (``kind`` in
        ``{'param', 'species'}``). The equilibration relaxes to STEADY STATE by default;
        ``equil_fixed_time`` instead runs it for that fixed duration (required for NF, and used by
        a fixed-time pre-incubation)."""
        self.preequilibrate = True
        self.equil_perturbations = list(equil_perturbations)
        self.measure_perturbations = list(measure_perturbations)
        self.equil_max_time = equil_max_time
        self.equil_fixed_time = None if equil_fixed_time is None else float(equil_fixed_time)


class Mutation:

    def __init__(self, name, operation, value, is_species=False, is_param_ref=False):
        """
        Create a mutation
        :param name: Name of the variable to mutate (a parameter id, or -- when
            ``is_species`` -- a BNGL species pattern like ``IGF1(ds,hs,label~hot)``)
        :type name: str
        :param operation: Operation to perform on the target variable; one of + - * / =
            (a species perturbation supports only ``=``, an absolute setConcentration)
        :type operation: str
        :param value: The value to add/subtract/etc (depending on the operation). For a
            parameter perturbation a float; for a species perturbation (``is_species``) the
            setConcentration value -- a number OR a param-expression string
            (``IGF1_cold_conc*(NA*Vecf)``), kept unevaluated for inline emission (#474); for a
            parameter-reference perturbation (``is_param_ref``) a **free-parameter id** string
            whose current fit value supplies the amount (ADR-0076).
        :type value: float | str
        :param is_species: True when ``name`` is a BNGL species pattern targeted by a
            ``setConcentration`` (a wash / bolus), rather than a parameter (setParameter).
            A species perturbation is applied INLINE only in a pre-equilibration protocol
            (ADR-0052); it has no meaning as a mutant parameter-block change, so
            :meth:`mutate` refuses it.
        :type is_species: bool
        :param is_param_ref: True when ``value`` is a free-parameter *id* (not a number): the
            condition sets ``name`` to that parameter's current fit value -- a per-condition
            estimated initial condition (PEtab's parameter-valued condition ``targetValue``,
            ADR-0076). The amount is resolved from the PSet at apply time (:meth:`amount`); the
            reference is to the fit vector, not a model quantity, so it is backend-agnostic.
        :type is_param_ref: bool
        """
        self.name = name
        self.operation = operation
        self.value = value
        self.is_species = is_species
        self.is_param_ref = is_param_ref
        if operation not in ('+', '-', '*', '/', '='):
            raise RuntimeError(f'Invalid mutation operation {operation}')
        self.old = None
        logger.debug(f'Created mutation {self.name} {self.operation} {self.value}')

    def amount(self, param_values=None):
        """The numeric right-hand-side amount this mutation applies to its target.

        A plain numeric perturbation passes its ``value`` through. A parameter-reference
        perturbation (``is_param_ref`` -- a per-condition estimated initial condition,
        ADR-0076) resolves ``value`` (a free-parameter id) against ``param_values``, a
        ``{param_id: value}`` snapshot of the model's current PSet; the reference is to the
        fit vector, so the same lookup serves every backend. Raises :class:`PybnfError` when
        the referenced id is not a free parameter of the fit (a clearer message than a
        downstream ``KeyError``)."""
        if not self.is_param_ref:
            return self.value
        if param_values is None or self.value not in param_values:
            raise PybnfError(
                f"Condition perturbation '{self.name} {self.operation} {self.value}' sets "
                f"'{self.name}' to the value of parameter '{self.value}', but '{self.value}' is "
                f"not a free parameter of this fit. A parameter-valued condition targetValue "
                f"must reference a declared free parameter (ADR-0076).")
        return float(param_values[self.value])

    def mutate(self, num, param_values=None):
        """
        Applies this mutation
        :param num:
        :param param_values: the ``{param_id: value}`` PSet snapshot used to resolve a
            parameter-reference (``is_param_ref``) value; unused for a numeric perturbation.
        :return: float
        """
        if self.is_species:
            raise PybnfError(
                f"Species perturbation setConcentration(\"{self.name}\", {self.value}) can only "
                "be applied inline in a pre-equilibration experiment (as an intervention between "
                "the equilibration and the measured phase, ADR-0052/#474) -- not as a mutant "
                "parameter-block change. Use it in a condition consumed by an experiment's "
                "'preequilibrate:' or measurement 'condition:'.")
        self.old = num
        amount = self.amount(param_values)
        if self.operation == '=':
            return amount
        elif self.operation == '+':
            return num + amount
        elif self.operation == '-':
            return num - amount
        elif self.operation == '*':
            return num * amount
        elif self.operation == '/':
            return num / amount

    def undo(self):
        """
        Undo the mutation we just did
        :return: float
        """
        if self.old is None:
            raise RuntimeError('Called undo() on a Mutation that was not performed')
        old = self.old
        self.old = None
        return old


class MutationSet:
    """
    A set of mutations that represents a mutant model
    """
    def __init__(self, mutations=(), suffix=''):
        """

        :param mutations: The mutations to include in this MutationSet
        :type mutations: iterable of Mutant
        :param suffix: The simulation suffix for this mutant. This will be appended to the action suffix
        :type suffix: str
        """
        self.mutations = mutations
        self.suffix = suffix
        logger.debug('Created MutationSet with %i mutations' % len(self.mutations))

    def __iter__(self):
        return iter(self.mutations)


def unmatched_target_error(mut, mi, model_name, kinds='species or global parameter'):
    """The error for a mutation ``mi`` of ``mut`` whose target the model does not have (#838).
    The configuration refuses one when it loads, so this is reached by a model that did not
    come from a load: one resumed from an older backup, or built in Python."""
    return PybnfError(
        f"Mutant or condition '{mut.suffix}' perturbs '{mi.name}', but model '{model_name}' has no "
        f"{kinds} with that name, so the perturbation would have no effect.",
        hint="A resumed fit keeps the models of the run it continues. If the configuration file "
             "has been corrected since that run, start a new fit instead of resuming it.")


class ModelError(Exception):
    # These are sometimes but not always user-generated, so need to be able to pass the info back to the
    # user exception handler.
    def __init__(self, message):
        self.message = message


class FreeParameter:
    """
    Class representing a free parameter in a model
    """

    def __init__(self, name, type, p1, p2, value=None, bounded=True, lb=None, ub=None,
                 initialization_distribution=INITIALIZATION_PRIOR,
                 initialization_lb=None, initialization_ub=None, p3=None):
        """
        Initializes a FreeParameter object based on information parsed from the configuration file

        :param name: The name of the parameter as it appears in the model
        :type name: str
        :param type: The type of the parameter as defined in the configuration file
        :type type: str
        :param p1: The first value governing the variable (lower bound or mean or initial value)
        :type p1: float
        :param p2: The second value governing the parameter (upper bound or standard deviation or step size)
        :type p2: float
        :param p3: The third distribution parameter, used only by a three-parameter prior
         family (student_t's scale, after df/location -- ADR-0057). ``None`` for the one- and
         two-parameter families and the no-prior carriers. Such families are authored only
         through the new-era ``parameter:`` record (no legacy positional form).
        :type p3: float
        :param value: The parameter's numerical value
        :type value: float
        :param bounded: Determines whether the parameter should be bounded after initial sampling
         (only relevant if parameter's initial distribution is bounded)
        :param lb: Optional lower truncation bound (in theta) for an unbounded-support
         prior (normal/laplace/log-*). With a finite ``lb`` and ``ub`` the prior is
         truncated to a two-sided reflecting box (ADR-0020, issue #411); an infinite
         bound on one side (or ``None``) gives a half-bounded box -- a single
         reflecting wall, the ``ub->inf`` limit of the fold (ADR-0047, issue #432).
         Both sides infinite/``None`` is the untruncated prior. A bound at or beyond the
         family's own support (``0`` below a gamma) truncates nothing either: it is the
         support wall, so ``lb=0, ub=inf`` on a gamma builds the untruncated prior (#1090).
         A family whose support is a finite interval (beta) keeps any declared finite
         bound as a truncation, so ``lb=0, ub=1`` on a beta is the finite box it states.
         Distinct from ``p1``,
         which is the family's location/scale, not a bound. Ignored for the Uniform
         families, whose bounds are ``p1``/``p2``.
        :param ub: Optional upper truncation bound (in theta); see ``lb``.
        :param initialization_distribution: Which distribution should generate
         algorithm start points: ``prior`` (backward-compatible) or ``bounds``.
        :param initialization_lb: Optional lower initialization bound in theta,
         used when ``initialization_distribution`` is ``bounds``.
        :param initialization_ub: Optional upper initialization bound in theta.
        """
        self.name = name
        self.type = type
        self.p1 = p1
        self.p2 = p2
        self.p3 = p3
        # The truncation box (in theta) requested for an unbounded-support family,
        # preserved verbatim so set_value can reconstruct the parameter (ADR-0020).
        self.trunc_lb = lb
        self.trunc_ub = ub
        self.initialization_distribution = initialization_distribution or INITIALIZATION_PRIOR
        self.initialization_lb = initialization_lb
        self.initialization_ub = initialization_ub
        if self.initialization_distribution not in INITIALIZATION_DISTRIBUTIONS:
            valid = ', '.join(sorted(INITIALIZATION_DISTRIBUTIONS))
            raise PybnfError(
                f"Parameter {self.name}: unknown initialization_distribution "
                f"{self.initialization_distribution!r}; expected one of {valid}.")
        if (self.initialization_lb is None) != (self.initialization_ub is None):
            raise PybnfError(
                f"Parameter {self.name}: initialization bounds need both lb and ub "
                f"(got lb={self.initialization_lb}, ub={self.initialization_ub}).")

        # The prior (distribution family in sampling space u) and the scale
        # (theta<->u transform) are resolved from the legacy *_var keyword via the
        # registry-derived map -- a behavior-preserving split (ADR-0010, M2.3).
        try:
            self._prior, self._scale = build_prior(type, p1, p2, p3)
        except PybnfError as exc:
            raise PybnfError(
                f"Parameter '{self.name}': {exc.log_message}",
                f"Parameter '{self.name}': {exc.message}") from None

        if self._prior.has_bounded_support:
            # Uniform: the bounds are p1/p2 in theta; the reflecting box is gated by
            # the b/u flag (replaces re.search('uniform', type)). Truncation bounds
            # do not apply -- the support is the family's own box.
            self.bounded = bounded
            self.lower_bound = -np.inf if not self.bounded else self.p1
            self.upper_bound = np.inf if not self.bounded else self.p2
        else:
            # Unbounded-support family with a (possibly one-sided) truncation box
            # (ADR-0020/0047). Bounds are in theta; a None or an explicit infinity on
            # a side means "no wall there". The reflecting box and the TruncatedPrior
            # both live in sampling space u, so detect open-ness there: an open side is
            # +-inf in u (linear -inf/inf, or a log family's natural floor 0 ->
            # log10(0) = -inf). A doubly-open box is just the untruncated prior; a
            # single finite u-wall is a half-bounded box (the ub->inf limit of the
            # two-sided fold); two finite walls are the original two-sided box.
            lo_theta = -np.inf if lb is None else float(lb)
            hi_theta = np.inf if ub is None else float(ub)
            lo_u = self._bound_to_u(lo_theta)
            hi_u = self._bound_to_u(hi_theta)
            if np.isnan(lo_u) or np.isnan(hi_u):
                raise PybnfError(
                    f"Parameter {self.name}: truncation bound is invalid in sampling "
                    f"space (a {self._scale.name} scale needs a positive lower bound), "
                    f"got theta [{lo_theta}, {hi_theta}].")
            if not lo_u < hi_u:
                raise PybnfError(
                    f"Parameter {self.name}: truncation bounds must be increasing in "
                    f"sampling space, got theta [{lo_theta}, {hi_theta}].")
            # The family's own support is a wall in its own right (#711). The positive
            # families (gamma/exponential/chisquare/rayleigh/weibull/inv_gamma/half_normal/
            # half_cauchy) are open below at u = 0 and beta is closed at both ends of
            # [0, 1]; outside that interval the declared prior density is exactly 0, so
            # there is nothing for a fit to find. Built from lb/ub alone, an omit-both
            # declaration -- the documented "untruncated prior" shorthand -- gave such a
            # family the doubly-infinite box of a normal, so set_value stored a negative
            # rate constant verbatim and a prior-ignoring population optimizer (de/pso/ss,
            # which add no prior term to the objective) could report a best fit from the
            # zero-density region, silently. Three declaration paths reach this
            # constructor and only one of them checks a bound against the support
            # (parameter_record._graded_truncation_bounds, on the `parameter:` record), so
            # the intersection belongs here, where all three meet. The PEtab importer in
            # particular relies on it: _truncation_box returns (None, None) for bounds
            # that cover the natural domain, so `lowerBound: 0` on a gamma row arrives as
            # no bound at all and takes its floor from the support. See ADR-0047, whose
            # amendment records why this is a fix rather than a new rule.
            supp_lo_u, supp_hi_u = self._prior.support()
            # Whether the declared bounds truncate anything -- decided before the support
            # is folded in below, because the two do different things (see the branch). A
            # side truncates only where its bound lies strictly inside the support. A bound
            # at the support's endpoint, or beyond it, cuts no mass: on a family whose
            # support is open on a side (gamma's [0, inf)) it is the support wall and
            # nothing more. ADR-0047 makes `lower: 0, upper: inf` on a gamma the explicit
            # spelling of the untruncated prior, equivalent to omitting both bounds.
            # Testing the bounds for finiteness instead made that spelling a
            # TruncatedPrior, which the start-point optimizers take as a box, while the
            # omit-both declaration stayed unbounded; PEtab writes both as 0/inf, so an
            # export and import turned the one into the other (#1090).
            #
            # A family whose support is a finite interval (beta's [0, 1]) is the exception.
            # There a declared bound closes a finite box even at the support, and a finite
            # box is what the start-point optimizers and profile likelihood search. Treating
            # it as no truncation would leave a beta no way into them short of a wall such
            # as 1e-300, and no PEtab round trip is at stake, since PyBNF does not export a
            # beta prior. So any declared finite bound on such a family still truncates, as
            # before #1090.
            finite_support = bool(np.isfinite(supp_lo_u) and np.isfinite(supp_hi_u))
            truncated = (lo_u > supp_lo_u or hi_u < supp_hi_u
                         or (finite_support and bool(np.isfinite(lo_u) or np.isfinite(hi_u))))
            # Only the binding side is re-derived: the declared side stays the user's own
            # number in theta, because 10 ** log10(20) is above 20, so round-tripping a
            # wall through u would move it out of the box the user wrote (#753, #750).
            if supp_lo_u > lo_u:
                lo_u, lo_theta = supp_lo_u, self._scale.inverse(supp_lo_u)
            if supp_hi_u < hi_u:
                hi_u, hi_theta = supp_hi_u, self._scale.inverse(supp_hi_u)
            if not lo_u < hi_u:
                raise PybnfError(
                    f"Parameter {self.name}: truncation bounds [{lb}, {ub}] do not "
                    f"overlap the {self.type} prior's support, which is theta "
                    f"[{self._scale.inverse(supp_lo_u)}, {self._scale.inverse(supp_hi_u)}] "
                    f"-- the whole box lies in the zero-density region (likely a wrong "
                    f"family or scale).")
            if np.isfinite(lo_u) or np.isfinite(hi_u):
                # At least one finite wall -- a half- or two-sided reflecting box. The fold
                # (_reflect) handles one infinite wall as the ub->inf limit of the triangle
                # wave.
                #
                # Only a declared wall inside the support (or, on a finite-support family,
                # any declared wall -- see `truncated` above) also truncates the prior's
                # density and sampling. A wall that is only the family's support truncates
                # nothing (the retained mass over the support is 1), and wrapping it would
                # still report has_bounded_support -- which is the box optimizers' "this is
                # a box to search" test (local_base._is_box_start, config._declaration_kind),
                # and a half-line is not a box. So a support wall moves the reflecting box
                # and nothing else, whether it was declared or not.
                self.bounded = True
                self.lower_bound = lo_theta
                self.upper_bound = hi_theta
                if truncated:
                    self._prior = TruncatedPrior(self._prior, lo_u, hi_u)
            else:
                # Both sides open (e.g. an explicit -inf/inf) -- the untruncated prior,
                # identical to omitting the bounds (the bounded flag is meaningless for
                # an unbounded-support family without a box).
                self.bounded = False
                self.lower_bound = -np.inf
                self.upper_bound = np.inf

        if self.lower_bound > self.upper_bound:
            raise PybnfError(f"Parameter {self.name} has a lower bound that is greater than its upper bound")
        if self.lower_bound == self.upper_bound:
            raise PybnfError(
                f"Parameter {self.name} has equal lower and upper bounds ({self.lower_bound})",
                f"Parameter '{self.name}' has equal lower and upper bounds ({self.lower_bound}). "
                "A free parameter must span a non-empty interval; to fix a parameter at a "
                "constant value, set it in the model file or a condition rather than declaring "
                "a zero-width free parameter.")
        if self.initialization_distribution == INITIALIZATION_BOUNDS:
            self._initialization_bounds_u()

        # Determine a positive value that can serve as the default for network generation
        self.default_value = None
        if self.lower_bound > 0.0:
            self.default_value = self.lower_bound
        elif np.isfinite(self.upper_bound):
            self.default_value = self.upper_bound
        else:
            self.default_value = 1.0

        # ``is not None``, not truthiness: 0.0 is a legitimate value for a linear parameter,
        # and guarding on ``if value:`` let exactly that one value skip the bounds check and
        # be stored out of box (#583). Every ``set_value`` passes its new value through here
        # positionally, so this check runs on every assignment, not just at declaration.
        if value is not None:
            if not self.lower_bound <= value <= self.upper_bound:  # not quite precise, but works well
                raise OutOfBoundsException(f"Free parameter {self.name} cannot be assigned the value {value}")
        self.value = value

        self.log_space = self._scale.is_log
        self.scale_name = self._scale.name

    @property
    def _distribution(self):
        """The prior's underlying frozen scipy.stats distribution, or None for a
        no-prior var/logvar. A back-compat passthrough: the family/scale split now
        owns the math (ADR-0010), but load_priors and the tests still read this."""
        return self._prior.frozen

    def to_sampling_space(self, theta):
        """Map a stored value ``theta`` into the sampling space ``u`` the prior and
        the proposal arithmetic operate in -- ``log10(theta)`` for a log parameter,
        identity otherwise.

        The **public** peer of the private ``_scale.forward`` (ADR-0010), added so
        the algorithm layer asks the parameter for the transform instead of
        inlining ``np.log10(x) if v.log_space else x`` at a dozen sites (#412).
        Accepts a scalar or a numpy array (the histogram path passes a column)."""
        return self._scale.forward(theta)

    def from_sampling_space(self, u):
        """Map a sampling-space value ``u`` back to a stored value -- ``10**u`` for a
        log parameter, identity otherwise. The inverse of :meth:`to_sampling_space`
        and the public peer of ``_scale.inverse``.

        Unguarded, bit-for-bit ``10.0 ** u`` (matching the inline ``10**`` the
        proposal arithmetic already used); an out-of-range result is handled by the
        box clamp / reflection at the call site. The *guarded* inverse for
        user-supplied ``logvar`` / ``lognormal`` start values is the separate
        ``exp10`` helper, which raises a configuration hint on overflow (#412)."""
        return self._scale.inverse(u)

    def d_from_sampling_space(self, u):
        """``d theta/d u`` at a sampling-space point ``u`` -- the analytic derivative of
        :meth:`from_sampling_space` (``1`` for a linear parameter, ``ln(10)*10**u`` for a
        log10 one, ``exp(u)`` for a natural-log one).

        The public peer of ``Scale.d_inverse`` (ADR-0087), and the diagonal of the
        native -> sampling Jacobian the gradient path applies once at the end of assembly
        (ADR-0029): closed form, so an ordinary log-scaled gradient fit needs no autodiff
        and hence no optional ``pybnf[jax]`` extra (#524). Raises ``NotImplementedError``
        for a custom scale that defines no derivative, which the gradient assembly answers
        by autodiffing :meth:`from_sampling_space_jax` instead."""
        return self._scale.d_inverse(u)

    def from_sampling_space_jax(self, u):
        """JAX-traceable peer of :meth:`from_sampling_space` (the ``u -> theta`` map,
        ADR-0059).

        The gradient-based ``hmc`` sampler evaluates the model's NLL at
        ``theta = scale.inverse(u)`` inside ``jax.grad``, so a log-scaled parameter
        composes with NUTS. Delegates to ``Scale.inverse_jax`` (``10**u`` / ``exp(u)`` /
        identity), keeping the sampler off the private ``_scale``; no Jacobian is added
        here -- the prior is defined in ``u`` (ADR-0010), so ``theta`` enters only through
        the likelihood."""
        return self._scale.inverse_jax(u)

    def prior_support(self):
        """The prior family's ``(lo, hi)`` support in **sampling space** ``u`` (ADR-0010).

        The information a support-aware unconstraining bijector keys on (ADR-0059 item 5):
        the gradient-based ``hmc`` sampler builds one bijector per parameter from this to
        reparameterize a constrained prior onto the unbounded space NUTS samples. Delegates
        to ``Prior.support`` -- e.g. ``(-inf, inf)`` for a normal, ``(0, inf)`` for a positive
        family, ``(lo, hi)`` for a uniform/``loguniform`` box or a truncated prior -- so the
        bijection respects the parameter's scale automatically (a ``loguniform`` box is finite
        in ``log10`` space, where its prior and proposal arithmetic already live)."""
        return self._prior.support()

    def set_value(self, new_value, reflect=True):
        """
        Creates a copy of the parameter with the given value

        :param new_value: A numeric value assigned to the FreeParameter
        :type new_value: float
        :param reflect: Determines whether to reflect the parameter value if it is outside of the defined bounds
        :type reflect: bool
        :return: FreeParameter
        """
        if new_value < self.lower_bound or new_value > self.upper_bound:
            if not reflect:
                raise OutOfBoundsException(f"Parameter {self} is outside of bounds")
            # NB: this deliberately does NOT write to self. It used to set
            # ``self.value = self.lower_bound`` when the template carried no value, which
            # mutated the shared FreeParameter living in ``Configuration.variables`` -- the
            # one every Algorithm aliases and every ``set_value`` copies from. Nothing read
            # the value it wrote (``_reflect`` uses only the bounds and the scale), but the
            # contamination rode into the algorithm's pickle and so survived a checkpoint
            # and a --resume (#583).
            # The fold lands inside the box, a wall included: a proposal within a
            # rounding of one folds onto it rather than a hair past it, which the
            # constructor's bounds check below would reject.
            adj = self._reflect(new_value)
            # `!r` on a plain float rather than `:f`. These two values routinely differ
            # only in their last bits -- the common case is a proposal a rounding past a
            # wall, folded onto it -- so at %f's six decimals the line printed the same
            # number twice and refuted itself: "Assigned value 20.000000 is out of defined
            # bounds: [1.2, 20.0].  Adjusted to 20.000000". Below 1e-6 both printed as
            # 0.000000 (#753). `repr` of a float is the shortest string that round-trips,
            # so it shows what is needed and no more; `float()` first so a numpy scalar
            # prints as its value rather than np.float64(...). The bounds already print at
            # full precision, str of a float being its repr.
            logger.debug(f'Assigned value {float(new_value)!r} is out of defined bounds: '
                         f'[{self.lower_bound}, {self.upper_bound}].  Adjusted to {float(adj)!r}')
            new_value = adj
        return FreeParameter(self.name, self.type, self.p1, self.p2, new_value,
                             bounded=self.bounded, lb=self.trunc_lb, ub=self.trunc_ub,
                             initialization_distribution=self.initialization_distribution,
                             initialization_lb=self.initialization_lb,
                             initialization_ub=self.initialization_ub, p3=self.p3)

    def _bound_to_u(self, theta):
        """Map a theta box-edge to sampling space ``u``, mapping an open side to
        ``+-inf`` without tripping numpy's ``log10`` warnings.

        On a log scale the family's natural floor (theta ``0`` or ``-inf``) is
        ``-inf`` in ``u``, and a *finite negative* theta is invalid -- it returns
        ``nan`` for the caller to reject (rather than warning via ``log10`` of a
        non-positive). Linear's ``forward`` already maps ``+-inf`` cleanly (ADR-0047).
        """
        if self._scale.is_log and theta <= 0.0:
            return -np.inf if (theta == 0.0 or theta == -np.inf) else np.nan
        return self._scale.forward(theta)

    def _reflect(self, new):
        """Reflect a proposed value back inside the parameter's bounds.

        The fold is computed in sampling space ``u`` (the scale owns the theta<->u
        transform, so log parameters reflect in log10 space). With two finite walls
        it is the triangle-wave fold of ``new`` into ``[lb, ub]``; with one infinite
        wall (a half-bounded box, ADR-0047) it degenerates to a single reflection at
        the finite wall -- the ``ub->inf`` limit of that wave. Both are symmetric,
        measure-preserving involutions depending only on the proposed value, so a
        random-walk proposal followed by the fold stays symmetric and the plain
        Metropolis acceptance the MCMC samplers use still targets the correct
        bound-restricted posterior. Closed form (no per-reflection iteration) makes
        it exact for an arbitrarily large step, with no iteration cap.

        Two roundings can carry the result a hair *outside* the box, and both are
        guarded, because the caller hands the value to the constructor, whose bounds
        check raises :class:`OutOfBoundsException` and ends the fit:

        * **The fold's own arithmetic beside the lower wall.** The wave is carried as
          the distance travelled from ``lo_u``, so a proposal one ulp below it wraps
          to a distance of 0 and folds to ``lo_u`` itself. Reconstructed from the far
          wall, as ``hi_u - (q - width)``, the same proposal gave ``hi_u - width``:
          on ``[0.1, 5]`` that is 0.09999999999999964, below the wall, and on a wide
          box it misses ``lo_u`` by an ulp of the *larger* number (1e-07 on
          ``[1e-09, 1e+09]``) -- inside the box, but nowhere near the proposal. Beside
          the upper wall the sum ``lo_u + width`` can overshoot ``hi_u``, by an ulp of
          ``hi_u``, and the clip below takes that back.
        * **The theta<->u round trip on a log scale**, where ``10 ** log10(30)`` is
          30.000000000000004: above its own wall whatever the fold does with it.

        So the folded value is clipped into the box last. The clip can only move a
        value that is already within a rounding of a wall, so the fold stays the
        symmetric map the samplers rely on everywhere it is not exact anyway. It can
        return a bound exactly, which the reflective number line never realizes on
        its own.
        """
        if self.lower_bound == self.upper_bound:
            return self.lower_bound
        lo_u = self._bound_to_u(self.lower_bound)
        hi_u = self._bound_to_u(self.upper_bound)
        new_u = self._scale.forward(new)
        if self._scale.is_log:
            # theta as well as u. The common fold on a log scale is a proposal a rounding
            # past a wall in theta, and log10 rounds that back onto the wall, so u alone
            # cannot explain the line: it would report a reflection of a value whose
            # ``new`` is printed as exactly equal to ``ub`` (#753).
            logger.debug(f"Reflecting in log space: theta={float(new)!r} new={new_u} "
                         f"lb={lo_u} ub={hi_u}")

        lo_finite = np.isfinite(lo_u)
        hi_finite = np.isfinite(hi_u)
        if lo_finite and hi_finite:
            # Two finite walls: the periodic triangle-wave fold, as the distance
            # travelled from the lower wall along the wave.
            width = hi_u - lo_u
            travelled = (new_u - lo_u) % (2.0 * width)
            folded = lo_u + min(travelled, 2.0 * width - travelled)
        elif lo_finite:
            # Open above: one reflecting wall at lo_u.
            folded = new_u if new_u >= lo_u else 2.0 * lo_u - new_u
        elif hi_finite:
            # Open below: one reflecting wall at hi_u.
            folded = new_u if new_u <= hi_u else 2.0 * hi_u - new_u
        else:
            # Both sides open -- no wall to fold into (an unbounded parameter never
            # reaches here; set_value only reflects an out-of-bounds value).
            folded = new_u

        theta = self._scale.inverse(folded)
        # The guarantee, after both roundings: never hand the constructor a value its
        # bounds check would reject. Written as comparisons rather than np.clip so a
        # NaN (an inf proposal folds to one) still travels to that check, as it did.
        if theta < self.lower_bound:
            return self.lower_bound
        if theta > self.upper_bound:
            return self.upper_bound
        return theta

    def sample_value(self, rng):
        """
        Samples a value from this parameter's objective prior distribution.

        :param rng: the caller's np.random.Generator, passed through to the prior
        :return: new FreeParameter instance or None
        """
        if not self._prior.has_prior:
            raise PybnfError(f"Parameter {self.name} does not have a sampling distribution")

        return self.set_value(self._scale.inverse(self._prior.rvs(rng)))

    def _initialization_bounds_u(self):
        """Finite initialization box in sampling space ``u``.

        ``bounds`` initialization spans the parameter's reflecting box when one
        exists (including PEtab-truncated normal/laplace priors) and otherwise
        falls back to a finite prior support (plain uniform/loguniform). The
        algorithms also operate in ``u``, so log parameters initialize uniformly
        over log-bounds.

        Raises when there is no such box, which is a configuration error and is reported as
        one: the refusal names ``initialization_distribution`` (the key that asked for the
        box), prints the bounds in the parameter's **own units** rather than in ``u``, and
        carries the two remedies as hints (#799). It used to print the sampling-space pair,
        so a parameter declared ``lower: 1e-12`` was refused with ``got [-12.0, inf]`` -- a
        number appearing nowhere in the user's conf.
        """
        if self.initialization_lb is not None:
            lo_theta, hi_theta = float(self.initialization_lb), float(self.initialization_ub)
            lo_u, hi_u = self._bound_to_u(lo_theta), self._bound_to_u(hi_theta)
            declared = 'the initialization bounds declared for it are'
        elif np.isfinite(self.lower_bound) and np.isfinite(self.upper_bound):
            lo_theta, hi_theta = self.lower_bound, self.upper_bound
            lo_u, hi_u = self._bound_to_u(lo_theta), self._bound_to_u(hi_theta)
            declared = 'its bounds are'
        elif self._prior.has_bounded_support:
            lo_u, hi_u = self._prior.support()
            lo_theta, hi_theta = self.lower_bound, self.upper_bound
            declared = 'its bounds are'
        elif self.trunc_lb is not None or self.trunc_ub is not None:
            # Bounds were declared but lie at the prior's own support, so they truncate
            # nothing (#1090) and the prior has no box -- still the bounds the user wrote,
            # so describe those, in the user's numbers.
            lo_theta = -np.inf if self.trunc_lb is None else float(self.trunc_lb)
            hi_theta = np.inf if self.trunc_ub is None else float(self.trunc_ub)
            # They cut nothing, so the region they leave is the support itself, and its open
            # sides are the support's: a gamma's floor closes it below however it was written.
            supp_lo_u, supp_hi_u = self._prior.support()
            raise self._refuse_initialization_box(
                'its bounds are', lo_theta, hi_theta,
                lo_open=supp_lo_u == -np.inf, hi_open=supp_hi_u == np.inf)
        else:
            raise self._no_initialization_box(
                f'{self.name} declares no bounds, and its {self.type} prior has no finite '
                f'support to fall back on', self._bound_to_u(self.lower_bound) == -np.inf,
                self._bound_to_u(self.upper_bound) == np.inf)

        if not (np.isfinite(lo_u) and np.isfinite(hi_u)) or lo_u >= hi_u:
            # Open is a question about u: on a log scale a lower bound of 0 is u = -inf.
            raise self._refuse_initialization_box(
                declared, lo_theta, hi_theta,
                lo_open=self._bound_to_u(lo_theta) == -np.inf,
                hi_open=self._bound_to_u(hi_theta) == np.inf)
        return lo_u, hi_u

    def _refuse_initialization_box(self, declared, lo, hi, lo_open, hi_open):
        """The refusal for a box given in theta (``lo``, ``hi``) that is not a finite box in
        ``u``. The description and the hint both go by ``lo_open``/``hi_open``, so the hint
        asks to close exactly the sides the description calls open."""
        return self._no_initialization_box(
            f'{declared} {self._describe_box(lo, hi, lo_open, hi_open)}', lo_open, hi_open)

    def _describe_box(self, lo, hi, lo_open, hi_open):
        """The declared box in the parameter's **own units**, saying what is wrong with it.

        ``lo_open``/``hi_open`` say which sides leave the region open in sampling space ``u``,
        which the caller knows and the theta numbers alone do not: on a log scale a lower
        bound of 0 is open, and a bound written at a half-line family's floor is not (#1090).

        ``repr`` on the floats, not ``%f``: these bounds are routinely far from 1 (a rate
        constant floored at 1e-12 prints as ``0.000000`` at six decimals), and repr is the
        shortest string that round-trips -- the same reasoning as :meth:`set_value`'s log
        line (#753)."""
        box = f'lower {float(lo)!r}, upper {float(hi)!r}'
        if lo_open or hi_open:
            on_log = (f' ({self.name} is sampled in {self._scale.name}, where a lower bound of '
                      f'0 is open)' if lo_open and self._scale.is_log and np.isfinite(lo) else '')
            if lo_open and hi_open:
                return f'{box} -- open on both sides{on_log}, so there is no region to draw over'
            return (f'{box} -- open {"below" if lo_open else "above"}{on_log}, so the region to '
                    f'draw over is a half-line rather than a box')
        if self._scale.is_log and (lo <= 0.0 or hi <= 0.0):
            return (f'{box} -- and {self.name} is sampled in {self._scale.name}, where a '
                    f'bound of 0 or below has no finite value')
        return f'{box} -- which is not an increasing range'

    def _no_initialization_box(self, because, lo_open, hi_open):
        """The refusal for ``initialization_distribution = 'bounds'`` with no finite box.

        One :class:`PybnfError`, built in one place so both raise sites in
        :meth:`_initialization_bounds_u` say the same thing: what was asked for, why this
        parameter cannot supply it, and the two ways out. ``lo_open``/``hi_open`` say which
        sides are open in sampling space ``u``, and the hint names only those -- telling
        someone who wrote ``lower: 1e-12, upper: inf`` to "give it a lower and an upper" is
        advice they have half-followed already.

        The remedies ride as ``hint``\\ s rather than as a ``user_message``, so they are
        appended to the diagnosis instead of replacing it: a refusal that shows only a
        generic remedy discards its own reason (#527)."""
        missing = [side for side, is_open in (("'lower:'", lo_open), ("'upper:'", hi_open))
                   if is_open]
        if len(missing) == 1:
            fix = f"Give {self.name} a finite {missing[0]} bound, so there is a box to draw over"
        elif missing:
            fix = (f"Give {self.name} finite {' and '.join(missing)} bounds, so there is a box "
                   f"to draw over")
        else:
            fix = f"Give {self.name} a box whose lower bound is below its upper bound"
        return PybnfError(
            f"Parameter {self.name}: initialization_distribution = 'bounds' draws start "
            f"points uniformly over a finite box, but {because}.",
            hint=[fix,
                  f"Or remove 'initialization_distribution = bounds' to draw {self.name} "
                  f"from its prior instead -- the default, which needs no finite box"])

    @property
    def has_bounded_initialization(self):
        """Whether this parameter can participate in Latin-hypercube seeding."""
        if self.initialization_distribution == INITIALIZATION_BOUNDS:
            return True
        return self._prior.has_bounded_support

    def sample_initial_value(self, rng):
        """Draw a start-point value from the configured initialization distribution."""
        if self.initialization_distribution == INITIALIZATION_PRIOR:
            return self.sample_value(rng)
        return self.initial_value_from_quantile(rng.random())

    def prior_logpdf(self, value):
        """
        Evaluate the log prior density for a regular-space parameter value.

        For log-space variables, the prior is evaluated in base-10 logarithmic
        space to match the historical parameterization of lognormal_var and
        loguniform_var.
        """
        if not self._prior.has_prior:
            return 0.
        if self.log_space and value <= 0.:
            return -np.inf
        return float(self._prior.logpdf(self._scale.forward(value)))

    def prior_logpdf_jax(self, u):
        """JAX-traceable log prior density at a **sampling-space** value ``u`` (ADR-0059).

        The JAX peer of :meth:`prior_logpdf`, used by the gradient-based ``hmc`` sampler.
        It takes ``u`` directly (HMC samples in ``u``, where the prior is defined --
        ADR-0010), so there is no ``theta -> u`` forward transform and no Jacobian here;
        the family supplies the differentiable log-density via ``Prior.logpdf_jax``. A
        no-prior carrier contributes ``0`` (``NoPrior.logpdf_jax``). Keeps the sampler off
        the private ``_prior`` attribute, mirroring the numpy ``prior_logpdf``."""
        return self._prior.logpdf_jax(u)

    @property
    def has_prior(self):
        """Whether this parameter has a proper prior distribution (False for the
        no-prior var/logvar Simplex start points). Used by samplers to decide
        which parameters contribute to the log prior."""
        return self._prior.has_prior

    @property
    def has_bounded_support(self):
        """Whether the prior family has finite support (the Uniform families).
        Drives latin-hypercube participation and the box-escape warning -- the
        property the algorithms ask instead of matching the ``*_var`` type string."""
        return self._prior.has_bounded_support

    @property
    def declared_bounds_cut_nothing(self):
        """Whether ``lower:``/``upper:`` were declared but lie at (or beyond) the prior's own
        support, so they truncate nothing and leave the prior with no box (ADR-0047, #1090).

        ``lower: 0, upper: inf`` on a gamma is the example. The refusals that need a box say
        so for such a parameter, since their usual advice -- add a ``lower:``/``upper:`` box
        -- is advice its record has already followed."""
        return (self._prior.has_prior and not self.has_bounded_support
                and (self.trunc_lb is not None or self.trunc_ub is not None))

    def value_from_quantile(self, q):
        """Map a [0, 1] quantile through the prior's inverse CDF, in scale.

        Returns a **new FreeParameter** at that value, not the bare number -- despite the
        name. Every caller wants the parameter (the samplers build a PSet straight from these),
        so passing the result back into :meth:`set_value` is a type error the bounds check
        reports obscurely, as ``'float' object has no attribute 'name'``.

        For the bounded (Uniform) families this is the latin-hypercube rescale:
        scale.inverse(lo + q*(hi - lo)) -- equal bit-for-bit to the historical
        p1 + q*(p2 - p1) (linear) / exp10(log10(p1) + q*...) (log10)."""
        return self.set_value(self._scale.inverse(self._prior.ppf(q)))

    def prior_quantile_u(self, q):
        """The prior's inverse CDF at quantile ``q``, in **sampling space** ``u``.

        The bare number, where :meth:`value_from_quantile` maps the same quantile back to
        ``theta`` and returns a new :class:`FreeParameter` sitting at it. Both exist because
        a caller measuring a *length* in ``u`` -- the box optimizers' per-coordinate search
        width, ``local_base._box_widths_u`` -- wants the difference of two quantiles, and
        reading that off two FreeParameters is wrong twice over: ``log10(10 ** u)`` moves a
        value by a few ULP, and ``set_value`` reflects a value that lands outside the box
        rather than returning it (#777, #750).

        Keeps the caller off the private ``_prior``, exactly as :meth:`prior_support` does.
        Raises for a no-prior ``var`` / ``logvar`` carrier, which has no inverse CDF to
        evaluate -- ask :attr:`has_prior` first."""
        return float(self._prior.ppf(q))

    def initial_value_from_quantile(self, q):
        """Map a [0, 1] quantile through the initialization distribution.

        Returns a **new FreeParameter**, like :meth:`value_from_quantile` -- see there."""
        if self.initialization_distribution == INITIALIZATION_PRIOR:
            return self.value_from_quantile(q)
        lo_u, hi_u = self._initialization_bounds_u()
        return self.set_value(self._scale.inverse(lo_u + q * (hi_u - lo_u)))

    def add(self, summand, reflect=True):
        """
        Adds a value to the existing value and returns a new FreeParameter instance.  Since free parameters
        can exist in regular or logarithmic space, the value to add is expected to already be transformed
        to the appropriate space

        :param summand: Value to add
        :return:
        """
        if self.value is None:
            logger.error('Cannot add to FreeParameter with "None" value')
        # Add the summand in sampling space u, then map back (Linear is identity;
        # Log10 gives 10**(log10(value) + summand)).
        return self.set_value(self._scale.inverse(self._scale.forward(self.value) + summand), reflect)

    def multiply(self, summand, reflect=True):
        """
        Adds a value to the existing value and returns a new FreeParameter instance. This version of add does
        not consider the space that the value is in and just sums them

        :param summand: Value to a multiply
        :return:
        """
        if self.value is None:
            logger.error('Cannot multiply to FreeParameter with "None" value')
        
        return self.set_value(self.value * summand, reflect)

    def add_rand(self, lb, ub, rng, reflect=True):
        """
        Like FreeParameter.add but instead adds a uniformly distributed random value according to the
        bounds provided

        :param lb:
        :param ub:
        :param rng: the caller's np.random.Generator
        :return:
        """
        try:
            # lb + (ub-lb)*U, matching legacy np.random.uniform(lb, ub). Computed
            # explicitly (rather than rng.uniform) because callers may pass lb > ub
            # (e.g. Scatter Search), which Generator.uniform rejects but the legacy
            # RandomState.uniform silently accepted.
            r = lb + (ub - lb) * rng.random()
        except OverflowError:
            logger.error(f'Random number overflow with lower bound {lb}, upper bound {ub}')
            r = 0.
        return self.add(r, reflect)

    def diff(self, other):
        """
        Calculates the difference between two FreeParameter instances.  Both instances must occupy the same space
        (log or regular) and if they are both in log space, the difference will be calculated based on their
        logarithms.
        :param other: A FreeParameter from which the difference will be calculated
        :return:
        """
        if not isinstance(other, FreeParameter):
            raise ValueError("Cannot compare FreeParameter with another object")
        if not self.log_space == other.log_space:
            raise ValueError("Cannot calculate diff between two FreeParameter instances that are not varying in the same"
                             "space")
        if self.log_space:
            # Difference in the parameter's sampling space; ``_scale.forward`` is the base
            # (log10 or ln), so this is log10(a/b) for a log10 parameter -- bit-identical to
            # the old hardcode -- and ln(a/b) for a natural-log one (ADR-0043).
            return self._scale.forward(self.value / other.value)
        else:
            return self.value - other.value

    def __hash__(self):
        return hash((self.name, self.value))

    def __eq__(self, other):
        if isinstance(other, self.__class__):
            return (self.name, self.type, self.value, self.p1, self.p2, self.p3) == \
                   (other.name, other.type, other.value, other.p1, other.p2, other.p3)
        return False

    def __lt__(self, other):
        return self.name < other.name

    def __str__(self):
        return f"FreeParameter: {self.name} = {self.value} -- [{self.lower_bound}, {self.upper_bound}]"

    def __repr__(self):
        return self.__str__()


def support_bounds_note(variables):
    """The sentence a box-needing refusal adds for parameters whose declared bounds cut
    nothing (:attr:`FreeParameter.declared_bounds_cut_nothing`), or ``''`` if there are none.

    One text for every refusal that needs a box (the start-point optimizers' and profile
    likelihood's), so they explain the case the same way (#1090)."""
    names = sorted(v.name for v in variables if v.declared_bounds_cut_nothing)
    if not names:
        return ''
    return (f"Parameter(s) {', '.join(names)} declare 'lower:'/'upper:' at or beyond the "
            f"prior's own support (for example 'lower: 0, upper: inf' on a gamma prior), "
            f"which truncates nothing: that is the untruncated prior. A box needs at least one "
            f"wall inside the support, such as a finite 'upper:'.")


class PSet:
    """
    Class representing a parameter set

    """

    def __init__(self, fps):
        """
        Creates a Pset based on the given dictionary

        :param fps: A list of FreeParameter instances whose values are not None
        """

        self._param_dict = {}
        self.fps = fps

        for fp in fps:
            if fp.value is None:
                raise PybnfError(f"Parameter {fp.name} has no value")
            elif fp.name in self._param_dict.keys():
                raise PybnfError("Parameters must have unique names")
            self._param_dict[fp.name] = fp

        self.name = None  # Can be set by Algorithms to give it a meaningful label in output file.

    #: The replicate offset an Algorithm asks for when it returns this PSet from
    #: ``got_result`` (ADR-0135, #661). Under the default ``stochastic_seed`` policy a
    #: simulation's seed comes from the parameter values and the replicate index, so a
    #: parameter set the fit has already scored would reproduce the same trajectory; an
    #: Algorithm that wants a fresh draw of it sets an offset past every index it used, and
    #: ``make_job`` reads it. A class attribute so a PSet unpickled from an older backup
    #: reads as 0. Not part of the identity: two PSets with the same values are equal
    #: whatever their offsets, as they are whatever their names.
    replicate_offset = 0

    def __iter__(self):
        # Return a fresh iterator over the parameter list rather than making the
        # PSet its own iterator with a cursor stored on self -- the latter is not
        # reentrant (nested or concurrent iteration over one PSet clobbers idx).
        return iter(self.fps)

    def __getitem__(self, item):
        """
        Returns the value of the specified parameter.

        This allows the standard dictionary syntax ps['paramname']
         to be used for accessing (but not changing) parameters.

        :param item: The str name of the parameter to look up
        :return: float
        """
        return self._param_dict[item].value

    def get_param(self, name):
        """
        Gets the full FreeParameter based on its name

        :param name:
        :return:
        """
        return self._param_dict[name]

    def __len__(self):
        return len(self._param_dict)

    def get_id(self):
        return self.__hash__()

    def __hash__(self):
        """
        Returns a unique identifier for this parameter set
        Two PSets will have the same identifier if they have the same keys and corresponding values

        :return: int
        """
        return hash(frozenset(self._param_dict.values()))

    def __str__(self):
        """
        When a PSet is converted to a str, returns "PSet:" followed by the parameter dict.
        :return: str
        """
        return "PSet:" + str(self._param_dict)

    def __repr__(self):
        """

        :return: str
        """
        return self.__str__()

    def __eq__(self, other):
        """
        Checks equality to another PSet by comparing the _param_dicts

        :param other:
        :return:
        """

        return self._param_dict == other._param_dict

    def keys(self):
        """
        Returns a list of the parameter keys
        :return: list
        """
        return self._param_dict.keys()

    def keys_to_string(self):
        """
        Returns the keys (parameter names) in a tab-separated str in alphabetical order

        :return: str
        """
        keys = [str(k) for k in self._param_dict.keys()]
        keys.sort()
        return '\t'.join(keys)

    def values_to_string(self):
        """
        Returns the parameter values in a tab-separated str, in alphabetical order
        according to the parameter name
        :return: str
        """
        keys = [str(k) for k in self._param_dict.keys()]
        keys.sort()
        values = [str(self[k]) for k in keys]  # Values are in alpha order by key name
        return '\t'.join(values)


class Trajectory:
    """
    Tracks the various PSet instances and the corresponding objective function values
    """

    #: The entry ``pin_best`` named as this trajectory's answer, as the same
    #: ``(-obj, name, PSet)`` tuple the heap holds, or None. Declared on the class so an
    #: Algorithm unpickled from a backup written by an older PyBNF reads as unpinned
    #: rather than raising.
    _pinned = None

    def __init__(self, max_output):
        # self._trajectory is a heap-based priority queue
        # Contains tuples (-score, name, PSet) - allows us to efficiently toss the worst PSet when we get a new one
        # Note we use -score so popping the worst entry is fast
        # As long as you follow the rule of no duplicate names, this is safe and won't compare PSets.
        self._trajectory = []
        self.max_output = max_output
        self._pinned = None

    def _valid_pset(self, pset):
        """
        Checks to confirm that a PSet is compatible with this Trajectory

        :param pset: A PSet instance
        :return: bool
        """
        existing_pset = self._trajectory[0][2]
        return pset.keys() == existing_pset.keys()

    def add(self, pset, obj, name, append_file=None, first=False):
        """
        Adds a PSet to the fitting trajectory

        :param pset: A particular point in parameter space
        :param obj: The objective function value upon executing the model at this point in parameter space
        :raises: Exception
        """
        if len(self._trajectory) > 0:
            if not self._valid_pset(pset):
                raise ValueError(f"PSet {pset} has incompatible parameters")
        if np.isnan(obj):
            # Treat nan values as Inf in order to sort correctly
            obj = np.inf

        if len(self._trajectory) < self.max_output:
            heapq.heappush(self._trajectory, (-obj, name, pset))
        else:
            # Add the current pset, and throw away the worst one
            heapq.heappushpop(self._trajectory, (-obj, name, pset))

        # A pinned best names one entry as this trajectory's answer, decided from what had
        # been scored at the time. A new evaluation can beat it, so the pin does not
        # outlive the addition. This is what keeps a refine phase, which shares the fit's
        # trajectory, from reporting the pre-refine point (#659).
        if self._pinned is not None:
            self._pinned = None

        if append_file:
            with open(append_file, 'a') as af:
                if first:
                    af.write(self._traj_write_header())
                af.write(self._traj_entry_format((-obj, name, pset)))

    def _traj_write_header(self):
        header = self._trajectory[0][2].keys_to_string()
        return f'#\tSimulation\tObj\t{header}\n'

    def _traj_entry_format(self, entry):
        """
        Formats a tuple (-obj, name, pset) as stored in self.trajectory into a string for printing
        """
        return f'\t{entry[1]}\t{-entry[0]}\t{entry[2].values_to_string()}\n'

    def _write(self):
        """Writes the Trajectory in a tab-delimited format"""
        s = self._traj_write_header()
        num_output = 0
        for k in sorted(self._trajectory, reverse=True):
            s += self._traj_entry_format(k)
            num_output += 1
            if num_output == self.max_output:
                break
        return s

    @staticmethod
    def load_trajectory(filename, variables, max_output):
        """Loads a Trajectory from file given Algorithm.variables information"""

        logger.info(f'Loading trajectory from {filename}')
        with open(filename, encoding='utf-8', errors='replace') as f:
            lines = f.readlines()
        if len(lines) == 0:
            raise IOError(f'Empty parameters file {filename}')
        var_names = re.split(r'\s+', lines[0].strip('#').strip())[2:]

        t = Trajectory(max_output)
        for l in lines[1:]:
            xs = re.split(r'\s+', l.strip())
            name = xs[0]
            obj = float(xs[1])
            var_dict = {var_names[i]: float(x) for i, x in enumerate(xs[2:])}
            pset = PSet([v.set_value(var_dict[v.name]) for v in variables])

            t.add(pset, obj, name)

        return t

    def write_to_file(self, filename):
        """
        Writes the Trajectory to a specified file

        :param filename: File to store Trajectory
        """
        try:
            with open(filename, 'w') as f:
                f.write(self._write())
                f.close()
        except IOError as e:
            logger.exception('Failed to save parameter sets to file')
            print1('Failed to save parameter sets to file.\nSee log for more information')
            if e.strerror == 'Too many open files':
                print0('Too many open files! See "Troubleshooting" in the documentation for how to deal with this '
                       'problem.')

    def __len__(self):
        """The number of parameter sets recorded so far.

        ``best_fit`` / ``best_fit_name`` / ``best_score`` fall back to the ``max`` of the
        underlying heap, so they are only defined on a non-empty Trajectory; this is how
        a caller asks whether there is a best fit at all -- e.g. a run that stopped
        before its first result came back (#529).
        """
        return len(self._trajectory)

    def top_fits(self, n, distinct=True):
        """The n best entries, best objective value first.

        Returns a list of ``(objective, name, PSet)`` triples, shorter than n when the
        trajectory holds fewer entries than that. With ``distinct`` (the default) a set of
        parameter values appears once however many times it was scored, so asking for ten
        candidates gets ten different parameter sets rather than ten records of the same
        one -- which is what a search that re-evaluates its population would otherwise
        give.

        Used by the end-of-fit stage that runs the top candidates again to decide which of
        them is really best (#659). Note that the objective value here is whatever the
        search recorded, which for a stochastic model came from a single simulation.
        """
        if n <= 0:
            return []
        chosen = []
        seen = []
        for entry in sorted(self._trajectory, reverse=True):
            pset = entry[2]
            if distinct:
                if any(pset == other for other in seen):
                    continue
                seen.append(pset)
            chosen.append((-entry[0], entry[1], pset))
            if len(chosen) == n:
                break
        return chosen

    def pin_best(self, pset, obj, name):
        """Name one parameter set as this trajectory's best fit, whatever the recorded
        objective values say.

        The end-of-fit confirmation stage (#659) decides the answer of a stochastic fit by
        running the top candidates again and averaging, so its winner is usually not the
        entry holding the lowest recorded value. That entry got there on a single lucky
        simulation. Pinning here rather than at each of the many places that ask for the
        best fit means the whole run -- the saved simulations, the best-fit model file, the
        information criteria, the refine start point, the bootstrap replicate -- reports
        the same parameter set.

        The pin is dropped as soon as anything else is added, since a new evaluation can
        beat it.
        """
        self._pinned = (-obj, name, pset)

    def clear_pinned_best(self):
        """Forget a pinned best fit, so the recorded objective values decide again."""
        self._pinned = None

    def pinned_best(self):
        """The pinned entry as a ``(-obj, name, PSet)`` tuple, or None when none is
        pinned."""
        return getattr(self, '_pinned', None)

    def best_fit(self):
        """
        Finds the best fit parameter set

        :return: PSet
        """
        return (self.pinned_best() or max(self._trajectory))[2]

    def best_fit_name(self):
        """
        Finds the name of the best fit parameter set (which is also the folder
        where that result is stored)

        :return: str
        """
        return (self.pinned_best() or max(self._trajectory))[1]

    def best_score(self):
        """
        Returns the best objective value in this trajectory
        :return: float
        """
        return -(self.pinned_best() or max(self._trajectory))[0]


class OutOfBoundsException(Exception):
    pass
