"""The names BioNetGen gives the seed species of a BNGL model, read from BNG2.pl itself.

A PEtab v2 mapping table names a BNGL species by the name BioNetGen writes for it,
exactly; a reader does no pattern matching (PEtab v2 specification, mapping table).
BioNetGen does not keep the name a user types. It sorts a molecule's components and a
complex's molecules (``A(s~u,b)`` becomes ``A(b,s~u)``), writes a compartment as a prefix
(``A(b,s~u)@c`` becomes ``@c::A(b,s~u)``), and marks a fixed species with ``$`` after the
prefix (``@c::$B(a)``). So the exporter and the importer ask BNG2.pl, rather than reproduce
BioNetGen's ordering rules in Python.

Only a seed species may be named. A species that only the reaction rules make is known only
once the reaction network is generated. Generating it can be slow, may never finish for a
rule set whose network has no bound, and BNG2.pl stops it without a message at ``max_iter``.
So neither the exporter nor the importer generates the network. A species that only the rules
make is refused, with the remedy: add it to the seed species with an amount of 0. Its amount
is then set before the simulation starts, which changes nothing else, since the network of
the model is the same.

Every BNG2.pl run here reads the model with ``skip_actions``, so it never runs the model's
own actions, and never generates the network.
"""

import os
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from ..printing import PybnfError
from ..pset import _subprocess_env

__all__ = ['locate_bng2', 'network_species_names', 'seed_species_name',
           'seed_species_names']

#: The line BNG2.pl prints for each setConcentration it applies. The name is
#: ``SpeciesGraph->StringExact``: the network name without the ``$`` of a fixed species.
_SET_LINE = re.compile(r'^Set concentration of species (\S+) to value ')

#: BNG2.pl's message when setConcentration names a species it does not have.
_NOT_FOUND = 'not found in SpeciesList'

_TIMEOUT = 300  # seconds. Reading a model without generating its network is quick.

#: The two lines that read a model without running its actions or generating its network.
_READ = 'readFile({file=>"model.bngl",skip_actions=>1})\n'

#: What to do about a species that only the reaction rules make.
SEED_SPECIES_REMEDY = (
    'If it is a species that only the reaction rules make, add it to the seed species of '
    'the model with an amount of 0. A PEtab problem can name only a seed species of a BNGL '
    'model: other species are known only after the reaction network is generated, which '
    'can be slow or never finish.')


def locate_bng2(conf=None, purpose='Exporting a condition that sets a species amount'):
    """Return the BNG2.pl the job names (``bng_command``) or ``$BNGPATH/BNG2.pl``.

    Raises ``PybnfError`` if neither is set or the file does not exist, because a species
    name cannot be checked without BioNetGen's own reading of it. ``purpose`` starts the
    message (what needs BioNetGen).
    """
    command = (conf or {}).get('bng_command') or ''
    if not command and os.environ.get('BNGPATH'):
        command = os.path.join(os.environ['BNGPATH'], 'BNG2.pl')
    command = os.path.abspath(os.path.expanduser(command)) if command else ''
    if not command or not os.path.isfile(command):
        raise PybnfError(
            f'{purpose} needs BioNetGen: a PEtab mapping table must name a species exactly as '
            f'BioNetGen names it, and only BNG2.pl can say what that name is. Set the BNGPATH '
            f'environment variable to the folder containing BNG2.pl'
            + (', or set bng_command in the configuration file.' if conf is not None else '.')
            + (f' (BNG2.pl was not found at {command}.)' if command else ''))
    return command


def network_species_names(model_text, patterns, bng_command, model_name):
    """Return ``{pattern: name}``, the name BioNetGen gives the seed species each pattern
    writes.

    ``model_text`` is the model as exported. Raises ``PybnfError`` naming the pattern when it
    is not a seed species of the model (see :data:`SEED_SPECIES_REMEDY`), or when BNG2.pl
    cannot read it as a species, as BNG2.pl would fail the same setConcentration during a fit.
    """
    patterns = list(dict.fromkeys(patterns))
    if not patterns:
        return {}
    for pattern in patterns:
        if "'" in pattern or '\n' in pattern:
            raise PybnfError(
                f"Model {model_name}: the species {pattern!r} that a condition sets cannot be "
                f"passed to BNG2.pl, because it contains a quote or a line break.")
    with tempfile.TemporaryDirectory(prefix='pybnf_species_') as tmp:
        tmp = Path(tmp)
        (tmp / 'model.bngl').write_text(model_text)
        names, failure = _lookup(tmp, bng_command, patterns)
    if failure is None:
        return names
    pattern, message = failure
    if _NOT_FOUND in message:
        raise PybnfError(
            f"Model {model_name}: the species {pattern!r} that a condition sets is not a seed "
            f"species of the model, so it cannot be named in the PEtab mapping table.",
            hint=SEED_SPECIES_REMEDY)
    raise PybnfError(
        f"Model {model_name}: BNG2.pl cannot read the species {pattern!r} that a condition "
        f"sets, so it cannot be named in the PEtab mapping table. BNG2.pl said: {message}",
        hint='Write the species as a complete species of the model, as in its seed species '
             'block (every component listed, with its state).')


def seed_species_names(model_text, bng_command, model_name):
    """The names BioNetGen gives the seed species of a model, as a frozenset.

    Each name is the one BNG2.pl writes in the network file (``@c::A(b,s~u)``,
    ``@c::$B(a)``). Raises ``PybnfError`` with BNG2.pl's message if it cannot read the model.
    """
    with tempfile.TemporaryDirectory(prefix='pybnf_species_') as tmp:
        tmp = Path(tmp)
        (tmp / 'model.bngl').write_text(model_text)
        (tmp / 'seed.bngl').write_text(_READ + 'writeXML({prefix=>"seed_names"})\n')
        proc = _run(tmp, bng_command, 'seed.bngl')
        if proc.returncode != 0 or not (tmp / 'seed_names.xml').is_file():
            output = proc.stdout + proc.stderr
            messages = [line.strip() for line in output.splitlines()
                        if line.lstrip().startswith(('ABORT', 'ERROR'))]
            raise PybnfError(
                f"BNG2.pl could not read the model {model_name}: "
                + (' '.join(messages) or output.strip()[-500:]))
        return frozenset(_xml_species(tmp / 'seed_names.xml'))


def seed_species_name(model_text, pattern, bng_command):
    """The name BioNetGen gives the seed species ``pattern`` writes, or ``None`` if the
    pattern is not a seed species of the model or BNG2.pl cannot read it.

    For messages only: it says how a name the user wrote another way is spelled.
    """
    if "'" in pattern or '\n' in pattern:
        return None
    with tempfile.TemporaryDirectory(prefix='pybnf_species_') as tmp:
        tmp = Path(tmp)
        (tmp / 'model.bngl').write_text(model_text)
        names, failure = _lookup(tmp, bng_command, [pattern])
    return None if failure is not None else names[pattern]


def _run(tmp, bng_command, driver):
    cmd = [bng_command, driver]
    if os.name == 'nt':
        # As everywhere PyBNF runs BNG2.pl: Windows does not honour its #! line.
        cmd = ['perl'] + cmd
    try:
        return subprocess.run(cmd, cwd=tmp, capture_output=True, text=True,
                              timeout=_TIMEOUT, check=False, env=_subprocess_env(cmd))
    except (OSError, subprocess.SubprocessError) as e:
        raise PybnfError(f'Running {bng_command} to read species names failed: {e}') from e


def _lookup(tmp, bng_command, patterns):
    """Run one BNG2.pl driver that applies setConcentration to each pattern in turn, on the
    seed species of the model in ``tmp / 'model.bngl'``.

    Returns ``(names, None)`` when every pattern was found, else ``(None, (pattern,
    message))`` for the first pattern BNG2.pl could not find or read.
    """
    (tmp / 'lookup.bngl').write_text(
        _READ + 'writeXML({prefix=>"seed_names"})\n'
        + ''.join(f"setConcentration('{p}', 0)\n" for p in patterns))
    proc = _run(tmp, bng_command, 'lookup.bngl')
    output = proc.stdout + proc.stderr
    exact = [m.group(1) for m in map(_SET_LINE.match, output.splitlines()) if m]
    if len(exact) < len(patterns):
        messages = [line.strip() for line in output.splitlines()
                    if line.lstrip().startswith(('ABORT', 'ERROR'))]
        message = ' '.join(messages) or output.strip()[-500:]
        return None, (patterns[len(exact)], message)
    if proc.returncode != 0:
        raise PybnfError(f'BNG2.pl failed while reading species names (exit code '
                         f'{proc.returncode}): {output.strip()[-500:]}')
    # The setConcentration line drops the $ of a fixed species; the XML keeps it.
    by_exact = {name.replace('$', '', 1): name for name in _xml_species(tmp / 'seed_names.xml')}
    return {p: by_exact.get(e, e) for p, e in zip(patterns, exact)}, None


def _xml_species(path):
    model = ET.parse(path).getroot().find('{*}model')  # noqa: S314 -- BNG2.pl wrote it
    return [s.get('name') for s in model.findall('{*}ListOfSpecies/{*}Species')]
