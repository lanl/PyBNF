"""The names BioNetGen gives the species a condition sets, read from BNG2.pl itself.

A PEtab v2 mapping table names a BNGL species by the name BioNetGen writes for it in the
generated network, exactly; a reader does no pattern matching (PEtab v2 specification,
mapping table). BioNetGen does not keep the name a user types. It sorts a molecule's
components and a complex's molecules (``A(s~u,b)`` becomes ``A(b,s~u)``), writes a
compartment as a prefix (``A(b,s~u)@c`` becomes ``@c::A(b,s~u)``), and marks a fixed species
with ``$``. So the exporter asks BNG2.pl, running the lookup that ``setConcentration`` runs
during a fit, rather than reproducing BioNetGen's ordering rules in Python.

The lookup first runs on the model as read, without network generation, which finds every
seed species quickly. Only a name that is not a seed species needs the network, so only then
is the model's own network definition run.
"""

import os
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from .._bngl_parameters import split_lines
from ..printing import PybnfError
from ..pset import _subprocess_env

__all__ = ['network_species_names', 'locate_bng2']

#: The line BNG2.pl prints for each setConcentration it applies. The name is
#: ``SpeciesGraph->StringExact``: the network name without the ``$`` of a fixed species.
_SET_LINE = re.compile(r'^Set concentration of species (\S+) to value ')

#: BNG2.pl's message when setConcentration names a species it does not have.
_NOT_FOUND = 'not found in SpeciesList'

#: A network definition among a model's actions (``generate_network(`` as a call).
_NETWORK_DEFINITION = re.compile(r'(?m)^\s*(\d+\s+)?generate_network\s*\(')

_TIMEOUT = 900  # seconds; generating a large network can take minutes


def locate_bng2(conf):
    """Return the BNG2.pl the job names (``bng_command``) or ``$BNGPATH/BNG2.pl``.

    Raises ``PybnfError`` if neither is set or the file does not exist, because a species
    name cannot be exported without BioNetGen's own reading of it.
    """
    command = conf.get('bng_command') or ''
    if not command and os.environ.get('BNGPATH'):
        command = os.path.join(os.environ['BNGPATH'], 'BNG2.pl')
    command = os.path.abspath(os.path.expanduser(command)) if command else ''
    if not command or not os.path.isfile(command):
        raise PybnfError(
            'Exporting a condition that sets a species amount needs BioNetGen: a PEtab mapping '
            'table must name the species exactly as BioNetGen writes it in the network, and '
            'only BNG2.pl can say what that name is. Set the BNGPATH environment variable to '
            'the folder containing BNG2.pl, or set bng_command in the configuration file.'
            + (f' (BNG2.pl was not found at {command}.)' if command else ''))
    return command


def network_species_names(model_text, patterns, bng_command, model_name):
    """Return ``{pattern: name}``, the network name BioNetGen gives each species pattern.

    ``model_text`` is the model as exported (its actions block holds at most the network
    definition). Raises ``PybnfError`` naming the pattern when BNG2.pl cannot find the species
    or cannot read the name, as BNG2.pl would fail the same setConcentration during a fit.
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
        # The seed species, without generating the network.
        names, failure = _lookup(
            tmp, bng_command, 'seed', patterns,
            before='readFile({file=>"model.bngl",skip_actions=>1})\n'
                   'writeXML({prefix=>"seed_names"})\n',
            names_from=lambda: _xml_species(tmp / 'seed_names.xml'))
        if failure is not None and _NOT_FOUND in failure[1]:
            # A species the rules make: generate the network and look again. Use the model's
            # own network definition if it has one (it may cap the network, as with max_agg);
            # otherwise generate it as a fit does, with BioNetGen's defaults.
            if _NETWORK_DEFINITION.search(_without_comments(model_text)):
                before = 'readFile({file=>"model.bngl"})\n'
            else:
                before = ('readFile({file=>"model.bngl",skip_actions=>1})\n'
                          'generate_network({overwrite=>1})\n')
            names, failure = _lookup(
                tmp, bng_command, 'network', patterns,
                before=before,
                after='writeNET({prefix=>"network_names"})\n',
                names_from=lambda: _net_species(tmp / 'network_names.net'))
        if failure is not None:
            pattern, message = failure
            raise PybnfError(
                f"Model {model_name}: BNG2.pl cannot find the species {pattern!r} that a "
                f"condition sets, so it cannot be named in the PEtab mapping table. BNG2.pl "
                f"said: {message}",
                hint='Write the species as a complete species of the model, as in its seed '
                     'species block or the network file (every component listed, with its '
                     'state).')
        return names


def _lookup(tmp, bng_command, stage, patterns, before, names_from, after=''):
    """Run one BNG2.pl driver that applies setConcentration to each pattern in turn.

    Returns ``(names, None)`` when every pattern was found, else ``(None, (pattern,
    message))`` for the first pattern BNG2.pl could not find or read.
    """
    driver = tmp / f'{stage}.bngl'
    driver.write_text(before
                      + ''.join(f"setConcentration('{p}', 0)\n" for p in patterns)
                      + after)
    cmd = [bng_command, driver.name]
    if os.name == 'nt':
        # As everywhere PyBNF runs BNG2.pl: Windows does not honour its #! line.
        cmd = ['perl'] + cmd
    try:
        proc = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True,
                              timeout=_TIMEOUT, check=False, env=_subprocess_env(cmd))
    except (OSError, subprocess.SubprocessError) as e:
        raise PybnfError(f'Running {bng_command} to read species names failed: {e}') from e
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
    # The setConcentration line drops the $ of a fixed species; the written model keeps it.
    by_exact = {name.replace('$', '', 1): name for name in names_from()}
    return {p: by_exact.get(e, e) for p, e in zip(patterns, exact)}, None


def _without_comments(text):
    # Split at \n only, as BNG2.pl does: text after a U+2028 in a comment is comment (#1097).
    return '\n'.join(line.split('#', 1)[0] for line in split_lines(text))


def _xml_species(path):
    model = ET.parse(path).getroot().find('{*}model')  # noqa: S314 -- BNG2.pl wrote it
    return [s.get('name') for s in model.findall('{*}ListOfSpecies/{*}Species')]


def _net_species(path):
    names, inside = [], False
    for line in path.read_text().splitlines():
        stripped = line.split('#', 1)[0].strip()
        if stripped == 'begin species':
            inside = True
        elif stripped == 'end species':
            break
        elif inside and stripped:
            names.append(stripped.split()[1])
    return names
