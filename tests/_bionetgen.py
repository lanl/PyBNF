"""The BioNetGen release the tests run, for the BNG2.pl oracles whose answer changed in 2.9.4.

Several of PyBNF's refusals exist because BioNetGen 2.9.3 and earlier read one text two ways,
and the tests that justify them run BNG2.pl to show it. BioNetGen 2.9.4 changed some of those
answers:

* A negative number raised to a power is written to the network file in parentheses, so
  run_network reads ``-2^2`` as BNG2.pl does, 4 (RuleWorld/bionetgen#341).
* run_network's ``if()`` takes any nonzero condition as true, as bngsim does (#342).
* BNG2.pl still evaluates an action's options as Perl (``10^2`` is still 8, exclusive or),
  but in a restricted compartment: the options can no longer reach the model (``$model``),
  hold a second statement (``;``) or run a shell command, and a bare word is read as a
  string.
* NFsim 2 accepts ``sample_times`` when the action gives no ``t_end``. With a ``t_end`` that is
  not after the last sample time, BNG2.pl sends NFsim a repeated time and the run fails
  (RuleWorld/bionetgen#378).
* BNG2.pl's own arithmetic returns the last operand of an ``&&`` whose operands are all
  nonzero, so ``2&&3`` is 3 there while run_network and bngsim give 1. This is a regression
  (RuleWorld/bionetgen#377); NFsim, which reads BNG2.pl's values, inherits it.

PyBNF keeps the refusals: each is correct for 2.9.3 and stops nothing a user needs on 2.9.4 or
later. The oracle tests check the release that is installed.
"""

import re
import subprocess
from pathlib import Path

#: The first release with the changes listed above.
BIONETGEN_2_9_4 = (2, 9, 4)


def bionetgen_version(bng2):
    """``(major, minor, patch)`` of the BioNetGen whose BNG2.pl is at ``bng2``."""
    version_file = Path(bng2).resolve().parent / 'VERSION'
    if version_file.is_file():
        text = version_file.read_text()
    else:
        text = subprocess.run(['perl', str(bng2), '-v'], capture_output=True, text=True,
                              timeout=60).stdout
    match = re.search(r'(\d+)\.(\d+)\.(\d+)', text)
    if match is None:
        raise RuntimeError(f'cannot tell the BioNetGen version of {bng2}: {text[:200]!r}')
    return tuple(int(part) for part in match.groups())
