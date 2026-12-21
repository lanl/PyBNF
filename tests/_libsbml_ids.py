"""Two SBML Level 3 Version 2 ids that libsbml finds only from 5.22.0 on (#1126).

Several tests check PyBNF's SBML id reader (``pybnf.petab._sbml.entity_ids``) against libsbml's
``Model.getElementBySId``, the lookup libpetab-python uses. Before libsbml 5.22.0 that lookup
misses two kinds of Level 3 Version 2 id that PyBNF's reader counts, correctly:

- the id of an initial assignment, a rule or an event assignment, which Level 3 Version 2 is the
  first SBML version to allow;
- an id written with a namespace prefix bound to the core namespace (``s:id="pk"``). libsbml
  reports such a document invalid on every version, but before 5.22.0 it also leaves the element
  with no id.

On an older libsbml those comparisons have no usable oracle, so they skip. PyBNF's export does not
use libsbml to find ids, so its output is the same on every libsbml version; on an older one,
libpetab-python's own check finds fewer clashes than PyBNF's, which only makes PyBNF stricter.
"""
import pytest

#: The first libsbml release whose ``getElementBySId`` finds both kinds of id, in the form
#: ``libsbml.getLibSBMLVersion()`` returns (52101 is 5.21.1).
FINDS_L3V2_IDS_FROM = 52200


def misses_l3v2_ids(version_number):
    """True for a libsbml whose ``getElementBySId`` misses the two kinds of id above."""
    return version_number < FINDS_L3V2_IDS_FROM


def _installed():
    try:
        import libsbml
    except ImportError:
        return None, None
    return libsbml.getLibSBMLVersion(), libsbml.getLibSBMLDottedVersion()


_NUMBER, _DOTTED = _installed()
_MISSES = _NUMBER is not None and misses_l3v2_ids(_NUMBER)

#: Skip a comparison whose L3V2 document has an id on an initial assignment, rule or event
#: assignment.
skip_if_libsbml_misses_l3v2_rule_ids = pytest.mark.skipif(
    _MISSES,
    reason=f'libsbml {_DOTTED} does not find the id of an SBML L3V2 initial assignment, rule or '
           f'event assignment, which PyBNF counts; needs libsbml 5.22.0 (#1126)')

#: Skip a comparison whose L3V2 document has an id written with a core-namespace prefix.
skip_if_libsbml_misses_l3v2_prefixed_ids = pytest.mark.skipif(
    _MISSES,
    reason=f'libsbml {_DOTTED} drops an SBML L3V2 id written with a namespace prefix (s:id), '
           f'which PyBNF counts; needs libsbml 5.22.0 (#1126)')
