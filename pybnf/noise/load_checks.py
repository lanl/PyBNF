"""Load-time checks that every noise setting a job names is one its fit reads.

A noise setting that names something the data or the formulas do not have was accepted and then
never read, so the fit ran to the end with another noise model than the one written
(lanl/PyBNF#818, #958). The checks take plain names, because two callers share them: the
configuration loader, and the PEtab exporter, which never builds a ``Configuration``.
"""

import difflib
import re

from ..printing import PybnfError

#: A per-row placeholder in a noise or observable formula (``noiseParameter1_y``), with its
#: whole name: what an experiment's ``measurement_params`` file binds, row by row (ADR-0045).
ROW_PLACEHOLDER = re.compile(r'\b(?:observable|noise)Parameter\d\w*')


def row_placeholders(formula):
    """The per-row placeholder names in the text of ``formula``."""
    return set(ROW_PLACEHOLDER.findall(formula))


def scored_columns(columns, indvar, read_as_noise=()):
    """The data columns of one file that can be scored as observables: every column but the
    independent variable, the ``<observable>_SD`` companion of another column, and the columns
    in ``read_as_noise``."""
    columns = set(columns)
    return {c for c in columns
            if c != indvar and c not in read_as_noise
            and not (c.endswith('_SD') and c[:-3] in columns)}


def refuse_unmatched_noise_names(settings, columns, observables):
    """Refuse a per-observable ``noise_model`` line that names no data column (#818).

    The fit looks a column's noise model up by the column's name, so a line under any other name
    was never read: the column kept the whole-fit noise model, and a parameter only that line
    used was searched although it could not change the score.

    :param settings: ``{name: what its line sets}``, e.g. ``{'ObsA': ['noise_model']}``.
    :param columns: every data column name but the independent variables; a name here is matched.
    :param observables: those of ``columns`` that are scored, to name in the message.
    """
    unmatched = sorted(set(settings) - set(columns))
    if not unmatched:
        return
    observables = sorted(observables)
    by_lower = {c.lower(): c for c in observables}
    listed = []
    for name in unmatched:
        close = difflib.get_close_matches(name.lower(), list(by_lower), n=1, cutoff=0.6)
        listed.append(name + (f" (did you mean {by_lower[close[0]]}?)" if close else ''))
    what = ' and '.join(sorted({s for name in unmatched for s in settings[name]}))
    raise PybnfError(
        f"A per-observable noise_model line names {', '.join(unmatched)}, which matches no "
        f"experimental data column",
        f"A per-observable noise_model line names {', '.join(listed)}, which matches no "
        f"experimental data column, so its {what} setting would never be used. "
        + (f"The data columns are: {', '.join(observables)}." if observables
           else "This job has no experimental data columns."),
        hint="Use the data column's name, including its letter case. For a column that an "
             "'observable:' line renames, use the new name. Otherwise remove the line.")


def refuse_measurement_params_mismatch(experiment, bound, read):
    """Refuse an experiment whose ``measurement_params`` file and formulas do not agree (#958).

    A value the file gives is used only where the noise or observable formula of that column
    names its placeholder. Any other value was loaded and never read. In the other direction, a
    placeholder the file does not bind failed every evaluation while it was being scored.

    :param experiment: the experiment's name, for the message.
    :param bound: ``{column: placeholders the file gives values for}``; empty with no file.
    :param read: ``{scored column: placeholders its formulas name}`` for every scored column.
    """
    unread = [(c, p) for c in sorted(bound) for p in sorted(bound[c]) if p not in read.get(c, ())]
    unbound = [(c, p) for c in sorted(read) for p in sorted(read[c]) if p not in bound.get(c, ())]
    if not unread and not unbound:
        return
    problems, hints = [], []
    if unread:
        problems.append(
            f"its measurement_params file gives values that nothing reads: {_pairs(unread)}")
        for column in sorted({c for c, _p in unread} - set(read)):
            problems.append(f"{column} is not a scored data column of this experiment (those are: "
                            f"{', '.join(sorted(read)) or 'none'})")
        column, placeholder = unread[0]
        hints.append(
            f"A per-row value is used only where a formula names it, for example "
            f"'noise_model {column} = normal, sigma = formula {placeholder}'."
            if placeholder.startswith('noise') else
            f"A per-row value is used only where a formula names it, for example "
            f"'observable: {column}, formula: {placeholder} * <model observable>'.")
        hints.append("Remove from the file the values the fit should not use.")
    if unbound:
        problems.append(
            "its formulas name per-row values that "
            + ("the measurement_params file does not give" if bound
               else "no measurement_params file gives")
            + f": {_pairs(unbound)}")
        hints.append("Give a value for each of them on every data row of that column, in the "
                     "file named by the experiment's 'measurement_params:' field.")
    raise PybnfError(
        f"Experiment '{experiment}': " + '; '.join(problems),
        f"Experiment '{experiment}': " + '. Also, '.join(problems) + '.',
        hint=hints)


def _pairs(pairs):
    return ', '.join(f"{placeholder} for column {column}" for column, placeholder in pairs)
