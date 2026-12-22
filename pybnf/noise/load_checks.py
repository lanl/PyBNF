"""Load-time checks that every noise setting a job names is one its fit reads.

A noise setting that names something the data or the formulas do not have was accepted and then
never read, so the fit ran to the end with another noise model than the one written
(lanl/PyBNF#818, #958). The checks take plain names, because two callers share them: the
configuration loader, and the PEtab exporter, which never builds a ``Configuration``.
"""

import difflib
import os
import re

import numpy as np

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


def measured_columns(data):
    """The columns of ``data`` that hold at least one data point. A ``nan`` is a missing point,
    which is not scored."""
    return {c for c, i in data.cols.items() if not np.isnan(data.data[:, i]).all()}


def refuse_unmatched_noise_names(settings, observables):
    """Refuse a per-observable ``noise_model`` line that names no scored data column (#818).

    The fit looks a column's noise model up by the column's name, so a line under any other name
    was never read: the column kept the whole-fit noise model, and a parameter only that line
    used was searched although it could not change the score. A column of noise values
    (``<observable>_SD``) is not scored, so a line for it is not read either.

    :param settings: ``{name: what its line sets}``, e.g. ``{'ObsA': ['noise_model']}``.
    :param observables: every scored data column of the job (:func:`scored_columns`).
    """
    unmatched = sorted(set(settings) - set(observables))
    if not unmatched:
        return
    listed = [name + _did_you_mean(name, observables) for name in unmatched]
    what = ' and '.join(sorted({s for name in unmatched for s in settings[name]}))
    raise PybnfError(
        f"A per-observable noise_model line names {', '.join(unmatched)}, which matches no "
        f"scored data column",
        f"A per-observable noise_model line names {', '.join(listed)}, which matches no "
        f"scored data column, so its {what} setting would never be used. "
        + (f"The scored data columns are: {', '.join(sorted(observables))}." if observables
           else "This job has no experimental data columns."),
        hint="Use the data column's name, including its letter case. For a column that an "
             "'observable:' line renames, use the new name. Otherwise remove the line.")


def refuse_measurement_params_mismatch(experiments, formulas_apply=True):
    """Refuse a job whose ``measurement_params`` files and formulas do not agree (#958).

    A value the file gives is used only where the noise or observable formula of that column
    names its placeholder. Any other value was loaded and never read. In the other direction, a
    placeholder the file does not bind failed every evaluation while it was being scored.

    Several experiments may name one file, and each then uses the values of the columns it
    measures. So a value is unread only if no experiment that names the file reads it.

    :param experiments: one dict per experiment: its ``name``, its ``file`` (``None`` if it has
        none), ``bound`` (``{column: placeholders the file gives values for}``), ``read``
        (``{scored column: placeholders its formulas name}``, for every scored column) and
        ``measured`` (the columns with at least one data point; a column left blank is not
        scored and needs no values).
    :param formulas_apply: False if the objective has no noise model, so that the advice is not
        to add a formula it would refuse.
    """
    read_from = {}
    for exp in experiments:
        if exp['file']:
            read_from.setdefault(os.path.normpath(exp['file']), set()).update(
                (c, p) for c, names in exp['read'].items() for p in names)
    for exp in experiments:
        bound, read = exp['bound'], exp['read']
        used = read_from[os.path.normpath(exp['file'])] if exp['file'] else set()
        unread = [(c, p) for c in sorted(bound) for p in sorted(bound[c]) if (c, p) not in used]
        unbound = [(c, p) for c in sorted(read) for p in sorted(read[c])
                   if p not in bound.get(c, ()) and c in exp['measured']]
        if unread or unbound:
            _refuse_mismatch(exp['name'], unread, unbound, bound, read, formulas_apply)


def _refuse_mismatch(experiment, unread, unbound, bound, read, formulas_apply):
    problems, hints = [], []
    if unread:
        problems.append(
            f"its measurement_params file gives values that nothing reads: {_pairs(unread)}")
        not_scored = sorted({c for c, _p in unread} - set(read))
        for column in not_scored:
            problems.append(f"{column}{_did_you_mean(column, read)} is not a scored data column "
                            f"of this experiment (those are: {', '.join(sorted(read)) or 'none'})")
        if not_scored:
            hints.append("In the file's 'column' field use the data column's name, including its "
                         "letter case. For a column that an 'observable:' line renames, use the "
                         "new name.")
        scored = [(c, p) for c, p in unread if c in read]
        if scored and formulas_apply:
            column, placeholder = scored[0]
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


def _did_you_mean(name, candidates):
    """``' (did you mean X?)'`` for the closest of ``candidates``, or an empty string."""
    by_lower = {c.lower(): c for c in sorted(candidates)}
    close = difflib.get_close_matches(name.lower(), list(by_lower), n=1, cutoff=0.6)
    return f" (did you mean {by_lower[close[0]]}?)" if close else ''


def _pairs(pairs):
    return ', '.join(f"{placeholder} for column {column}" for column, placeholder in pairs)
