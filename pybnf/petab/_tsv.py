"""Shared TSV helpers for the PEtab v2 exporter and importer (issue #407, ADR-0025).

The exporter's *disposable* output half (mirroring the importer's stdlib-``csv``
reader): a dependency-free, deterministic tab-separated writer. The valuable layer
is the object -> neutral-row mapping in :mod:`pybnf.petab.parameters` /
``observables`` / ``measurements``; this just serializes the rows. :func:`open_tsv` is how
each of those modules opens a table to read.
"""

import codecs
import csv
import math


def num(x):
    """Format a number for a PEtab TSV cell.

    Integral floats are written without a trailing ``.0`` (``43.0`` -> ``43``,
    ``-10.0`` -> ``-10``) so the emitted table reads like the source data; other
    values keep full ``repr`` precision. A non-finite value serializes as ``repr``
    (``inf`` / ``-inf`` / ``nan``) -- PEtab v2 uses ``inf`` for a steady-state
    measurement time (ADR-0046). ``None`` becomes an empty cell.
    """
    if x is None:
        return ''
    x = float(x)
    if not math.isfinite(x):
        return repr(x)   # 'inf' / '-inf' / 'nan'
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return repr(x)


def open_tsv(path):
    """Open the table at ``path`` for :mod:`csv` to read, without the UTF-8 byte-order mark some
    editors and spreadsheets write first. Left in, the mark became part of the first column's
    name, and the column read as missing. libpetab ignores it too."""
    with open(path, 'rb') as fh:
        marked = fh.read(len(codecs.BOM_UTF8)) == codecs.BOM_UTF8
    return open(path, newline='', encoding='utf-8-sig' if marked else None)


def write_tsv(path, header, records):
    """Write ``header`` then ``records`` (an iterable of cell-sequences) as a TSV."""
    with open(path, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(header)
        for rec in records:
            writer.writerow(rec)
