"""Balanced donor partitions for the null calibration."""
from __future__ import annotations

from itertools import combinations


def balanced_splits(donors, anchor=None):
    """All unique ways to divide donors into two groups of equal size.

    A partition and its complement define the same two-sided comparison, so
    only partitions in which `anchor` (by default the first donor in sorted
    order) belongs to group A are returned. For 8 donors this gives
    C(7, 3) = 35 partitions.
    """
    donors = sorted(str(d) for d in donors)
    n = len(donors)
    if n % 2 != 0:
        raise ValueError("balanced splits need an even number of donors")
    if anchor is None:
        anchor = donors[0]
    if anchor not in donors:
        raise ValueError("anchor donor not in donor list")
    rest = [d for d in donors if d != anchor]
    out = []
    for combo in combinations(rest, n // 2 - 1):
        group_a = tuple(sorted((anchor,) + combo))
        group_b = tuple(d for d in donors if d not in group_a)
        out.append((group_a, group_b))
    return out


def split_table(donors):
    """Return a list of dicts describing each split, with a stable split id."""
    rows = []
    for i, (a, b) in enumerate(balanced_splits(donors), start=1):
        rows.append({"split": f"S{i:02d}", "group_a": ";".join(a), "group_b": ";".join(b)})
    return rows
