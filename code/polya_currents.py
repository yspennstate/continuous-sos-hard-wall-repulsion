"""Exact rational currents of the Polya paths used in Lemmas 2.2 and 2.4.

Unsigned path from 0: at displacement z (in N^d, |z|_1 = n) the next step is +e_i
with probability (z_i + 1)/(n + d).  Signed path: the same path reflected by
independent uniform signs, one per coordinate.  The currents are computed on the
infinite lattice (no stopping), level by level, with exact fractions.  Stopping on
exit from a box only lowers each current, so the maxima below are upper bounds for
the stopped currents as well.

Checked for d = 2, ..., 5 and levels n < NMAX:
  * the level-n law of the unsigned path is uniform on weak compositions of n;
  * Kirchhoff's law: inflow = outflow at every vertex of level >= 1;
  * unsigned currents: max over edges leaving level n is 1/binom(n+d-1, d-1);
  * signed currents: max over all edges is 1/(2d);
  * signed currents times 2d, edges leaving level >= 1 only: max is 2/(d+1);
  * partial sums of squared signed currents (bounded for d >= 3, ~log for d = 2).
"""
from fractions import Fraction as F
from math import comb
import sys

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 14


def compositions(n, d):
    if d == 1:
        yield (n,)
        return
    for k in range(n + 1):
        for rest in compositions(n - k, d - 1):
            yield (k,) + rest


def unsigned(d):
    law = {(0,) * d: F(1)}
    worst_ratio = F(0)
    for n in range(NMAX):
        target = F(1, comb(n + d - 1, d - 1))
        assert set(law) == set(compositions(n, d))
        assert all(p == target for p in law.values()), (d, n)
        new = {}
        edge_max = F(0)
        for z, p in law.items():
            for i in range(d):
                cur = p * F(z[i] + 1, n + d)
                edge_max = max(edge_max, cur)
                w = list(z); w[i] += 1; w = tuple(w)
                new[w] = new.get(w, F(0)) + cur
        assert edge_max <= target
        worst_ratio = max(worst_ratio, edge_max / target)
        law = new
    return worst_ratio


def signed(d):
    """Return (max current, max of 2d*current beyond level 0, partial sums of j^2)."""
    law = {(0,) * d: F(1)}
    max_all = F(0)
    max_after_first = F(0)
    sq_sums = []
    total_sq = F(0)
    for n in range(NMAX):
        new = {}
        outflow = {}
        level_sq = F(0)
        for v, p in law.items():
            for i in range(d):
                pick = p * F(abs(v[i]) + 1, n + d)
                dirs = [1 if v[i] > 0 else -1] if v[i] != 0 else [1, -1]
                for s in dirs:
                    cur = pick / len(dirs)
                    max_all = max(max_all, cur)
                    if n >= 1:
                        max_after_first = max(max_after_first, 2 * d * cur)
                    level_sq += cur * cur
                    outflow[v] = outflow.get(v, F(0)) + cur
                    w = list(v); w[i] += s; w = tuple(w)
                    new[w] = new.get(w, F(0)) + cur
        # Kirchhoff: inflow into each vertex of level n equals its outflow
        if n >= 1:
            for v, p in law.items():
                assert outflow[v] == p
        total_sq += level_sq
        sq_sums.append(total_sq)
        law = new
    return max_all, max_after_first, sq_sums


if __name__ == "__main__":
    print(f"levels n < {NMAX}")
    for d in range(2, 6):
        ratio = unsigned(d)
        m_all, m_after, sq = signed(d)
        assert m_all == F(1, 2 * d)
        assert m_after == F(2, d + 1)
        print(f"d={d}: unsigned max current / binom^-1 = {ratio}; "
              f"signed max = {m_all}; 2d*signed max beyond first edges = {m_after}; "
              f"sum j^2 up to level {NMAX-1} = {float(sq[-1]):.6f} "
              f"(level {NMAX//2 - 1}: {float(sq[NMAX//2 - 1]):.6f})")
