#!/usr/bin/env python3
"""Can the volume be lowered a little by giving up the product form?

A product construction puts prism (i,j) at x_ij = f_i, y_ij = g_j. Move the prisms
of one row i sideways, prism (i,j) by eps*d_j. To first order the volume changes
by eps*F_i(d), where

  F_i(d) = int over heights where the right end of interval i is exposed of
               int over y of max{d_j : J_j(c) contains y}
         - int over heights where its left end is exposed of
               int over y of min{d_j : J_j(c) contains y},

and J_j(c) = [g_j + c*j/n, g_j + c*j/n + 1/n]. Splitting d into level sets shows
that F_i(d) >= 0 for every d exactly when, for every set S of columns,

  F_i(S) = int_right |J(S)| dc - int_left (|J(all)| - |J(not S)|) dc >= 0,

and F_i(all) = 0 at an optimal product. The same holds for columns. First-order
changes of different rows and columns add up, so checking all 2^n sets for every
row and column decides whether any small move of all n^2 prisms lowers the volume
to first order. All integrals are exact: everything is linear or constant between
the heights where interval ends cross.

Run:  python3 verify/product_test.py 8       (n = 8 or 16; needs numpy)
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_3d import ROOT, breakpoints


def exposed(f, c):
    """which intervals have an uncovered right end / left end at height c"""
    n = len(f)
    l = f + c * np.arange(n) / n
    o = np.argsort(l)
    free = np.diff(l[o]) > 1.0 / n
    R, L = np.zeros(n, bool), np.zeros(n, bool)
    R[o[-1]] = L[o[0]] = True
    R[o[:-1]], L[o[1:]] = free, free
    return R, L


def first_order(f, g):
    """F[i, S] for every row i and every set S of columns (bit j of S = column j)"""
    n = len(f)
    w, S = 1.0 / n, np.arange(1 << n)
    b = np.unique(np.concatenate([[0.0, 1.0], breakpoints(f), breakpoints(g)]))
    right, left = np.zeros((n, 1 << n)), np.zeros((n, 1 << n))
    for lo, hi in zip(b[:-1], b[1:]):
        if hi - lo < 1e-13:
            continue
        c = 0.5 * (lo + hi)
        R, L = exposed(f, c)
        y = g + c * np.arange(n) / n
        e = np.unique(np.concatenate([y, y + w]))
        J = np.zeros(1 << n)                                  # |J(S)| for all S at once
        for u, v in zip(e[:-1], e[1:]):
            m = 0.5 * (u + v)
            cover = int(sum(1 << j for j in range(n) if y[j] <= m <= y[j] + w))
            if cover:
                J += (v - u) * ((S & cover) != 0)
        right[R] += (hi - lo) * J
        left[L] += (hi - lo) * (J[-1] - J[::-1])              # J[::-1][S] = |J(not S)|
    return right - left


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    rec = json.load(open(os.path.join(ROOT, "results", "kakeya3d.json")))[str(n)]
    f, g = np.array(rec["f"]), np.array(rec["g"])
    ok = True
    for name, a, b in (("rows", f, g), ("columns", g, f)):
        F = first_order(a, b)
        size = np.abs(F).max(1)
        covered = size < 1e-6              # interval i lies inside the others at (almost) every height
        rest = F[~covered][:, 1:-1].min()
        print(f"{name}: |F(all)| <= {np.abs(F[:, -1]).max():.0e} for all {n}; {covered.sum()} are covered by the others "
              f"(|F| <= {size[covered].max() if covered.any() else 0:.0e}); for the other {n - covered.sum()}, "
              f"F >= {rest:.3f} on all {2**n - 2} proper subsets")
        ok = ok and np.abs(F[:, -1]).max() < 1e-6 and rest > 1e-3
    print(f"n = {n}: " + ("no small move of the prisms lowers the volume to first order"
                          if ok else "undecided, or some small move lowers the volume"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
