#!/usr/bin/env python3
"""Independent check of the 3D constructions (Problem 10 of the AlphaEvolve
problem repository).

There are n^2 prisms P_{i,j}, i,j = 0..n-1. At height c in [0,1] the horizontal
cross-section of P_{i,j} is the square
    [x_ij + c*i/n, x_ij + c*i/n + 1/n]  x  [y_ij + c*j/n, y_ij + c*j/n + 1/n]
(exactly the membership test in AlphaEvolve's notebook). The score is the volume
of the union (smaller is better).

The constructions are products: x_ij = f_i and y_ij = g_j. The volume is computed
exactly with the product form, and the product form is checked in two ways:
  * product : exact. For a product the union of the squares at height c is
              (union of x-intervals) x (union of y-intervals), so the volume is
              int_0^1 U_f(c) U_g(c) dc with U_f, U_g piecewise linear.
  * slices  : at random heights all n^2 squares are written out and the area of
              their union is computed without using the product form. It must equal
              U_f(c) U_g(c) at every one of these heights.
  * MC      : for n <= 64, AlphaEvolve's own convention: the fraction of random
              points of the box [0,2.5] x [0,2.5] x [0,1] that lie in at least one
              of the n^2 prisms, each tested one by one (volume = 6.25 * fraction).
The script also checks that every prism lies inside that box, and recomputes the
volume of AlphaEvolve's own prisms and of the product of two Keich constructions,
with and without turning one factor upside down.

Run:  python3 verify/verify_3d.py [--fast]      (needs numpy)
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FAST = "--fast" in sys.argv
AE_REPORTED = {8: 0.021198255941271782, 16: 0.015686817467212677,   # "union_volume_n" in the notebook
               32: 0.014813416637480259, 64: 0.014487585984170437}


def union_len(starts, w):
    s = np.sort(starts)
    return w + np.minimum(np.diff(s), w).sum()


def U(f, c):
    n = len(f)
    return union_len(np.asarray(f) + c * np.arange(n) / n, 1.0 / n)


def breakpoints(f):
    """heights at which two of the 2n end-point lines of the intervals cross"""
    n = len(f)
    s = np.concatenate([np.arange(n), np.arange(n)]) / n
    a = np.concatenate([f, np.asarray(f) + 1.0 / n])
    p, q = np.triu_indices(2 * n, 1)
    ds = s[p] - s[q]
    ok = ds != 0
    c = (a[q] - a[p])[ok] / ds[ok]
    return c[(c > 0) & (c < 1)]


def product_volume(f, g):
    b = np.unique(np.concatenate([[0.0, 1.0], breakpoints(f), breakpoints(g)]))
    b = b[np.concatenate([[True], np.diff(b) > 1e-14])]
    m = 0.5 * (b[1:] + b[:-1])
    F0, G0 = np.array([U(f, c) for c in b]), np.array([U(g, c) for c in b])
    # U is linear between breakpoints, so the product is quadratic and Simpson is exact
    Fm, Gm = 0.5 * (F0[1:] + F0[:-1]), 0.5 * (G0[1:] + G0[:-1])
    return float((np.diff(b) / 6 * (F0[:-1] * G0[:-1] + 4 * Fm * Gm + F0[1:] * G0[1:])).sum())


def union_area_squares(px, py, w):
    """area of the union of the squares [px,px+w] x [py,py+w], no structure assumed"""
    xs = np.unique(np.concatenate([px, px + w]))
    tot = 0.0
    for a, b in zip(xs[:-1], xs[1:]):
        mid = 0.5 * (a + b)
        sel = (px <= mid) & (mid <= px + w)
        if sel.any():
            tot += (b - a) * union_len(py[sel], w)
    return tot


def squares_area(X, Y, n, c):
    """area of the slice at height c, from all n^2 squares"""
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    return union_area_squares(X + c * I.ravel() / n, Y + c * J.ravel() / n, 1.0 / n)


def slices_volume(X, Y, n, m):
    """volume by Simpson's rule over m heights, for positions of any form"""
    cs = np.linspace(0, 1, m)
    v = np.array([squares_area(X, Y, n, c) for c in cs])
    h = cs[1] - cs[0]
    return h / 3 * (v[0] + v[-1] + 4 * v[1:-1:2].sum() + 2 * v[2:-1:2].sum())


def mc_fraction(X, Y, n, samples, seed=1722):
    """tests every random point against every prism"""
    rng = np.random.default_rng(seed)
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    I, J = (I.ravel() / n)[None, :], (J.ravel() / n)[None, :]
    hits, done, chunk = 0, 0, max(1000, 4000000 // (n * n))
    while done < samples:
        k = min(chunk, samples - done)
        p = rng.random((k, 3)) * np.array([2.5, 2.5, 1.0])
        dx = p[:, 0:1] - (X[None, :] + p[:, 2:3] * I)
        dy = p[:, 1:2] - (Y[None, :] + p[:, 2:3] * J)
        hits += int(((dx >= 0) & (dx <= 1.0 / n) & (dy >= 0) & (dy <= 1.0 / n)).any(1).sum())
        done += k
    return hits / samples


def inside_box(a, box=2.5):
    """every interval [a_i + c*i/n, a_i + c*i/n + 1/n], c in [0,1], lies in [0, box]"""
    n = len(a)
    s = np.arange(n) / n
    return min(a.min(), (a + s).min()) >= 0 and max((a + 1.0 / n).max(), (a + s + 1.0 / n).max()) <= box


def keich(n):
    k = int(round(np.log2(n)))
    j = np.arange(1, k + 1)
    return np.array([float(np.sum((1 - j) * np.array(list(np.binary_repr(i, width=k)), int) * 2.0 ** -j / k)) for i in range(n)])


def upside_down(f):
    """same slices in the opposite order: U(upside_down(f), c) = U(f, 1 - c)"""
    n = len(f)
    return np.asarray(f)[::-1] - np.arange(n) / n


def main():
    ours = json.load(open(os.path.join(ROOT, "results", "kakeya3d.json")))
    ae = json.load(open(os.path.join(ROOT, "data", "alphaevolve_kakeya3d_positions.json")))
    prior = json.load(open(os.path.join(ROOT, "data", "earlier_values.json")))["prisms"]
    ok, ae_diffs = True, []
    print("volume of the union, smaller is better")
    for n_str, rec in sorted(ours.items(), key=lambda t: int(t[0])):
        n = int(n_str)
        f, g = np.array(rec["f"]), np.array(rec["g"])
        I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
        X, Y = f[I].ravel(), g[J].ravel()
        vp = product_volume(f, g)
        heights = np.random.default_rng(n).random({8: 400, 16: 400, 32: 200, 64: 100, 128: 60, 256: 20}[n] // (10 if FAST else 1))
        gap = max(abs(squares_area(X, Y, n, c) - U(f, c) * U(g, c)) for c in heights)
        print(f"n={n}\n   this repository  {vp:.12f}; product form holds at {len(heights)} random heights to {gap:.0e} (all {n*n} prisms)", end="")
        bad = []
        if gap > 1e-11: bad.append("a slice of the prisms does not have the product area")
        if n <= 64:
            N = (100000 if FAST else {8: 4000000, 16: 4000000, 32: 2000000, 64: 500000}[n])
            fr = mc_fraction(X, Y, n, N)
            sd = 6.25 * np.sqrt(fr * (1 - fr) / N)
            print(f"; Monte Carlo {6.25*fr:.5f} +- {sd:.5f}", end="")
            if abs(6.25 * fr - vp) > 5 * sd: bad.append("Monte Carlo disagrees")
        print()
        if abs(vp - rec["volume"]) > 1e-12: bad.append(f"stored volume {rec['volume']} is wrong")
        if not (inside_box(f) and inside_box(g)): bad.append("some prism leaves the box [0,2.5]^2 x [0,1]")
        if n_str in prior:
            p = prior[n_str]
            print(f"   earlier best     {p['value']:.12f} ({p['who']}, {p['date']}): {100*(vp/p['value']-1):+.2f}%")
        if n_str in ae:
            m = (101 if n <= 32 else 41) if FAST else (401 if n <= 32 else 201)
            va = slices_volume(np.array(ae[n_str]["X_RAND"]), np.array(ae[n_str]["Y_RAND"]), n, m)
            pr = 6.25 * AE_REPORTED[n]
            ae_diffs.append(abs(va - pr))
            print(f"   AlphaEvolve      {va:.8f} from slices, {pr:.8f} reported: {100*(vp/pr-1):+.2f}%")
        k = keich(n)
        print(f"   Keich x Keich    {product_volume(k, k):.8f}, with one factor upside down {product_volume(k, upside_down(k)):.8f}")
        for b in bad:
            ok = False; print("   !!", b)
    print(f"\nlargest |slices - AlphaEvolve's reported volume| over its constructions: {max(ae_diffs):.1e}")
    if max(ae_diffs) > (1e-4 if FAST else 1e-5):
        ok = False; print("!! AlphaEvolve's reported volumes not reproduced")
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
