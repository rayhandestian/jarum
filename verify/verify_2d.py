#!/usr/bin/env python3
"""Independent check of the 2D constructions (Problem 9 of the AlphaEvolve
problem repository, Georgiev, Gomez-Serrano, Tao, Wagner 2025).

For n slopes a_j = j/n (j = 1..n) and offsets x_1..x_n:
  triangle      T_j = conv{(x_j,0), (x_j+1/n,0), (x_j+a_j,1)}
  parallelogram P_j = conv{(x_j,0), (x_j+1/n,0), (x_j+a_j+1/n,1), (x_j+a_j,1)}
The score is the area of the union (smaller is better).

Two independent area computations are printed for every configuration:
  * shapely  : polygon union with the shapely/GEOS library (what AlphaEvolve used)
  * sweep    : exact piecewise-linear integration written from scratch below
Run:  python3 verify/verify_2d.py      (needs numpy and shapely)
"""
import json, math, os, sys
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def polygons(x, kind):
    n = len(x)
    out = []
    for j in range(1, n + 1):
        a, xj = j / n, float(x[j - 1])
        if kind == "triangles":
            out.append(Polygon([(xj, 0), (xj + 1 / n, 0), (xj + a, 1)]))
        else:
            out.append(Polygon([(xj, 0), (xj + 1 / n, 0), (xj + a + 1 / n, 1), (xj + a, 1)]))
    return out


def area_shapely(x, kind):
    return unary_union(polygons(x, kind)).area


def area_sweep(x, kind):
    """Exact area. At height y every piece is the interval [l_j(y), l_j(y)+L(y)],
    l_j(y) = x_j + a_j*y, L(y) = (1-y)/n (triangles) or 1/n (parallelograms).
    The union length is piecewise linear in y, with breakpoints where two of the
    2n endpoint lines cross, so the trapezoid rule between breakpoints is exact."""
    n = len(x)
    s = 1.0 if kind == "triangles" else 0.0
    a = np.arange(1, n + 1) / n
    slopes = np.concatenate([a, a - s / n])
    consts = np.concatenate([x, np.asarray(x) + 1.0 / n])
    ys = {0.0, 1.0}
    for p in range(2 * n):
        for q in range(p + 1, 2 * n):
            d = slopes[p] - slopes[q]
            if d != 0:
                yc = (consts[q] - consts[p]) / d
                if 0 < yc < 1:
                    ys.add(float(yc))
    ys = sorted(ys)

    def length(y):
        L = (1 - s * y) / n
        l = np.sort(np.asarray(x) + a * y)
        return L + np.minimum(np.diff(l), L).sum()

    tot, py, pv = 0.0, ys[0], length(ys[0])
    for y in ys[1:]:
        v = length(y)
        tot += 0.5 * (pv + v) * (y - py)
        py, pv = y, v
    return tot


def keich(n):
    """Keich's 1999 construction (n = 2^k), as written in the AlphaEvolve notebook."""
    k = int(round(math.log2(n)))
    j = np.arange(1, k + 1)
    xs = []
    for i in range(n):
        eps = np.array(list(np.binary_repr(i, width=k)), dtype=int)
        xs.append(float(np.sum((1 - j) * eps * (2.0 ** -j) / k)))
    return np.array(xs)


def main():
    ours = json.load(open(os.path.join(ROOT, "results", "kakeya2d.json")))
    ae = json.load(open(os.path.join(ROOT, "data", "alphaevolve_kakeya2d_positions.json")))
    earlier = json.load(open(os.path.join(ROOT, "data", "earlier_values.json")))
    ok, worst = True, 0.0
    for kind, key in (("triangles", "tri"), ("parallelograms", "para")):
        print(f"\n{kind}: area of the union, smaller is better")
        print(f"{'n':>5} {'Keich 1999':>12} {'AlphaEvolve':>12} {'earlier best':>13} | {'here (sweep)':>14} {'here (shapely)':>15} {'vs earlier best':>16}")
        for n in sorted(map(int, ours[kind])):
            rec = ours[kind][str(n)]
            sw, sh = area_sweep(rec["x"], kind), area_shapely(rec["x"], kind)
            worst = max(worst, abs(sw - sh))
            if abs(sw - sh) > 1e-10 or abs(sw - rec["area"]) > 1e-12:
                ok = False
                print("  !! areas disagree:", sw, sh, rec["area"])
            a_k = area_sweep(keich(n), kind)
            a_ae = area_sweep(ae[key][str(n)], kind)
            e = earlier[kind][str(n)]
            ev = ("~" if e.get("approx") else "") + f"{e['value']:.4f}" if e.get("approx") else f"{e['value']:.9f}"
            print(f"{n:>5} {a_k:>12.8f} {a_ae:>12.8f} {ev:>13} | {sw:>14.10f} {sh:>15.10f} {100*(sw/e['value']-1):>+15.3f}%")
    print(f"\nlargest |sweep - shapely| over all constructions here: {worst:.1e}")
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
