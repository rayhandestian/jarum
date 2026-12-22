"""Make the figures in figures/ from results/ and data/."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
from shapely.geometry import Polygon
from shapely.ops import unary_union

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
plt.rcParams.update({"font.family": "Open Sans", "font.size": 11})
INK, AE_C, OUR_C, KC = "#1f2430", "#c0504d", "#2e75b6", "#7f7f7f"


def fig3d():
    ours = json.load(open(R("results", "kakeya3d.json")))
    early = json.load(open(R("data", "earlier_values.json")))["prisms"]
    ae = {int(n): v for n, v in json.load(open(R("data", "earlier_values.json")))["alphaevolve_2025"]["prisms"].items()}
    ns = sorted(int(k) for k in ours)
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    ax.plot(sorted(ae), [ae[n] for n in sorted(ae)], "^-", color=AE_C, lw=2, label="AlphaEvolve (2025)")
    es = sorted(int(k) for k in early)
    ax.plot(es, [early[str(n)]["value"] for n in es], "s--", color=KC, lw=1.5, label="best from earlier work")
    ax.plot(ns, [ours[str(n)]["volume"] for n in ns], "o-", color=OUR_C, lw=2, label="this repository")
    ax.set_xscale("log", base=2); ax.set_xticks(ns); ax.set_xticklabels([str(n) for n in ns])
    ax.set_xlabel("n  (n² prisms, directions (i/n, j/n, 1))"); ax.set_ylabel("volume of the union")
    ax.set_ylim(0, None)
    ax.set_title("3D Kakeya needle problem: smaller is better", color=INK)
    ax.grid(alpha=0.3); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(R("figures", "volumes_3d.png"), dpi=150); plt.close(fig)


def width_profile(f, m=2001):
    n = len(f); cs = np.linspace(0, 1, m); out = []
    for c in cs:
        l = np.sort(np.asarray(f) + c * np.arange(n) / n)
        out.append(1 / n + np.minimum(np.diff(l), 1 / n).sum())
    return cs, np.array(out)


def fig_factors(n=16):
    rec = json.load(open(R("results", "kakeya3d.json")))[str(n)]
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.15]})
    cols = (OUR_C, "#c98a1b")
    for ax, key, name, col in zip(axs, ("f", "g"), ("first factor", "second factor:\nthe first one, upside down"), cols):
        x = np.array(rec[key])
        ps = [[(a, 0), (a + 1 / n, 0), (a + 1 / n + i / n, 1), (a + i / n, 1)] for i, a in enumerate(x)]
        U = unary_union([Polygon(p) for p in ps])
        for gg in getattr(U, "geoms", [U]):
            ax.add_patch(MPoly(list(gg.exterior.coords), fc=col, ec="none", alpha=0.85))
            for h in gg.interiors: ax.add_patch(MPoly(list(h.coords), fc="white", ec="none"))
        a, _, b, _ = U.bounds
        ax.set_xlim(a - 0.02, b + 0.02); ax.set_ylim(-0.02, 1.02); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        [q.set_visible(False) for q in ax.spines.values()]
        ax.set_title(name, color=INK, fontsize=12)
    ax = axs[2]
    cs, uf = width_profile(rec["f"]); _, ug = width_profile(rec["g"])
    ax.plot(uf, cs, color=cols[0], lw=2, label="first factor"); ax.plot(ug, cs, color=cols[1], lw=2, label="second factor")
    ax.set_ylim(0, 1); ax.set_xlim(0, None); ax.set_ylabel("height"); ax.set_xlabel("width"); ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=9)
    ax.set_title("width of each factor by height", color=INK, fontsize=12)
    fig.tight_layout(); fig.savefig(R("figures", f"two_factors_n{n}.png"), dpi=150); plt.close(fig)


def fig3d_slice(n=32, c=0.5):
    ours = json.load(open(R("results", "kakeya3d.json")))[str(n)]
    ae = json.load(open(R("data", "alphaevolve_kakeya3d_positions.json")))[str(n)]
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij"); I = I.ravel(); J = J.ravel()
    f, g = np.array(ours["f"]), np.array(ours["g"])
    confs = [(np.array(ae["X_RAND"]), np.array(ae["Y_RAND"]), AE_C, "AlphaEvolve (2025)"),
             (f[I], g[J], OUR_C, "this repository")]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    unions = []
    for (X, Y, col, name) in confs:
        px, py = X + c * I / n, Y + c * J / n
        unions.append(unary_union([Polygon([(a, b), (a + 1 / n, b), (a + 1 / n, b + 1 / n), (a, b + 1 / n)]) for a, b in zip(px, py)]))
    wx = max(u.bounds[2] - u.bounds[0] for u in unions) + 0.03
    wy = max(u.bounds[3] - u.bounds[1] for u in unions) + 0.03
    for ax, U, (X, Y, col, name) in zip(axs, unions, confs):
        for gg in getattr(U, "geoms", [U]):
            ax.add_patch(MPoly(list(gg.exterior.coords), fc=col, ec="none", alpha=0.85))
            for h in gg.interiors: ax.add_patch(MPoly(list(h.coords), fc="white", ec="none"))
        mnx, mny, mxx, mxy = U.bounds; cx, cy = (mnx + mxx) / 2, (mny + mxy) / 2
        ax.set_xlim(cx - wx / 2, cx + wx / 2); ax.set_ylim(cy - wy / 2, cy + wy / 2); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        ax.set_title(f"{name}\nslice area = {U.area:.4f}", color=INK)
    fig.suptitle(f"n = {n}: the slice at height {c}, a union of {n*n} squares (same scale)", color=INK)
    fig.tight_layout(); fig.savefig(R("figures", f"slice_n{n}.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    os.makedirs(R("figures"), exist_ok=True)
    fig3d()
    fig_factors(16)
    fig3d_slice(32, 0.8)
    print("figures written")
