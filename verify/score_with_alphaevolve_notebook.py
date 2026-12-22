#!/usr/bin/env python3
"""Score the 2D constructions with AlphaEvolve's own scoring code.

    git clone https://github.com/google-deepmind/alphaevolve_repository_of_problems
    python3 verify/score_with_alphaevolve_notebook.py \
        alphaevolve_repository_of_problems/experiments/kakeya_needle_2d/kakeya_needle_2d.ipynb

The script runs two code cells of that notebook unchanged: the evaluation cell
("Evaluation for the AlphaEvolve search setup", which defines the triangles,
the parallelograms and get_score_shapely) and the definition of
get_keich_positions. It then scores AlphaEvolve's constructions (data/), Keich's
construction and the constructions in results/kakeya2d.json with them.

It executes code taken from the notebook, so read those two cells first.
Needs numpy and shapely.
"""
import json, os, sys
from typing import Any

from shapely import geometry

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def cell(nb, title):
    for c in nb["cells"]:
        src = "".join(c["source"])
        if c["cell_type"] == "code" and src.lstrip().startswith("# @title " + title):
            return src
    sys.exit(f"no cell titled {title!r} in the notebook")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    nb = json.load(open(sys.argv[1]))
    env = {"Any": Any, "geometry": geometry}          # the notebook's own imports
    exec(cell(nb, "Evaluation for the AlphaEvolve search setup"), env)
    keich_cell = cell(nb, "Keich construction for parallelograms")
    exec(keich_cell.split("\nkeich_positions =")[0], env)  # just the function definition

    ae = json.load(open(os.path.join(ROOT, "data", "alphaevolve_kakeya2d_positions.json")))
    ours = json.load(open(os.path.join(ROOT, "results", "kakeya2d.json")))
    score = env["get_score_shapely"]
    shapes = {"triangles": ("tri", env["get_all_triangle_vertices"]),
              "parallelograms": ("para", env["get_all_parallelogram_vertices"])}
    print("area of the union, by the notebook's get_score_shapely (smaller is better)")
    for name, (key, vertices) in shapes.items():
        print(f"\n{name}\n    n        Keich  AlphaEvolve   this repository")
        for n in sorted(map(int, ours[name])):
            k = score(vertices([float(v) for v in env["get_keich_positions"](n)]))
            a = score(vertices([float(v) for v in ae[key][str(n)]])) if str(n) in ae[key] else float("nan")
            o = score(vertices([float(v) for v in ours[name][str(n)]["x"]]))
            print(f"  {n:>3}  {k:.8f}   {a:.8f}   {o:.8f}")


if __name__ == "__main__":
    main()
