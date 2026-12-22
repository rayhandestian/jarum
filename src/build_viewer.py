"""Build the interactive viewer.

    python3 src/build_viewer.py                 # docs/index.html, self-contained
    python3 src/build_viewer.py --split DIR     # DIR/index.html + DIR/data.json (fetched by the page)

The data is one record per (shape, n): AlphaEvolve's value, the best earlier
value, the value here, and the positions of AlphaEvolve's construction and this
one where AlphaEvolve published one.
"""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = lambda *p: os.path.join(ROOT, *p)
r2 = json.load(open(R("results", "kakeya2d.json")))
r3 = json.load(open(R("results", "kakeya3d.json")))
a2 = json.load(open(R("data", "alphaevolve_kakeya2d_positions.json")))
a3 = json.load(open(R("data", "alphaevolve_kakeya3d_positions.json")))
early = json.load(open(R("data", "earlier_values.json")))

records = []
for kind, key in [("triangles", "tri"), ("parallelograms", "para")]:
    for n, rec in sorted(r2[kind].items(), key=lambda t: int(t[0])):
        has = n in a2[key]
        records.append({"kind": kind, "n": int(n), "earlier": early[kind].get(n),
                        "ae_value": early["alphaevolve_2025"][kind].get(n), "ours_value": rec["area"],
                        "ae": a2[key][n] if has else None,
                        "ours": [round(v, 12) for v in rec["x"]] if has else None})
for n, rec in sorted(r3.items(), key=lambda t: int(t[0])):
    has = n in a3
    records.append({"kind": "prisms", "n": int(n), "earlier": early["prisms"].get(n),
                    "ae_value": early["alphaevolve_2025"]["prisms"].get(n), "ours_value": rec["volume"],
                    "ae": {"X": a3[n]["X_RAND"], "Y": a3[n]["Y_RAND"]} if has else None,
                    "ours": {"f": rec["f"], "g": rec["g"]} if has else None})

lines = "[\n" + ",\n".join(json.dumps(r, separators=(",", ":")) for r in records) + "\n]\n"
template = open(R("docs", "template.html")).read()
if "--split" in sys.argv:
    out = sys.argv[sys.argv.index("--split") + 1]
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "index.html"), "w").write(template.replace("<!--DATA-->\n", ""))
    open(os.path.join(out, "data.json"), "w").write(lines)
    print(f"{out}/index.html and {out}/data.json written ({len(lines) // 1024} KiB of data)")
else:
    html = template.replace("<!--DATA-->", "<script>window.JARUM_DATA = " + lines.strip() + ";</script>")
    open(R("docs", "index.html"), "w").write(html)
    print("docs/index.html written,", len(html) // 1024, "KiB")
