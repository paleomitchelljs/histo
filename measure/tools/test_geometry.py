#!/usr/bin/env python3
"""Check that the tool (measure/geometry.js, run in Node) and the importer give the same mark numbers and sizes, and that
both are right about as often as they should be on simulated sections (sim_sections.py: intact, broken, crushed).

Usage: python3 measure/tools/test_geometry.py [more exports to compare ...]
"""
import argparse, json, math, os, statistics as st, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import import_exports as imp  # noqa: E402
from sim_sections import make  # noqa: E402

NODE = r"""
const fs = require('fs'); require(process.argv[2]); const G = globalThis.HGeo;
const out = JSON.parse(fs.readFileSync(process.argv[3])).map((d) => { const o = G.orderedBoundaries(d), R = G.cortexRing(d), marks = G.linkMarks(d, o.list, R);
  const by = Object.fromEntries(d.curves.map((c) => [c.id, c]));
  return { order: o.list.map((c) => c.id), R, marks: marks.map((m) => ({ ...m, size: G.markSize(d, R, m.traces.map((i) => by[i]), m.cross.map(([t, n]) => G.markCrossings(by[t])[n].p)) })) }; });
fs.writeFileSync(process.argv[4], JSON.stringify(out));
"""


def by_importer(d):
    d = imp.close_periosteum(d)
    _, order = imp.ordered_boundaries(d)
    R = imp.cortex_ring(d)
    by = {c["id"]: c for c in d["curves"]}
    marks = imp.link_marks(d, order, R)
    for m in marks:
        m["size"] = imp.mark_size(d, R, [by[i] for i in m["traces"]], [imp.mark_crossings(by[t])[n]["p"] for t, n in m["cross"]])
    return {"order": [c["id"] for c in order], "R": R, "marks": marks}


def close(a, b):
    return a == b or (isinstance(a, (int, float)) and isinstance(b, (int, float)) and math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6))


def main():
    sims = [(k, *make(s, k)) for k in ("intact", "broken", "crushed") for s in range(500, 540)]
    docs = [d for _, d, _ in sims]
    # parts of bones: only one edge, or neither, or transects that stop at the edge of the picture
    for s in range(600, 620):
        d, _ = make(s, "intact")
        d["setup"]["view"] = "part"
        drop = [("medullary",), ("periosteum",), ("medullary", "periosteum"), ()][s % 4]
        d["curves"] = [c for c in d["curves"] if c["kind"] not in drop]
        for c in d["curves"]:
            if c["kind"] == "transect" and "medullary" in drop:
                c["ends"]["inner"] = "image_edge"
            if c["kind"] == "transect" and "periosteum" in drop:
                c["ends"]["outer"] = "unclear"
        docs.append(d)
    n_real = 0
    for p in imp.find_exports(sys.argv[1:]):
        d = json.load(open(p))
        if d.get("curves"):
            docs.append(d)
            n_real += 1
    with tempfile.TemporaryDirectory() as tmp:
        js, a, b = (os.path.join(tmp, f) for f in ("run.js", "in.json", "out.json"))
        open(js, "w").write(NODE)
        json.dump(docs, open(a, "w"))
        subprocess.run(["node", js, os.path.join(HERE, "..", "geometry.js"), a, b], check=True)
        tool = json.load(open(b))
    fails = []
    for d, t in zip(docs, tool):
        name, i = d["task"].get("figure_id"), by_importer(d)
        if i["order"] != t["order"]:
            fails.append(f"{name}: curve order differs")
        if (i["R"] is None) != (t["R"] is None) or (i["R"] and not all(close(x, y) for k in ("rin", "rout") for x, y in zip(i["R"][k], t["R"][k]))):
            fails.append(f"{name}: ring differs")
        if [(m["traces"], [list(x) for x in m["cross"]]) for m in i["marks"]] != [(m["traces"], m["cross"]) for m in t["marks"]]:
            fails.append(f"{name}: marks linked differently")
        elif not all(close(m["size"][k], n["size"][k]) for m, n in zip(i["marks"], t["marks"]) for k in m["size"]):
            fails.append(f"{name}: sizes differ")
    print(f"tool and importer compared on {len(docs)} sections ({len(sims)} simulated whole, 20 simulated parts, {n_real} real): {len(fails)} differences")
    # and are they right?
    for kind, want in (("intact", .80), ("broken", .70), ("crushed", .70)):
        right = n = 0
        err = []
        for (k, d, truth), t in zip(sims, tool):
            if k != kind:
                continue
            rank = {m: i for i, m in enumerate(truth["order"])}
            for i, m in enumerate(t["marks"]):
                got = [truth["item"]["trace", x] for x in m["traces"]] + [truth["item"]["cross", x, j] for x, j in m["cross"]]
                right += sum(rank[g] == i for g in got)
                n += len(got)
                if len(set(got)) == 1 and m["size"]["circ"]:
                    c = truth["marks"][got[0]]["circ"]
                    err.append(abs(m["size"]["circ"] - c) / c)
        print(f"  {kind}: {100 * right / n:.0f}% of numbers right; circumference off by {100 * st.median(err):.1f}% (median)")
        if right / n < want or st.median(err) > .05:
            fails.append(f"{kind}: worse than expected")
    print("\n".join(fails[:20]) if fails else "all checks passed")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
