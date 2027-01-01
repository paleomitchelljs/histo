#!/usr/bin/env python3
"""Ranked work list for step 1 (marks the authors show), from data_raw/catalogue/figures_draft.csv. Draft: captions only, every figure still needs a look.
   python3 src/41_digitizing_worklist.py   -> data_raw/catalogue/worklist_step1.csv"""
import csv, os, re, subprocess, collections
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); R = [r for r in csv.DictReader(open("data_raw/catalogue/figures_draft.csv")) if r["marks_shown"] == "True"]
PRINTED = {"Weiss2025": "circumferences", "Bybee2006": "circumferences", "Woodward2015": "circumferences", "Huttenlocker2013": "circumferences", "Sombathy2025": "circumferences", "Hoffman2025": "circumferences", "Han2020": "radii", "Botha2025": "zone widths", "Barta2022": "zone widths"}
TIME = ("rsos.260040", "new_crocs", "Mascarenhas", "Schlief", "Klein2024", "Buso")                       # animals of known age or with dated labels
def px(r):
    try: o = subprocess.run(["pdfimages", "-list", "-f", r["page"], "-l", r["page"], os.path.join("data_raw", r["folder"], r["file"])], capture_output=True, text=True).stdout
    except OSError: return 0
    return max([int(l.split()[3]) for l in o.splitlines()[2:] if len(l.split()) > 4 and l.split()[2] == "image"] or [0])
for r in R:
    r["sizes_printed"] = next((v for k, v in PRINTED.items() if r["file"].startswith(k)), ""); r["known_age"] = any(r["file"].startswith(k) for k in TIME); r["image_width_px"] = px(r); w = r["whole_section"] == "True"
    r["group"] = "benchmark" if r["sizes_printed"] else "ring sizes" if w else "spacing only"
    r["score"] = 3 * r["known_age"] + 3 * w + 2 * (not r["sizes_printed"]) + (r["image_width_px"] >= 1000) + (r["image_width_px"] >= 2000)
R.sort(key=lambda r: (-r["score"], r["file"], int(r["page"]))); K = ["score", "group", "file", "page", "figure", "whole_section", "known_age", "sizes_printed", "image_width_px", "scale", "caption"]
with open("data_raw/catalogue/worklist_step1.csv", "w", newline="") as fh: w = csv.DictWriter(fh, K, extrasaction="ignore"); w.writeheader(); w.writerows(R)
print(collections.Counter(r["group"] for r in R)); G = collections.OrderedDict()
for r in R: g = G.setdefault(r["file"], [0, r["score"], 0, r["group"], r["known_age"]]); g[0] += 1; g[2] = max(g[2], r["image_width_px"])
for f, g in list(G.items())[:16]: print(f"  {f[:56]:56} {g[0]:>2} figures, score {g[1]}, {g[2]:>5} px, {g[3]}{', known age' if g[4] else ''}")
