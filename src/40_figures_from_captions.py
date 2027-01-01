#!/usr/bin/env python3
"""Draft of the figure catalogue (docs/intake_measurement_plan.md, section 3) from the captions in the held PDFs. Text only; every row still needs a look at the figure.

One row per figure caption that shows bone: source, page, figure, whether it is a whole section, whether the AUTHORS SHOW the growth marks (arrows, numbers, traced lines), scale, species
words, and the caption. Writes data_raw/catalogue/figures_draft.csv.   python3 src/40_figures_from_captions.py"""
import csv, hashlib, os, re, subprocess
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); os.chdir(R)
MARK = r"(?:LAGs?|lines? of arrested growth|annul(?:us|i)|growth marks?|CGMs?|GMs?\b|growth lines?|growth rings?|growth cycles?|growth zones?)"
SIGN = r"(?:arrow(?:head)?s?|triangles?|numbers?|numbered|numerals?|dots?|circles?|asterisks?|stars?|brackets?|dashed|dotted|traced|tracings?|outlined|highlighted|coloured|colored|lines?\s+(?:indicate|mark|trace|denote|represent)|red|blue|yellow|green|white|black)"
rows, seen = [], set()
for d, _, F in os.walk("data_raw"):
    for f in sorted(F):
        if not f.lower().endswith(".pdf") or "_duplicates" in d: continue
        p = os.path.join(d, f); b = open(p, "rb").read(); h = hashlib.md5(b).hexdigest()
        if h in seen or not b: continue
        seen.add(h); t = subprocess.run(["pdftotext", "-enc", "UTF-8", p, "-"], capture_output=True, text=True, errors="ignore").stdout.replace("\xad", "")
        for n, pg in enumerate(t.split("\f"), 1):
            s = re.sub(r"\s+", " ", re.sub(r"-\n(?=[a-z])", "", pg)); s = re.sub(r"F I G U R E", "FIGURE", s)
            hits = [m for m in re.finditer(r"(?:(?<=[.\d)\]] )|^|(?<=[a-z] ))(FIGURE|Figure|Fig\.|FIG\.|TEXT-FIG\.)\s?(S?\d+(?: \d(?!\d))?)[.:|]?\s+(?=[A-Z(])", s)]
            for i, m in enumerate(hits):
                e = hits[i + 1].start() if i + 1 < len(hits) else len(s); c = s[m.start():min(e, m.start() + 2600)]
                if not re.search(r"histolog|section|micrograph|cortex|cortical|diaphys|midshaft|medullar|periost", c, re.I) or len(c) < 80: continue
                shown = bool(re.search(SIGN + r"[^.;]{0,90}" + MARK, c, re.I) or re.search(MARK + r"[^.;]{0,70}(?:indicated|marked|shown|highlighted|traced|denoted|labell?ed|numbered|pointed)", c, re.I) or re.search(MARK + r"[^.;]{0,25}\((?:[^)]{0,25}arrow|[^)]{0,25}triangle)", c, re.I))
                whole = bool(re.search(r"(?:whole|entire|complete|full|overview)[^.;]{0,40}(?:section|cortex|view)|(?:cross|transverse|thin)[- ]sections? of (?:the )?[^.;]{0,60}(?:femur|tibia|humerus|fibula|ulna|radius|metatars|phalan|rib)", c, re.I)); bar = re.search(r"[Ss]cale\s?bars?\s?(?:=|:|equals?|are|is|represents?)?[^.;]{0,70}", c)
                rows.append(dict(file=f, folder=os.path.relpath(d, "data_raw"), page=n, figure=m[2].replace(" ", ""), marks_mentioned=bool(re.search(MARK, c)), marks_shown=shown, whole_section=whole, scale=bar[0][:80] if bar else "", caption=c[:1500]))
with open("data_raw/catalogue/figures_draft.csv", "w", newline="") as fh: w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
k = lambda q: sum(1 for r in rows if q(r)); print(len(seen), "papers,", len(rows), "bone figures in", len({r["file"] for r in rows}), "papers; marks mentioned", k(lambda r: r["marks_mentioned"]), "| marks shown by the authors", k(lambda r: r["marks_shown"]), "in", len({r["file"] for r in rows if r["marks_shown"]}), "papers | of these whole sections", k(lambda r: r["marks_shown"] and r["whole_section"]))
