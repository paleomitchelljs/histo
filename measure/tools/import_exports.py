#!/usr/bin/env python3
"""Import Histology Measure exports (JSON, schema 0.1-0.5) into flat tables for analysis.

Everything is recomputed from the raw image-pixel points and the scale bar; the `derived` block in each export
is used only as a cross-check. All lengths are written in mm (um and cm exports are converted).

Usage:
    python3 measure/tools/import_exports.py EXPORTS [EXPORTS ...] [--out data_clean] [--prefix digitized_]
EXPORTS are export files or folders (searched recursively for *.json files that carry `curves`).

Writes <out>/<prefix>{sections,curves,marks,zones,transects,lacunae,features,feature_zones}.csv:
  sections  one row per kept export: identity, image setup (view, light, other-light image), section metadata,
            flags, scores (with "can't tell" reasons), mark counts as an interval [count_lo, count_hi], outer-edge
            preservation (periosteum vs broken edge), circumferences, diameters, areas and cortical thickness, skipped
            steps and their reasons, scale, import issues
  marks     one row per growth mark, from every place it was seen (traced lines and transect crossings share one set of
            numbers): share of the cortex, circumference and how it was obtained, depth below the surface
  curves    one row per traced curve, innermost first (`radial_rank`), with length, radii, angular coverage and
            two circumference estimates (see README, "Import")
  zones     one row per zone between consecutive boundaries (or one "field" row for a close-up), with the
            student's raw answers (obs_*) and the descriptors derived from them by guide.js (rules_version)
  transects one row per transect point: order, kind, shared mark number, distance from the outer end, radius from
            the centre and width to the next crossing inward (mm)
  lacunae   one row per counting area: lacunae counted, area (mm2), density (per mm2)
  features  one row per labelled feature (canal, osteon, ...): label, centroid, area (mm2) and shape, recomputed from
            its pixel runs, and the zone it lies in (nearest boundary outward from the centre)
  feature_zones  per zone and label: count, area and area fraction, with the zone's searched area taken from the
            tool's `derived.features` block (it needs the image, so it cannot be recomputed here)

Published sizes: a published_sizes.csv beside the exports (or --published FILE) is compared with the digitized sizes, which
shows wrong scale bars. One row per figure_id, any of circ_mm, area_mm2, diam_max_mm, diam_min_mm, and source.

If the same measurer exported the same image more than once (same figure_id, measurer and repeat flag), only the
latest export is kept and the others are listed as superseded. Standard library only.
"""
import argparse, csv, json, math, os, sys
from collections import defaultdict
from itertools import combinations

BOUNDARY = {"periosteum", "broken_edge", "medullary", "remodel_front", "mark", "label", "efs_inner"}
OUTER = {"periosteum", "broken_edge"}
OBS = ("canal_amount", "canal_pattern", "prim_osteons", "sec_osteons", "matrix_xpl", "lacuna_shape")
DESC = ("matrix", "vasc_density", "vasc_orient", "remodelling", "prim_osteons", "tissue", "basis_light", "rules_version")
TO_MM = {"mm": 1.0, "um": 1e-3, "cm": 10.0}
BIN = 5                      # degrees per angular bin, as in the tool
NB = 360 // BIN


# ---------- geometry (mirrors measure/app.js) ----------
def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def resample(seg, step=2.0):
    out = []
    for a, b in zip(seg, seg[1:]):
        n = max(1, math.ceil(dist(a, b) / step))
        out += [[a[0] + (b[0] - a[0]) * j / n, a[1] + (b[1] - a[1]) * j / n] for j in range(n)]
    if seg:
        out.append(seg[-1])
    return out


def sample(c, mx=60):
    p = [q for s in c["segments"] for q in resample(s)]
    if len(p) <= mx:
        return p
    k = len(p) / mx
    return [p[int(i * k)] for i in range(mx)]


def angle(q, z):
    return (math.degrees(math.atan2(q[1] - z[1], q[0] - z[0])) + 360) % 360


def nearest_on(p, segs):
    """Nearest point to p on a set of polylines (a lone point counts as one): (distance, x, y)."""
    best, x, y = math.inf, 0.0, 0.0
    for s in segs:
        for a, b in (zip(s, s[1:]) if len(s) > 1 else [(q, q) for q in s]):
            dx, dy = b[0] - a[0], b[1] - a[1]
            L2 = dx * dx + dy * dy
            t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2)) if L2 else 0.0
            qx, qy = a[0] + t * dx, a[1] + t * dy
            d2 = (p[0] - qx) ** 2 + (p[1] - qy) ** 2
            if d2 < best:
                best, x, y = d2, qx, qy
    return math.sqrt(best), x, y


def dist_to_polyline(p, segs):
    return nearest_on(p, [s for s in segs if len(s) > 1])[0]


def poly_area(pts):
    return abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(pts, pts[1:] + pts[:1]))) / 2


def in_poly(p, pts):
    inside, j = False, len(pts) - 1
    for i in range(len(pts)):
        a, b = pts[i], pts[j]
        if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]:
            inside = not inside
        j = i
    return inside


def binned_radius(c, z):
    """Mean radius (px) from the centre in each 5-degree bin; None where the curve was not traced."""
    acc = defaultdict(list)
    for s in c["segments"]:
        for q in resample(s):
            acc[int(angle(q, z) // BIN) % NB].append(dist(q, z))
    return [sum(acc[i]) / len(acc[i]) if acc[i] else None for i in range(NB)]


def arc(bins):
    """Coverage (deg) and occupied arc [start, end], same rule as the tool: the largest empty run is the gap."""
    n = sum(b is not None for b in bins)
    if n == NB:
        return 360, 0, 360
    gs, gl = 0, 0
    for i in range(NB):
        if bins[i] is None:
            L = 0
            while L < NB and bins[(i + L) % NB] is None:
                L += 1
            if L > gl:
                gs, gl = i, L
    return n * BIN, ((gs + gl) % NB) * BIN, (gs * BIN) % 360 or 360


def fill_circular(bins):
    """Linear interpolation of missing bins around the circle."""
    have = [i for i, b in enumerate(bins) if b is not None]
    if not have:
        return None
    out = list(bins)
    for i in range(NB):
        if out[i] is None:
            lo = max((h for h in have if h < i), default=have[-1] - NB)
            hi = min((h for h in have if h > i), default=have[0] + NB)
            t = (i - lo) / (hi - lo)
            out[i] = bins[lo % NB] * (1 - t) + bins[hi % NB] * t
    return out


def star_perimeter(r):
    pts = [(r[i] * math.cos(math.radians((i + .5) * BIN)), r[i] * math.sin(math.radians((i + .5) * BIN))) for i in range(NB)]
    return sum(dist(p, q) for p, q in zip(pts, pts[1:] + pts[:1]))


# ---------- reading ----------
def migrate(d):
    if d.get("schema_version") in ("0.2", "0.3", "0.4", "0.5"):
        d.setdefault("features", {"settings": {}, "objects": []})
        return d, None
    if d.get("schema_version") != "0.1":
        return None, f"unknown schema_version {d.get('schema_version')!r}"
    for c in d.get("curves", []):
        if c.get("kind") == "mark":
            if c.get("mark_type") == "double_multiple":
                c["mark_type"], c["branch_of"] = "LAG", c.get("linked_to")
            c.pop("linked_to", None)
            c.setdefault("branch_of", None)
    d.setdefault("section", {})
    if (d.get("flags") or {}).pop("section_oblique", False):
        d["section"]["plane"] = "oblique"
    d.setdefault("lacunae", [])
    d["migrated_from"] = "0.1"
    d["features"] = {"settings": {}, "objects": []}
    return d, None


def find_exports(paths):
    for p in paths:
        if os.path.isdir(p):
            for root, _, files in os.walk(p):
                for f in sorted(files):
                    if f.endswith(".json") and f != "manifest.json" and f != "truth.json":
                        yield os.path.join(root, f)
        else:
            yield p


def scale(d):
    c = d.get("calibration") or {}
    if not (c.get("p1") and c.get("p2") and (c.get("length") or 0) > 0):
        return None, None
    u = c.get("unit", "mm")
    if u not in TO_MM:
        return None, u
    return dist(c["p1"], c["p2"]) / (c["length"] * TO_MM[u]), u      # px per mm


def r4(v):
    return None if v is None or not math.isfinite(v) else round(v, 4)


def st_mean(v):
    return sum(v) / len(v)


def segs_ok(c):
    return any(len(s) for s in c.get("segments", []))


def outer_segments(d):
    return [s for c in d["curves"] if c["kind"] in OUTER for s in c["segments"] if len(s) > 1]


def radial_sort(curves, inner, outer):
    """Curves sorted from the inside out (same rule as the tool's radialSort). `inner` is the medullary margin or the
    centre, `outer` the outer edge (either may be empty). Two curves are compared only where they run side by side: a
    mean over each whole arc compares different parts of the bone, which misorders partial arcs on bones that are not
    round. Curves that never run side by side go by their mean share of the cortex (a best guess)."""
    def out(q):                                          # how far out q lies
        return nearest_on(q, inner)[0] if inner else -nearest_on(q, outer)[0]
    pts = [sample(c, 40) for c in curves]
    high = [[out(q) for q in p] for p in pts]
    share = [sum(h / (h + nearest_on(q, outer)[0] or 1) if inner and outer else h for h, q in zip(hs, p)) / len(p)
             for hs, p in zip(high, pts)]                # 0 inner margin, 1 outer edge

    blur = 0.05 * max((abs(h) for hs in high for h in hs), default=0)

    def lean(a, b):
        """How far a lies outside b (negative = inside), from the points of a whose nearest point on b is within 45
        degrees of straight in or out. Close stretches count most, but not where the gap is so small that it is only
        tracing error (growth lines merge, so two marks are often traced along the same line for part of the way)."""
        s = 0.0
        for q, h in zip(pts[a], high[a]):
            d, x, y = nearest_on(q, curves[b]["segments"])
            rise = h - out((x, y))
            if abs(rise) > 0.7 * d:
                s += rise / (d + blur) ** 2
        return s
    pairs = []
    for a, b in combinations(range(len(curves)), 2):
        beside = lean(a, b) - lean(b, a)
        t = beside or share[a] - share[b]
        pairs.append((beside == 0, -abs(t), *((b, a) if t > 0 else (a, b))))
    within = [set() for _ in curves]                     # settle the clearest pairs first; skip pairs that contradict them
    for _, _, lo, hi in sorted(pairs, key=lambda p: p[:2]):
        if hi not in within[lo]:
            for x in range(len(curves)):
                if x == hi or hi in within[x]:
                    within[x] |= {lo} | within[lo]
    return [curves[i] for i in sorted(range(len(curves)), key=lambda i: len(within[i]))]


def ordered_boundaries(d):
    """Innermost first. Medullary margin always innermost, outer edge (periosteum, broken edge) always outermost; the
    rest by how far they lie from the medullary margin, else from the centre, else below the outer edge, else by kind
    and index (as in the tool)."""
    bs = [c for c in d["curves"] if c["kind"] in BOUNDARY and not c.get("branch_of") and segs_ok(c)]
    z = d.get("centre")

    def of(kind):
        return [c for c in bs if c["kind"] == kind]

    def segs(kind):
        return [s for c in of(kind) for s in c["segments"] if len(s) > 1]
    med, outer = segs("medullary"), segs("periosteum") or segs("broken_edge")
    method = "medullary_distance" if med else "centre" if z else "periosteum_distance" if outer else "index"
    rest = [c for c in bs if c["kind"] != "medullary" and c["kind"] not in OUTER]
    if method == "index":
        rank = {"remodel_front": 0, "mark": 1, "label": 1, "efs_inner": 2}
        rest.sort(key=lambda c: rank[c["kind"]] * 1000 + (c.get("mark_index") or c.get("label_index") or 0))
    else:
        rest = radial_sort(rest, med or ([[z]] if z else []), outer)
    return method, of("medullary") + rest + of("periosteum") + of("broken_edge")


def zone_boundaries(order):
    """The outer edge counts once: the periosteum if traced, else the broken edge."""
    outers = [c for c in order if c["kind"] in OUTER]
    return [c for c in order if c["kind"] not in OUTER] + outers[:1]


def coverage(c_list, z):
    bins = set()
    for c in c_list:
        for s in c["segments"]:
            for q in resample(s):
                bins.add(int(angle(q, z) // BIN) % NB)
    return len(bins) * BIN


def circle_centre(pts):
    """Centre of the least-squares circle through pts (as in the tool's circleFit), or None if they lie on a line."""
    if len(pts) < 3:
        return None
    mx, my = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)
    uv = [(p[0] - mx, p[1] - my) for p in pts]
    suu, svv, suv = sum(u * u for u, _ in uv), sum(v * v for _, v in uv), sum(u * v for u, v in uv)
    b1, b2 = sum(u * (u * u + v * v) for u, v in uv) / 2, sum(v * (u * u + v * v) for u, v in uv) / 2
    det = suu * svv - suv * suv
    return None if abs(det) < 1e-9 else [mx + (b1 * svv - b2 * suv) / det, my + (suu * b2 - suv * b1) / det]


def broken_share(peri, brk, z, view):
    """Share of the outer edge that is lost, by angle; None if it cannot be told.

    Whole sections: the share of the circle without periosteum (broken edges are often radial cracks, so their own
    coverage understates the loss). Bones too elongated for a centre are measured around a circle fitted to all the
    outer edges, which only has to divide the outline into angles. A fragment with a centre compares the two edges'
    coverage. Without one, its broken sides cannot be told from lost surface, so there is a value only if a single
    kind of edge was traced."""
    if not peri and not brk:
        return None
    if not z and view == "whole":
        z = circle_centre([q for c in peri + brk for s in c["segments"] for q in resample(s, 3)])
    if z and (view or "whole") == "whole":
        return 1 - coverage(peri, z) / 360
    if z:
        p, b = coverage(peri, z), coverage(brk, z)
        return b / (p + b)
    return None if peri and brk else 1.0 if brk else 0.0


def close_periosteum(d):
    """A periosteum traced all the way round ends a click short of where it started. Close it when the gap is at most
    12% of its length and no broken edge was traced across the gap (same rule as the tool's closeLoop)."""
    brk = [c for c in d["curves"] if c["kind"] == "broken_edge"]
    out = []
    for c in d["curves"]:
        if c["kind"] == "periosteum":
            segs = []
            for s in c["segments"]:
                if len(s) >= 4:
                    a, b = s[0], s[-1]
                    gap, L = dist(a, b), sum(dist(p, q) for p, q in zip(s, s[1:]))
                    mid = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]
                    if 0 < gap <= 0.12 * L and not any(dist_to_polyline(mid, x["segments"]) < gap for x in brk):
                        s = s + [a]
                segs.append(s)
            c = dict(c, segments=segs)
        out.append(c)
    return dict(d, curves=out)


# ---------- the cortex as coordinates: shared mark numbers and sizes (mirrors measure/geometry.js) ----------
# Settings chosen on simulated intact, broken and crushed sections and checked on others (see README, "Mark numbers").
NEW, SKIP, TIE, TOL, LEAN = .30, .05, .30, .02, .30
LEANS = [(0.0, 0.0)] + [(a, k * math.pi / 6) for a in (.06, .12, .18) for k in range(12)]


def pieces(d, *kinds):
    return [s for c in d["curves"] if c["kind"] in kinds for s in c["segments"] if len(s) > 1]


def length(segs):
    return sum(dist(a, b) for s in segs for a, b in zip(s, s[1:]))


def fine(segs):
    """Points along the lines, at least one per degree on a ring however small it is."""
    step = min(2.0, max(length(segs) / 360, 1e-6))
    return [q for s in segs for q in resample(s, step)]


def bin_points(pts, z):
    acc = defaultdict(list)
    for q in pts:
        acc[int(angle(q, z) // BIN) % NB].append(dist(q, z))
    return [sum(acc[i]) / len(acc[i]) if acc[i] else None for i in range(NB)]


def loop(pts):
    """The points as a ring (sorted by direction from their mean) and its centroid."""
    m = [sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)]
    ring = sorted(pts, key=lambda q: angle(q, m))
    A = x = y = 0.0
    for p, q in zip(ring, ring[1:] + ring[:1]):
        c = p[0] * q[1] - q[0] * p[1]
        A, x, y = A + c, x + (p[0] + q[0]) * c, y + (p[1] + q[1]) * c
    return ring, [x / 3 / A, y / 3 / A] if abs(A) > 1e-9 else m


def is_crushed(d):
    return bool((d.get("flags") or {}).get("deformation_visible"))


def cortex_ring(d):
    """The cortex of a whole bone in 72 directions from a point inside it: radius (px) of the cavity margin and of the
    outer surface. Where the surface is lost, the cortex is taken to be as thick as on the two sides of the gap (graded
    evenly between them), and at least as thick as what is left. None if the outline does not go round (300 degrees) or
    the cavity margin was traced less than half way round, for parts and close-ups, and for crushed bones."""
    if ((d.get("setup") or {}).get("view") or "whole") != "whole" or is_crushed(d):
        return None
    peri, brk, med = (fine(pieces(d, k)) for k in ("periosteum", "broken_edge", "medullary"))
    if len(peri) < 3:
        return None
    _, z = loop(peri + brk)
    if len(med) > 2:
        ring, mz = loop(med)
        if not in_poly(z, ring):
            z = mz
    if sum(b is not None for b in bin_points(peri + brk, z)) * BIN < 300:
        return None
    inner = bin_points(med, z) if med else [0.0] * NB
    if sum(b is not None for b in inner) * BIN < 180:
        return None
    rin, rp, rb = fill_circular(inner), bin_points(peri, z), bin_points(brk, z)
    if not any(r is not None for r in rp):
        return None
    thick = fill_circular([r - i if r is not None else None for r, i in zip(rp, rin)])
    rout = [r if r is not None else max(i + t, b or 0) for r, i, t, b in zip(rp, rin, thick, rb)]
    return {"z": z, "rin": rin, "rout": rout, "real": [r is not None for r in rp], "cavity": bool(med)}


def at_angle(bins, a):
    x = a / BIN - .5
    i = math.floor(x)
    return bins[i % NB] * (1 - x + i) + bins[(i + 1) % NB] * (x - i)


def clamp(v, lo=0.0, hi=1.0):
    return min(max(v, lo), hi)


def ring_share(R, q):
    """How far out q lies: 0 at the cavity margin, 1 at the surface."""
    a = angle(q, R["z"])
    i, o = at_angle(R["rin"], a), at_angle(R["rout"], a)
    return clamp((dist(q, R["z"]) - i) / (o - i or 1))


def edge_share(q, inner, outer, facing=True):
    """The same from the nearest inner and outer edge, without a ring. If `facing`, None unless the two lie on opposite
    sides of q (within 60 degrees): otherwise one of them belongs to another plate, or no edge survives beside q."""
    a, ax, ay = nearest_on(q, inner)
    b, bx, by = nearest_on(q, outer)
    if min(a, b) < 1e-6:
        return 0.0 if a <= b else 1.0
    if facing and ((ax - q[0]) * (bx - q[0]) + (ay - q[1]) * (by - q[1])) / (a * b) > -.5:
        return None
    return a / (a + b)


def segment_cuts(a, b, segs):
    """Where the line a-b crosses the polylines, as shares of a-b."""
    out, dx, dy = [], b[0] - a[0], b[1] - a[1]
    for s in segs:
        for p, q in zip(s, s[1:]):
            ex, ey, wx, wy = q[0] - p[0], q[1] - p[1], p[0] - a[0], p[1] - a[1]
            den = dx * ey - dy * ex
            if abs(den) > 1e-12 and 0 <= (wx * dy - wy * dx) / den <= 1:
                out.append((wx * ey - wy * ex) / den)
    return out


def mark_crossings(c):
    """Mark crossings of a transect, outer end first."""
    return [x for x in sorted(c.get("crossings") or [], key=lambda x: x.get("t", 0)) if x.get("kind") == "mark"]


def mark_places(d, order, R):
    """How far out every traced mark and every transect crossing lies, as a share of the cortex.
    -> traces [(id, [(share, direction), ...], segments)], transects {id: ([[share, direction, tie, n], ...] inside out, ends on a broken edge)}"""
    inner, peri = pieces(d, "medullary"), pieces(d, "periosteum")
    outer = peri or pieces(d, "broken_edge")
    trs = [c for c in d["curves"] if c["kind"] == "transect" and c["segments"] and len(c["segments"][0]) == 2 and mark_crossings(c)]
    span = {c["id"]: dist(*c["segments"][0]) for c in trs}
    ends = {c["id"]: ((c.get("ends") or {}).get("outer") in OUTER, (c.get("ends") or {}).get("inner") == "medullary") for c in trs}
    # without both edges there is no share: use the depth, on the scale of the transects that do run from edge to edge
    full = [span[i] for i in span if all(ends[i])] or list(span.values()) or [1.0]
    ref = max(full)
    traces = []
    marks = [c for c in order if c["kind"] == "mark"]
    for n, c in enumerate(marks):
        pts = sample(c, 25)
        if R:
            v = [(ring_share(R, q), math.radians(angle(q, R["z"]))) for q in pts]
        elif inner and outer:
            v = [edge_share(q, inner, outer) for q in pts]
            v = [(x, None) for x in ([x for x in v if x is not None] or [edge_share(q, inner, outer, False) for q in pts])]
        elif outer:
            v = [(clamp(1 - nearest_on(q, outer)[0] / ref), None) for q in pts]
        elif inner:
            v = [(clamp(nearest_on(q, inner)[0] / ref), None) for q in pts]
        else:
            v = [((n + .5) / len(marks), None)]
        traces.append((c["id"], v, c["segments"]))
    transects = {}
    for c in trs:
        a, b = c["segments"][0]
        xs = mark_crossings(c)
        o_ok, i_ok = ends[c["id"]]
        items = []
        for n in range(len(xs) - 1, -1, -1):
            t = xs[n]["t"]
            if R:
                p, th = ring_share(R, xs[n]["p"]), math.radians(angle(xs[n]["p"], R["z"]))
            else:
                p, th = (1 - t if o_ok == i_ok else clamp(1 - t * span[c["id"]] / ref) if o_ok else clamp((1 - t) * span[c["id"]] / ref)), None
            items.append([p, th, None, n])
        # a crossing on a traced line speaks for that mark: closest first, one crossing per line
        cand = sorted((abs(xs[it[3]]["t"] - t), k, j) for j, (_, _, segs) in enumerate(traces) for t in segment_cuts(a, b, segs)
                      for k, it in enumerate(items) if abs(xs[it[3]]["t"] - t) < TOL)
        used = set()
        for _, k, j in cand:
            if items[k][2] is None and j not in used:
                items[k][2] = traces[j][0]
                used.add(j)
        transects[c["id"]] = (items, (c.get("ends") or {}).get("outer") == "broken_edge")
    return traces, transects


def link_marks(d, order, R):
    """One list of marks, inside out, from the traced lines and the crossings on every transect.

    Each transect is laid against the marks found so far so that the order is kept and the shares of the cortex differ
    least. A crossing that fits none (NEW) starts a new mark; a mark the transect lacks costs a little (SKIP); a crossing on
    a traced line favours that mark (TIE) without forcing it, because two crossings can lie near one line. Marks lean to
    one side of the bone, mostly the same one, so on whole bones a common lean is fitted; elsewhere each transect may shift
    a little. Transects that end on a broken edge may also stretch.
    -> [{"traces": [ids], "cross": [(transect id, n)], "share": mean}], n counting mark crossings from the outer end."""
    traces, transects = mark_places(d, order, R)
    ids = sorted(transects, key=lambda i: (transects[i][1], -len(transects[i][0])))

    def pos(g):
        return sum(g["m"].values()) / len(g["m"])

    def lay(shares, ties, groups):
        n, m = len(shares), len(groups)
        gp = [pos(g) for g in groups]
        cost, back = [[j * SKIP for j in range(m + 1)]], {}
        for i in range(1, n + 1):
            row = [cost[i - 1][0] + NEW]
            back[i, 0] = 2
            for j in range(1, m + 1):
                same = cost[i - 1][j - 1] + (-TIE if ties[i - 1] is not None and ties[i - 1] == groups[j - 1]["t"] else abs(shares[i - 1] - gp[j - 1]))
                skip, new = row[j - 1] + SKIP, cost[i - 1][j] + NEW
                back[i, j] = 0 if same <= skip and same <= new else 1 if skip <= new else 2
                row.append((same, skip, new)[back[i, j]])
            cost.append(row)
        out, i, j = [None] * n, n, m
        while i:
            b = back[i, j]
            if b == 0:
                out[i - 1] = j - 1
            i, j = i - (b != 1), j - (b != 2)
        return cost[n][m], out

    def solve(A, phi):
        def lean(p, th):
            return p if th is None or not A else p - 4 * p * (1 - p) * A * math.cos(th - phi)
        G, total = [], LEAN * A
        for cid, v, _ in traces:
            s = [lean(p, th) for p, th in v]
            mean = sum(s) / len(s)
            G.append({"m": {("trace", cid): mean}, "t": cid})
            total += sum(abs(x - mean) for x in s) / len(s)
        for again in (False, True):
            for tid in ids:
                items, brk = transects[tid]
                if again:                                    # take the transect out and lay it against the others
                    for g in G:
                        g["m"] = {k: v for k, v in g["m"].items() if k[:2] != ("cross", tid)}
                    G = [g for g in G if g["m"]]
                ties, best = [it[2] for it in items], None
                for sc in ((1, .9, 1.1, .8, 1.2) if R else (1, .9, .8, .7, .6, .5)) if brk else (1,):
                    for a in (0.0,) if R else (0.0, -.05, .05, -.1, .1, -.15, .15, -.2, .2):
                        P = [min(it[0] * sc, .995) for it in items]
                        P = [lean(p, it[1]) for p, it in zip(P, items)] if R else [p + a * 4 * p * (1 - p) for p in P]
                        c, out = lay(P, ties, G)
                        c += LEAN * abs(a) + .1 * abs(1 - sc)
                        if best is None or c < best[0] - 1e-12:
                            best = (c, out, P)
                at, new = 0, []
                for it, g, p in zip(items, best[1], best[2]):
                    if g is None:
                        new.append((at, it[3], p))
                    else:
                        G[g]["m"]["cross", tid, it[3]] = p
                        at = g + 1
                for k, n, p in reversed(new):                # a new mark goes just outside the last one that matched
                    while k < len(G) and pos(G[k]) < p and not any(q[:2] == ("cross", tid) for q in G[k]["m"]):
                        k += 1
                    G.insert(k, {"m": {("cross", tid, n): p}, "t": None})
        tie = {("cross", tid, it[3]): it[2] for tid, (items, _) in transects.items() for it in items}
        for g in G:                                          # what this lean costs overall: few marks, close shares
            mean, nx = pos(g), sum(k[0] == "cross" for k in g["m"])
            total += NEW + SKIP * (len(ids) - nx) + sum(-TIE if tie[k] and tie[k] == g["t"] else abs(p - mean) for k, p in g["m"].items() if k[0] == "cross")
        return total, G
    best = None
    for A, phi in LEANS if R and transects else LEANS[:1]:
        r = solve(A, phi)
        if best is None or r[0] < best[0] - 1e-9:
            best = r
    return [{"traces": [k[1] for k in g["m"] if k[0] == "trace"], "cross": [k[1:] for k in g["m"] if k[0] == "cross"], "share": pos(g)} for g in best[1]]


def even_length(segs):
    """Length of the lines without their fine roughness: measured in steps of 1% of the total."""
    total, out = length(segs), 0.0
    for s in segs:
        n, L = 0, length([s])
        n = max(1, round(L / (.01 * total or 1)))
        pts, at, k = [s[0]], 0.0, 1
        for a, b in zip(s, s[1:]):
            g = dist(a, b)
            while k < n and at + g >= k * L / n - 1e-9 and g:
                t = (k * L / n - at) / g
                pts.append([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t])
                k += 1
            at += g
        pts.append(s[-1])
        out += length([pts])
    return out


def runs_along(s, inner):
    """True for an edge that runs along the bone, False for the broken side of a plate, which runs towards the cavity: its
    distance from the cavity margin changes by nearly as much as it is long."""
    L = length([s])
    a = [nearest_on(q, inner)[0] for q in resample(s, max(L / 24, 1e-6))]
    return sum(abs(p - q) for p, q in zip(a, a[1:])) < .75 * L


def standing_edge(d):
    """Outer edge of a crushed bone, for adding up: the periosteum, and those broken edges that run along the bone (a worn
    surface). Broken sides of plates do not count."""
    inner = pieces(d, "medullary")
    return pieces(d, "periosteum") + [s for s in pieces(d, "broken_edge") if inner and runs_along(s, inner)]


def mark_size(d, R, traced, crossed):
    """Circumference (px) of a mark from the lines traced along it and the points where transects cross it.
    -> {circ, area, method, seen (degrees), share, share_sd, share_n}; circ is None if it cannot be told, area (px2, inside the mark) only for rings.
    ring: the unseen stretches keep the share of the cortex seen on either side of them.
    pieces (crushed bones): the share is applied to the summed lengths of the inner and outer edges."""
    out = {"circ": None, "area": None, "method": None, "seen": None, "share": None, "share_sd": None, "share_n": 0}

    def spread(v):
        m = sum(v) / len(v)
        out.update(share=m, share_n=len(v), share_sd=math.sqrt(sum((x - m) ** 2 for x in v) / len(v)))
        return m
    if R:
        b = bin_points(fine([s for c in traced for s in c["segments"]]), R["z"]) if traced else [None] * NB
        seen = [clamp((r - i) / (o - i or 1)) if r is not None else None for r, i, o in zip(b, R["rin"], R["rout"])]
        out["seen"] = sum(s is not None for s in seen) * BIN
        for p in crossed:
            k = int(angle(p, R["z"]) // BIN) % NB
            if seen[k] is None:
                seen[k] = ring_share(R, p)
        have = [s for s in seen if s is not None]
        if have:
            spread(have)
            full = fill_circular(seen)
            at = [i + s * (o - i) for s, i, o in zip(full, R["rin"], R["rout"])]
            out["circ"] = star_perimeter(at)
            out["area"] = .5 * math.sin(math.radians(BIN)) * sum(p * q for p, q in zip(at, at[1:] + at[:1]))
            out["method"] = "traced ring" if out["seen"] >= 330 else "filled ring"
        return out
    inner, peri = pieces(d, "medullary"), pieces(d, "periosteum")
    outer = peri or pieces(d, "broken_edge")
    if not inner or not outer:
        return out
    v = [x for c in traced for x in (edge_share(q, inner, outer) for q in sample(c, 40)) if x is not None]
    w = [x for x in (edge_share(p, inner, outer, False) for p in crossed) if x is not None]
    if not v and not w:
        return out
    weight = max(1.0, len(v) / 8) if v else 0.0              # a traced line speaks for more of the ring than one crossing
    f = ((sum(v) / len(v) * weight if v else 0.0) + sum(w)) / (weight + len(w))
    spread(v + w)
    out["share"] = f
    if is_crushed(d) and ((d.get("setup") or {}).get("view") or "whole") == "whole" and peri:
        Li, Lo = even_length(inner), even_length(standing_edge(d))
        out["circ"], out["method"] = Li + f * (Lo - Li), "pieces"
    return out


def widths(pts):
    """Largest width of an outline and its width at right angles to that."""
    def w(t):
        v = [p[0] * math.cos(t) + p[1] * math.sin(t) for p in pts]
        return max(v) - min(v)
    a = max((i * math.pi / 360 for i in range(360)), key=w)
    return w(a), w(a + math.pi / 2)


def section_size(d, R, mm):
    """Outer and cavity circumference, diameters, areas and cortical thickness. For a broken bone they describe the
    restored outline (outer_restored_deg = how much of it is restored); for a crushed one only the summed edge lengths and
    the thickness are given."""
    o = {}
    if R:
        def ring(r):
            return [[R["z"][0] + v * math.cos(math.radians((i + .5) * BIN)), R["z"][1] + v * math.sin(math.radians((i + .5) * BIN))] for i, v in enumerate(r)]
        P, scale2 = ring(R["rout"]), (mm(1) or math.nan) ** 2
        dmax, dmin = widths(P)
        o.update(size_method="restored ring" if not all(R["real"]) else "ring", outer_restored_deg=(NB - sum(R["real"])) * BIN,
                 outer_circ_mm=mm(star_perimeter(R["rout"])), outer_diam_max_mm=mm(dmax), outer_diam_min_mm=mm(dmin), outer_area_mm2=poly_area(P) * scale2)
        if R["cavity"]:
            M = ring(R["rin"])
            dmax, dmin = widths(M)
            t = [a - b for a, b, real in zip(R["rout"], R["rin"], R["real"]) if real]
            o.update(cavity_circ_mm=mm(star_perimeter(R["rin"])), cavity_diam_max_mm=mm(dmax), cavity_diam_min_mm=mm(dmin), cavity_area_mm2=poly_area(M) * scale2,
                     cortex_mean_mm=mm(sum(t) / len(t)), cortex_min_mm=mm(min(t)), cortex_max_mm=mm(max(t)))
        return o
    inner, peri = pieces(d, "medullary"), pieces(d, "periosteum")
    if is_crushed(d) and peri and ((d.get("setup") or {}).get("view") or "whole") == "whole":
        o.update(size_method="pieces", outer_circ_mm=mm(even_length(standing_edge(d))), cavity_circ_mm=mm(even_length(inner)) if inner else None)
    if inner and peri:
        t = []
        for s in peri:
            pts = resample(s, max(length(peri) / 200, 1e-6))
            for q in pts:
                a, x, y = nearest_on(q, inner)
                b = nearest_on([x, y], peri)[0]              # keep it only if the edges face each other
                if a and b > .7 * a:
                    t.append(a)
        if t:
            o.update(cortex_mean_mm=mm(sum(t) / len(t)), cortex_min_mm=mm(min(t)), cortex_max_mm=mm(max(t)))
    return o


# ---------- published sizes ----------

def read_sizes(paths, given=None):
    """{figure_id: row} from the file given, or from published_sizes.csv in or beside the export folders."""
    near = [os.path.join(q, "published_sizes.csv") for p in paths for q in (p, os.path.dirname(os.path.abspath(p)))]
    out = {}
    for f in [given] if given else dict.fromkeys(q for q in near if os.path.isfile(q)):
        for r in csv.DictReader(open(f, newline="", encoding="utf-8-sig")):
            out[(r.get("figure_id") or "").strip()] = r
    return out


def against_published(px, pub, k, tol):
    """Compare a section with its published size. px: section_size() in pixels; k: px per mm, or None without a scale.
    Every published measure gives the scale at which both would agree; size_ratio is the median of these over k, so it is a
    ratio of lengths (area enters as its root, two diameters as their geometric mean). -> (columns, issue or None)"""
    def num(name):
        try:
            v = float(pub.get(name) or "nan")
        except ValueError:
            v = math.nan
        return v if v > 0 else None
    fit = {}
    if px.get("outer_circ_mm") and num("circ_mm"):
        fit["circumference"] = px["outer_circ_mm"] / num("circ_mm")
    if px.get("outer_area_mm2") and num("area_mm2"):
        fit["area"] = math.sqrt(px["outer_area_mm2"] / num("area_mm2"))
    d = {t: px[f"outer_{n}_mm"] / num(f"{n}_mm") for t, n in (("largest diameter", "diam_max"), ("smallest diameter", "diam_min"))
         if px.get(f"outer_{n}_mm") and num(f"{n}_mm")}
    each = {**fit, **d}
    if d:
        fit["diameter"] = math.prod(d.values()) ** (1 / len(d))
    out = {f"published_{n}": num(n) for n in ("circ_mm", "area_mm2", "diam_max_mm", "diam_min_mm")}
    out["published_size_source"] = (pub.get("source") or "").strip() or None
    if not fit:
        return out, None
    v = sorted(fit.values())
    m = (v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2
    out.update(px_per_mm_published=r4(m), size_ratio=r4(m / k) if k else None, flag_size_mismatch=None)
    if not k:
        return out, f"the published size gives {m:.4g} px per mm"
    off = [f for f in v if abs(f / k - 1) > tol]
    out["flag_size_mismatch"] = bool(off)
    if not off:
        return out, None
    if max(each.values()) / min(each.values()) - 1 <= tol:   # all published measures say the same: the scale is suspect
        return out, f"size is {m / k:.2f} of the published one: the scale would be {m:.4g} px per mm, not {k:.4g}"
    return out, "size against the published one: " + ", ".join(f"{n} {f / k:.2f}" for n, f in each.items())


# ---------- one export ----------
def process(path, d, args):
    d = close_periosteum(d)
    issues = []
    ex = os.path.splitext(os.path.basename(path))[0]
    task = dict(d.get("task") or {})
    task.update({k: v for k, v in (d.get("identity_edits") or {}).items() if v not in (None, "")})
    k, unit = scale(d)
    if k is None:
        issues.append(f"no usable scale (unit {unit})" if unit else "no scale")
    mm = (lambda px: px / k) if k else (lambda px: None)
    z = d.get("centre")
    by_id = {c["id"]: c for c in d["curves"]}
    method, order = ordered_boundaries(d)
    rank = {c["id"]: i + 1 for i, c in enumerate(order)}
    R = cortex_ring(d)
    linked = link_marks(d, order, R)
    number = {}                                          # traced line, or (transect, n), -> number shared by all of them
    for i, g in enumerate(linked, 1):
        number.update({k: i for k in g["traces"] + g["cross"]})
    moved = []                                           # automatic numbers follow the order; typed ones are kept
    for c in [c for c in order if c["kind"] == "mark"] if method != "index" else []:
        if c.get("index_auto") and c.get("mark_index") != number[c["id"]]:
            moved.append(f"{c.get('mark_index')} to {number[c['id']]}")
            c["mark_index"] = number[c["id"]]
    if moved:
        issues.append(f"marks renumbered ({', '.join(moved)}): the export was numbered by an older rule")

    peri = next((c for c in order if c["kind"] == "periosteum"), None)
    osegs = outer_segments(d)
    peri_bins = binned_radius(peri, z) if (peri and z) else None
    peri_cov = arc(peri_bins)[0] if peri_bins else 0
    peri_circ = star_perimeter(fill_circular(peri_bins)) if peri_bins and peri_cov >= 330 else None

    base = {"export_id": ex, "figure_id": task.get("figure_id"), "measurer": d.get("measurer"),
            "source_id": task.get("source_id"), "taxon": task.get("taxon"), "specimen": task.get("specimen"),
            "element": task.get("element")}
    curves, zones, counts = [], [], []
    for c in d["curves"]:
        if not segs_ok(c) or c["kind"] in ("ignore", "transect"):
            continue
        closed = c["kind"] == "count_area"
        L = sum(dist(a, b) for s in c["segments"] for a, b in zip(s, s[1:]))
        if closed:
            L += sum(dist(s[-1], s[0]) for s in c["segments"] if len(s) > 2)
        parent = by_id.get(c.get("branch_of")) if c.get("branch_of") else None
        if c.get("branch_of") and not parent:
            issues.append(f"branch {c['id']} points to a missing mark")
        row = dict(base, curve_id=c["id"], kind=c["kind"], radial_rank=rank.get(c["id"]),
                   mark_index=(parent or c).get("mark_index") if c["kind"] == "mark" else None,
                   is_branch=bool(parent), branch_of=c.get("branch_of"),
                   mark_type=c.get("mark_type"), confidence=c.get("confidence"), index_uncertain=c.get("index_uncertain"),
                   in_efs=c.get("in_efs"), label_index=c.get("label_index"), dye=c.get("dye"),
                   label_date=c.get("label_date") or None, age_days=c.get("age_days"),
                   n_segments=len(c["segments"]), n_points=sum(len(s) for s in c["segments"]),
                   length_mm=r4(mm(L)))
        if closed:
            counts.append((c, row))
            continue
        if z and row["n_points"] > 1:
            pts = [q for s in c["segments"] for q in resample(s)]
            rs = [dist(q, z) for q in pts]
            bins = binned_radius(c, z)
            cov, a0, a1 = arc(bins)
            row.update(radius_mean_mm=r4(mm(sum(rs) / len(rs))), radius_min_mm=r4(mm(min(rs))), radius_max_mm=r4(mm(max(rs))),
                       coverage_deg=cov, arc_start_deg=a0, arc_end_deg=a1)
            if cov >= args.min_coverage:
                row["circ_polar_mm"] = r4(mm(star_perimeter(fill_circular(bins))))
            if peri_circ and c is not peri:
                rat = [bins[i] / peri_bins[i] for i in range(NB) if bins[i] is not None and peri_bins[i]]
                if rat:
                    row["circ_peri_scaled_mm"] = r4(mm(peri_circ * sum(rat) / len(rat)))
            elif c is peri and peri_circ:
                row["circ_peri_scaled_mm"] = r4(mm(peri_circ))
        elif osegs and c["kind"] not in OUTER and row["n_points"] > 0:   # wedge with no centre: depth below the outer edge
            ds = [dist_to_polyline(q, osegs) for s in c["segments"] for q in resample(s)]
            row["depth_mean_mm"] = r4(mm(sum(ds) / len(ds)))
        curves.append(row)

    def zone_row(zd, **kw):
        ob = zd.get("obs") or {}
        r = dict(base, zone_rank=len(zones) + 1, **kw)
        r.update({f: zd.get(f) for f in DESC})
        r.update({f"obs_{f}": ob.get(f) for f in OBS})
        r.update(varies=zd.get("varies"), legacy=zd.get("legacy"),
                 described=any(zd.get(f) for f in ("matrix", "vasc_density", "vasc_orient", "remodelling", "tissue")))
        return r
    zb = zone_boundaries(order)
    for i, c in enumerate(zb):
        if c["kind"] == "medullary":
            continue
        inner = zb[i - 1] if i > 0 else None
        zones.append(zone_row(c.get("zone") or {}, inner_curve_id=inner["id"] if inner else None,
                              inner_kind=inner["kind"] if inner else None,
                              inner_mark_index=inner.get("mark_index") if inner else None,
                              outer_curve_id=c["id"], outer_kind=c["kind"], outer_mark_index=c.get("mark_index")))
    if not zones and d.get("field"):
        zones.append(zone_row(d["field"], inner_curve_id=None, inner_kind="field", inner_mark_index=None,
                              outer_curve_id=None, outer_kind="field", outer_mark_index=None))

    # transects: points ordered from the outer end. mark_index is the number shared with the traced lines and the other
    # transects; n_from_inner counts the mark crossings of this transect alone
    tr_rows = []
    places = defaultdict(lambda: ([], []))               # mark number -> (traced curves, [(transect id, crossing, transect)])
    for c in d["curves"]:
        if c["kind"] == "mark" and not c.get("branch_of") and segs_ok(c) and c.get("mark_index") is not None:
            places[c["mark_index"]][0].append(c)
    for ti, c in enumerate([c for c in d["curves"] if c["kind"] == "transect" and c["segments"] and len(c["segments"][0]) == 2]):
        a, b = c["segments"][0]
        xs = sorted(c.get("crossings") or [], key=lambda x: x.get("t", 0))
        n_m = sum(x.get("kind") == "mark" for x in xs)
        seen_m = 0
        ends = c.get("ends") or {}
        pts = [("outer_end", a, None)] + [(x.get("kind"), x["p"], x) for x in xs] + [("inner_end", b, None)]
        rows = []
        for j, (kind, p, x) in enumerate(pts):
            idx = nth = None
            if kind == "mark":
                nth, seen_m = n_m - seen_m, seen_m + 1
                idx = x.get("mark_index") if x.get("index_auto") is False else number.get((c["id"], n_m - nth))
                if idx is not None:
                    places[idx][1].append((c["id"], x, c))
            rows.append(dict(base, transect_id=c["id"], transect_n=ti + 1, order_from_outer=j, kind=kind,
                             end_type=ends.get("outer") if kind == "outer_end" else ends.get("inner") if kind == "inner_end" else None,
                             mark_index=idx, n_from_inner=nth, dist_from_outer_mm=r4(mm(dist(p, a))),
                             radius_mm=r4(mm(dist(p, z))) if z else None,
                             angle_deg=round(angle(p, z), 1) if z else None, x_px=round(p[0], 1), y_px=round(p[1], 1)))
        for j in range(len(rows) - 1):
            rows[j]["width_to_next_inward_mm"] = r4(rows[j + 1]["dist_from_outer_mm"] - rows[j]["dist_from_outer_mm"]) if k else None
        if not n_m:
            issues.append(f"transect {ti + 1} has no mark crossings")
        on = [r["mark_index"] for r in rows if r["kind"] == "mark" and r["mark_index"] is not None]
        if any(a <= b for a, b in zip(on, on[1:])):
            issues.append(f"mark numbers out of order on transect {ti + 1}: {', '.join(map(str, on))} from the outer end")
        tr_rows += rows

    # marks: one row per mark, from every place it was seen
    outer_s = pieces(d, "periosteum") or pieces(d, "broken_edge")
    mark_rows = []
    for n in sorted(places):
        tc, xc = places[n]
        size = mark_size(d, R, tc, [x["p"] for _, x, _ in xc])
        deep = [nearest_on(q, outer_s)[0] for c in tc for q in sample(c, 40)] if outer_s else []
        deep_x = [dist(x["p"], c["segments"][0][0]) if (c.get("ends") or {}).get("outer") == "periosteum" else nearest_on(x["p"], outer_s)[0]
                  for _, x, c in xc if outer_s or (c.get("ends") or {}).get("outer") == "periosteum"]
        types = [c.get("mark_type") for c in tc if c.get("mark_type")]
        mark_rows.append(dict(base, mark_index=n, n_traced=len(tc), n_crossings=len(xc), curve_ids=" ".join(c["id"] for c in tc) or None,
                              transect_ids=" ".join(i for i, _, _ in xc) or None, mark_type=max(set(types), key=types.count) if types else None,
                              confidence=max((c.get("confidence") or 0 for c in tc), default=None) or None,
                              in_efs=any(c.get("in_efs") for c in tc) if tc else None,
                              number_typed=any(c.get("index_auto") is False for c in tc) or any(x.get("index_auto") is False for _, x, _ in xc),
                              number_uncertain=any(c.get("index_uncertain") for c in tc),
                              n_branches=sum(c.get("branch_of") in {t["id"] for t in tc} for c in d["curves"] if c["kind"] == "mark"),
                              cortex_share=r4(size["share"]), cortex_share_sd=r4(size["share_sd"]) if size["share_n"] > 1 else None,
                              n_places=size["share_n"], traced_deg=size["seen"], circ_mm=r4(mm(size["circ"])) if size["circ"] is not None else None,
                              area_mm2=r4(size["area"] * (mm(1) or math.nan) ** 2) if size["area"] is not None and k else None,
                              circ_method=size["method"] if k else None, depth_mean_mm=r4(mm(st_mean(deep + deep_x))) if deep + deep_x else None))

    lac = d.get("lacunae") or []
    inside = set()
    lac_rows = []
    for c, row in counts:
        poly = c["segments"][0]
        if len(poly) < 3:
            continue
        idx = [j for j, q in enumerate(lac) if in_poly(q, poly)]
        inside.update(idx)
        a = poly_area(poly) / k / k if k else None
        lac_rows.append(dict(base, area_id=c["id"], n_lacunae=len(idx), area_mm2=r4(a),
                             density_per_mm2=r4(len(idx) / a) if a else None))
    if len(lac) - len(inside):
        issues.append(f"{len(lac) - len(inside)} lacunae outside any counting area")

    # features: recompute area, centroid and shape from the pixel runs
    feat_rows, fz_rows = [], []
    fs = d.get("features") or {}
    prof = [(c["id"], binned_radius(c, z)) for c in zb] if z else []

    def zone_of(x, y):
        if not z:
            return None
        b, r = int(angle((x, y), z) // BIN) % NB, dist((x, y), z)
        best = min(((pr[b], cid) for cid, pr in prof if pr[b] is not None and pr[b] >= r), default=None)
        return best[1] if best else None
    for o in fs.get("objects", []):
        runs = o.get("runs") or []
        n = sx = sy = sxx = syy = sxy = 0
        for i in range(0, len(runs), 3):
            y, x0, x1 = runs[i], runs[i + 1], runs[i + 2]
            m = x1 - x0 + 1
            sxs = (x0 + x1) * m / 2
            n += m; sx += sxs; sy += y * m; sxy += y * sxs; syy += y * y * m
            sxx += (x1 * (x1 + 1) * (2 * x1 + 1) - (x0 - 1) * x0 * (2 * x0 - 1)) / 6
        if not n:
            issues.append(f"feature {o.get('id')} has no pixels")
            continue
        cx, cy = sx / n, sy / n
        vxx, vyy, vxy = sxx / n - cx * cx + 1 / 12, syy / n - cy * cy + 1 / 12, sxy / n - cx * cy
        tr, det = vxx + vyy, vxx * vyy - vxy * vxy
        disc = math.sqrt(max(tr * tr / 4 - det, 0))
        l1, l2 = tr / 2 + disc, max(tr / 2 - disc, 1e-6)
        th = 0.5 * math.atan2(2 * vxy, vxx - vyy)
        zid = zone_of(cx, cy)
        feat_rows.append(dict(base, feature_id=o.get("id"), label=o.get("label"), source=o.get("source"),
                              mask_value=o.get("mask_value"), cx_px=round(cx, 1), cy_px=round(cy, 1), area_px=n,
                              area_mm2=r4(n / k / k) if k else None,
                              equiv_diameter_um=r4(2 * math.sqrt(n / math.pi) / k * 1000) if k else None,
                              elongation=r4(1 - math.sqrt(l2 / l1)), orientation_deg=round(math.degrees(th), 1),
                              radial_cos=r4(abs(math.cos(th - math.atan2(cy - z[1], cx - z[0])))) if z else None,
                              zone_outer_curve_id=zid, zone_outer_kind=by_id[zid]["kind"] if zid else None,
                              zone_outer_mark_index=by_id[zid].get("mark_index") if zid else None))
    dfe = (d.get("derived") or {}).get("features") or {}
    u2 = (dfe.get("unit2") or "")[:-1]
    f2 = TO_MM[u2] ** 2 if u2 in TO_MM else None
    for zr in dfe.get("by_zone", []):
        for lab, e in (zr.get("classes") or {}).items():
            fz_rows.append(dict(base, zone_outer_curve_id=zr.get("zone_outer_id"), zone_outer=zr.get("zone_outer"),
                                region=dfe.get("region"), label=lab, n=e.get("n"),
                                area_mm2=r4(e["area"] * f2) if f2 and e.get("area") is not None else None,
                                zone_region_area_mm2=r4(zr["region_area"] * f2) if f2 and zr.get("region_area") is not None else None,
                                area_fraction=e.get("area_fraction"),
                                density_per_mm2=r4(e["n"] / (zr["region_area"] * f2)) if f2 and zr.get("region_area") else None))

    # cross-check against the tool's own derived block (lengths only; same unit as the export)
    dv = d.get("derived")
    if dv and k and dv.get("px_per_unit"):
        f = TO_MM[dv.get("unit", "mm")] if dv.get("unit") in TO_MM else None
        mine = {r["curve_id"]: r["length_mm"] for r in curves + [r for _, r in counts]}
        for dc in dv.get("curves", []):
            v = dc.get("length", dc.get("perimeter"))
            if f and v is not None and mine.get(dc["id"]) is not None and abs(v * f - mine[dc["id"]]) > 1e-3 * max(1, abs(v * f)):
                issues.append(f"length of {dc['id']} differs from the tool's ({v * f:.4f} vs {mine[dc['id']]:.4f} mm)")

    sec = d.get("section") or {}
    marks = [r for r in curves if r["kind"] == "mark" and not r["is_branch"]]
    idxs = [r["mark_index"] for r in marks if r["mark_index"] is not None]
    if len(idxs) != len(set(idxs)):
        issues.append("duplicate mark indices")
    su = d.get("setup") or {}
    comp = su.get("companion") or {}
    cnt = d.get("counts") or {}
    tr_marks = max([sum(1 for r in tr_rows if r["transect_id"] == tid and r["kind"] == "mark")
                    for tid in {r["transect_id"] for r in tr_rows}] or [0])
    # count_lo: marks that are certainly there. Guesses (confidence 1) count towards count_hi only
    vis = cnt.get("visible_marks")
    marks_main = [c for c in d["curves"] if c["kind"] == "mark" and not c.get("branch_of") and segs_ok(c)]
    sure = sum((c.get("confidence") or 3) > 1 for c in marks_main)
    lo = max(sure, tr_marks, vis or 0)
    closed_count = vis is not None and not cnt.get("visible_at_least")
    if closed_count and vis < max(sure, tr_marks):
        issues.append(f"count {vis} is below the marks traced or crossed ({max(sure, tr_marks)})")
    hi = max(vis, len(marks_main)) if closed_count and vis >= lo else None
    peri_c = [c for c in d["curves"] if c["kind"] == "periosteum" and segs_ok(c)]
    brk_c = [c for c in d["curves"] if c["kind"] == "broken_edge" and segs_ok(c)]
    pcov, bcov = (coverage(peri_c, z), coverage(brk_c, z)) if z else (None, None)
    steps = d.get("steps") or {}
    srow = dict(base, citation=task.get("citation"), view=su.get("view") or task.get("view"), light=su.get("light") or task.get("light"),
                task_view=task.get("view"), task_light=task.get("light"),
                companion_file=comp.get("file"), companion_light=comp.get("light"), companion_alignment=comp.get("transform_method"),
                centre_method=d.get("centre_method") or ("clicked" if z else None),
                centre_fit_method=(d.get("centre_fit") or {}).get("method"), centre_fit_arc_deg=(d.get("centre_fit") or {}).get("arc_deg"),
                n_marks_traced=len(marks_main), n_marks_guessed=len(marks_main) - sure, n_marks_linked=len(places), n_transects=len({r["transect_id"] for r in tr_rows}), max_marks_on_transect=tr_marks,
                count_visible=vis, count_at_least=cnt.get("visible_at_least"), count_lo=lo if (lo or vis is not None) else None, count_hi=hi,
                efs_lines_min=cnt.get("efs_lines_min"),
                has_broken_edge=bool(brk_c), has_remodel_front=any(c["kind"] == "remodel_front" and segs_ok(c) for c in d["curves"]),
                periosteum_cov_deg=pcov, broken_edge_cov_deg=bcov,
                outer_broken_share=r4(broken_share(peri_c, brk_c, z, su.get("view"))),
                **{q: v if isinstance(v, str) or q.endswith("_deg") else r4(v) for q, v in (section_size(d, R, mm) if k else {}).items()},
                rules_version=d.get("rules_version"),
                steps_skipped="; ".join(f"{k}: {v.get('reason')}" for k, v in steps.items() if (v or {}).get("status") == "skipped") or None,
                quality_tier=task.get("quality_tier"), repeat=d.get("repeat"), schema_version=d.get("schema_version"),
                migrated_from=d.get("migrated_from"), tool_version=d.get("tool_version"),
                exported_at=d.get("exported_at"), time_spent_s=d.get("time_spent_s"),
                image_file=(d.get("image") or {}).get("file"), image_sha256=(d.get("image") or {}).get("sha256"),
                sha256_matches_manifest=(d.get("image") or {}).get("sha256_matches_manifest"),
                calib_unit=(d.get("calibration") or {}).get("unit"), scale_from=(d.get("calibration") or {}).get("same_as"), px_per_mm=r4(k), has_centre=bool(z),
                zone_order_method=method, position=sec.get("position"), plane=sec.get("plane"),
                min_circumference=sec.get("min_circumference"), n_marks=len(marks),
                n_branches=sum(r["is_branch"] for r in curves), n_labels=sum(r["kind"] == "label" for r in curves),
                has_periosteum=peri is not None, periosteum_coverage_deg=peri_cov if peri_bins else None,
                n_zones=len(zones), n_zones_described=sum(r["described"] for r in zones), n_lacunae=len(lac),
                n_features=len(feat_rows), feature_region=dfe.get("region"),
                n_ignore_boxes=sum(c["kind"] == "ignore" for c in d["curves"]),
                based_on=(d.get("based_on") or {}).get("file"), mask_file=(fs.get("mask") or {}).get("file"))
    # flags and scores are open-ended dictionaries: flatten them with prefixes
    for kf, v in (d.get("flags") or {}).items():
        srow[f"flag_{kf}"] = v
    for kf, v in (d.get("scores") or {}).items():
        srow[f"score_{kf}"] = v
    pub = (getattr(args, "sizes", None) or {}).get(task.get("figure_id"))
    if pub:
        cols, issue = against_published(section_size(d, R, lambda px: px), pub, k, getattr(args, "size_tolerance", .1))
        srow.update(cols)
        if issue:
            issues.append(issue)
    srow["notes"] = (d.get("notes") or "").replace("\n", " ").strip() or None
    srow["validation_warnings"] = "; ".join(d.get("validation_warnings") or []) or None
    srow["import_issues"] = "; ".join(issues) or None
    return srow, curves, mark_rows, zones, tr_rows, lac_rows, feat_rows, fz_rows


def write(path, rows):
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else v) for k, v in r.items()})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("paths", nargs="+", help="export files or folders")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "..", "data_clean"))
    ap.add_argument("--prefix", default="digitized_")
    ap.add_argument("--min-coverage", type=float, default=180,
                    help="degrees of arc a curve needs before its polar circumference is estimated (default 180)")
    ap.add_argument("--published", help="CSV of published sizes (default: published_sizes.csv in or beside the export folders)")
    ap.add_argument("--size-tolerance", type=float, default=.1,
                    help="difference from the published size that is reported, as a share of length (default 0.1)")
    args = ap.parse_args(argv)
    args.sizes = read_sizes(args.paths, args.published)

    docs, skipped = [], []
    for p in find_exports(args.paths):
        try:
            d = json.load(open(p))
        except (OSError, json.JSONDecodeError) as e:
            skipped.append((p, f"unreadable: {e}"))
            continue
        if not isinstance(d, dict) or "curves" not in d:
            continue                                     # not an export
        d, err = migrate(d)
        if err:
            skipped.append((p, err))
            continue
        docs.append((p, d))

    latest, superseded = {}, []
    for p, d in docs:
        key = ((d.get("task") or {}).get("figure_id"), d.get("measurer"), bool(d.get("repeat")))
        if key in latest:
            old = latest[key]
            keep, drop = ((p, d), old) if (d.get("exported_at") or "") > (old[1].get("exported_at") or "") else (old, (p, d))
            latest[key] = keep
            superseded.append(drop[0])
        else:
            latest[key] = (p, d)

    S, C, M, Z, T, L, FT, FZ = [], [], [], [], [], [], [], []
    for p, d in sorted(latest.values(), key=lambda x: x[0]):
        s, c, m, z, t, l, ft, fz = process(p, d, args)
        S.append(s); C += c; M += m; Z += z; T += t; L += l; FT += ft; FZ += fz

    os.makedirs(args.out, exist_ok=True)
    for name, rows in (("sections", S), ("curves", C), ("marks", M), ("zones", Z), ("transects", T), ("lacunae", L), ("features", FT),
                       ("feature_zones", FZ)):
        write(os.path.join(args.out, f"{args.prefix}{name}.csv"), rows)

    print(f"{len(S)} exports imported -> {os.path.normpath(args.out)}/{args.prefix}*.csv "
          f"({len(C)} curves, {len(M)} marks, {len(Z)} zones, {len(T)} transect points, {len(L)} counting areas, {len(FT)} features)")
    for p in superseded:
        print(f"  superseded by a later export: {p}")
    for p, why in skipped:
        print(f"  skipped {p}: {why}")
    ratio = sorted(s["size_ratio"] for s in S if s.get("size_ratio"))
    if ratio:
        print(f"  published sizes: {len(ratio)} compared, median ratio {ratio[len(ratio) // 2]:.3f}, "
              f"{sum(bool(s.get('flag_size_mismatch')) for s in S)} off by more than {100 * args.size_tolerance:.0f}%")
    for s in S:
        if s["import_issues"]:
            print(f"  {s['export_id']}: {s['import_issues']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
