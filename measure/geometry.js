/* Histology Measure: geometry.
 * Pure functions with no page and no state: everything they need is passed in. The same code runs in the tool and in Node
 * (measure/tools/test_geometry.mjs compares it with the importer, which applies the same rules). Lengths are image pixels.
 * Loaded before app.js.
 */
(function (root) {
"use strict";
const OUTER = new Set(["periosteum", "broken_edge"]);
const BOUNDARY = new Set([...OUTER, "medullary", "remodel_front", "mark", "label", "efs_inner"]);
const NB = 72, BIN = 5;                                // directions: 72 bins of 5 degrees
const RAD = Math.PI / 180;

// ---------- lines and points ----------
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
const sum = (v) => v.reduce((a, b) => a + b, 0), mean = (v) => sum(v) / v.length;
const clamp = (v, lo = 0, hi = 1) => Math.min(Math.max(v, lo), hi);
const angle = (q, z) => ((Math.atan2(q[1] - z[1], q[0] - z[0]) / RAD) + 360) % 360;
const hasPts = (c) => c.segments.some((s) => s.length);
function resample(sg, step) { const out = [];
  for (let i = 0; i < sg.length - 1; i++) { const a = sg[i], b = sg[i + 1], L = dist(a, b), n = Math.max(1, Math.ceil(L / step));
    for (let j = 0; j < n; j++) out.push([a[0] + (b[0] - a[0]) * j / n, a[1] + (b[1] - a[1]) * j / n]); }
  if (sg.length) out.push(sg[sg.length - 1]); return out; }
function sample(c, max = 60) { const p = c.segments.flatMap((s) => resample(s, 2)); if (p.length <= max) return p;
  const k = p.length / max; return [...Array(max)].map((_, i) => p[Math.floor(i * k)]); }
const lengthOf = (segs) => { let L = 0; for (const s of segs) for (let i = 1; i < s.length; i++) L += dist(s[i - 1], s[i]); return L; };
// Nearest point to p on a set of polylines (a lone point counts as one): [distance, x, y].
function nearestOn(p, segs) { let best = Infinity, x = 0, y = 0;
  for (const s of segs) for (let i = 0; i < Math.max(Math.min(1, s.length), s.length - 1); i++) { const a = s[i], b = s[i + 1] || a;
    const dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx * dx + dy * dy;
    const t = L2 ? Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2)) : 0;
    const qx = a[0] + t * dx, qy = a[1] + t * dy, d2 = (p[0] - qx) ** 2 + (p[1] - qy) ** 2;
    if (d2 < best) { best = d2; x = qx; y = qy; } }
  return [Math.sqrt(best), x, y]; }
const distToPolyline = (p, segs) => nearestOn(p, segs.filter((s) => s.length > 1))[0];
function project(p, a, b) { const dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx * dx + dy * dy;
  const t = L2 ? Math.max(0, Math.min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2)) : 0; return { t, p: [a[0] + t * dx, a[1] + t * dy] }; }
function polyArea(pts) { let a = 0; for (let i = 0; i < pts.length; i++) { const p = pts[i], q = pts[(i + 1) % pts.length]; a += p[0] * q[1] - q[0] * p[1]; } return Math.abs(a) / 2; }
function inPoly(p, pts) { let inside = false;
  for (let i = 0, j = pts.length - 1; i < pts.length; j = i++) { const a = pts[i], b = pts[j];
    if ((a[1] > p[1]) !== (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]) inside = !inside; }
  return inside; }
// Where the line a-b crosses the polylines, as shares of a-b.
function segmentCuts(a, b, segs) { const out = [], dx = b[0] - a[0], dy = b[1] - a[1];
  for (const s of segs) for (let i = 1; i < s.length; i++) { const p = s[i - 1], q = s[i], ex = q[0] - p[0], ey = q[1] - p[1], wx = p[0] - a[0], wy = p[1] - a[1], den = dx * ey - dy * ex;
    if (Math.abs(den) <= 1e-12) continue; const u = (wx * dy - wy * dx) / den; if (u >= 0 && u <= 1) out.push((wx * ey - wy * ex) / den); }
  return out; }

// A periosteum traced all the way round ends a click short of where it started. Treat it as closed when the gap is
// small (at most 12% of its length) and no broken edge was traced across the gap.
function closeLoop(sg, kind, d) {
  if (kind !== "periosteum" || sg.length < 4) return sg;
  const a = sg[0], b = sg[sg.length - 1], gap = dist(a, b), L = lengthOf([sg]);
  if (!gap || gap > 0.12 * L) return sg;
  const mid = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
  if (d.curves.some((c) => c.kind === "broken_edge" && distToPolyline(mid, c.segments) < gap)) return sg;
  return [...sg, a];
}
const segsOf = (c, d) => c.segments.map((sg) => closeLoop(sg, c.kind, d));
const pieces = (d, ...kinds) => d.curves.filter((c) => kinds.includes(c.kind)).flatMap((c) => segsOf(c, d)).filter((s) => s.length > 1);

// ---------- directions round a centre ----------
function coverageOf(pts, z) { const bins = new Array(NB).fill(false); for (const q of pts) bins[Math.floor(angle(q, z) / BIN) % NB] = true; return bins; }
// Angular coverage (5-degree bins) and the arc occupied, as [start, end] degrees clockwise in image coordinates.
function angular(c, z, d) {
  const pts = segsOf(c, d).flatMap((s) => resample(s, 2)); if (!z || pts.length < 2) return null;
  const bins = coverageOf(pts, z), n = bins.filter(Boolean).length; if (n === NB) return { coverage_deg: 360, arc_deg: [0, 360] };
  let gapStart = 0, gapLen = 0;                       // the largest empty run marks where the arc is not
  for (let i = 0; i < NB; i++) if (!bins[i]) { let L = 0; while (L < NB && !bins[(i + L) % NB]) L++; if (L > gapLen) { gapLen = L; gapStart = i; } }
  return { coverage_deg: n * BIN, arc_deg: [((gapStart + gapLen) % NB) * BIN, (gapStart * BIN) % 360 || 360] };
}
// Points along the lines, at least one per degree on a ring however small it is.
const fine = (segs) => { const step = Math.min(2, Math.max(lengthOf(segs) / 360, 1e-6)); return segs.flatMap((s) => resample(s, step)); };
function binPoints(pts, z) { const S = new Array(NB).fill(0), n = new Array(NB).fill(0);
  for (const q of pts) { const i = Math.floor(angle(q, z) / BIN) % NB; S[i] += dist(q, z); n[i]++; }
  return S.map((s, i) => (n[i] ? s / n[i] : null)); }
// Missing directions filled in evenly between their neighbours.
function fillCircular(bins) { const have = bins.map((b, i) => (b != null ? i : -1)).filter((i) => i >= 0); if (!have.length) return null;
  return bins.map((b, i) => { if (b != null) return b; let lo = have[have.length - 1] - NB, hi = have[0] + NB;
    for (const k of have) { if (k < i) lo = k; if (k > i) { hi = k; break; } }
    const t = (i - lo) / (hi - lo); return bins[(lo + NB) % NB] * (1 - t) + bins[hi % NB] * t; }); }
const polar = (r, z = [0, 0]) => r.map((v, i) => [z[0] + v * Math.cos((i + .5) * BIN * RAD), z[1] + v * Math.sin((i + .5) * BIN * RAD)]);
const starPerimeter = (r) => { const p = polar(r); return sum(p.map((q, i) => dist(q, p[(i + 1) % NB]))); };
// The points as a ring (sorted by direction from their mean) and its centroid.
function loop(pts) { const m = [mean(pts.map((p) => p[0])), mean(pts.map((p) => p[1]))], ring = pts.map((q) => [angle(q, m), q]).sort((a, b) => a[0] - b[0]).map((x) => x[1]); let A = 0, x = 0, y = 0;
  ring.forEach((p, i) => { const q = ring[(i + 1) % ring.length], c = p[0] * q[1] - q[0] * p[1]; A += c; x += (p[0] + q[0]) * c; y += (p[1] + q[1]) * c; });
  return { ring, z: Math.abs(A) > 1e-9 ? [x / 3 / A, y / 3 / A] : m }; }

// ---------- order of the curves ----------
// Curves sorted from the inside out. `inner` is the medullary margin or the centre, `outer` the outer edge (either may
// be empty). Two curves are compared only where they run side by side: a mean over each whole arc compares different
// parts of the bone, which misorders partial arcs on bones that are not round.
function radialSort(curves, inner, outer) {
  const out = (q) => (inner.length ? nearestOn(q, inner)[0] : -nearestOn(q, outer)[0]);         // how far out q lies
  const cs = curves.map((c) => { const p = sample(c, 40), h = p.map(out);
    const share = inner.length && outer.length ? p.map((q, i) => h[i] / (h[i] + nearestOn(q, outer)[0] || 1)) : h;   // 0 inner margin, 1 outer edge
    return { c, p, h, share: mean(share), within: new Set() }; });
  // How far a lies outside b (negative = inside), from the points of a whose nearest point on b is within 45 degrees of
  // straight in or out. Close stretches count most, but not where the gap is so small that it is only tracing error
  // (growth lines merge, so two marks are often traced along the same line for part of the way).
  const blur = 0.05 * Math.max(0, ...cs.flatMap((c) => c.h.map(Math.abs)));
  const lean = (a, b) => a.p.reduce((acc, q, i) => { const [d, x, y] = nearestOn(q, b.c.segments), rise = a.h[i] - out([x, y]);
    return Math.abs(rise) > 0.7 * d ? acc + rise / (d + blur) ** 2 : acc; }, 0);
  const pairs = [];
  cs.forEach((a, i) => cs.slice(i + 1).forEach((b) => { const beside = lean(a, b) - lean(b, a), t = beside || a.share - b.share;
    pairs.push({ lo: t > 0 ? b : a, hi: t > 0 ? a : b, beside: beside !== 0, w: Math.abs(t) }); }));
  // Settle the clearest pairs first and skip any later pair that contradicts them. Curves that never run side by side
  // come last, by their mean share of the cortex (a best guess).
  pairs.sort((p, q) => q.beside - p.beside || q.w - p.w);
  for (const { lo, hi } of pairs) if (!lo.within.has(hi))
    for (const x of cs) if (x === hi || x.within.has(hi)) for (const y of [lo, ...lo.within]) x.within.add(y);
  return cs.sort((a, b) => a.within.size - b.within.size).map((x) => x.c);
}
// Boundaries in radial order, innermost first. The medullary margin is always innermost and the outer edge
// (periosteum, broken edge) always outermost; the rest are sorted by how far they lie from the medullary margin, else
// from the centre, else below the outer edge (wedges), otherwise by kind and index.
function orderedBoundaries(d) {
  const bs = d.curves.filter((c) => BOUNDARY.has(c.kind) && !c.branch_of && hasPts(c)), z = d.centre;
  const of = (kind) => bs.filter((c) => c.kind === kind), segs = (kind) => of(kind).flatMap((c) => segsOf(c, d)).filter((s) => s.length > 1);
  const med = segs("medullary"), peri = segs("periosteum"), outer = peri.length ? peri : segs("broken_edge");
  const method = med.length ? "medullary_distance" : z ? "centre" : outer.length ? "periosteum_distance" : "index";
  const rest = bs.filter((c) => c.kind !== "medullary" && !OUTER.has(c.kind));
  const rank = { remodel_front: 0, mark: 1, label: 1, efs_inner: 2 }, key = (c) => rank[c.kind] * 1000 + (c.mark_index || c.label_index || 0);
  const mid = method === "index" ? rest.sort((a, b) => key(a) - key(b)) : radialSort(rest, med.length ? med : z ? [[z]] : [], outer);
  return { method, list: [...of("medullary"), ...mid, ...of("periosteum"), ...of("broken_edge")] };
}
// Zones: the tissue just inside each boundary. Descriptors are stored on the zone's outer boundary (`zone`). The outer
// edge counts once: its zone is stored on the periosteum if traced, otherwise on the broken edge.
function zones(d) {
  const { method, list } = orderedBoundaries(d), outers = list.filter((c) => OUTER.has(c.kind)), rep = outers[0];
  const L = list.filter((c) => !OUTER.has(c.kind)); if (rep) L.push(rep);
  const out = [];
  L.forEach((c, i) => { if (c.kind === "medullary") return; out.push({ inner: L[i - 1] || null, outer: c }); });
  return { method, zones: out };
}

// ---------- centre ----------
function circleFit(pts) {
  const n = pts.length, mx = mean(pts.map((p) => p[0])), my = mean(pts.map((p) => p[1]));
  let suu = 0, svv = 0, suv = 0, suuu = 0, svvv = 0, suvv = 0, svuu = 0;
  for (const p of pts) { const u = p[0] - mx, v = p[1] - my; suu += u * u; svv += v * v; suv += u * v; suuu += u * u * u; svvv += v * v * v; suvv += u * v * v; svuu += v * u * u; }
  const det = suu * svv - suv * suv; if (Math.abs(det) < 1e-9) return null;
  const b1 = (suuu + suvv) / 2, b2 = (svvv + svuu) / 2, uc = (b1 * svv - b2 * suv) / det, vc = (suu * b2 - suv * b1) / det;
  const c = [mx + uc, my + vc], r = Math.sqrt(uc * uc + vc * vc + (suu + svv) / n);
  return { c, r, rms: Math.sqrt(pts.reduce((a, p) => a + (dist(p, c) - r) ** 2, 0) / n) };
}
// The middle of the outline if the outer edges (periosteum and broken edge together) go round; else a circle through the
// periosteum, if it spans 240 degrees: on shorter arcs of bones that are not round the circle's centre is far off
// (on 27 real outlines, 26-33% of the radius at 90-120 degrees, 9% at 240).
function fitCentre(d) {
  const peri = pieces(d, "periosteum").flatMap((s) => resample(s, 3)), all = pieces(d, "periosteum", "broken_edge").flatMap((s) => resample(s, 3));
  if (all.length < 8) return { err: "No outer edge" };
  const deg = (pts, z) => coverageOf(pts, z).filter(Boolean).length * BIN, L = loop(all), round = deg(all, L.z);
  if (round >= 330) return { c: L.z, fit: { method: "outline_centroid", arc_deg: round } };
  const cf = peri.length >= 8 ? circleFit(peri) : null, arc = cf ? deg(peri, cf.c) : 0;
  if (arc < 240) return { err: `Arc ${arc}° (< 240°)` };
  const rel = cf.rms / cf.r; if (rel > 0.15) return { err: `Not circular (rms ${(100 * rel).toFixed(0)}% of radius)` };
  return { c: cf.c, fit: { method: "circle_fit", arc_deg: arc, rms_px: +cf.rms.toFixed(2), rms_rel: +rel.toFixed(4) } };
}

// ---------- the cortex as coordinates ----------
const isCrushed = (d) => !!(d.flags && d.flags.deformation_visible), isWhole = (d) => ((d.setup && d.setup.view) || "whole") === "whole";
// The cortex of a whole bone in 72 directions from a point inside it: radius of the cavity margin and of the outer surface.
// Where the surface is lost, the cortex is taken to be as thick as on the two sides of the gap (graded evenly between
// them), and at least as thick as what is left. null if the outline does not go round (300 degrees) or the cavity margin
// was traced less than half way round, for parts and close-ups, and for crushed bones, whose plates have moved.
function cortexRing(d) {
  if (!isWhole(d) || isCrushed(d)) return null;
  const [peri, brk, med] = ["periosteum", "broken_edge", "medullary"].map((k) => fine(pieces(d, k))); if (peri.length < 3) return null;
  const n = (b) => b.filter((x) => x != null).length * BIN, all = [...peri, ...brk]; let z = loop(all).z;
  if (med.length > 2) { const m = loop(med); if (!inPoly(z, m.ring)) z = m.z; }
  if (n(binPoints(all, z)) < 300) return null;
  const inner = med.length ? binPoints(med, z) : new Array(NB).fill(0); if (n(inner) < 180) return null;
  const rin = fillCircular(inner), rp = binPoints(peri, z), rb = binPoints(brk, z); if (!n(rp)) return null;
  const thick = fillCircular(rp.map((r, i) => (r != null ? r - rin[i] : null)));
  return { z, rin, rout: rp.map((r, i) => (r != null ? r : Math.max(rin[i] + thick[i], rb[i] || 0))), real: rp.map((r) => r != null), cavity: med.length > 0 };
}
const mod = (i) => ((i % NB) + NB) % NB;
const atAngle = (bins, a) => { const x = a / BIN - .5, i = Math.floor(x); return bins[mod(i)] * (1 - x + i) + bins[mod(i + 1)] * (x - i); };
// How far out q lies: 0 at the cavity margin, 1 at the surface.
function ringShare(R, q) { const a = angle(q, R.z), i = atAngle(R.rin, a), o = atAngle(R.rout, a); return clamp((dist(q, R.z) - i) / (o - i || 1)); }
// The same from the nearest inner and outer edge, without a ring. If `facing`, null unless the two lie on opposite sides
// of q (within 60 degrees): otherwise one of them belongs to another plate, or no edge survives beside q.
function edgeShare(q, inner, outer, facing = true) {
  const [a, ax, ay] = nearestOn(q, inner), [b, bx, by] = nearestOn(q, outer);
  if (Math.min(a, b) < 1e-6) return a <= b ? 0 : 1;
  if (facing && ((ax - q[0]) * (bx - q[0]) + (ay - q[1]) * (by - q[1])) / (a * b) > -.5) return null;
  return a / (a + b);
}

// ---------- one set of mark numbers for traced lines and transects ----------
// Settings chosen on simulated intact, broken and crushed sections and checked on others (see README, "Mark numbers").
const NEW = .30, SKIP = .05, TIE = .30, TOL = .02, LEAN = .30;
const LEANS = [[0, 0]]; for (const a of [.06, .12, .18]) for (let k = 0; k < 12; k++) LEANS.push([a, k * Math.PI / 6]);
const SHIFTS = [0, -.05, .05, -.1, .1, -.15, .15, -.2, .2];
const byT = (xs) => [...(xs || [])].sort((a, b) => a.t - b.t);
const markCrossings = (c) => byT(c.crossings).filter((x) => x.kind === "mark");      // outer end first

// How far out every traced mark and every transect crossing lies, as a share of the cortex.
function markPlaces(d, order, R) {
  const inner = pieces(d, "medullary"), peri = pieces(d, "periosteum"), outer = peri.length ? peri : pieces(d, "broken_edge");
  const trs = d.curves.filter((c) => c.kind === "transect" && c.segments.length && c.segments[0].length === 2 && markCrossings(c).length);
  const info = trs.map((c) => { const e = c.ends || {}, [a, b] = c.segments[0]; return { c, a, b, span: dist(a, b), out: OUTER.has(e.outer), in: e.inner === "medullary", brk: e.outer === "broken_edge" }; });
  // without both edges there is no share: use the depth, on the scale of the transects that do run from edge to edge
  const full = info.filter((x) => x.out && x.in), ref = Math.max(...((full.length ? full : info).map((x) => x.span)), info.length ? 0 : 1);
  const marks = order.filter((c) => c.kind === "mark");
  const traces = marks.map((c, n) => { const pts = sample(c, 25); let v;
    if (R) v = pts.map((q) => [ringShare(R, q), angle(q, R.z) * RAD]);
    else if (inner.length && outer.length) { v = pts.map((q) => edgeShare(q, inner, outer)).filter((x) => x != null); if (!v.length) v = pts.map((q) => edgeShare(q, inner, outer, false)); v = v.map((x) => [x, null]); }
    else if (outer.length) v = pts.map((q) => [clamp(1 - nearestOn(q, outer)[0] / ref), null]);
    else if (inner.length) v = pts.map((q) => [clamp(nearestOn(q, inner)[0] / ref), null]);
    else v = [[(n + .5) / marks.length, null]];
    return { id: c.id, v, segs: c.segments }; });
  const transects = info.map((x) => { const xs = markCrossings(x.c), items = [];
    for (let n = xs.length - 1; n >= 0; n--) { const t = xs[n].t;
      if (R) items.push({ p: ringShare(R, xs[n].p), th: angle(xs[n].p, R.z) * RAD, tie: null, n, t });
      else items.push({ p: x.out === x.in ? 1 - t : x.out ? clamp(1 - t * x.span / ref) : clamp((1 - t) * x.span / ref), th: null, tie: null, n, t }); }
    // a crossing on a traced line speaks for that mark: closest first, one crossing per line
    const cand = []; traces.forEach((tr, j) => segmentCuts(x.a, x.b, tr.segs).forEach((t) => items.forEach((it, k) => { const e = Math.abs(it.t - t); if (e < TOL) cand.push([e, k, j]); })));
    cand.sort((p, q) => p[0] - q[0] || p[1] - q[1] || p[2] - q[2]); const used = new Set();
    for (const [, k, j] of cand) if (items[k].tie == null && !used.has(j)) { items[k].tie = traces[j].id; used.add(j); }
    return { id: x.c.id, items, brk: x.brk }; });
  return { traces, transects };
}
// One list of marks, inside out, from the traced lines and the crossings on every transect. Each transect is laid against
// the marks found so far so that the order is kept and the shares of the cortex differ least. A crossing that fits none
// (NEW) starts a new mark; a mark the transect lacks costs a little (SKIP); a crossing on a traced line favours that mark
// (TIE) without forcing it, because two crossings can lie near one line. Marks lean to one side of the bone, mostly the
// same one, so on whole bones a common lean is fitted; elsewhere each transect may shift a little. Transects that end on a
// broken edge may also stretch.
// -> [{traces: [ids], cross: [[transect id, n]], share}], n counting mark crossings from the outer end.
function linkMarks(d, order, R) {
  const { traces, transects } = markPlaces(d, order, R), ids = [...transects].sort((a, b) => a.brk - b.brk || b.items.length - a.items.length);
  const pos = (g) => sum(g.m.map((x) => x.p)) / g.m.length;
  const lay = (P, items, G) => { const n = P.length, m = G.length, gp = G.map(pos), cost = [Array.from({ length: m + 1 }, (_, j) => j * SKIP)], back = [[]];
    for (let i = 1; i <= n; i++) { const row = [cost[i - 1][0] + NEW], bk = [2], tie = items[i - 1].tie;
      for (let j = 1; j <= m; j++) { const same = cost[i - 1][j - 1] + (tie != null && tie === G[j - 1].t ? -TIE : Math.abs(P[i - 1] - gp[j - 1])), skip = row[j - 1] + SKIP, nw = cost[i - 1][j] + NEW;
        const b = same <= skip && same <= nw ? 0 : skip <= nw ? 1 : 2; bk.push(b); row.push([same, skip, nw][b]); }
      cost.push(row); back.push(bk); }
    const out = new Array(n).fill(null); let i = n, j = m; while (i) { const b = back[i][j]; if (b === 0) out[i - 1] = j - 1; if (b !== 1) i--; if (b !== 2) j--; }
    return [cost[n][m], out]; };
  const solve = (A, phi) => { const lean = (p, th) => (th == null || !A ? p : p - 4 * p * (1 - p) * A * Math.cos(th - phi)); let total = LEAN * A;
    let G = traces.map(({ id, v }) => { const s = v.map(([p, th]) => lean(p, th)), m = mean(s); total += sum(s.map((x) => Math.abs(x - m))) / s.length; return { m: [{ trace: id, p: m }], t: id }; });
    for (const again of [false, true]) for (const tr of ids) {
      if (again) { for (const g of G) g.m = g.m.filter((x) => x.tid !== tr.id); G = G.filter((g) => g.m.length); }      // take the transect out and lay it against the others
      let best = null;
      for (const sc of tr.brk ? (R ? [1, .9, 1.1, .8, 1.2] : [1, .9, .8, .7, .6, .5]) : [1]) for (const a of R ? [0] : SHIFTS) {
        const P = tr.items.map((it) => { const p = Math.min(it.p * sc, .995); return R ? lean(p, it.th) : p + a * 4 * p * (1 - p); });
        let [c, out] = lay(P, tr.items, G); c += LEAN * Math.abs(a) + .1 * Math.abs(1 - sc); if (!best || c < best.c - 1e-12) best = { c, out, P }; }
      let at = 0; const nw = [];
      tr.items.forEach((it, i) => { const g = best.out[i], x = { tid: tr.id, n: it.n, p: best.P[i], tie: it.tie }; if (g == null) nw.push([at, x]); else { G[g].m.push(x); at = g + 1; } });
      for (let [k, x] of nw.reverse()) { while (k < G.length && pos(G[k]) < x.p && !G[k].m.some((q) => q.tid === tr.id)) k++; G.splice(k, 0, { m: [x], t: null }); } }   // a new mark goes just outside the last one that matched
    for (const g of G) { const m = pos(g), xs = g.m.filter((x) => x.tid != null); total += NEW + SKIP * (ids.length - xs.length) + sum(xs.map((x) => (x.tie != null && x.tie === g.t ? -TIE : Math.abs(x.p - m)))); }
    return [total, G]; };
  let best = null; for (const [A, phi] of R && transects.length ? LEANS : LEANS.slice(0, 1)) { const r = solve(A, phi); if (!best || r[0] < best[0] - 1e-9) best = r; }
  return best[1].map((g) => ({ traces: g.m.filter((x) => x.trace != null).map((x) => x.trace), cross: g.m.filter((x) => x.tid != null).map((x) => [x.tid, x.n]), share: pos(g) }));
}

// ---------- sizes ----------
// Length of the lines without their fine roughness: measured in steps of 1% of the total.
function evenLength(segs) { const total = lengthOf(segs); let out = 0;
  for (const s of segs) { const L = lengthOf([s]), n = Math.max(1, roundEven(L / (.01 * total || 1))), pts = [s[0]]; let at = 0, k = 1;
    for (let i = 1; i < s.length; i++) { const a = s[i - 1], b = s[i], g = dist(a, b); while (k < n && at + g >= k * L / n - 1e-9 && g) { const t = (k * L / n - at) / g; pts.push([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]); k++; } at += g; }
    pts.push(s[s.length - 1]); out += lengthOf([pts]); }
  return out; }
const roundEven = (v) => { const f = Math.floor(v), r = v - f; return r < .5 || (r === .5 && f % 2 === 0) ? f : f + 1; };      // as Python rounds
// True for an edge that runs along the bone, false for the broken side of a plate, which runs towards the cavity: its distance
// from the cavity margin changes by nearly as much as it is long.
function runsAlong(s, inner) { const L = lengthOf([s]), a = resample(s, Math.max(L / 24, 1e-6)).map((q) => nearestOn(q, inner)[0]); let v = 0; for (let i = 1; i < a.length; i++) v += Math.abs(a[i] - a[i - 1]); return v < .75 * L; }
// Outer edge of a crushed bone, for adding up: the periosteum, and those broken edges that run along the bone (a worn surface).
function standingEdge(d) { const inner = pieces(d, "medullary"); return [...pieces(d, "periosteum"), ...pieces(d, "broken_edge").filter((s) => inner.length && runsAlong(s, inner))]; }
// Circumference of a mark from the lines traced along it and the points where transects cross it. ring: the unseen
// stretches keep the share of the cortex seen on either side of them. pieces (crushed bones): the share is applied to the
// summed lengths of the inner and outer edges.
function markSize(d, R, traced, crossed) {
  const out = { circ: null, area: null, method: null, seen: null, share: null, share_sd: null, share_n: 0 };
  const spread = (v) => { const m = mean(v); Object.assign(out, { share: m, share_n: v.length, share_sd: Math.sqrt(sum(v.map((x) => (x - m) ** 2)) / v.length) }); };
  if (R) { const b = traced.length ? binPoints(fine(traced.flatMap((c) => c.segments)), R.z) : new Array(NB).fill(null);
    const seen = b.map((r, i) => (r != null ? clamp((r - R.rin[i]) / (R.rout[i] - R.rin[i] || 1)) : null)); out.seen = seen.filter((s) => s != null).length * BIN;
    for (const p of crossed) { const k = Math.floor(angle(p, R.z) / BIN) % NB; if (seen[k] == null) seen[k] = ringShare(R, p); }
    const have = seen.filter((s) => s != null); if (!have.length) return out;
    spread(have); const at = fillCircular(seen).map((s, i) => R.rin[i] + s * (R.rout[i] - R.rin[i])); out.circ = starPerimeter(at); out.area = .5 * Math.sin(BIN * Math.PI / 180) * sum(at.map((r, i) => r * at[(i + 1) % NB])); out.method = out.seen >= 330 ? "traced ring" : "filled ring"; return out; }
  const inner = pieces(d, "medullary"), peri = pieces(d, "periosteum"), outer = peri.length ? peri : pieces(d, "broken_edge"); if (!inner.length || !outer.length) return out;
  const v = traced.flatMap((c) => sample(c, 40).map((q) => edgeShare(q, inner, outer))).filter((x) => x != null), w = crossed.map((p) => edgeShare(p, inner, outer, false)); if (!v.length && !w.length) return out;
  const k = v.length ? Math.max(1, v.length / 8) : 0, f = ((v.length ? mean(v) * k : 0) + sum(w)) / (k + w.length);      // a traced line speaks for more of the ring than one crossing
  spread([...v, ...w]); out.share = f;
  if (isCrushed(d) && isWhole(d) && peri.length) { const Li = evenLength(inner), Lo = evenLength(standingEdge(d)); out.circ = Li + f * (Lo - Li); out.method = "pieces"; }
  return out;
}

// ---------- the cortex unrolled ----------
// Lanes follow the outer surface. At each step: the surface point O and the point I on the cavity margin below it. A whole
// bone gives one lane that closes on itself; crushed or partial bones give one lane per traced piece of the outer edge.
function lanes(d, R = cortexRing(d)) {
  const finish = (L) => { L.at = [0]; for (let i = 1; i < L.O.length; i++) L.at.push(L.at[i - 1] + dist(L.O[i - 1], L.O[i])); L.len = L.at[L.at.length - 1]; L.deep = mean(L.O.map((o, i) => dist(o, L.I[i]))); return L; };
  if (R) { const N = 720, on = (r, i) => { const a = i * 360 / N, v = atAngle(r, a); return [R.z[0] + v * Math.cos(a * RAD), R.z[1] + v * Math.sin(a * RAD)]; }, idx = [...Array(N + 1).keys()];
    return [finish({ O: idx.map((i) => on(R.rout, i)), I: idx.map((i) => on(R.rin, i)), closed: true, ring: R })]; }
  const inner = pieces(d, "medullary"), outer = pieces(d, "periosteum", "broken_edge"); if (!outer.length) return [];
  const total = lengthOf(outer), all = outer.flatMap((s) => resample(s, total / 200)), mid = loop([...all, ...inner.flat()]).z, out = [];
  for (const s of outer) { const L = lengthOf([s]); if (L < .04 * total) continue; const n = Math.max(12, Math.round(240 * L / total)), O = resample(s, L / n); let I;
    if (inner.length) { if (!runsAlong(s, inner)) continue; I = O.map((o) => { const [a, x, y] = nearestOn(o, inner), b = nearestOn([x, y], outer)[0]; return b > .35 * a ? [x, y] : null; }); if (I.filter(Boolean).length < .3 * O.length) I = O.map((o) => nearestOn(o, inner).slice(1));
      const have = I.map((v, i) => (v ? i : -1)).filter((i) => i >= 0); I = I.map((v, i) => { if (v) return v; const lo = have.filter((k) => k < i).pop(), hi = have.find((k) => k > i); if (lo == null) return add(O[i], sub(I[hi], O[hi])); if (hi == null) return add(O[i], sub(I[lo], O[lo])); const t = (i - lo) / (hi - lo); return add(O[i], add(scale(sub(I[lo], O[lo]), 1 - t), scale(sub(I[hi], O[hi]), t))); }); }
    else { const k = Math.max(3, Math.round(.15 * O.length)), even = O.map((_, i) => { const w = O.slice(Math.max(0, i - k), i + k + 1); return [mean(w.map((p) => p[0])), mean(w.map((p) => p[1]))]; });      // straight down from the smoothed surface, or the strip would fan out
      const side = O.map((o, i) => { const p = even[Math.max(0, i - k)], q = even[Math.min(O.length - 1, i + k)], l = dist(p, q) || 1; return [-(q[1] - p[1]) / l, (q[0] - p[0]) / l]; });
      const w = d.image && d.image.px_width, h = d.image && d.image.px_height, aim = w ? [w / 2, h / 2] : mid;      // no margin below: as deep as the picture goes
      const sign = Math.sign(sum(O.map((o, i) => side[i][0] * (aim[0] - o[0]) + side[i][1] * (aim[1] - o[1])))) || 1, room = O.map(([x, y], i) => { const [p, q] = scale(side[i], sign); return Math.min(p > 0 ? (w - x) / p : p < 0 ? x / -p : 1e9, q > 0 ? (h - y) / q : q < 0 ? y / -q : 1e9); }).sort((a, b) => a - b);
      const depth = w ? clamp(room[Math.floor(.3 * room.length)], .05 * L, 1.5 * L) : .3 * L; I = O.map((o, i) => add(o, scale(side[i], sign * depth))); }
    const sm = I.map((_, i) => { const w = I.slice(Math.max(0, i - 2), i + 3); return [mean(w.map((p) => p[0])), mean(w.map((p) => p[1]))]; }); out.push(finish({ O, I: sm, closed: false, ring: null })); }
  return out;
}
const add = (p, q) => [p[0] + q[0], p[1] + q[1]], sub = (p, q) => [p[0] - q[0], p[1] - q[1]], scale = (p, k) => [p[0] * k, p[1] * k];
// Surface and cavity points at distance u along a lane.
function laneEnds(L, u) { if (L.closed) u = ((u % L.len) + L.len) % L.len; if (u < 0 || u > L.len) return null; let lo = 0, hi = L.at.length - 1; while (hi - lo > 1) { const m = (lo + hi) >> 1; if (L.at[m] <= u) lo = m; else hi = m; }
  const t = (u - L.at[lo]) / (L.at[hi] - L.at[lo] || 1), mix = (a, b) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]; return [mix(L.O[lo], L.O[hi]), mix(L.I[lo], L.I[hi])]; }
const lanePoint = (L, u, v) => { const e = laneEnds(L, u); return e && [e[0][0] + (e[1][0] - e[0][0]) * v, e[0][1] + (e[1][1] - e[0][1]) * v]; };
// Where an image point lies on the lanes: {lane, u, v} (v: 0 surface, 1 cavity margin), or null if it is on none of them.
function onLanes(Ls, q) { let best = null;
  Ls.forEach((L, lane) => {
    if (L.ring) { const a = angle(q, L.ring.z), i = a / 360 * (L.O.length - 1), k = Math.floor(i), o = atAngle(L.ring.rout, a), n = atAngle(L.ring.rin, a); best = { lane, u: L.at[k] + (L.at[Math.min(k + 1, L.at.length - 1)] - L.at[k]) * (i - k), v: (o - dist(q, L.ring.z)) / (o - n || 1), e: 0 }; return; }
    L.O.forEach((o, i) => { const p = L.I[i], dx = p[0] - o[0], dy = p[1] - o[1], v = ((q[0] - o[0]) * dx + (q[1] - o[1]) * dy) / (dx * dx + dy * dy || 1); if (v < -.3 || v > 1.3) return; const e = dist(q, [o[0] + v * dx, o[1] + v * dy]); if (!best || e < best.e) best = { lane, u: L.at[i], v, e, i }; }); });
  if (!best) return null; const L = Ls[best.lane];
  if (!L.ring) { const gap = L.len / (L.O.length - 1); if (best.e > 1.5 * gap) return null;
    for (let k = 0; k < 5; k++) { const [o, p] = laneEnds(L, best.u), dx = p[0] - o[0], dy = p[1] - o[1]; best.v = ((q[0] - o[0]) * dx + (q[1] - o[1]) * dy) / (dx * dx + dy * dy || 1);      // slide along the lane until q lies on its own cross-line
      const lo = Math.max(0, best.u - gap / 2), hi = Math.min(L.len, best.u + gap / 2), f = lanePoint(L, lo, best.v), g = lanePoint(L, hi, best.v), c = lanePoint(L, best.u, best.v), l2 = dist(f, g) ** 2 || 1; best.u = clamp(best.u + (hi - lo) * ((q[0] - c[0]) * (g[0] - f[0]) + (q[1] - c[1]) * (g[1] - f[1])) / l2, 0, L.len); } }
  return { lane: best.lane, u: best.u, v: best.v }; }

root.HGeo = { OUTER, BOUNDARY, NB, BIN, dist, sum, mean, clamp, angle, hasPts, resample, sample, lengthOf, nearestOn, distToPolyline, project, polyArea, inPoly, segmentCuts,
  closeLoop, segsOf, pieces, coverageOf, angular, fine, binPoints, fillCircular, polar, starPerimeter, loop, radialSort, orderedBoundaries, zones, circleFit, fitCentre,
  isCrushed, isWhole, cortexRing, atAngle, ringShare, edgeShare, byT, markCrossings, linkMarks, evenLength, standingEdge, markSize, lanes, laneEnds, lanePoint, onLanes };
})(typeof window !== "undefined" ? window : globalThis);
