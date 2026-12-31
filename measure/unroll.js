/* Histology Measure: the cortex unrolled.
 * A second view under the picture: along the bone from left to right, surface at the top, cavity margin at the bottom, so that
 * growth marks run nearly level. Whole bones give one endless strip; crushed or partial bones one strip per traced piece of
 * surface. Whatever is clicked here is stored as ordinary image points. Coordinates: lanes() in geometry.js.
 */
(function () {
"use strict";
const HM = window.HM, G = window.HGeo, HPix = window.HPix; if (!HM) return;
const { S, $, el } = HM, box = $("unroll"), cv = $("uPix"), sv = $("uSvg"), GAP = .03, EDGE = .06;
const U = { on: false, lanes: [], at: [], total: 0, sig: "", key: null, u0: 0, u1: 1, v0: -EDGE, v1: 1 + EDGE, local: false, drag: null, cache: null };

// ---------- lanes side by side ----------
const outlineSig = (d) => JSON.stringify([d.curves.filter((c) => ["periosteum", "broken_edge", "medullary"].includes(c.kind)).map((c) => [c.kind, c.segments]), d.flags.deformation_visible, d.setup.view]);
function relane() {
  const sig = outlineSig(S.doc), fresh = U.key !== S.img.key; if (sig === U.sig && !fresh) return;
  U.lanes = G.lanes(S.doc); U.at = []; let x = 0; const sum = U.lanes.reduce((a, L) => a + L.len, 0); for (const L of U.lanes) { U.at.push(x); x += L.len + GAP * sum; } const was = U.total; U.total = Math.max(1, x - GAP * sum);
  if (fresh || !was) wide(); else { const k = U.total / was; U.u0 *= k; U.u1 *= k; } U.sig = sig; U.key = S.img.key; U.cache = null;
}
function wide() { U.u0 = 0; U.u1 = U.total; U.v0 = -EDGE; U.v1 = 1 + EDGE; }
// The outer third, where marks crowd together as growth slows: enlarged in depth, at most twice as much as along the bone.
function outer() {
  const [W, H] = size(), mid = (U.u0 + U.u1) / 2, L = (laneAt(mid) || [U.lanes[0]])[0], e = G.laneEnds(L, L.len / 2) || G.laneEnds(L, 0), t = 1 / 3 + EDGE, w = 2 * W / H * t * Math.hypot(e[1][0] - e[0][0], e[1][1] - e[0][1]);
  const k = Math.min(1, w / (U.u1 - U.u0)) * (U.u1 - U.u0) / 2; hold(mid - k, mid + k, -EDGE, t - EDGE);
}
const endless = () => U.lanes.length === 1 && U.lanes[0].closed;
function laneAt(u) { if (endless()) return [U.lanes[0], u]; for (let i = 0; i < U.lanes.length; i++) if (u >= U.at[i] && u <= U.at[i] + U.lanes[i].len) return [U.lanes[i], u - U.at[i]]; return null; }
const size = () => { const r = sv.getBoundingClientRect(); return [Math.max(1, Math.round(r.width)), Math.max(1, Math.round(r.height))]; };
const toStrip = (ev) => { const r = sv.getBoundingClientRect(); return [U.u0 + (ev.clientX - r.left) / r.width * (U.u1 - U.u0), U.v0 + (ev.clientY - r.top) / r.height * (U.v1 - U.v0)]; };
const toImage = ([u, v]) => { const a = laneAt(u); return a && G.lanePoint(a[0], a[1], v); };

// ---------- drawing ----------
let queued = false; const redraw = () => { if (queued || !U.on) return; queued = true; requestAnimationFrame(() => { queued = false; if (U.on) { pixels(); lines(); } }); };
function pixels() {
  const [W, H] = size(), g = cv.getContext("2d"); if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
  if (!S.doc || !S.img) { g.clearRect(0, 0, W, H); return; } relane();
  const comp = S.comp && S.blend > .5, key = [U.sig, U.key, comp, U.u0, U.u1, U.v0, U.v1, W, H, U.local].join("|"); if (U.cache === key) return; U.cache = key; g.clearRect(0, 0, W, H); if (!U.lanes.length) return;
  const T = comp ? S.doc.setup.companion.transform : null, n = T ? T[0] ** 2 + T[1] ** 2 : 1, at = T ? ([x, y]) => [(T[0] * (x - T[2]) + T[1] * (y - T[3])) / n, (-T[1] * (x - T[2]) + T[0] * (y - T[3])) / n] : (p) => p;
  const id = HPix.unroll(comp ? S.comp.pix : S.img.pix, W, H, (x) => { const a = laneAt(U.u0 + (x + .5) / W * (U.u1 - U.u0)); if (!a) return null; const e = G.laneEnds(a[0], a[1]); if (!e) return null; const f = (v) => at([e[0][0] + (e[1][0] - e[0][0]) * v, e[0][1] + (e[1][1] - e[0][1]) * v]); return [f(U.v0), f(U.v1)]; });
  g.putImageData(U.local ? HPix.localContrast(id, Math.max(10, Math.round(H / 12))) : id, 0, 0);
}
function lines() {
  sv.innerHTML = ""; if (!S.doc || !U.lanes.length) return; const [W, H] = size(), kx = W / (U.u1 - U.u0), ky = H / (U.v1 - U.v0), Y = (v) => (v - U.v0) * ky, turn = endless() ? U.lanes[0].len : 0;
  const put = (q) => { const p = G.onLanes(U.lanes, q); return p && [U.at[p.lane] + p.u, p.v]; };
  const each = (pts, f) => { let run = [], last = null; const flush = () => { if (run.length) for (const s of turn ? [-1, 0, 1, 2] : [0]) f(run.map(([u, v]) => [(u + s * turn - U.u0) * kx, Y(v)])); run = []; };      // one lane at a time; an endless strip repeats
    for (const q of pts) { let p = put(q); if (p && last && turn) { while (p[0] - last[0] > turn / 2) p = [p[0] - turn, p[1]]; while (p[0] - last[0] < -turn / 2) p = [p[0] + turn, p[1]]; } if (!p || (last && !turn && laneAt(p[0]) && laneAt(last[0]) && laneAt(p[0])[0] !== laneAt(last[0])[0])) { flush(); last = null; if (!p) continue; } run.push(p); last = p; } flush(); };
  const seen = (P) => P.some((p) => p[0] > -W && p[0] < 2 * W);
  for (const c of S.doc.curves) { const K = HM.KINDS[c.kind], sel = S.current === c.id || (S.active && S.active.curveId === c.id) || S.activeT === c.id || S.hover === c.id;
    if (c.kind === "transect") { each(c.segments[0], (P) => { if (P.length > 1 && seen(P)) el("polyline", { points: P.map((p) => p.join(",")).join(" "), fill: "none", stroke: K.color, "stroke-width": sel ? 2.4 : 1.4 }, sv); });
      for (const x of c.crossings || []) each([x.p], ([p]) => { if (!seen([p])) return; const col = x.kind === "mark" ? "var(--c-mark)" : HM.KINDS[x.kind].color; el("line", { x1: p[0] - 8, x2: p[0] + 8, y1: p[1], y2: p[1], stroke: col, "stroke-width": 3 }, sv); if (x.kind === "mark") text(p[0] + 10, p[1] + 4, x._idx ?? "?", col); }); continue; }
    if (K.closed) continue;
    c.segments.forEach((sg, i) => { if (!sg.length) return; each(G.resample(sg, U.total / 700), (P) => { if (!seen(P)) return; if (P.length > 1) el("polyline", { points: P.map((p) => p[0].toFixed(1) + "," + p[1].toFixed(1)).join(" "), fill: "none", stroke: K.color, "stroke-width": sel ? 2.6 : 1.6, opacity: .9, "stroke-dasharray": c.kind === "broken_edge" ? "6 4" : "" }, sv);
        if (!i && (c.kind === "mark" || c.kind === "label")) text(P[0][0] + 4, P[0][1] - 5, HM.shortName(c), K.color); });
      if (S.active && S.active.curveId === c.id && S.active.seg === i) each([sg[sg.length - 1]], ([p]) => el("circle", { cx: p[0], cy: p[1], r: 5, fill: "var(--sel)", stroke: "#000" }, sv)); }); }
}
const text = (x, y, s, col) => { const t = el("text", { x, y, fill: col, "font-size": 12, "font-weight": 700, stroke: "#000", "stroke-width": 3, "paint-order": "stroke" }, sv); t.textContent = s; };
// The same place marked in the picture above.
function ghost(p) { const g = $("layerGhost"); g.innerHTML = ""; if (p) el("circle", { cx: p[0], cy: p[1], r: 6 * HM.upp(), fill: "none", stroke: "var(--sel)", "stroke-width": 1.6 * HM.upp() }, g); }

// ---------- pointer ----------
sv.addEventListener("contextmenu", (e) => e.preventDefault());
sv.addEventListener("pointerdown", (ev) => { if (!S.doc || !U.lanes.length) return; HM.touch(); const s = toStrip(ev);
  if (ev.button || S.space || !["trace", "transect", "cross"].includes(S.tool)) { U.drag = { x: ev.clientX, y: ev.clientY, u0: U.u0, u1: U.u1, v0: U.v0, v1: U.v1 }; sv.setPointerCapture(ev.pointerId); return; }
  const p = toImage(s); if (!p) return;
  if (S.tool === "trace" && S.active) HM.addVertex(p, "unrolled");
  else if (S.tool === "transect") { const a = laneAt(s[0]); if (a) HM.transectAcross(a[0], a[1]); }
  else if (S.tool === "cross" && S.activeT) HM.addCrossing(p, "unrolled"); });
sv.addEventListener("pointermove", (ev) => { if (!S.doc || !U.lanes.length) return; const d = U.drag;
  if (d) { const [W, H] = size(), du = (d.x - ev.clientX) / W * (d.u1 - d.u0), dv = (d.y - ev.clientY) / H * (d.v1 - d.v0); hold(d.u0 + du, d.u1 + du, d.v0 + dv, d.v1 + dv); redraw(); return; } ghost(toImage(toStrip(ev))); });
sv.addEventListener("pointerup", () => { U.drag = null; }); sv.addEventListener("pointercancel", () => { U.drag = null; }); sv.addEventListener("pointerleave", () => ghost(null));
sv.addEventListener("wheel", (ev) => { if (!S.doc || !U.lanes.length) return; ev.preventDefault(); const f = Math.exp(ev.deltaY * (ev.ctrlKey ? .01 : .0015)), [u, v] = toStrip(ev);
  hold(u - (u - U.u0) * f, u + (U.u1 - u) * f, v - (v - U.v0) * f, v + (U.v1 - v) * f); redraw(); }, { passive: false });
function hold(u0, u1, v0, v1) {                                    // stay on the strip; never wider than all of it, never deeper than the cortex
  let w = Math.min(u1 - u0, U.total), t = Math.min(v1 - v0, 1 + 2 * EDGE); if (w < U.total / 200 || t < .02) return; if (!endless()) u0 = Math.min(Math.max(u0, 0), U.total - w); else u0 = ((u0 % U.total) + U.total) % U.total; v0 = Math.min(Math.max(v0, -EDGE), 1 + EDGE - t);
  Object.assign(U, { u0, u1: u0 + w, v0, v1: v0 + t }); }

function toggle(on = !U.on) { const whole = S.img && S.view.w >= S.img.w && S.view.h >= S.img.h; U.on = on; box.hidden = !on; $("padUnroll").classList.toggle("active", on); if (on && S.doc) HM.used("unrolled"); U.cache = null; ghost(null); if (whole) HM.fit(); else HM.onResize(); redraw(); }
$("padUnroll").addEventListener("click", () => S.doc && toggle()); $("uFit").addEventListener("click", () => { wide(); redraw(); });
$("uOuter").addEventListener("click", () => { if (S.doc && U.lanes.length) { outer(); redraw(); } });
$("uLocal").addEventListener("change", (e) => { U.local = e.target.checked; redraw(); });
document.addEventListener("keydown", (ev) => { if (/^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement.tagName) || ev.metaKey || ev.ctrlKey || ev.altKey || !S.doc) return; if (ev.key.toLowerCase() === "r") toggle(); });
HM.hooks.render.push(redraw); HM.hooks.open.push(() => { U.sig = ""; if (U.on) { HM.used("unrolled"); redraw(); } });
HM.unroll = { U, outer, toggle, redraw, toImage, laneAt, relane };
})();
