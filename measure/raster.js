/* Histology Measure: pixels.
 * Opens images (PNG, JPEG, WebP and TIFF), draws any part of them quickly however large they are, evens out contrast, samples
 * the unrolled cortex, and finds lines and outlines for the assist mode. Knows nothing about the page or the measurements.
 * Loaded after geometry.js and before app.js.
 */
(function (root) {
"use strict";
const { dist, angle, clamp, polyArea, ringShare } = root.HGeo;

// ---------- TIFF (8 or 16 bits; grey, RGB or palette; uncompressed, LZW, Deflate or PackBits; strips or tiles) ----------
function lzw(src, size) {                                          // TIFF flavour: codes from the high bit, width grows one code early
  const out = new Uint8Array(size), prefix = new Int32Array(4097), suffix = new Uint8Array(4097), len = new Int32Array(4097);
  for (let i = 0; i < 256; i++) { suffix[i] = i; len[i] = 1; prefix[i] = -1; }
  let pos = 0, bits = 0, nbits = 0, width = 9, next = 258, prev = -1, o = 0;
  while (o < size) {
    while (nbits < width) { if (pos >= src.length) return out; bits = ((bits << 8) | src[pos++]) & 0xffffff; nbits += 8; }
    const code = (bits >>> (nbits - width)) & ((1 << width) - 1); nbits -= width;
    if (code === 257) break;
    if (code === 256) { width = 9; next = 258; prev = -1; continue; }
    const from = code < next ? code : prev; if (from < 0) throw new Error("bad LZW data");
    const n = len[from]; let k = from; for (let i = o + n - 1; i >= o; i--) { if (i < size) out[i] = suffix[k]; k = prefix[k]; }
    const first = out[o]; o += n; if (code >= next && o < size) out[o++] = first; else if (code >= next) o++;
    if (prev >= 0 && next < 4096) { prefix[next] = prev; suffix[next] = first; len[next] = len[prev] + 1; next++; }
    prev = code; if (next >= (1 << width) - 1 && width < 12) width++;
  }
  return out;
}
function packBits(src, size) { const out = new Uint8Array(size); let i = 0, o = 0;
  while (i < src.length && o < size) { const n = (src[i++] << 24) >> 24; if (n >= 0) { for (let k = 0; k <= n && o < size; k++) out[o++] = src[i++]; } else if (n !== -128) { const v = src[i++]; for (let k = 0; k < 1 - n && o < size; k++) out[o++] = v; } }
  return out; }
async function inflate(src) { const s = new Blob([src]).stream().pipeThrough(new DecompressionStream("deflate")); return new Uint8Array(await new Response(s).arrayBuffer()); }
async function decodeTiff(buf) {
  const v = new DataView(buf), le = v.getUint16(0) === 0x4949, u16 = (p) => v.getUint16(p, le), u32 = (p) => v.getUint32(p, le);
  if (u16(2) !== 42) throw new Error("not a classic TIFF");
  const SIZE = { 1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 16: 8 }, dirs = [];
  for (let p = u32(4), guard = 0; p && guard < 50; guard++) { const n = u16(p), T = {};
    for (let i = 0; i < n; i++) { const e = p + 2 + 12 * i, type = u16(e + 2), cnt = u32(e + 4), at = cnt * (SIZE[type] || 1) <= 4 ? e + 8 : u32(e + 8);
      if (type === 3 || type === 4 || type === 1) T[u16(e)] = Array.from({ length: Math.min(cnt, 4e6) }, (_, k) => (type === 3 ? u16(at + 2 * k) : type === 4 ? u32(at + 4 * k) : v.getUint8(at + k))); }
    dirs.push(T); p = u32(p + 2 + 12 * n); }
  const T = dirs.filter((d) => d[256] && d[257]).sort((a, b) => b[256][0] * b[257][0] - a[256][0] * a[257][0])[0]; if (!T) throw new Error("no image in the TIFF");
  const w = T[256][0], h = T[257][0], bps = (T[258] || [1])[0], comp = (T[259] || [1])[0], photo = (T[262] || [1])[0], spp = (T[277] || [1])[0], planar = (T[284] || [1])[0], pred = (T[317] || [1])[0];
  if (bps !== 8 && bps !== 16) throw new Error(`TIFF with ${bps} bits`); if (planar !== 1 && spp > 1) throw new Error("TIFF in separate planes"); if (photo > 3) throw new Error(`TIFF colour type ${photo}`);
  if (![1, 5, 8, 32946, 32773].includes(comp)) throw new Error(`TIFF compression ${comp}`);
  const tiled = !!T[322], bw = tiled ? T[322][0] : w, bh = tiled ? T[323][0] : Math.min((T[278] || [h])[0], h), off = T[tiled ? 324 : 273], cnt = T[tiled ? 325 : 279], across = Math.ceil(w / bw), B = bps / 8;
  const im = new ImageData(w, h), px = im.data, map = T[320];
  for (let b = 0; b < off.length; b++) { const X = (b % across) * bw, Y = Math.floor(b / across) * bh, rows = tiled ? bh : Math.min(bh, h - Y), size = bw * rows * spp * B; if (Y >= h) break;
    const raw = new Uint8Array(buf, off[b], cnt ? cnt[b] : size), d = comp === 1 ? raw : comp === 5 ? lzw(raw, size) : comp === 32773 ? packBits(raw, size) : await inflate(raw);
    const line = new Uint8Array(bw * spp);
    for (let y = 0; y < rows && Y + y < h; y++) { const at = y * bw * spp * B;
      if (B === 1) { for (let i = 0; i < line.length; i++) line[i] = pred === 2 && i >= spp ? line[i - spp] + d[at + i] : d[at + i]; }
      else { let last = new Int32Array(spp); for (let i = 0; i < line.length; i++) { const s = le ? d[at + 2 * i] | (d[at + 2 * i + 1] << 8) : (d[at + 2 * i] << 8) | d[at + 2 * i + 1], c = i % spp, val = pred === 2 && i >= spp ? (last[c] + s) & 0xffff : s; last[c] = val; line[i] = val >> 8; } }
      for (let x = 0; x < bw && X + x < w; x++) { const o = 4 * ((Y + y) * w + X + x), i = x * spp; let r = line[i], g = r, u = r;
        if (photo === 2) { g = line[i + 1]; u = line[i + 2]; } else if (photo === 0) r = g = u = 255 - r; else if (photo === 3 && map) { const n = map.length / 3; g = map[n + r] >> 8; u = map[2 * n + r] >> 8; r = map[r] >> 8; }
        px[o] = r; px[o + 1] = g; px[o + 2] = u; px[o + 3] = 255; } } }
  return im;
}
const isTiff = (name) => /\.tiff?$/i.test(name || "");

// ---------- opening and drawing ----------
// {w, h, levels: [{s, bmp}]}: the image and copies reduced by 2, 4, ... so that drawing never touches more pixels than it shows.
async function openImage(file) {
  let src = file; if (isTiff(file.name)) src = await decodeTiff(await file.arrayBuffer());
  const bmp = await createImageBitmap(src), pix = { w: bmp.width, h: bmp.height, levels: [{ s: 1, bmp }] };
  for (let s = 2, last = bmp; Math.max(bmp.width, bmp.height) / s > 600; s *= 2) { last = await createImageBitmap(last, { resizeWidth: Math.max(1, Math.round(bmp.width / s)), resizeHeight: Math.max(1, Math.round(bmp.height / s)), resizeQuality: "medium" }); pix.levels.push({ s, bmp: last }); }
  return pix;
}
const closeImage = (pix) => { if (pix) for (const l of pix.levels) l.bmp.close(); };
const levelFor = (pix, perPx) => { let L = pix.levels[0]; for (const l of pix.levels) if (l.s <= perPx * 1.01) L = l; return L; };
// Draw the part of the image inside view {x, y, w, h} (image pixels) onto a canvas W x H. transform [a, b, tx, ty] places a second image.
function draw(g, pix, view, W, H, { transform = null, alpha = 1 } = {}) {
  const k = W / view.w, m = transform ? Math.hypot(transform[0], transform[1]) : 1, L = levelFor(pix, 1 / (k * m)); g.save(); g.globalAlpha = alpha; g.imageSmoothingEnabled = k * m < 2; g.imageSmoothingQuality = "medium";
  if (transform) { const [a, b, tx, ty] = transform; g.setTransform(k * a * L.s, k * b * L.s, -k * b * L.s, k * a * L.s, k * (tx - view.x), k * (ty - view.y)); g.drawImage(L.bmp, 0, 0); }
  else { const x0 = Math.max(0, view.x), y0 = Math.max(0, view.y), x1 = Math.min(pix.w, view.x + view.w), y1 = Math.min(pix.h, view.y + view.h);
    if (x1 > x0 && y1 > y0) { const fx = L.bmp.width / pix.w, fy = L.bmp.height / pix.h; g.drawImage(L.bmp, x0 * fx, y0 * fy, (x1 - x0) * fx, (y1 - y0) * fy, (x0 - view.x) * k, (y0 - view.y) * k, (x1 - x0) * k, (y1 - y0) * k); } }
  g.restore();
}
function region(pix, x, y, w, h, W, H) { const g = new OffscreenCanvas(W, H).getContext("2d", { willReadFrequently: true }); g.fillStyle = "#808080"; g.fillRect(0, 0, W, H); draw(g, pix, { x, y, w, h }, W, H); return g.getImageData(0, 0, W, H); }
const grey = (d, n) => { const L = new Float32Array(n); for (let i = 0, j = 0; i < n; i++, j += 4) L[i] = 0.3 * d[j] + 0.59 * d[j + 1] + 0.11 * d[j + 2]; return L; };

// ---------- local contrast ----------
function boxBlur(a, w, h, r) { const t = new Float32Array(w * h), o = new Float32Array(w * h);
  for (let y = 0; y < h; y++) { let s = 0, n = 0; for (let x = -r; x < w; x++) { if (x + r < w) { s += a[y * w + x + r]; n++; } if (x - r - 1 >= 0) { s -= a[y * w + x - r - 1]; n--; } if (x >= 0) t[y * w + x] = s / n; } }
  for (let x = 0; x < w; x++) { let s = 0, n = 0; for (let y = -r; y < h; y++) { if (y + r < h) { s += t[(y + r) * w + x]; n++; } if (y - r - 1 >= 0) { s -= t[(y - r - 1) * w + x]; n--; } if (y >= 0) o[y * w + x] = s / n; } }
  return o; }
// Every pixel against the mean and spread of its surroundings (radius r), in grey. Changes the ImageData in place.
function localContrast(id, r = 28) { const { width: w, height: h, data: d } = id, n = w * h, L = grey(d, n); for (let i = 0; i < n; i++) L[i] = Math.log(8 + L[i]);
  const m = boxBlur(L, w, h, r), q = new Float32Array(n); for (let i = 0; i < n; i++) q[i] = (L[i] - m[i]) ** 2; const v = boxBlur(q, w, h, 2 * r);
  for (let i = 0; i < n; i++) { const t = clamp(128 + 50 * (L[i] - m[i]) / Math.sqrt(v[i] + .002), 0, 255); d[4 * i] = d[4 * i + 1] = d[4 * i + 2] = t; } return id; }

// ---------- unrolled cortex ----------
// Fill a W x H picture whose column x lies between the image points top(x) and bottom(x) (null = blank). Each pixel is averaged a
// little along the bone, which brings out lines that run with the surface.
function unroll(pix, W, H, ends, { along = 2 } = {}) {
  const col = Array.from({ length: W }, (_, x) => ends(x)), out = new ImageData(W, H); let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity, step = Infinity;
  for (const c of col) if (c) for (const p of c) { x0 = Math.min(x0, p[0]); y0 = Math.min(y0, p[1]); x1 = Math.max(x1, p[0]); y1 = Math.max(y1, p[1]); } if (!(x1 > x0) || !(y1 > y0)) return out;
  for (let x = 0; x < W; x += 16) if (col[x]) step = Math.min(step, dist(col[x][0], col[x][1]) / H);
  x0 = Math.max(0, Math.floor(x0) - 2); y0 = Math.max(0, Math.floor(y0) - 2); x1 = Math.min(pix.w, Math.ceil(x1) + 2); y1 = Math.min(pix.h, Math.ceil(y1) + 2); if (x1 <= x0 || y1 <= y0) return out;
  const s = Math.max(1, Math.min(step, 64), Math.sqrt((x1 - x0) * (y1 - y0) / 1.2e7)), rw = Math.max(1, Math.round((x1 - x0) / s)), rh = Math.max(1, Math.round((y1 - y0) / s)), R = region(pix, x0, y0, x1 - x0, y1 - y0, rw, rh).data, kx = rw / (x1 - x0), ky = rh / (y1 - y0), o = out.data;
  for (let x = 0; x < W; x++) { if (!col[x]) continue; const near = []; for (let k = -along; k <= along; k++) { const c = col[x + k]; if (c && dist(c[0], col[x][0]) < 8 * (Math.abs(k) + 1) * dist(col[x][0], (col[x + 1] || col[x - 1] || col[x])[0]) + 1) near.push(c); }
    for (let y = 0; y < H; y++) { const v = (y + .5) / H; let r = 0, g = 0, b = 0, n = 0;
      for (const [a, z] of near) { const X = ((a[0] + (z[0] - a[0]) * v - x0) * kx) | 0, Y = ((a[1] + (z[1] - a[1]) * v - y0) * ky) | 0; if (X < 0 || Y < 0 || X >= rw || Y >= rh) continue; const q = 4 * (Y * rw + X); r += R[q]; g += R[q + 1]; b += R[q + 2]; n++; }
      if (n) { const q = 4 * (y * W + x); o[q] = r / n; o[q + 1] = g / n; o[q + 2] = b / n; o[q + 3] = 255; } } }
  return out;
}

// ---------- assist: follow a line or an edge between two clicks ----------
function gauss(a, w, h, sig) { const r = Math.ceil(2.5 * sig), k = []; let s = 0; for (let i = -r; i <= r; i++) { const v = Math.exp(-i * i / (2 * sig * sig)); k.push(v); s += v; } const t = new Float32Array(w * h), o = new Float32Array(w * h);
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { let v = 0; for (let i = -r; i <= r; i++) v += k[i + r] * a[y * w + clamp(x + i, 0, w - 1)]; t[y * w + x] = v / s; }
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { let v = 0; for (let i = -r; i <= r; i++) v += k[i + r] * t[clamp(y + i, 0, h - 1) * w + x]; o[y * w + x] = v / s; } return o; }
function simplify(p, tol) { if (p.length < 3) return p; const keep = new Uint8Array(p.length), st = [[0, p.length - 1]]; keep[0] = keep[p.length - 1] = 1;
  while (st.length) { const [i, j] = st.pop(), [a, b] = [p[i], p[j]], L = dist(a, b) || 1; let m = 0, at = -1; for (let k = i + 1; k < j; k++) { const e = a[0] === b[0] && a[1] === b[1] ? dist(p[k], a) : Math.abs((b[0] - a[0]) * (p[k][1] - a[1]) - (b[1] - a[1]) * (p[k][0] - a[0])) / L; if (e > m) { m = e; at = k; } } if (m > tol) { keep[at] = 1; st.push([i, at], [at, j]); } }
  return p.filter((_, i) => keep[i]); }
// Cheapest way from a to b, where moving along a dark or bright line (kind "line") or a boundary (kind "edge") is cheap. With a
// ring (geometry.js) the way is also held near the depth between the two clicks, so that it cannot jump to the next line.
// -> {a, b, between}: the two clicks moved onto the line (by a few pixels at most) and the points between them.
function follow(pix, a, b, { kind = "line", ring = null } = {}) {
  const L = dist(a, b); if (L < 5) return { a, b, between: [] }; const m = Math.max(10, .35 * L), x0 = Math.min(a[0], b[0]) - m, y0 = Math.min(a[1], b[1]) - m, bw = Math.abs(a[0] - b[0]) + 2 * m, bh = Math.abs(a[1] - b[1]) + 2 * m;
  const s = Math.min(2, 420 / Math.max(bw, bh)), w = Math.max(8, Math.round(bw * s)), h = Math.max(8, Math.round(bh * s)), n = w * h, G = gauss(grey(region(pix, x0, y0, bw, bh, w, h).data, n), w, h, 1.4);
  const toImg = (i) => [x0 + ((i % w) + .5) / s, y0 + (((i / w) | 0) + .5) / s], toWin = (p) => [clamp(Math.floor((p[0] - x0) * s), 1, w - 2), clamp(Math.floor((p[1] - y0) * s), 1, h - 2)];
  // which way the line should run here, and how far each place lies from the expected depth
  const share = ring ? [ringShare(ring, a), ringShare(ring, b)] : null, th = ring ? angle(a, ring.z) : 0; let turn = ring ? angle(b, ring.z) - th : 0; if (turn > 180) turn -= 360; if (turn < -180) turn += 360;
  const guide = new Float32Array(n), dir = new Float32Array(2 * n), ux = (b[0] - a[0]) / L, uy = (b[1] - a[1]) / L;
  for (let i = 0; i < n; i++) { const p = toImg(i);
    if (ring && Math.abs(turn) > 1) { let t = angle(p, ring.z) - th; if (t > 180) t -= 360; if (t < -180) t += 360; const e = Math.max(0, turn > 0 ? Math.max(-t, t - turn) : Math.max(t, turn - t)), f = clamp(t / turn); guide[i] = ((ringShare(ring, p) - share[0] - (share[1] - share[0]) * f) / .06) ** 2 + (e / 4) ** 2; const r = dist(p, ring.z) || 1; dir[2 * i] = -(p[1] - ring.z[1]) / r; dir[2 * i + 1] = (p[0] - ring.z[0]) / r; }
    else { const px = p[0] - a[0], py = p[1] - a[1], along = px * ux + py * uy, off = Math.abs(px * uy - py * ux); guide[i] = kind === "edge" ? .15 * (off / L / .3) ** 2 : (off / L / .12) ** 2 + (Math.max(0, -along, along - L) / L / .1) ** 2; dir[2 * i] = ux; dir[2 * i + 1] = uy; } }
  const strength = (sign) => { const S = new Float32Array(n);
    for (let y = 2; y < h - 2; y++) for (let x = 2; x < w - 2; x++) { const i = y * w + x;
      if (kind === "edge") { S[i] = Math.hypot(G[i + 1] - G[i - 1], G[i + w] - G[i - w]); continue; }
      const xx = G[i + 2] - 2 * G[i] + G[i - 2], yy = G[i + 2 * w] - 2 * G[i] + G[i - 2 * w], xy = (G[i + 1 + w] - G[i - 1 + w] - G[i + 1 - w] + G[i - 1 - w]), A = sign * (xx + yy) / 2, D = Math.hypot((xx - yy) / 2, xy / 1), l = A + D; if (l <= 0) continue;
      const ang = .5 * Math.atan2(2 * sign * xy, sign * (xx - yy)), c = Math.abs(-Math.sin(ang) * dir[2 * i] + Math.cos(ang) * dir[2 * i + 1]); S[i] = l * c * c; }           // the line runs across the direction of strongest curvature
    const v = []; for (let i = 0; i < n; i += 3) if (guide[i] < 1.5) v.push(S[i]); v.sort((p, q) => p - q); const top = v[Math.floor(.95 * (v.length - 1))] || 1; for (let i = 0; i < n; i++) S[i] = Math.min(1, S[i] / top); return S; };
  const route = (S) => { const near = (p) => { const [cx, cy] = toWin(p); let best = cy * w + cx, bs = -1; const r = Math.max(1, Math.min(4, Math.round(1.5 * s))); for (let y = cy - r; y <= cy + r; y++) for (let x = cx - r; x <= cx + r; x++) if (x > 0 && y > 0 && x < w - 1 && y < h - 1) { const v = S[y * w + x] - .12 * Math.hypot(x - cx, y - cy); if (v > bs) { bs = v; best = y * w + x; } } return best; };
    const from = near(a), to = near(b), D = new Float32Array(n).fill(Infinity), back = new Int32Array(n).fill(-1), done = new Uint8Array(n), hk = [], hi = [];
    const up = (k, i) => { let j = hk.length; hk.push(k); hi.push(i); while (j) { const p = (j - 1) >> 1; if (hk[p] <= k) break; hk[j] = hk[p]; hi[j] = hi[p]; j = p; } hk[j] = k; hi[j] = i; };
    const pop = () => { const i = hi[0], k = hk.pop(), e = hi.pop(), N = hk.length; if (N) { let j = 0; for (;;) { let c = 2 * j + 1; if (c >= N) break; if (c + 1 < N && hk[c + 1] < hk[c]) c++; if (hk[c] >= k) break; hk[j] = hk[c]; hi[j] = hi[c]; j = c; } hk[j] = k; hi[j] = e; } return i; };
    const cost = (i) => .25 + .75 * (1 - S[i]) + Math.min(guide[i], 20); D[from] = 0; up(0, from);
    while (hk.length) { const i = pop(); if (done[i]) continue; done[i] = 1; if (i === to) break; const x = i % w, y = (i / w) | 0;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) { if (!dx && !dy) continue; const X = x + dx, Y = y + dy; if (X < 1 || Y < 1 || X > w - 2 || Y > h - 2) continue; const j = Y * w + X; if (done[j]) continue; const d = D[i] + (dx && dy ? 1.41421 : 1) * (cost(i) + cost(j)) / 2; if (d < D[j]) { D[j] = d; back[j] = i; up(d, j); } } }
    const path = []; for (let i = to; i >= 0; i = back[i]) path.push(i); return { cost: D[to], path: path.reverse() }; };
  const r = kind === "edge" ? route(strength(1)) : [1, -1].map((g) => route(strength(g))).sort((p, q) => p.cost - q.cost)[0];
  let p = r.path.map(toImg); p = p.map((q, i) => { const lo = Math.max(0, i - 2), hi = Math.min(p.length - 1, i + 2); let X = 0, Y = 0; for (let k = lo; k <= hi; k++) { X += p[k][0]; Y += p[k][1]; } return [X / (hi - lo + 1), Y / (hi - lo + 1)]; });   // take out the pixel stairs
  p = simplify(p, .5 / s); return { a: p[0], b: p[p.length - 1], between: p.slice(1, -1) };
}

// Where a line crosses the transect a-b nearest to share t of it: the darkest or brightest place within `reach` pixels, judged on a
// profile averaged across the transect. Returns t unchanged if nothing stands out.
function crossingNear(pix, a, b, t, reach, clear = 2) {
  const L = dist(a, b); if (L < 8) return t; const ux = (b[0] - a[0]) / L, uy = (b[1] - a[1]) / L, half = Math.max(4, 1.2 * reach), p = [a[0] + ux * L * t, a[1] + uy * L * t], r = 2.4 * reach + half + 3, k = Math.min(3, 200 / (2 * r)), W = Math.max(12, Math.round(2 * r * k)), G = grey(region(pix, p[0] - r, p[1] - r, 2 * r, 2 * r, W, W).data, W * W);
  const at = (x, y) => { const X = clamp(Math.round((x - p[0] + r) * k - .5), 0, W - 1), Y = clamp(Math.round((y - p[1] + r) * k - .5), 0, W - 1); return G[Y * W + X]; }, n = 40, P = [];
  for (let i = -n * 2; i <= n * 2; i++) { const d = i / n * reach; let v = 0, c = 0; for (let j = -8; j <= 8; j++) { const e = j / 8 * half; v += at(p[0] + ux * d - uy * e, p[1] + uy * d + ux * e); c++; } P.push(v / c); }
  const w = n / 2; let best = 0, at_ = 0, sd = 0; const m = P.reduce((x, y) => x + y, 0) / P.length; for (const v of P) sd += (v - m) ** 2; sd = Math.sqrt(sd / P.length) || 1;
  for (let i = -n; i <= n; i++) { const c = 2 * n + i, side = (P[c - w] + P[c + w]) / 2, v = Math.abs(P[c] - side) / sd * (1 - .6 * (i / n) ** 2); if (v > best) { best = v; at_ = i; } }
  return best > clear ? clamp(t + at_ / n * reach / L) : t; }

// ---------- assist: outline against a plain background ----------
// The background is whatever has the colour of the picture's border (as evenly as the border itself does) and touches it.
// A ring that has come open is bridged, so that the outline does not run in through the gap. The cavity is given only if it
// is one compact hole near the middle. -> {outer, cavity}: closed rings or null.
function draftOutline(pix, max = 1400) {
  const k = Math.min(1, max / Math.max(pix.w, pix.h)), w = Math.max(8, Math.round(pix.w * k)), h = Math.max(8, Math.round(pix.h * k)), n = w * h, big = Math.max(w, h), d = region(pix, 0, 0, pix.w, pix.h, w, h).data;
  const soft = [0, 1, 2].map((c) => { const a = new Float32Array(n); for (let i = 0; i < n; i++) a[i] = d[4 * i + c]; return boxBlur(a, w, h, Math.max(1, Math.round(.0025 * big))); });
  const rim = []; for (let x = 0; x < w; x++) rim.push(x, (h - 1) * w + x); for (let y = 0; y < h; y++) rim.push(y * w, y * w + w - 1);
  const med = (v) => { v.sort((a, b) => a - b); return v[v.length >> 1]; }, bg = soft.map((a) => med(rim.map((i) => a[i]))), off = (i) => Math.max(Math.abs(soft[0][i] - bg[0]), Math.abs(soft[1][i] - bg[1]), Math.abs(soft[2][i] - bg[2]));
  const tol = clamp(12 + 4 * med(rim.map(off)), 14, 42), none = { outer: null, cavity: null }; if (rim.filter((i) => off(i) <= tol).length < .5 * rim.length) return none;
  const flood = (seeds, ok) => { const seen = new Uint8Array(n), st = [...seeds]; let c = 0; while (st.length) { const i = st.pop(); if (seen[i] || !ok(i)) continue; seen[i] = 1; c++; const x = i % w; if (x) st.push(i - 1); if (x < w - 1) st.push(i + 1); if (i >= w) st.push(i - w); if (i < n - w) st.push(i + w); } return { seen, c }; };
  const spread = (m, r, grow) => { const s = boxBlur(Float32Array.from(m), w, h, r); return Uint8Array.from(s, (v) => (grow ? v > 1e-4 : v > 1 - 1e-4) ? 1 : 0); };
  const pad = (m, r) => { const W = w + 2 * r, H = h + 2 * r, o = new Float32Array(W * H); for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) o[(y + r) * W + x + r] = m[y * w + x]; return [o, W, H]; };
  const close = (m, r) => { const [o, W, H] = pad(m, r), g = Float32Array.from(boxBlur(o, W, H, r), (v) => (v > 1e-4 ? 1 : 0)), e = boxBlur(g, W, H, r), q = new Uint8Array(n); for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) q[y * w + x] = e[(y + r) * W + x + r] > 1 - 1e-4 || m[y * w + x] ? 1 : 0; return q; };      // padded, so that bone touching the border stays
  const biggest = (mask, min) => { const seen = new Uint8Array(n); let best = null; for (let i = 0; i < n; i++) if (mask[i] && !seen[i]) { const f = flood([i], (j) => mask[j] && !seen[j]); for (let j = 0; j < n; j++) if (f.seen[j]) seen[j] = 1; if (f.c > min && (!best || f.c > best.c)) best = f; } return best; };
  const ring = (mask) => { let i = 0; while (!mask[i]) i++; const out = [], N8 = [1, 1 + w, w, w - 1, -1, -1 - w, -w, 1 - w], X = [1, 1, 0, -1, -1, -1, 0, 1], Y = [0, 1, 1, 1, 0, -1, -1, -1]; const start = i; let dir = 6, guard = 0;
    do { out.push([((i % w) + .5) / k, (((i / w) | 0) + .5) / k]); let q = 0; for (; q < 8; q++) { const e = (dir + 6 + q) % 8, x = (i % w) + X[e], y = ((i / w) | 0) + Y[e]; if (x >= 0 && y >= 0 && x < w && y < h && mask[i + N8[e]]) { dir = e; i += N8[e]; break; } } if (q === 8) break; } while (i !== start && ++guard < 8 * n);
    return simplify(out, .0012 * Math.max(pix.w, pix.h)); };
  const back = flood(rim, (i) => off(i) <= tol).seen; let m = Uint8Array.from(back, (v) => 1 - v); m = spread(spread(m, 1, false), 1, true);                  // without specks
  const shape = (r) => { const body = biggest(close(m, Math.max(2, Math.round(r * big))), .01 * n); if (!body) return null; const out = flood(rim, (i) => !body.seen[i]).seen; let area = 0; for (let i = 0; i < n; i++) if (!out[i]) area++; return { body, out, area }; };
  // Things that are not the bone: inset photographs or boxes, which fill their bounding box as no bone does (looked for after
  // shaving off hairlines and captions, which often link them to the bone), and slivers of a neighbouring panel at the border.
  const split = (mask) => { const seen = new Uint8Array(n), parts = []; for (let i = 0; i < n; i++) if (mask[i] && !seen[i]) { const st = [i], p = { px: [], x0: w, x1: 0, y0: h, y1: 0 }; seen[i] = 1;
      while (st.length) { const j = st.pop(), x = j % w, y = (j / w) | 0; p.px.push(j); if (x < p.x0) p.x0 = x; if (x > p.x1) p.x1 = x; if (y < p.y0) p.y0 = y; if (y > p.y1) p.y1 = y; for (const k of [x ? j - 1 : -1, x < w - 1 ? j + 1 : -1, j - w, j + w]) if (k >= 0 && k < n && mask[k] && !seen[k]) { seen[k] = 1; st.push(k); } }
      parts.push(p); } return parts.sort((p, q) => q.px.length - p.px.length); };
  // A photograph in a corner of the picture may even overlap the bone: the largest solid rectangle in the corner, if there is
  // mostly background beyond its two free sides.
  for (const [cx, cy, sx, sy] of [[0, 0, 1, 1], [w - 1, 0, -1, 1], [0, h - 1, 1, -1], [w - 1, h - 1, -1, -1]]) { let W = w, best = null; const at = (x, y) => m[(cy + sy * y) * w + cx + sx * x];
    for (let y = 0; y < h * .6 && W; y++) { let r = 0; while (r < W && at(r, y)) r++; W = r; if (W && (!best || W * (y + 1) > best.a)) best = { a: W * (y + 1), W, H: y + 1 }; }
    if (!best || best.a < .004 * n || best.a > .25 * n) continue; let free = 0, all = 0; for (let x = 0; x < best.W; x++) { all++; free += !at(x, Math.min(h - 1, best.H + 4)); } for (let y = 0; y < best.H; y++) { all++; free += !at(Math.min(w - 1, best.W + 4), y); }
    if (free > .5 * all) for (let y = 0; y < Math.min(h, best.H + 5); y++) for (let x = 0; x < Math.min(w, best.W + 5); x++) m[(cy + sy * y) * w + cx + sx * x] = 0; }
  const thin = Math.max(2, Math.round(.013 * big));                    // taller than half a line of lettering; a square brush leaves a photograph's shape as it is
  for (const p of split(spread(spread(m, thin, false), thin, true)).slice(1)) if (p.px.length > .004 * n && p.px.length > .9 * (p.x1 - p.x0 + 1) * (p.y1 - p.y0 + 1))
    for (let y = Math.max(0, p.y0 - thin); y <= Math.min(h - 1, p.y1 + thin); y++) for (let x = Math.max(0, p.x0 - thin); x <= Math.min(w - 1, p.x1 + thin); x++) m[y * w + x] = 0;
  for (const p of split(m).slice(1)) if (p.px.length < .025 * n && (!p.x0 || !p.y0 || p.x1 === w - 1 || p.y1 === h - 1)) for (const j of p.px) m[j] = 0;
  let S = shape(.008); if (!S) return none;
  const wide = shape(.03); if (wide && wide.area > 1.12 * S.area) S = wide;                 // the ring was open
  if (S.area > .96 * n) return none;
  const holes = new Uint8Array(n); for (let i = 0; i < n; i++) if (!S.out[i] && off(i) <= tol && !m[i]) holes[i] = 1;
  for (let i = 0; i < n; i++) if (!S.out[i] && !holes[i] && off(i) <= tol) holes[i] = 1;
  let solid = Uint8Array.from(S.out, (v) => 1 - v); { const r = Math.max(2, Math.round(.014 * big)), [o, W, H] = pad(solid, r), e = Float32Array.from(boxBlur(o, W, H, r), (v) => (v > 1 - 1e-4 ? 1 : 0)), g = boxBlur(e, W, H, r), q = new Uint8Array(n);      // letters, box lines and other thin things attached to the bone
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) { const i = y * w + x, edge = x < r || y < r || x >= w - r || y >= h - r; q[i] = solid[i] && (edge || g[(y + r) * W + x + r] > 1e-4) ? 1 : 0; } const b = biggest(q, .01 * n); if (b) solid = b.seen; }
  const hole = biggest(spread(spread(holes, 2, false), 2, true), .03 * S.area); let cavity = null;
  if (hole) { const c = ring(hole.seen), H = hull(c), mid = (mask, N) => { let x = 0, y = 0; for (let i = 0; i < n; i++) if (mask[i]) { x += i % w; y += (i / w) | 0; } return [x / N, y / N]; };
    if (hole.c / (k * k) > .82 * polyArea(H) && dist(mid(hole.seen, hole.c), mid(solid, S.area)) < .3 * Math.sqrt(S.area / Math.PI)) cavity = c; }
  return { outer: ring(solid), cavity, covers: S.area / n };
}
function hull(p) { const q = [...p].sort((a, b) => a[0] - b[0] || a[1] - b[1]), half = (v) => { const o = []; for (const c of v) { while (o.length > 1 && (o[o.length - 1][0] - o[o.length - 2][0]) * (c[1] - o[o.length - 2][1]) - (o[o.length - 1][1] - o[o.length - 2][1]) * (c[0] - o[o.length - 2][0]) <= 0) o.pop(); o.push(c); } o.pop(); return o; }; return [...half(q), ...half(q.reverse())]; }

// ---------- assist: scale bars ----------
// Long, thin, evenly dark or white rectangles with something else above and below. -> [{p1, p2, cut}], longest first; cut: the
// bar runs into the edge of the picture.
function findBars(pix) { const k = Math.min(1, 2600 / Math.max(pix.w, pix.h)), w = Math.round(pix.w * k), h = Math.round(pix.h * k), L = grey(region(pix, 0, 0, pix.w, pix.h, w, h).data, w * h), out = [];
  for (const dark of [true, false]) { const on = (i) => (dark ? L[i] < 70 : L[i] > 225), min = Math.max(14, .035 * w), done = []; let open = [];
    for (let y = 0; y <= h; y++) { const runs = []; if (y < h) for (let x = 0; x < w;) { if (!on(y * w + x)) { x++; continue; } let e = x; while (e < w && on(y * w + e)) e++; if (e - x >= min && e - x < .75 * w) runs.push([x, e - 1]); x = e; }
      const next = runs.map(([a, b]) => { const o = open.find((q) => !q.hit && Math.abs(q.x0 - a) <= 2 && Math.abs(q.x1 - b) <= 2); if (!o) return { x0: a, x1: b, y0: y, y1: y }; o.hit = true; o.y1 = y; o.x0 = Math.min(o.x0, a); o.x1 = Math.max(o.x1, b); return o; });
      for (const o of open) if (!o.hit) done.push(o); for (const o of next) o.hit = false; open = next; }
    for (const b of [...done, ...open]) { const len = b.x1 - b.x0 + 1, th = b.y1 - b.y0 + 1; if (th < 2 || len / th < 4 || th > .035 * h) continue;
      const share = (y) => { if (y < 0 || y >= h) return 0; let c = 0; for (let x = b.x0; x <= b.x1; x++) c += on(y * w + x); return c / len; }; if (share(b.y0 - 3) > .35 || share(b.y1 + 3) > .35) continue;
      const y = (b.y0 + b.y1 + 1) / 2 / k; out.push({ p1: [b.x0 / k, y], p2: [(b.x1 + 1) / k, y], cut: b.x0 <= 1 || b.x1 >= w - 2, rank: len * (th < 3 ? .5 : 1) }); } }
  return out.sort((a, b) => b.rank - a.rank).slice(0, 6); }

root.HPix = { openImage, closeImage, decodeTiff, isTiff, draw, region, localContrast, unroll, follow, crossingNear, simplify, draftOutline, findBars };
})(typeof window !== "undefined" ? window : globalThis);
