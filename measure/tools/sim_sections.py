"""Simulated sections with known marks, as tool exports (schema 0.5): intact, broken (a sector of the surface lost) and
crushed (cut into plates that are turned and moved). Used to test how marks are numbered and sized.

make(seed, kind, ...) -> (export dict, truth) where truth has, per mark, its id, true circumference and share of the
cortex; and, per traced line and per transect crossing, the mark it really is.
"""
import math, random

TAU = 2 * math.pi


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def make(seed, kind="intact", p_trace=0.5, n_transects=None, stray=0.0, whole_trace=False):
    R = random.Random(seed)
    U = R.uniform
    asp = U(1, 2.4)
    ry = U(280, 420)
    rx = ry * asp
    mf = U(.2, .5)
    my = ry * mf
    mx = my * U(1, 1 + (asp - 1) * .9)
    dr = U(0, .5) * min(rx - mx, ry - my)               # the cavity has drifted since the marks formed
    da, eps, ph, rot = U(0, TAU), U(0, .06), U(0, TAU), U(0, math.pi)

    def P(f, t):
        """Point at share f of the cortex (0 cavity margin, 1 surface) in direction t."""
        w = 1 + eps * f * math.cos(3 * t + ph)
        x = (mx + (rx - mx) * f) * math.cos(t) * w + dr * math.cos(da) * (1 - f)
        y = (my + (ry - my) * f) * math.sin(t) * w + dr * math.sin(da) * (1 - f)
        return [1500 + x * math.cos(rot) - y * math.sin(rot), 1500 + x * math.sin(rot) + y * math.cos(rot)]

    def per(f):
        """Perimeter of the ring at share f, or at f(t) if f is a function of direction."""
        g = f if callable(f) else (lambda t: f)
        pts = [P(g(i / 360 * TAU), i / 360 * TAU) for i in range(361)]
        return sum(dist(a, b) for a, b in zip(pts, pts[1:]))

    n = R.randint(2, 10)
    fr = [1 - math.exp(-.28 * (i + 1.2)) for i in range(n)]
    fs = [f / fr[-1] * U(.88, .985) for f in fr]
    fs.sort()
    # Marks wander within the cortex as much as the real ones do (32 Tenontosaurus marks: a one-sided lean of 0.066 x 4f(1-f)
    # at the median and 0.14 at the 90th percentile, mostly in one direction per bone, plus 0.015 of smaller waves).
    lean, way = abs(R.gauss(0, .09)), U(0, TAU)
    own = [(lean * U(.5, 1.5), way + R.gauss(0, .5), R.gauss(0, .011), U(0, TAU), R.gauss(0, .011), U(0, TAU)) for _ in fs]

    def share_at(i, t):
        """Share of the cortex of mark i in direction t (radians); marks may close up but never cross."""
        v = 0.0
        for j in range(i + 1):
            a1, p1, a2, p2, a3, p3 = own[j]
            f = fs[j]
            g = f + 4 * f * (1 - f) * (a1 * math.cos(t - p1) + a2 * math.cos(2 * t + p2) + a3 * math.cos(3 * t + p3))
            v = max(g, v + .008)
        return min(v, .995)
    click = U(.2, 1.5)                                   # how precisely points are clicked (px; the cortex is ~200 px)

    def N(p):
        return [p[0] + R.gauss(0, click), p[1] + R.gauss(0, click)]

    # --- where bone is lost, and how plates have moved ---
    lost = lambda f, t: False
    limit = None
    if kind == "broken":
        b0, bw = U(0, 360), U(60, 200)
        lo, hi, bp = U(.35, .7), U(.7, .95), U(0, TAU)

        def limit(t):                                    # share of the cortex still standing at t (degrees), 1 = all of it
            u = (t - b0) % 360
            return 1.0 if u >= bw else (lo + hi) / 2 + (hi - lo) / 2 * math.sin(3 * math.radians(u) + bp)
        lost = lambda f, t: f > limit(t)
    moves = None
    if kind == "crushed":
        k = R.randint(3, 7)
        c0 = U(0, 360)
        cuts = sorted((c0 + 360 * j / k + U(-18, 18)) % 360 for j in range(k))
        flat = U(.35, .8)                                # flattening: plates slide towards the long axis
        moves = []
        for j in range(k):
            a, b = cuts[j], cuts[(j + 1) % k] + (360 if j == k - 1 else 0)
            c = P(.6, math.radians((a + b) / 2))
            # plates close the cavity at most: bone cannot pass through bone
            rim = [P(0, math.radians(a + (b - a) * q / 12))[1] - 1500 for q in range(13)]
            room = min(rim) if min(rim) > 0 else -max(rim) if max(rim) < 0 else 0
            dy = min(abs(1500 - c[1]) * (1 - flat), .95 * room)
            moves.append((a, b, c, U(-14, 14), math.copysign(dy, 1500 - c[1]), math.radians(U(-10, 10))))

    def place(f, t):
        """(plate number, point) for direction t in degrees."""
        if not moves:
            return 0, P(f, math.radians(t))
        for j, (a, b, c, dx, dy, th) in enumerate(moves):
            for q in (t, t + 360, t - 360):
                if a <= q < b:
                    p = P(f, math.radians(t))
                    x, y = p[0] - c[0], p[1] - c[1]
                    return j, [c[0] + dx + x * math.cos(th) - y * math.sin(th), c[1] + dy + x * math.sin(th) + y * math.cos(th)]
        return 0, P(f, math.radians(t))

    def arc(f_, a0, ln, st=5):
        """Traced pieces: a click about every st degrees, one at each end, and one on each side of a crack or a gap."""
        F = f_ if callable(f_) else (lambda t: f_)
        segs, cur, last, prev = [], [], None, None
        m = max(3, round(ln * 4))
        k = 4 * st
        for i in range(m + 1):
            t = (a0 + ln * i / m) % 360
            f = F(math.radians(t))
            if lost(f, t):
                if cur:
                    cur.append(N(prev))
                    segs.append(cur)
                cur, last = [], None
                continue
            j, p = place(f, t)
            if last is not None and j != last:
                cur.append(N(prev))
                segs.append(cur)
                cur = [N(p)]
            elif i % k == 0 or i == m or last is None:
                cur.append(N(p))
            last, prev = j, p
        if cur:
            segs.append(cur)
        return [g for g in segs if len(g) > 1]

    curves = [{"id": "peri", "kind": "periosteum", "segments": arc(1, 0 if kind != "broken" else (b0 + bw) % 360, 357 if kind != "broken" else 360 - bw - .5, 3)},
              {"id": "med", "kind": "medullary", "segments": arc(0, 0, 357, 4)}]
    if kind == "broken":
        m = max(8, round(bw / 4))
        edge = [N(P(limit((b0 + bw * i / m) % 360) if 0 < i < m else 1.0, math.radians(b0 + bw * i / m))) for i in range(m + 1)]
        curves.append({"id": "brk", "kind": "broken_edge", "segments": [edge]})
    if moves:
        if R.random() < .35:                             # the measurer also traces the broken sides of the plates
            sides = [[N(place(1, c)[1]), N(place(0, c)[1])] for a, b, *_ in moves for c in (a + 1, b - 1)]
            curves.append({"id": "brk", "kind": "broken_edge", "segments": sides})
        if R.random() < .35:                             # the surface of one plate is worn
            a, b = moves[R.randrange(len(moves))][:2]
            w = U(.86, .97)
            on = lambda q: any(dist(q, place(1, a + (b - a) * j / 40)[1]) < 9 for j in range(1, 40))
            curves[0]["segments"] = [s for s in curves[0]["segments"] if sum(map(on, s)) < .6 * len(s)] or curves[0]["segments"]
            if not any(sum(map(on, s)) >= .6 * len(s) for s in curves[0]["segments"]):
                worn = [N(place(w, a + .5 + (b - a - 1) * j / 14)[1]) for j in range(15)]
                old = next((c for c in curves if c["kind"] == "broken_edge"), None)
                if old:
                    old["segments"].append(worn)
                else:
                    curves.append({"id": "brk", "kind": "broken_edge", "segments": [worn]})
    if R.random() < .3:                                  # an outline drafted from the pixels is rough
        rough = lambda s: [[q[0] + R.gauss(0, 1.6), q[1] + R.gauss(0, 1.6)] for a, b in zip(s, s[1:]) for j in range(6) for q in [[a[0] + (b[0] - a[0]) * j / 6, a[1] + (b[1] - a[1]) * j / 6]]] + [s[-1]]
        curves[0]["segments"] = [rough(s) for s in curves[0]["segments"]]
    truth = {"marks": {}, "item": {}, "outer": per(1), "inner": per(0)}
    for i in range(len(fs)):
        f = lambda t, i=i: share_at(i, t)
        truth["marks"][i] = {"circ": per(f), "share": sum(f(j / 72 * TAU) for j in range(72)) / 72}
        if R.random() >= p_trace:
            continue
        w = 357 if whole_trace else R.choice([40, 80, 80, 150, 250, 357])
        pieces = arc(f, U(0, 360), w)
        if R.random() < .35 and w < 200:
            pieces += arc(f, U(0, 360), U(20, 60))
        if not pieces:
            continue
        curves.append({"id": f"m{i}", "kind": "mark", "segments": pieces, "mark_index": None, "index_auto": True, "branch_of": None,
                       "confidence": 3, "mark_type": "LAG"})
        truth["item"][("trace", f"m{i}")] = i
        truth["marks"][i]["arc"] = w
    k = R.randint(2, 5) if n_transects is None else n_transects
    a0 = U(0, 360)
    miss = R.choice([0, .1, .25])
    for j in range(k):
        t = (a0 + j * 360 / max(k, 1) + U(-17, 17)) % 360
        if moves:                                        # keep the whole transect on one plate
            for _ in range(60):
                if all(place(.5, (t + e) % 360)[0] == place(.5, t)[0] for e in (-5, 5)):
                    break
                t = U(0, 360)
        top = limit(t) if limit else 1.0
        o, i_ = N(place(top, t)[1]), N(place(0, t)[1])
        L2 = dist(o, i_) ** 2
        xs = []

        def cross(q, mk):
            u = ((q[0] - o[0]) * (i_[0] - o[0]) + (q[1] - o[1]) * (i_[1] - o[1])) / L2
            u = min(max(u, 0), 1)
            xs.append(({"p": [o[0] + u * (i_[0] - o[0]), o[1] + u * (i_[1] - o[1])], "t": u, "kind": "mark", "index_auto": True, "mark_index": None}, mk))
        for m_ in range(len(fs)):
            f = share_at(m_, math.radians(t))
            if f <= top and R.random() >= miss:
                cross(N(place(f, t)[1]), m_)
        if R.random() < stray:                           # something that is not a mark
            cross(place(U(.1, .95) * top, t)[1], f"stray{j}")
        xs.sort(key=lambda x: x[0]["t"])
        tid = f"t{j}"
        curves.append({"id": tid, "kind": "transect", "segments": [[o, i_]], "crossings": [x for x, _ in xs],
                       "ends": {"outer": "periosteum" if top == 1 else "broken_edge", "inner": "medullary"}})
        for n_, (_, mk) in enumerate(xs):
            truth["item"][("cross", tid, n_)] = mk
    seen = {m for m in truth["item"].values()}
    truth["order"] = [m for m in range(len(fs)) if m in seen]
    d = {"schema_version": "0.5", "tool_version": "sim", "measurer": "SIM", "task": {"figure_id": f"{kind}{seed}"},
         "calibration": {"p1": [0, 0], "p2": [100, 0], "length": 1, "unit": "mm"}, "centre": None,
         "setup": {"view": "whole", "light": "plain"}, "flags": {"deformation_visible": kind == "crushed"}, "section": {}, "scores": {},
         "counts": {}, "steps": {}, "curves": curves, "lacunae": [], "features": {"settings": {}, "objects": []}}
    return d, truth
