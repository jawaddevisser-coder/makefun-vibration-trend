"""Vibration trend classification and onset estimation.

Reads one irregularly sampled vibration series (JSON line with
``timestamps`` and ``values``) and writes one JSON line with ``label``
and ``onset_time``.

Method, all in log space (amplitudes are positive and span decades):
inactive floor readings are split off by the largest low gap, the
series is reduced to robust per-bin medians, and three shapes are
fitted by least squares on those bins -- a step, a continuous kink
(a sustained rise) and an elevated middle that recovers (a spike).
The winner is picked by BIC, then checked against the brief's
confirmation rules; anything clear but unconfirmed is
insufficient_data, and anything small, decayed or a return to an
earlier regime is no_change.

Standard library only. Deterministic: same input, same bytes out.
"""

import json
import math
import os


def med(a):
    a = sorted(a)
    n = len(a)
    if n == 0:
        return 0.0
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def classify(t, v):
    y = [math.log(x) if x > 0 else -30.0 for x in v]
    n = len(t)
    # --- split off the inactive floor: lowest cluster behind a wide gap.
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    cut = None
    best_gap = 0.0
    for k in range(n - 1):
        g = sy[k + 1] - sy[k]
        if g < 0.4 or g <= best_gap:
            continue
        low = sy[:k + 1]
        if med(low) > -2.0 or low[-1] > -1.35:
            continue
        best_gap = g
        cut = sy[k]
    at = [t[i] for i in range(n) if cut is None or y[i] > cut]
    ay = [y[i] for i in range(n) if cut is None or y[i] > cut]
    na = len(at)
    if na < 15 or (na and at[-1] - at[0] < 14.0):
        return "insufficient_data", None
    # --- robust time bins (median per bin, median-of-3 smoothed).
    span = at[-1] - at[0]
    w = max(span / 45.0, 1.5)
    w = max(w, span / 350.0)
    w = min(w, 10.0)
    bins = {}
    for ti, yi in zip(at, ay):
        bins.setdefault(int((ti - at[0]) / w), []).append(yi)
    bt = sorted(bins)
    bx = [med(bins[b]) for b in bt]
    bc = [len(bins[b]) for b in bt]
    btime = [at[0] + (b + 0.5) * w for b in bt]
    B = len(bt)
    sx = [med(bx[max(0, j - 1):min(B, j + 2)]) for j in range(B)]
    # Prefix sums for O(1) constant-segment SSE on both series.
    W, S1, S2 = _prefix(sx, bc)
    RW, RS1, RS2 = _prefix(bx, bc)

    def sse(P, a, b):
        ww = P[0][b] - P[0][a]
        if ww <= 0:
            return 0.0
        s = P[1][b] - P[1][a]
        return max(0.0, P[2][b] - P[2][a] - s * s / ww)

    def wmean(P, a, b):
        ww = P[0][b] - P[0][a]
        return (P[1][b] - P[1][a]) / ww if ww else 0.0

    SP = (W, S1, S2)
    RP = (RW, RS1, RS2)
    # --- best step (smoothed) and best spike (raw bins, short spikes
    # survive only there: smoothing erases a one-bin elevation).
    best_step = None
    for s in range(2, B - 1):
        c = sse(SP, 0, s) + sse(SP, s, B)
        if best_step is None or c < best_step[0]:
            best_step = (c, s, wmean(SP, s, B) - wmean(SP, 0, s))
    best_step_raw = None
    for s in range(2, B - 1):
        c = sse(RP, 0, s) + sse(RP, s, B)
        if best_step_raw is None or c < best_step_raw[0]:
            best_step_raw = (c, s)
    best_spike = None
    ranked = []
    for a in range(1, B - 2):
        for b in range(a + 2, B):
            if (btime[b - 1] - btime[a]) + w < 2.0:
                continue
            if (btime[B - 1] - btime[b]) + w < 2.0:
                continue
            m0 = wmean(RP, 0, a)
            m1 = wmean(RP, a, b)
            m2 = wmean(RP, b, B)
            if m1 - m0 < 0.20:
                continue
            if abs(m2 - m0) > max(0.25, 0.50 * (m1 - m0)):
                continue
            c = sse(RP, 0, a) + sse(RP, a, b) + sse(RP, b, B)
            ranked.append((c, a, b))
    ranked.sort()
    for c, a, b in ranked[:30]:
        m0 = med(bx[0:a])
        m1 = med(bx[a:b])
        m2 = med(bx[b:B])
        if m1 - m0 < 0.25:
            continue
        if abs(m2 - m0) > max(0.18, 0.40 * (m1 - m0)):
            continue
        if best_spike is None or c < best_spike[0]:
            best_spike = (c, a, b, m1 - m0)
    # --- best continuous kink: flat before, straight line after.
    best_rise = None
    for k in range(2, B - 2):
        pre = wmean(SP, 0, k)
        num = den = cpost = 0.0
        for j in range(k, B):
            dt = btime[j] - btime[k]
            num += bc[j] * dt * (sx[j] - pre)
            den += bc[j] * dt * dt
        sl = num / den if den > 0 else 0.0
        for j in range(k, B):
            r = sx[j] - pre - sl * (btime[j] - btime[k])
            cpost += bc[j] * r * r
        c = sse(SP, 0, k) + cpost
        if best_rise is None or c < best_rise[0]:
            best_rise = (c, k, sl)

    def bic(c, k):
        return na * math.log(max(c, 1e-9) / na) + k * math.log(na)

    # Return to an earlier high regime: ends agree, middle is lower.
    q = B // 4
    if abs(wmean(SP, 0, q) - wmean(SP, B - q, B)) < 0.12 \
            and wmean(SP, 0, q) - wmean(SP, q, B - q) > 0.2:
        return "no_change", None
    scored = []
    if best_step:
        scored.append((bic(best_step[0], 3), "step"))
    if best_rise:
        scored.append((bic(best_rise[0], 4), "rise"))
    if not scored and not best_spike:
        return "no_change", None
    scored.sort()
    kind = scored[0][1] if scored else "spike"
    if best_spike and best_step_raw \
            and bic(best_spike[0], 4) < bic(best_step_raw[0], 3) \
            and best_spike[3] >= 0.25:
        kind = "spike"

    def thirds(s):
        pn = B - s
        p1 = wmean(SP, s, s + max(1, pn // 3))
        p3 = wmean(SP, B - max(1, pn // 3), B)
        return p1, p3

    if kind == "step":
        _, s, d = best_step
        if d < 0.15:
            return "no_change", None
        pre = wmean(SP, 0, s)
        post = wmean(SP, s, B)
        p1, p3 = thirds(s)
        mid = wmean(SP, s, s + max(1, (B - s) // 2))
        if abs(p3 - pre) <= max(0.15, 0.35 * (post - pre)) \
                and mid - pre >= 0.25 and p3 < mid - 0.15:
            kind = "spike"
        elif p3 - p1 >= max(0.12, 0.35 * (post - pre)):
            kind = "rise"
    if kind == "rise":
        _, k, sl = best_rise
        pre = wmean(SP, 0, k)
        total = sl * (btime[B - 1] - btime[k])
        if total < 0.15 or sl <= 0:
            return "no_change", None
        p1, p3 = thirds(k)
        if p3 - p1 < max(0.12, 0.35 * total):
            kind = "step"
    ctx = {"at": at, "ay": ay, "w": w, "wmean": lambda a, b: wmean(SP, a, b), "B": B}
    if kind == "step":
        _, s, _d = best_step
        pre = wmean(SP, 0, s)
        post = wmean(SP, s, B)
        return _finish("step_stable", _refine(at, ay, pre, post, btime[s], w), ctx, pre)
    if kind == "rise":
        _, k, sl = best_rise
        pre = wmean(SP, 0, k)
        return _finish("sustained_rise", _rise_onset(btime, sx, k, sl, w), ctx, pre)
    # spike
    if best_spike is None:
        _, s, _d = best_step
        return _finish("spike_recovery",
                       _refine(at, ay, wmean(SP, 0, s), wmean(SP, s, B), btime[s], w),
                       ctx, wmean(SP, 0, s))
    _, a, b, e = best_spike
    pre = med(bx[0:a])
    onset = _refine(at, ay, pre, med(bx[a:b]), btime[a], w)
    elev = [ti for ti, yi in zip(at, ay)
            if btime[a] - w <= ti < btime[b] + w and yi > pre + 0.3 * e]
    if len(elev) < 3 or (len(elev) >= 2 and elev[-1] - elev[0] < 1.5):
        return "no_change", None
    return _finish("spike_recovery", onset, ctx, pre)


def _prefix(x, bc):
    W = [0.0]
    S1 = [0.0]
    S2 = [0.0]
    for xi, ci in zip(x, bc):
        W.append(W[-1] + ci)
        S1.append(S1[-1] + ci * xi)
        S2.append(S2[-1] + ci * xi * xi)
    return W, S1, S2


def _interp(btime, sx, tq):
    if tq <= btime[0]:
        return sx[0]
    if tq >= btime[-1]:
        return sx[-1]
    for j in range(len(btime) - 1):
        if btime[j] <= tq <= btime[j + 1]:
            f = (tq - btime[j]) / max(1e-9, btime[j + 1] - btime[j])
            return sx[j] * (1 - f) + sx[j + 1] * f
    return sx[-1]


def _fwd_slope(btime, sx, j, win):
    pts = [(btime[i], sx[i]) for i in range(j, len(btime))
           if btime[i] - btime[j] <= win]
    if len(pts) < 3:
        return 0.0
    nn = len(pts)
    st = sum(p[0] for p in pts)
    stt = sum(p[0] * p[0] for p in pts)
    sv = sum(p[1] for p in pts)
    stx = sum(p[0] * p[1] for p in pts)
    det = nn * stt - st * st
    return (nn * stx - st * sv) / det if abs(det) > 1e-9 else 0.0


def _rise_onset(btime, sx, k, sl, w):
    # First bin where the slope turns up and stays up: a level-block
    # switch has a steep forward slope too, but the level behind it
    # does not keep climbing.
    thr = max(0.012, 0.4 * sl)
    win = max(7.0, 3.0 * w)
    ca = 3.0 + w
    cb = 14.0 + 2.0 * w
    for j in range(max(0, k - 3), len(btime) - 1):
        if _fwd_slope(btime, sx, j, win) < thr:
            continue
        if j + 1 < len(btime) and _fwd_slope(btime, sx, j + 1, win) < 0.5 * thr:
            continue
        cont = (_interp(btime, sx, btime[j] + cb)
                - _interp(btime, sx, btime[j] + ca)) / (cb - ca)
        if cont < 0.5 * sl:
            continue
        return btime[j]
    return btime[k]


def _refine(ft, fy, pre, post, tb, w):
    # Onset as the midpoint between the last pre-level reading and the
    # first post-level reading near the detected boundary; a gap puts
    # it inside the gap, as the brief allows.
    span = max(6.0, 2.0 * w)
    lo = hi = None
    tol = 0.35 * (abs(post - pre) + 0.2)
    for ti, yi in zip(ft, fy):
        if tb - span <= ti <= tb and abs(yi - pre) < tol:
            lo = ti
        if tb <= ti <= tb + span and abs(yi - post) < tol and hi is None:
            hi = ti
    if lo is not None and hi is not None and hi > lo:
        return 0.5 * (lo + hi)
    return tb


def _finish(label, onset, ctx, pre):
    at = ctx["at"]
    ay = ctx["ay"]
    pre_ts = [x for x in at if x < onset]
    post_ts = [x for x in at if x >= onset]
    ok_pre = len(pre_ts) >= 6 and len(pre_ts) >= 2 \
        and pre_ts[-1] - pre_ts[0] >= 10.0
    ok_post = len(post_ts) >= 7 and len(post_ts) >= 2 \
        and post_ts[-1] - post_ts[0] >= 14.0
    if not (ok_pre and ok_post):
        # A departure that decayed back to baseline is a transient,
        # not a late change; a return to an earlier high level is a
        # regime return, not a new step. Both are no_change.
        if len(post_ts) >= 2:
            tail = [yi for ti, yi in zip(at, ay) if ti >= post_ts[-1] - 3.0]
            if tail and abs(med(tail) - pre) <= 0.15:
                return "no_change", None
        q = ctx["B"] // 4
        early = ctx["wmean"](0, q)
        post_y = [yi for ti, yi in zip(at, ay) if ti >= onset]
        if post_y and abs(med(post_y) - early) <= 0.12 \
                and abs(med(post_y) - pre) >= 0.2:
            return "no_change", None
        return "insufficient_data", None
    onset = max(at[0], min(at[-1], onset))
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.load(fh)
        t = [float(x) for x in case["timestamps"]]
        v = [float(x) for x in case["values"]]
        label, onset = classify(t, v)
        out = {"label": label,
               "onset_time": None if onset is None else round(float(onset), 4)}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
