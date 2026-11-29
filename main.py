"""Vibration trend classification and onset estimation.

Reads each .in file in MAKEFUN_INPUT_DIR (default /input) and writes the
matching .out file in MAKEFUN_OUTPUT_DIR (default /output).  Standard
library only, deterministic, O(n log n).

Log10 space, robust medians throughout:
  1. Split off low inactive-floor readings with 1-D 2-means (validated:
     the low cluster must be small in value, have >= 3 readings, and
     sit far below the active cluster); a large log gap is the fallback.
  2. Rules A/B on the active readings (count < 15, span < 14 days).
  3. Binned baseline curve; the baseline is the median of the first
     three bins.  A two-line (kink) scan with an F-test finds the
     change; a direct elevation gate (peak several bin-scatters above
     the baseline) catches short spikes and slow rises the F-test
     misses.  The change start is the earliest of the kink start and
     the curve's own half-level rise.
  4. Shape from the post-change readings: a return toward the baseline
     is a spike; a jump that takes days to climb from 10% to 90% of
     its level is a rise; anything else that holds its level is a
     step.  Brief transients are ignored.
  5. Rule C: a departure only at the very end with 2-5 elevated
     readings inside 7 days is insufficient data.
  6. Onset: half-level crossing for step/spike; for a rise, a
     quadratic fit to the binned curve extrapolated back to the
     baseline (a threshold crossing from the change start as fallback).
"""
import json
import math
import os

IN_DIR = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
OUT_DIR = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")


def med(a):
    a = sorted(a)
    n = len(a)
    m = n // 2
    return a[m] if n % 2 else 0.5 * (a[m - 1] + a[m])


def fit_line(xs, ys, ws):
    """Weighted least squares y = a + b*x; returns (a, b, sse)."""
    sw = sum(ws)
    if sw <= 0 or len(xs) < 2:
        return None
    mx = sum(w * x for w, x in zip(ws, xs)) / sw
    my = sum(w * y for w, y in zip(ws, ys)) / sw
    sxx = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
    if sxx <= 0:
        return (my, 0.0, sum(w * (y - my) ** 2 for w, y in zip(ws, ys)))
    sxy = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys))
    b = sxy / sxx
    a = my - b * mx
    return (a, b, sum(w * (yy - a - b * xx) ** 2 for w, xx, yy in zip(ws, xs, ys)))


def floor_split(t, y):
    """Return the active indices (floor readings removed)."""
    n = len(y)
    s = sorted(y)
    c1 = s[max(0, n // 10 - 1)]
    c2 = s[min(n - 1, 9 * n // 10)]
    for _ in range(50):
        a = [v for v in y if abs(v - c1) <= abs(v - c2)]
        b = [v for v in y if abs(v - c1) > abs(v - c2)]
        if not a or not b:
            break
        n1 = sum(a) / len(a)
        n2 = sum(b) / len(b)
        if abs(n1 - c1) < 1e-12 and abs(n2 - c2) < 1e-12:
            c1, c2 = n1, n2
            break
        c1, c2 = n1, n2
    lo, hi = min(c1, c2), max(c1, c2)
    cut = (lo + hi) / 2.0
    low = [v for v in y if v <= cut]
    if len(low) >= 3 and max(low) <= math.log10(0.2) and hi - lo >= 0.4:
        return [j for j in range(n) if y[j] > cut]
    # fallback: largest log gap below the median
    m0 = med(y)
    best_gap = 0.0
    best_i = -1
    for i in range(n - 1):
        if s[i] >= m0:
            break
        g = s[i + 1] - s[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    if best_i >= 0 and best_gap >= 0.65 and best_i + 1 >= 3:
        cut = s[best_i]
        return [j for j in range(n) if y[j] > cut]
    return list(range(n))


def tail_run(ta, ya, thr):
    """Indices of the contiguous elevated run at the series end.

    One lone dip inside the run is tolerated (a single glitch must not
    break an otherwise clear tail), but the last reading itself must be
    elevated: a tail that has already decayed is a transient, not a
    departure.
    """
    na = len(ya)
    run = []
    dips = 0
    j = na - 1
    while j >= 0:
        if ya[j] > thr:
            run.append(j)
            j -= 1
        elif dips == 0 and run:
            dips += 1
            j -= 1
        else:
            break
    run.reverse()
    return run


def rule_c_check(ta, ya, b0, thr):
    """True if the series ends with a rule-C departure: the last few
    readings are elevated, 2-5 of them, the last active reading less
    than 7 days after the midpoint between the last pre-departure
    reading and the first elevated one, and no earlier sustained
    elevation of comparable size (an earlier confirmed change is
    classified as such instead).  The elevation is measured against
    half the tail's own peak, so a wandering bump just before the tail
    does not inflate the count."""
    na = len(ya)
    if na < 2:
        return False
    peak_tail = max(ya[max(0, na - 6):])
    if peak_tail - b0 <= 2.0 * thr:
        return False
    half = b0 + 0.5 * (peak_tail - b0)
    run = tail_run(ta, ya, half)
    if not 2 <= len(run) <= 5:
        return False
    fe = run[0]
    if fe == 0:
        return False
    mid = 0.5 * (ta[fe - 1] + ta[fe])
    if ta[-1] - mid >= 7.0:
        return False
    earlier = [j for j in range(fe) if ya[j] > half]
    if len(earlier) >= 4 and ta[earlier[-1]] - ta[earlier[0]] >= 7.0:
        return False
    return True


def classify(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]
    act = floor_split(t, y)
    ta = [t[j] for j in act]
    ya = [y[j] for j in act]

    # ---- rules A / B
    na = len(ta)
    if na < 15 or ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # ---- binned curve
    span = ta[-1] - ta[0]
    bw = min(8.0, max(2.5, span / 18.0))
    nb = int(span / bw) + 1
    bins = [[] for _ in range(nb)]
    for j in range(na):
        k = int((ta[j] - ta[0]) / bw)
        bins[min(k, nb - 1)].append(ya[j])
    bm = []
    for k in range(nb):
        if bins[k]:
            bm.append((ta[0] + (k + 0.5) * bw, med(bins[k]), len(bins[k])))
    m = len(bm)
    if m < 4:
        return "no_change", None
    xs = [b[0] for b in bm]
    ys = [b[1] for b in bm]
    ws = [b[2] for b in bm]

    # baseline from the first three bins (a change can only raise the
    # level, so the start of the series is the baseline), and the
    # per-bin scatter from first differences of the bin medians.
    b0 = med(ys[:3])
    d = [ys[i + 1] - ys[i] for i in range(m - 1)]
    sig_bin = 0.02
    if d:
        sig_bin = max(0.01, 1.4826 * med([abs(x - med(d)) for x in d]) / math.sqrt(2.0))
    peak = max(ys)

    # ---- two-line kink scan over the bins
    one = fit_line(xs, ys, ws)
    sse0 = one[2] if one else 0.0
    best = None
    for c in range(3, m - 2):
        f1 = fit_line(xs[:c], ys[:c], ws[:c])
        f2 = fit_line(xs[c:], ys[c:], ws[c:])
        if f1 is None or f2 is None:
            continue
        sse = f1[2] + f2[2]
        if best is None or sse < best[0]:
            best = (sse, c, f1, f2)
    kink_c = None
    if best is not None:
        sse1, c, (a1, b1, _), (a2, b2, _) = best
        dof = max(1, m - 4)
        fstat = ((sse0 - sse1) / 2.0) / (sse1 / dof) if sse1 > 0 else 999.0
        if fstat >= 10.0:
            kink_c = c

    # ---- direct elevation gate: a short spike moves only a few bins and
    # a slow rise bends rather than kinks, so the F-test misses both.
    # A real change stands several bin-scatters above the baseline.
    if kink_c is None and peak - b0 <= max(0.08, 5.0 * sig_bin):
        return rule_c_or_flat(ta, ya)

    # change start: the earliest of the kink start and the curve's own
    # half-level rise (walking back from the peak bin).  An early start
    # is harmless -- the onset estimators search forward from it -- while
    # a late one would miss the crossing entirely.
    tk = None
    if kink_c is not None:
        tk = bm[kink_c][0] - bw / 2.0  # start of the first post-kink bin
    thr = b0 + 0.5 * (peak - b0)
    pi = ys.index(peak)
    i0 = pi
    while i0 > 0 and ys[i0 - 1] > thr:
        i0 -= 1
    tk_curve = xs[i0] - bw / 2.0
    tk = tk_curve if tk is None else min(tk, tk_curve)

    # ---- rule C: a departure only at the very end
    if rule_c_check(ta, ya, b0, max(0.08, 4.0 * sig_bin)):
        return "insufficient_data", None

    # ---- shape from the post-change curve
    post = [b for b in bm if b[0] >= tk]
    if not post:
        return "no_change", None
    peak = max(b[1] for b in post)
    if peak - b0 <= 0.05:
        return rule_c_or_flat(ta, ya)
    post_idx = [j for j in range(na) if ta[j] >= tk]
    if not post_idx:
        return "no_change", None
    # a brief bump is a transient, not a confirmed change: the elevation
    # must span at least 3 days over at least 3 readings
    elev_idx = [j for j in post_idx if ya[j] > b0 + 0.5 * (peak - b0)]
    if len(elev_idx) < 3 or ta[elev_idx[-1]] - ta[elev_idx[0]] < 3.0:
        return "no_change", None
    end_level = med([b[1] for b in post[-3:]])
    # first level after the change settles: the first bins at or after
    # the curve's own half-level rise (the kink start can precede the
    # change, which would drag this down and fake a rise)
    first_bins = [b for b in bm if b[0] >= tk_curve]
    first_level = med([b[1] for b in first_bins[:3]]) if first_bins else post[0][1]
    # a change needs a real post-change group (the brief's confirmation
    # criteria); a stub of a few readings is not one
    fe = next((j for j in post_idx if ya[j] > b0 + 0.5 * (peak - b0)), na - 1)
    if na - fe < 4 or ta[-1] - ta[fe] < 5.0:
        return "no_change", None
    # spike: the level returns toward the baseline (a partial recovery
    # still counts: the dev spike keeps ~half its peak at the end)
    if end_level - b0 < 0.6 * (peak - b0):
        hi_n = sum(1 for j in post_idx if ya[j] > b0 + 0.5 * (peak - b0))
        if hi_n >= 3:
            return "spike_recovery", half_level_onset(ta, ya, b0, peak, tk)
    # rise: still climbing through the post-change window.  A step jumps
    # from baseline to plateau in a day or two, while a rise takes
    # days to climb from 10% to 90% of its peak -- so measure the
    # transition time on the readings, requiring the level to stay
    # above each threshold (a noise dip does not count).
    def _stay_time(thr):
        for i in range(len(post_idx)):
            j = post_idx[i]
            if ya[j] > thr and len(post_idx) - i >= 5:
                nxt = [ya[post_idx[k]] for k in range(i, min(len(post_idx), i + 5))]
                if med(nxt) > thr:
                    return ta[j]
        return None
    t10 = _stay_time(b0 + max(0.1 * (end_level - b0), 2.5 * sig_bin))
    t90 = _stay_time(b0 + 0.9 * (end_level - b0))
    if t10 is not None and t90 is not None and t90 - t10 >= 5.0:
        qo = quad_onset(bm, b0, tk, tk_curve)
        if qo is not None:
            return "sustained_rise", qo
        return "sustained_rise", rise_onset(ta, ya, b0, sig_bin, tk)
    return "step_stable", half_level_onset(ta, ya, b0, peak, tk)


def quad_onset(bm, b0, tk, hi):
    """Onset of a rise: fit a quadratic to the binned curve from the
    change start and extrapolate it back to the baseline.  A quadratic
    captures a linear, accelerating or saturating rise, so the root
    lands near the true onset where a threshold crossing is late (an
    accelerating rise stays near the baseline for days).  The onset is
    the crossing where the curve is rising; if the fitted curve never
    reaches the baseline (it bottoms out above it) the vertex is the
    onset for a convex rise.  Returns None when the fit has no usable
    root in range."""
    xs = [b[0] for b in bm if b[0] >= tk]
    ys = [b[1] for b in bm if b[0] >= tk]
    ws = [b[2] for b in bm if b[0] >= tk]
    if len(xs) < 5:
        return None
    # centre x for a well-conditioned fit
    x0 = 0.5 * (xs[0] + xs[-1])
    us = [x - x0 for x in xs]
    S = [0.0] * 5
    T = [0.0] * 3
    for u, y, w in zip(us, ys, ws):
        p = 1.0
        for k in range(5):
            S[k] += w * p
            if k < 3:
                T[k] += w * y * p
            p *= u
    A = [[S[0], S[1], S[2]], [S[1], S[2], S[3]], [S[2], S[3], S[4]]]
    for i in range(3):
        piv = max(range(i, 3), key=lambda r: abs(A[r][i]))
        if abs(A[piv][i]) < 1e-12:
            return None
        A[i], A[piv] = A[piv], A[i]
        T[i], T[piv] = T[piv], T[i]
        for r in range(i + 1, 3):
            f = A[r][i] / A[i][i]
            for k in range(i, 3):
                A[r][k] -= f * A[i][k]
            T[r] -= f * T[i]
    coef = [0.0] * 3
    for i in range(2, -1, -1):
        coef[i] = (T[i] - sum(A[i][k] * coef[k] for k in range(i + 1, 3))) / A[i][i]
    a, b, c = coef[0], coef[1], coef[2]
    lo = bm[0][0]
    if abs(c) < 1e-12:
        if abs(b) < 1e-12:
            return None
        r = (b0 - a) / b + x0
        return round(r, 4) if lo <= r <= hi else None
    disc = b * b - 4.0 * c * (a - b0)
    if disc >= 0:
        sq = math.sqrt(disc)
        roots = [(-b - sq) / (2.0 * c) + x0, (-b + sq) / (2.0 * c) + x0]
        # the onset is the crossing where the curve is rising
        rising = [r for r in roots
                  if lo <= r <= hi and b + 2.0 * c * (r - x0) > 0]
        if rising:
            return round(min(rising), 4)
        return None
    # no crossing: a convex curve bottoms out above the baseline, so
    # the vertex is where it leaves the baseline
    if c > 0:
        r = -b / (2.0 * c) + x0
        return round(r, 4) if lo <= r <= hi else None
    return None




def half_level_onset(ta, ya, b0, peak, tk):
    """First sustained crossing of the half level, near the kink."""
    na = len(ta)
    half = b0 + 0.5 * (peak - b0)
    for j in range(na):
        if ta[j] < tk - 15.0:
            continue
        if ta[j] > tk + 20.0:
            break
        if ya[j] > half:
            nxt = ya[max(0, j - 2):j + 3]
            if len(nxt) >= 3 and med(nxt) > half:
                if j == 0:
                    return round(ta[0], 4)
                return round(0.5 * (ta[j - 1] + ta[j]), 4)
    return round(min(max(tk, ta[0]), ta[-1]), 4)


def rise_onset(ta, ya, b0, sig_pre, tk):
    """First sustained crossing of b0 + 1.5 * pre-kink scatter, from tk on."""
    na = len(ta)
    thr = max(0.04, 1.5 * sig_pre)
    for j in range(na):
        if ta[j] < tk:
            continue
        if ta[j] > tk + 25.0:
            break
        if ya[j] > b0 + thr:
            nxt = ya[max(0, j - 2):j + 3]
            if len(nxt) >= 3 and med(nxt) > b0 + thr:
                if j == 0:
                    return round(ta[0], 4)
                return round(0.5 * (ta[j - 1] + ta[j]), 4)
    return round(min(max(tk, ta[0]), ta[-1]), 4)


def rule_c_or_flat(ta, ya):
    """No significant kink: a late elevated tail is rule C, else flat."""
    na = len(ta)
    srt = sorted(ya)
    b0 = med(srt[: max(1, (2 * na) // 5)])
    # scale from the lower half's spread
    lo = srt[: na // 2]
    sig = 1.4826 * med([abs(x - b0) for x in lo]) if lo else 0.02
    thr = min(0.15, max(0.08, 3.5 * sig))
    if rule_c_check(ta, ya, b0, thr):
        return "insufficient_data", None
    return "no_change", None




def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    for name in sorted(os.listdir(IN_DIR)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(IN_DIR, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        t = data["timestamps"]
        v = data["values"]
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        if label in ("sustained_rise", "step_stable", "spike_recovery"):
            if onset is None:
                onset = round(t[0], 4)
            onset = min(max(onset, t[0]), t[-1])
        else:
            onset = None
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(OUT_DIR, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
