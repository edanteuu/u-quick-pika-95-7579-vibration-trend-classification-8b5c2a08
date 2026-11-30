import json, math, os


def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def quad_fit(ts, ys):
    # Least-squares y = a + b*u + c*u^2 with u = t - t0. Returns (a, b, c, t0).
    n = len(ts)
    t0 = ts[0]
    u = [t - t0 for t in ts]
    s0 = float(n)
    s1 = sum(u)
    s2 = sum(x * x for x in u)
    s3 = sum(x ** 3 for x in u)
    s4 = sum(x ** 4 for x in u)
    t0s = sum(ys)
    t1 = sum(x * y for x, y in zip(u, ys))
    t2 = sum(x * x * y for x, y in zip(u, ys))
    a = [[s0, s1, s2, t0s], [s1, s2, s3, t1], [s2, s3, s4, t2]]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-12:
            return None
        a[col], a[piv] = a[piv], a[col]
        for r in range(3):
            if r != col:
                f = a[r][col] / a[col][col]
                for k in range(col, 4):
                    a[r][k] -= f * a[col][k]
    return a[0][3] / a[0][0], a[1][3] / a[1][1], a[2][3] / a[2][2], t0


def quad_root_onset(fit, base, t_lo, t_hi):
    # Largest root of the fitted quadratic at y = base, within [t_lo, t_hi].
    a, b, c, t0 = fit
    A, B, C = c, b, a - base
    roots = []
    if abs(A) < 1e-12:
        if abs(B) < 1e-12:
            return None
        roots = [-C / B]
    else:
        disc = B * B - 4 * A * C
        if disc < 0:
            return None
        sq = math.sqrt(disc)
        roots = [(-B - sq) / (2 * A), (-B + sq) / (2 * A)]
    cands = [r + t0 for r in roots if t_lo - 1e-9 <= r + t0 <= t_hi + 1e-9]
    if not cands:
        return None
    return max(cands)


def interp_cross(at, av, level):
    # First time the series reaches level, linearly interpolated. None if never.
    for i in range(len(at)):
        if av[i] >= level:
            if i == 0:
                return at[0]
            x0, x1 = av[i - 1], av[i]
            if x1 == x0:
                return at[i]
            f = (level - x0) / (x1 - x0)
            f = min(1.0, max(0.0, f))
            return at[i - 1] + f * (at[i] - at[i - 1])
    return None


def classify(ts, vs):
    lg = [math.log10(v) for v in vs]
    # 1. Floor split: largest gap in sorted log values.
    s = sorted(lg)
    bi = max(range(len(s) - 1), key=lambda j: s[j + 1] - s[j])
    gap = s[bi + 1] - s[bi]
    if gap >= 0.15 and s[bi] <= -0.7:
        act = [(t, x) for t, x in zip(ts, lg) if x > s[bi]]
    else:
        act = list(zip(ts, lg))
    n = len(act)
    # 2. Rules A / B: too few active readings, or too short an active span.
    if n < 15 or (act[-1][0] - act[0][0]) < 14:
        return "insufficient_data", None
    at = [p[0] for p in act]
    ax = [p[1] for p in act]
    # stay(): median-of-5 smoothing, robust to isolated glitches.
    stay = [med(ax[max(0, i - 2):min(n, i + 3)]) for i in range(n)]
    # 3. Sixteen equal-time bins over the active span; bin value is the
    # median log level, bin time the median timestamp in the bin.
    nb = min(16, n)
    bins = []
    t0, t1 = at[0], at[-1]
    w = (t1 - t0) / nb if nb else 1.0
    for k in range(nb):
        lo_t = t0 + k * w
        hi_t = t0 + (k + 1) * w if k < nb - 1 else t1 + 1e-9
        idx = [j for j in range(n) if lo_t <= at[j] < hi_t]
        if not idx:
            continue
        bins.append((med([at[j] for j in idx]), med([ax[j] for j in idx])))
    by = [b[1] for b in bins]
    base = med(by[:3])
    end = med(by[-3:])
    peak = max(by)
    diffs = [by[i + 1] - by[i] for i in range(len(by) - 1)]
    md = med(diffs)
    sig = med([abs(d - md) for d in diffs])
    maxjump = max((abs(d) for d in diffs), default=0.0)
    # 4. Change gate.
    gate = (peak - base) > max(0.08, 4 * sig) or ((end - base) > 0.04 and maxjump > 0.035)
    if not gate:
        return "no_change", None
    # 5. Elevated runs on the smoothed series. A run is a maximal run of
    # consecutive readings above half the gate level; short runs are
    # restart transients or lone glitches, not changes.
    thr = base + 0.5 * max(0.08, 4 * sig)
    runs = []
    j = 0
    while j < n:
        if stay[j] > thr:
            k = j
            while k + 1 < n and stay[k + 1] > thr:
                k += 1
            runs.append((j, k))
            j = k + 1
        else:
            j += 1
    sust = [(a, b) for a, b in runs if (b - a + 1) >= 3 and (at[b] - at[a]) >= 3]

    def tail_insufficient(a):
        # Rule C on raw readings: a departure only at the very end with
        # 2-5 elevated active readings and a tail window under 7 days.
        # Counted on raw values, not the smoothed series (smoothing smears
        # a short departure over more readings than it really has).
        if a <= 0:
            return False
        raw = sum(1 for i in range(a, n) if ax[i] > thr)
        mid = 0.5 * (at[a - 1] + at[a])
        return 2 <= raw <= 5 and (at[-1] - mid) < 7

    if not sust:
        # 6. Rule C: departure only at the very end, and no earlier
        # confirmed change.
        if runs:
            a, b = runs[-1]
            if b >= n - 2 and tail_insufficient(a):
                return "insufficient_data", None
        return "no_change", None
    # The change run: the longest sustained run (a late noise run must not
    # outrank the real change just for reaching the end).
    a, b = max(sust, key=lambda r: (at[r[1]] - at[r[0]], r[1] - r[0]))
    if b >= n - 2 and tail_insufficient(a):
        return "insufficient_data", None
    rs = at[a]
    peak2 = max([bv for bt, bv in bins if bt >= rs], default=peak)
    # 7. Shape: spike if the level recovers most of the way toward baseline.
    if (end - base) < 0.6 * (peak2 - base):
        level = base + 0.5 * (peak2 - base)
        onset = interp_cross(at[a:], stay[a:], level)
        if onset is None:
            onset = at[a]
        return "spike_recovery", onset
    # Rise vs step via t50 -> t90 on the smoothed series, from the run start.
    l50 = base + 0.5 * (end - base)
    l90 = base + 0.9 * (end - base)
    t50 = interp_cross(at[a:], stay[a:], l50)
    t90 = interp_cross(at[a:], stay[a:], l90)
    if t50 is not None and t90 is not None and (t90 - t50) >= 4:
        # Sustained rise: onset from a least-squares quadratic fit to the
        # bins above the 20% level, extrapolated back to the baseline.
        lev20 = base + 0.2 * (end - base)
        pts = [(bt, bv) for bt, bv in bins if bv > lev20]
        onset = None
        if len(pts) >= 3:
            fit = quad_fit([p[0] for p in pts], [p[1] for p in pts])
            if fit is not None:
                onset = quad_root_onset(fit, base, at[0], pts[0][0])
        if onset is None:
            onset = interp_cross(at[a:], stay[a:], lev20)
        if onset is None:
            onset = t50
        return "sustained_rise", min(max(onset, at[0]), at[-1])
    # Step: anchored half-level crossing from the run start.
    onset = interp_cross(at[a:], stay[a:], l50)
    if onset is None:
        onset = at[a]
    return "step_stable", onset


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outdir, exist_ok=True)
    for name in sorted(os.listdir(indir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(indir, name)) as f:
            d = json.loads(f.readline())
        label, onset = classify(d["timestamps"], d["values"])
        stem = name[:-3]
        with open(os.path.join(outdir, stem + ".out"), "w") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
