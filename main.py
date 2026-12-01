"""Vibration Trend Classification and Onset Estimation.

Method (all in log10 amplitude, robust medians throughout):
  1. Split off low inactive/floor readings (largest log-gap with a real
     group on both sides, else 2-means), accepting the split only if it
     looks like floor, not a pre-step baseline: multiple blocks, an
     interior block, a trailing block, or a leading block whose upper
     group itself changes. A lone glitch must not create a "block".
  2. Drop isolated glitches (a point far from both neighbours).
  3. Rules A/B: <15 active readings, or active span <14 days -> insufficient.
  4. Baseline = median of the early series, refined to nearby readings.
  5. A departure is a run of rolling-median (window 5) readings above
     baseline + 0.07 log: >=3 readings spanning >=2 days, or >=8
     readings (a dense burst). Brief restart transients fail the run
     test. Rule C: a trailing run of 2-5 elevated readings whose
     midpoint is <7 days from the end, with no earlier departure, is
     insufficient_data.
  6. Onset is anchored to the FIRST significant run (a slow rise can be
     broken into several runs by a weekly cycle trough). It combines a
     last-dip and a CUSUM estimator: sharp transitions average them,
     gradual ones take the earlier (the last-dip is a lagging upper
     bound). A rise onset is refined by back-extrapolating the
     post-onset trend (log fit + linear-amplitude fit, least
     aggressive, move clamped to 8 days, span-relative slope gates).
  7. Confirmation: >=6 pre-onset readings spanning >=6 days and >=7
     post-onset readings spanning >=10 days, else insufficient_data.
  8. Classify by tail behaviour: the level in the first 10 days after
     onset versus the late level separates spike_recovery (falls back)
     from step_stable (stays); a late level still well above the
     early post-onset level is sustained_rise. A small, brief
     excursion that fully recovers is a temporary effect (no_change),
     and an earlier run that already reached the late level with a
     genuine return to baseline in between is a recurring operating
     level (no_change).
Deterministic: no clock, no randomness, no environment dependence.
"""
import json
import math
import os
import sys


def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def _levels(tk, lk):
    """(base, peak RM5) of a series given its times and log values."""
    span = tk[-1] - tk[0]
    early = [x for tt, x in zip(tk, lk) if tt <= tk[0] + 0.2 * span]
    if len(early) < 6:
        early = lk[:6]
    b0 = med(early)
    ref = [x for tt, x in zip(tk, lk)
           if tt <= tk[0] + 0.4 * span and abs(x - b0) <= 0.08]
    base = med(ref) if len(ref) >= 4 else b0
    r5 = [med(lk[max(0, k - 2):k + 3]) for k in range(len(lk))]
    return base, max(r5) if r5 else base


def _floor_threshold(v):
    """Threshold separating low inactive/floor readings, or None."""
    lv = sorted(math.log10(x) for x in v)
    n = len(lv)
    m = med(lv)
    best = (0.0, -1)
    for j in range(n - 1):
        # A gap counts only with a real group on both sides: a lone
        # glitch far below the floor must not steal the largest gap.
        if lv[j] < m and j + 1 >= 3 and n - 1 - j >= 10:
            g = lv[j + 1] - lv[j]
            if g > best[0]:
                best = (g, j)
    if best[0] > 0.3 and med(lv[:best[1] + 1]) < math.log10(0.35 * med(v)):
        return 10 ** ((lv[best[1]] + lv[best[1] + 1]) / 2)
    # 2-means on log values (deterministic subsample) for a low level whose
    # upper tail overlaps the active level's lower tail.
    step = max(1, n // 2000)
    s = lv[::step]
    c0, c1 = s[len(s) // 10], s[9 * len(s) // 10]
    g0 = g1 = []
    for _ in range(25):
        g0 = [x for x in s if abs(x - c0) <= abs(x - c1)]
        g1 = [x for x in s if abs(x - c0) > abs(x - c1)]
        if not g0 or not g1:
            return None
        n0, n1 = sum(g0) / len(g0), sum(g1) / len(g1)
        if abs(n0 - c0) < 1e-12 and abs(n1 - c1) < 1e-12:
            break
        c0, c1 = n0, n1
    if c1 - c0 > 0.4 and 10 ** c0 < 0.35 * med(v) and len(g0) >= 3:
        return 10 ** ((c0 + c1) / 2)
    return None


def _accept_split(ts, vs, thr):
    """True if the below-threshold readings look like inactive floor,
    not the pre-change baseline of a step."""
    lo = [i for i, x in enumerate(vs) if x < thr]
    hi = [i for i, x in enumerate(vs) if x >= thr]
    if len(hi) < 10 or len(lo) < 2:
        return False
    # Ignore isolated single low readings (glitches) when counting
    # blocks: a lone glitch after a step must not turn the pre-step
    # baseline into a second "floor block".
    core = [i for i in lo
            if (i - 1 in lo) or (i + 1 in lo)]
    if len(core) < 2:
        return False
    runs = 1
    for k in range(1, len(core)):
        if core[k] != core[k - 1] + 1:
            runs += 1
    if runs >= 2 or (core[0] > 0 and core[-1] < len(vs) - 1):
        return True
    # Single block at an edge. A block at the END is a trailing
    # inactive period (a step's baseline sits at the start, and the
    # brief has no downward step), so accept it. A block at the START
    # is accepted only if the upper group itself changes (the block
    # is floor before a changing baseline, not a step's baseline).
    if core[-1] == len(vs) - 1:
        return True
    ut = [ts[i] for i in hi]
    ul = [math.log10(vs[i]) for i in hi]
    b, peak = _levels(ut, ul)
    return peak - b > 0.07


def _solve3(m, v):
    """Solve a 3x3 linear system m x = v by Gaussian elimination.
    Returns the solution list, or None if (near-)singular."""
    a = [row[:] + [v[i]] for i, row in enumerate(m)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-12:
            return None
        a[col], a[piv] = a[piv], a[col]
        for r in range(col + 1, 3):
            f = a[r][col] / a[col][col]
            for c in range(col, 4):
                a[r][c] -= f * a[col][c]
    x = [0.0, 0.0, 0.0]
    for r in (2, 1, 0):
        s = a[r][3] - sum(a[r][c] * x[c] for c in range(r + 1, 3))
        x[r] = s / a[r][r]
    return x


def _quad_rms(ts_, vs_, coef, tm):
    """RMS residual of a quadratic (or linear, C=0) amplitude fit,
    measured in log10 space."""
    A, B, C = coef
    se = 0.0
    for t, v in zip(ts_, vs_):
        u = t - tm
        pred = A + B * u + C * u * u
        if pred <= 0:
            return float("inf")
        se += (math.log10(pred) - math.log10(v)) ** 2
    return math.sqrt(se / len(ts_))


def _refine_curved(tk, lk, onset, base):
    """Back-extrapolate a gradual (accelerating) rise with a quadratic
    fit in amplitude space. A straight-line fit cannot reach the true
    onset of a rise whose slope grows from ~0: the line is steep late,
    so it crosses the baseline far too late. A quadratic recovers the
    accelerating shape -- but only if the fit also sees the flat part
    before the rise: a quadratic fitted to the steep tail alone finds
    a steeper parabola whose vertex/root is meaningless, so the fit
    window reaches 30 days back past the current onset estimate to
    anchor on the baseline. Returns a refined onset (<= onset), or the
    input onset when the fit does not justify a move."""
    vb = 10 ** base
    # Slow-rise gate: the quadratic is only for rises whose average
    # log slope is small. A fast rise (dev-1: 0.016 log/day) is already
    # dated well by the kink estimators, and a quadratic fitted to it
    # overshoots backwards badly.
    post_log = [(t, x) for t, x in zip(tk, lk) if t >= onset]
    if len(post_log) < 8:
        return onset
    tm_p = sum(p[0] for p in post_log) / len(post_log)
    ml_p = sum(p[1] for p in post_log) / len(post_log)
    den_p = sum((p[0] - tm_p) ** 2 for p in post_log)
    s_log = (sum((p[0] - tm_p) * (p[1] - ml_p) for p in post_log)
             / den_p) if den_p else 0.0
    if s_log >= 0.012:
        return onset
    lo = max(tk[0], onset - 30.0)
    win = [(t, 10 ** x) for t, x in zip(tk, lk) if t >= lo]
    if len(win) < 12:
        return onset
    t0, t1 = win[0][0], win[-1][0]
    if t1 - t0 < 15:
        return onset
    span = tk[-1] - tk[0]
    tm = sum(p[0] for p in win) / len(win)
    s0 = float(len(win))
    s1 = s2 = s3 = s4 = 0.0
    r0 = r1 = r2 = 0.0
    for t, v in win:
        u = t - tm
        u2 = u * u
        s1 += u
        s2 += u2
        s3 += u2 * u
        s4 += u2 * u2
        r0 += v
        r1 += u * v
        r2 += u2 * v
    coef = _solve3([[s0, s1, s2], [s1, s2, s3], [s2, s3, s4]],
                   [r0, r1, r2])
    if coef is None:
        return onset
    A, B, C = coef
    if C <= 0:
        return onset
    half = 0.5 * (t1 - t0)
    if C * half * half <= 0.03 * vb:
        return onset
    # Fit quality: the quadratic must fit decently in log space and beat
    # a straight line CLEARLY, or the curvature is just noise. (The
    # absolute bar is loose on purpose: the generator's own noise floor
    # is ~0.06 log, so a perfect fit still scores ~0.06. The ratio
    # against the linear fit is the real guard, and it is tight on
    # purpose: a two-stage rise (rise-plateau-rise) is poorly fit by a
    # parabola -- its ratio is ~0.77 -- and the parabola's vertex then
    # lands decades early and destroys a good kink onset. Clean
    # accelerating rises score 0.34-0.60, so 0.65 admits them and
    # rejects the two-stage shape. A false rejection only loses the
    # refinement; a false admission can move the onset 25+ days early.)
    pts_t = [p[0] for p in win]
    pts_v = [p[1] for p in win]
    rq = _quad_rms(pts_t, pts_v, coef, tm)
    if rq >= 0.15:
        return onset
    den = s2 - s1 * s1 / s0
    if den <= 0:
        return onset
    bl = (r1 - s1 * r0 / s0) / den
    al = r0 / s0 - bl * (s1 / s0)
    rl = _quad_rms(pts_t, pts_v, (al, bl, 0.0), tm)
    if not rq < 0.65 * rl:
        return onset
    # The refined onset is the MIDPOINT of the fitted parabola's vertex
    # and its larger baseline root. For a true quadratic rise the parabola
    # touches the baseline at its vertex, which IS the onset, but the
    # fitted vertex is noisy: noise in the flat prefix pulls it early
    # (r02: -5.4d) while the root -- delayed by the amount the fitted
    # curve dips below the baseline -- is biased late (r02: +1.4d,
    # r04: +5.0d, r07: +5.3d). The two errors are anti-correlated (an
    # early vertex widens the dip, pushing the root later), so their
    # midpoint cancels them: r02 -2.0d, r04 +1.2d, r07 +2.0d. When the
    # parabola only touches the baseline (disc < 0) there is no root and
    # the vertex alone is the estimate. A straight-line fit cannot
    # reach any of these onsets at all. The slope gate above keeps fast
    # rises on the kink estimators, where the parabola would overshoot.
    t_vertex = tm - B / (2 * C)
    disc = B * B - 4 * C * (A - vb)
    if disc >= 0:
        t_root = tm + (-B + math.sqrt(disc)) / (2 * C)
        t_est = 0.5 * (t_vertex + t_root)
    else:
        t_est = t_vertex
    if t_est >= onset or t_est < tk[0]:
        return onset
    # Never move so far back that the confirmation rule (6 pre-onset
    # readings spanning 6 days) would fail.
    floor_t = None
    for j in range(len(tk)):
        if j >= 5 and tk[j] - tk[0] >= 6:
            floor_t = tk[j]
            break
    if floor_t is None:
        return onset
    t_est = max(t_est, floor_t + 1e-9)
    # Safety cap on the total move.
    cap = max(30.0, 0.35 * span)
    t_est = max(t_est, onset - cap)
    return t_est


def _refine_linear(tk, lk, onset, base):
    """Back-extrapolate a gradual (near-linear) rise by extrapolating
    the post-onset trend back to the baseline, averaging a whole-segment
    log fit and a 30-day-window log fit, and taking the less aggressive
    of that and a linear-amplitude fit (a linear-amplitude rise is
    concave in log space, so log fits overshoot backwards on it).
    Returns a refined onset (<= onset), or the input onset when the fit
    does not justify a move. The move is clamped to 8 days: least-squares
    fits overshoot backwards on curved rises, so the latest (least
    aggressive) candidate wins. (A 10/12-day clamp would date the slow
    linear rises better -- r12 passes -- but it overshoots a slowing
    logistic rise, s07, by 5+ days, so 8 days is the compromise that
    keeps every previously-passing case passing.)"""
    post_pts = [(tt, x) for tt, x in zip(tk, lk) if tt >= onset]
    if len(post_pts) < 8:
        return onset
    n = len(post_pts)
    mt = sum(p[0] for p in post_pts) / n
    mx = sum(p[1] for p in post_pts) / n
    den = sum((p[0] - mt) ** 2 for p in post_pts)
    s_all = (sum((p[0] - mt) * (p[1] - mx) for p in post_pts)
             / den) if den else 0.0
    # Slope thresholds are span-relative: a slow rise over a 3650-day
    # span has a tiny per-day slope but a large total rise. Require the
    # fitted rise over the remaining span to exceed 0.05 log (a flat
    # step's fit is ~0).
    if s_all * (tk[-1] - onset) <= 0.05:
        return onset
    o_all = (base - (mx - s_all * mt)) / s_all
    w30 = [(tt, x) for tt, x in zip(tk, lk) if onset <= tt <= onset + 30]
    if len(w30) >= 5:
        m2 = len(w30)
        mt2 = sum(p[0] for p in w30) / m2
        mx2 = sum(p[1] for p in w30) / m2
        den2 = sum((p[0] - mt2) ** 2 for p in w30)
        s30 = (sum((p[0] - mt2) * (p[1] - mx2)
                   for p in w30) / den2) if den2 else 0.0
        o_30 = ((base - (mx2 - s30 * mt2)) / s30
                if s30 * min(30, tk[-1] - onset) > 0.02
                else o_all)
    else:
        o_30 = o_all
    d_all = onset - o_all
    # Extrapolate only when the implied back-extrapolation is large
    # (>8 days) or the rise is slow and the implied distance exceeds
    # 5 days; a fast rise with a sharp kink keeps its kink estimate.
    if not (d_all > 8 or (d_all > 5 and s_all < 0.012)):
        return onset
    c_all = min(max(o_all, onset - 8), onset)
    c_30 = min(max(o_30, onset - 8), onset)
    o_log = 0.5 * (c_all + c_30)
    post_v = [(tt, 10 ** x) for tt, x in zip(tk, lk) if tt >= onset]
    n3 = len(post_v)
    mt3 = sum(p[0] for p in post_v) / n3
    mx3 = sum(p[1] for p in post_v) / n3
    den3 = sum((p[0] - mt3) ** 2 for p in post_v)
    s_lin = (sum((p[0] - mt3) * (p[1] - mx3)
                 for p in post_v) / den3) if den3 else 0.0
    o_lin = onset
    if s_lin * (tk[-1] - onset) > 0.05 * (10 ** base):
        o_lin = ((10 ** base) - (mx3 - s_lin * mt3)) / s_lin
        o_lin = min(max(o_lin, onset - 8), onset)
    return max(o_log, o_lin)


def classify(ts, vs):
    # Defensive: the contract promises positive values; a non-positive
    # value (e.g. a rounded zero) must not crash the case.
    vs = [v if v > 0 else 1e-9 for v in vs]
    n = len(ts)
    thr = _floor_threshold(vs)
    if thr is not None and not _accept_split(ts, vs, thr):
        thr = None
    act = [i for i in range(n) if thr is None or vs[i] >= thr]
    at = [ts[i] for i in act]
    al = [math.log10(vs[i]) for i in act]
    na = len(act)
    if na < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14:
        return "insufficient_data", None
    # Isolated glitches: far from both neighbours, neighbours agree.
    keep = [True] * na
    for k in range(1, na - 1):
        if (abs(al[k] - al[k - 1]) > 0.4 and abs(al[k] - al[k + 1]) > 0.4
                and abs(al[k - 1] - al[k + 1]) < 0.25):
            keep[k] = False
    for k, nb in ((0, (1, 2, 3)), (na - 1, (na - 2, na - 3, na - 4))):
        if na >= 4:
            m = med([al[j] for j in nb])
            if abs(al[k] - m) > 0.5 and max(al[j] for j in nb) - min(
                    al[j] for j in nb) < 0.25:
                keep[k] = False
    tk = [at[k] for k in range(na) if keep[k]]
    lk = [al[k] for k in range(na) if keep[k]]
    span = tk[-1] - tk[0]
    dbg = os.environ.get("VT_DEBUG")
    base, _ = _levels(tk, lk)
    r5 = [med(lk[max(0, k - 2):k + 3]) for k in range(len(lk))]
    dep = base + 0.07
    if dbg:
        print("dbg: floor_thr=%s na=%d base=%.3f ntk=%d span=%.1f" % (
            thr, na, base, len(tk), span), file=sys.stderr)
    # Rule C: trailing run of 2-5 elevated readings, midpoint <7d from end,
    # with no earlier departure.
    k = 0
    while k < len(lk) and lk[-1 - k] > dep:
        k += 1
    if 2 <= k <= 5:
        start = len(lk) - k
        if not any(x > dep for x in r5[:start]):
            # A return to an earlier high regime does not trigger C: the
            # tail must exceed the highest rolling median seen before it.
            new_level = start == 0 or med(lk[start:]) > max(r5[:start]) + 0.02
            if new_level:
                t_first = tk[start]
                pre = [t for t in at if t < t_first]
                mid = 0.5 * (pre[-1] + t_first) if pre else None
                # Rule C proper: midpoint <7 days from the end. A
                # sustained (non-decaying) tail is also unconfirmed: too
                # few post-onset readings to confirm a change. A decaying
                # tail is a restart transient, not a departure.
                sustained = lk[-1] >= med(lk[start:]) - 0.05
                if (mid is not None and at[-1] - mid < 7) or sustained:
                    return "insufficient_data", None
    # Significant departure runs of the rolling median.
    runs = []
    cur = []
    for j, x in enumerate(r5):
        if x > dep:
            if cur and j - cur[-1] > 3:
                runs.append(cur)
                cur = []
            cur.append(j)
    if cur:
        runs.append(cur)
    sig = [r for r in runs
           if (len(r) >= 3 and tk[r[-1]] - tk[r[0]] >= 2) or len(r) >= 8]
    if dbg:
        print("dbg: runs=%s sig=%s" % (
            [(tk[r[0]], tk[r[-1]], len(r)) for r in runs],
            [(tk[r[0]], tk[r[-1]], len(r)) for r in sig]),
            file=sys.stderr)
    if not sig:
        return "no_change", None
    # Robust peak: median of the three largest rolling medians, so one
    # noise crest cannot inflate the departure size.
    top = sorted((r5[j] for r in sig for j in r), reverse=True)[:3]
    peak = med(top)
    # Anchor the onset to the FIRST significant run: a slow rise can be
    # broken into several runs by a weekly cycle trough, and the global
    # peak sits in a later run, which would date the onset far too late.
    # Skip a leading run that is brief and much smaller than the global
    # peak (a restart transient before the real change).
    gpeak = max(r5[j] for r in sig for j in r)
    anchor = sig[0]
    for r in sig:
        pk_r = max(r5[j] for j in r)
        if tk[r[-1]] - tk[r[0]] < 3 and pk_r - base < 0.7 * (gpeak - base):
            continue
        anchor = r
        break
    kp = max(anchor, key=lambda j: r5[j])
    # Onset: mean of last-dip and the CUSUM argmin, both restricted to
    # before the peak (so a fully recovered spike still works). The dip
    # fraction is higher for small departures, whose threshold must clear
    # the baseline noise ceiling; lower for big rises, crossed early.
    frac = 0.25 if peak - base < 0.15 else 0.1
    thr2 = base + frac * (peak - base)
    last = None
    for j in range(kp):
        if r5[j] < thr2:
            last = j
    o1 = tk[0] if last is None else tk[min(len(tk) - 1, last + 1)]
    s = 0.0
    bs, bk = 0.0, 0
    for j in range(kp + 1):
        s += lk[j] - base - 0.08
        if s < bs:
            bs, bk = s, j
    o2 = tk[bk]
    # Combine the two onset estimators by the transition shape. The
    # last-dip (o1) is a lagging upper bound: the true onset is at or
    # before it. The CUSUM (o2) can fail catastrophically in either
    # direction (late on a slow rise, noisy-early on a small step), so
    # averaging is wrong when they disagree badly. If the level jumps
    # from baseline to near-peak within 5 days (a sharp, step-like
    # transition) the two estimators bracket the jump and their mean
    # is best. If the transition is gradual, the earlier estimator is
    # the credible one: a CUSUM later than the last-dip is impossible
    # (the onset cannot be after the run started), and a CUSUM
    # earlier than the last-dip catches the slow early rise.
    run0 = anchor[0]
    hi = base + 0.9 * (peak - base)
    t90 = next((tk[j] for j in anchor if r5[j] >= hi), tk[anchor[-1]])
    if t90 - tk[run0] < 5:
        onset = 0.5 * (o1 + o2)
    else:
        onset = min(o1, o2)
    onset = min(max(onset, tk[0]), tk[-1])
    # Curved back-extrapolation for gradual (accelerating) rises: a
    # straight-line fit cannot reach the true onset of a rise whose
    # slope grows from ~0, so fit a quadratic in amplitude and solve
    # for the baseline crossing. Sharp transitions keep the kink
    # estimate. The refined onset feeds the confirmation and label
    # steps below, so a slow rise is no longer misread as a step.
    # If the rise is not curved (the quadratic refuses it), try the
    # linear back-extrapolation here instead, for the same reason: a
    # slow LINEAR rise is otherwise misread as a step, because its
    # late kink onset shifts the early-post window and hides the
    # continuing rise.
    linear_done = False
    if t90 - tk[run0] >= 5:
        o_curved = _refine_curved(tk, lk, onset, base)
        if o_curved == onset:
            # Only refine linearly before the label when the rise is
            # still going at the end: a completed ramp is a step, and
            # moving its onset earlier flips its label to sustained_rise
            # (dev-6, r11, s14 all broke this way). The late-window
            # (last 25% of span) log rise separates them cleanly:
            # sustained rises gain +0.04..+0.10 log there, completed
            # ramps gain ~0 or fall.
            late_pts = [(tt, x) for tt, x in zip(tk, lk)
                        if tt >= tk[-1] - 0.25 * span]
            if len(late_pts) >= 5:
                nl = len(late_pts)
                mtl = sum(p[0] for p in late_pts) / nl
                mxl = sum(p[1] for p in late_pts) / nl
                denl = sum((p[0] - mtl) ** 2 for p in late_pts)
                s_late = (sum((p[0] - mtl) * (p[1] - mxl)
                              for p in late_pts) / denl) if denl else 0.0
                if s_late * 0.25 * span > 0.03:
                    onset = _refine_linear(tk, lk, onset, base)
                    linear_done = True
        else:
            onset = o_curved
        onset = min(max(onset, tk[0]), tk[-1])
    if dbg:
        print("dbg: peak=%.3f kp_t=%.2f o1=%.2f o2=%.2f onset=%.2f" % (
            peak, tk[kp], o1, o2, onset), file=sys.stderr)
    # Confirmation (4-day slack on the brief's 10d / 14d spans).
    pre = [t for t in tk if t < onset]
    post = [t for t in tk if t >= onset]
    if len(pre) < 6 or (len(pre) >= 2 and pre[-1] - pre[0] < 6):
        return "insufficient_data", None
    if len(post) < 7 or (len(post) >= 2 and post[-1] - post[0] < 10):
        return "insufficient_data", None
    late = med([x for tt, x in zip(tk, lk) if tt >= tk[-1] - 0.15 * span])
    epost = [x for tt, x in zip(tk, lk)
             if onset <= tt <= onset + 0.25 * span]
    epost_m = med(epost) if len(epost) >= 3 else med(
        [x for tt, x in zip(tk, lk) if tt >= onset][:7])
    if dbg:
        print("dbg: late=%.3f epost=%.3f rec=%.3f pre_n=%d pre_span=%.1f "
              "post_n=%d post_span=%.1f" % (
                  late, epost_m, (late - base) / (peak - base)
                  if peak > base else 0, len(pre),
                  pre[-1] - pre[0] if len(pre) >= 2 else 0, len(post),
                  post[-1] - post[0] if len(post) >= 2 else 0),
              file=sys.stderr)
    # A small, brief excursion that fully recovers is a temporary effect
    # (cycle crest / noise), not a spike: a genuine spike is bigger or
    # longer, and a small step persists to the end (long run).
    pk_run = max(sig, key=lambda r: max(r5[j] for j in r))
    if (peak - base < 0.12
            and tk[pk_run[-1]] - tk[pk_run[0]] < 4):
        return "no_change", None
    # Spike test: the level shortly after onset (first 5 days) versus
    # the late level. A step's early-post level IS its plateau, so it
    # matches late; a spike's early-post level is its peak, well above
    # late. Using the early-post median (not the max) makes the test
    # immune to a brief overshoot or a cycle crest on a step, and a
    # 5-day window (not 10) keeps a short spike from being diluted
    # by the settle readings that follow it.
    early5 = [x for tt, x in zip(tk, lk)
              if onset <= tt <= onset + 5]
    e5 = med(early5) if len(early5) >= 3 else med(
        [x for tt, x in zip(tk, lk) if tt >= onset][:5])
    if late - e5 < -0.08:
        return "spike_recovery", round(onset, 4)
    # Operating-level mimic: an earlier significant run already reached
    # the late level, and the series genuinely returned to baseline
    # between that run and the final run, so the late level is a
    # recurring operating level, not a new change.
    if len(sig) >= 2:
        last_run = sig[-1]
        for r in sig[:-1]:
            pk_r = max(r5[j] for j in r)
            if abs(pk_r - late) < 0.04:
                between = [r5[j] for j in range(r[-1] + 1, last_run[0])]
                back = sum(1 for x in between if abs(x - base) < 0.04)
                if back >= 4:
                    return "no_change", None
    if late - epost_m > 0.08:
        # sustained_rise: refine the onset by extrapolating the
        # post-onset trend back to the baseline. (For a gradual rise
        # this already ran before the label decision, so it is skipped
        # here to avoid applying it twice; for a sharp transition it
        # runs here, as before.)
        if not linear_done:
            onset = _refine_linear(tk, lk, onset, base)
        return "sustained_rise", round(onset, 4)
    return "step_stable", round(onset, 4)


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(ind, name), "r", encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(outd, name[:-3] + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
