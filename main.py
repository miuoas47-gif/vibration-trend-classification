"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...elapsed days...], "values": [...positive amplitudes...]}
and writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output)
with the same stem: {"label": ..., "onset_time": ...}.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Analysis is done in log10 space, where the
multiplicative vibration levels become additive shifts.

Method
------
1. Floor readings: inactive periods log readings far below the operating
   level.  The largest gap in the sorted log-values splits the low
   cluster off when it is a minority and either interleaved in time with
   the rest (floor readings recur through the series) or separated by at
   least 1 dex in level (a long inactive stretch).
2. Glitches: an isolated reading far from the median of its neighbours
   (both sides back near that median) is a sensor glitch.  Glitches keep
   their timestamps for the data rules but not their values.
3. Rules A/B: fewer than 15 active readings, or an active span under
   14 days, is insufficient_data whatever the shape.
4. Change-point search on a 7-reading rolling median: a step model (two
   means) and a broken-line model (a slope change) are scored with
   prefix sums.  The shape of the smoothed trajectory decides the label:
   a level that falls back most of the way toward the baseline is a
   spike, one that keeps climbing is a sustained rise, otherwise a step.
5. Onset: for a step or a spike, the persistent jump - the split whose
   level stays shifted in a delayed window, so a brief restart
   transient does not win.  For a sustained rise, the first sustained
   local-slope crossing after the broken-line split.
6. A departure with too few post-onset readings or too short a
   post-onset span is insufficient_data, unless the tail decayed back
   to baseline, which is a transient (no_change).
"""

import json
import math
import os
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def rolling_median(y, w):
    """Centred rolling median with a shrinking window at the edges."""
    n = len(y)
    half = w // 2
    out = []
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        out.append(median(y[lo:hi]))
    return out


def prefix_sums(xs):
    s = [0.0]
    for x in xs:
        s.append(s[-1] + x)
    return s


def seg_sse(s1, s2, a, b):
    """Sum of squared errors of a flat fit on xs[a:b] from prefix sums."""
    n = b - a
    if n <= 0:
        return 0.0
    t1 = s1[b] - s1[a]
    t2 = s2[b] - s2[a]
    v = t2 - t1 * t1 / n
    return v if v > 0.0 else 0.0


def floor_flags(ts, y):
    """Flag inactive floor readings: the low cluster split off by the
    largest gap in the sorted log-values, when it is a minority and
    either interleaved in time with the rest or a full dex below it."""
    n = len(y)
    s = sorted(y)
    best_gap = -1.0
    best_i = -1
    for i in range(n - 1):
        g = s[i + 1] - s[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    if best_gap < 0.15:
        return [False] * n
    cut = s[best_i]
    low = [v for v in y if v <= cut]
    high = [v for v in y if v > cut]
    if len(low) > len(high):
        return [False] * n
    low_t = [t for t, v in zip(ts, y) if v <= cut]
    high_t = [t for t, v in zip(ts, y) if v > cut]
    overlap = max(low_t) > min(high_t) and max(high_t) > min(low_t)
    if overlap or median(high) - median(low) >= 1.0:
        return [v <= cut for v in y]
    return [False] * n


def seg_line_sse(st, sy, stt, sty, syy, a, b):
    """SSE of a least-squares line fit on (t[a:b], y[a:b]); slope >= 0."""
    n = b - a
    if n < 2:
        return seg_sse(sy, syy, a, b)
    mt = (st[b] - st[a]) / n
    my = (sy[b] - sy[a]) / n
    sxx = (stt[b] - stt[a]) - n * mt * mt
    sxy = (sty[b] - sty[a]) - n * mt * my
    syy_ = (syy[b] - syy[a]) - n * my * my
    if sxx <= 1e-12:
        return syy_ if syy_ > 0.0 else 0.0
    slope = sxy / sxx
    if slope < 0.0:
        slope = 0.0
    sse = syy_ - 2.0 * slope * sxy + slope * slope * sxx
    return sse if sse > 0.0 else 0.0


def broken_line_best(tv, r):
    """Best continuous piecewise-linear fit (slope change at k) on the
    smoothed series.  Returns (sse, k, slope_before, slope_after)."""
    m = len(tv)
    st = prefix_sums(tv)
    sr = prefix_sums(r)
    stt = prefix_sums([t * t for t in tv])
    str_ = prefix_sums([t * v for t, v in zip(tv, r)])
    srr = prefix_sums([v * v for v in r])
    best = None
    for k in range(6, m - 6):
        tk = tv[k]
        n1 = k
        n2 = m - k
        su = st[k] - k * tk
        suu = stt[k] - 2.0 * tk * st[k] + k * tk * tk
        sw = (st[m] - st[k]) - n2 * tk
        sww = (stt[m] - stt[k]) - 2.0 * tk * (st[m] - st[k]) + n2 * tk * tk
        syu = str_[k] - tk * sr[k]
        syw = (str_[m] - str_[k]) - tk * (sr[m] - sr[k])
        sy = sr[m]
        syy = srr[m]
        a = [[float(m), su, sw], [su, suu, 0.0], [sw, 0.0, sww]]
        b = [sy, syu, syw]
        ok = True
        for c in range(3):
            piv = max(range(c, 3), key=lambda rr: abs(a[rr][c]))
            if abs(a[piv][c]) < 1e-12:
                ok = False
                break
            a[c], a[piv] = a[piv], a[c]
            b[c], b[piv] = b[piv], b[c]
            for rr in range(c + 1, 3):
                f = a[rr][c] / a[c][c]
                for cc in range(c, 3):
                    a[rr][cc] -= f * a[c][cc]
                b[rr] -= f * b[c]
        if not ok:
            continue
        x = [0.0, 0.0, 0.0]
        for c in range(2, -1, -1):
            x[c] = (b[c] - sum(a[c][cc] * x[cc] for cc in range(c + 1, 3))
                    ) / a[c][c]
        sse = syy - (x[0] * sy + x[1] * syu + x[2] * syw)
        if sse < 0.0:
            sse = 0.0
        if best is None or sse < best[0]:
            best = (sse, k, x[1], x[2])
    return best


def persistent_jump(tv, yv):
    """Locate a lasting level shift: for each split, compare the level
    in a window starting 3 days after the split with the level in the
    13 days before it, so a brief transient scores near zero.  Returns
    (score, j) with the shift between readings j and j+1."""
    import bisect
    m = len(tv)
    best = None
    for j in range(2, m - 3):
        tj = tv[j]
        pre_lo = bisect.bisect_left(tv, tj - 13.0)
        pre = yv[max(pre_lo, j - 8):j]
        post_lo = bisect.bisect_right(tv, tj + 3.0)
        post_hi = bisect.bisect_right(tv, tj + 13.0)
        post = yv[post_lo:min(post_lo + 8, post_hi)]
        if len(pre) < 3 or len(post) < 3:
            continue
        sc = median(post) - median(pre)
        if best is None or sc > best[0]:
            best = (sc, j)
    return best


def slope_trigger_onset(tv, r, start_k):
    """Onset of a sustained rise: first index at/after start_k where the
    local 15-day slope of the smoothed series exceeds half the largest
    slope in the second half, for three windows running.  The slope is
    centred, so the rise began about two days before the trigger."""
    m = len(tv)
    st = prefix_sums(tv)
    sr = prefix_sums(r)
    stt = prefix_sums([t * t for t in tv])
    str_ = prefix_sums([t * v for t, v in zip(tv, r)])
    slopes = []
    lo = 0
    hi = 0
    for j in range(m):
        while lo < m and tv[lo] < tv[j] - 7.5:
            lo += 1
        if hi < lo:
            hi = lo
        while hi < m and tv[hi] <= tv[j] + 7.5:
            hi += 1
        n = hi - lo
        if n < 5:
            slopes.append(0.0)
            continue
        mt = (st[hi] - st[lo]) / n
        my = (sr[hi] - sr[lo]) / n
        sxx = (stt[hi] - stt[lo]) - n * mt * mt
        sxy = (str_[hi] - str_[lo]) - n * mt * my
        slopes.append(sxy / sxx if sxx > 1e-12 else 0.0)
    smax = max(slopes[m // 2:]) if m > 2 else 0.0
    if smax <= 0.0:
        return None
    thr = 0.5 * smax
    for j in range(start_k, m - 2):
        if slopes[j] > thr and slopes[j + 1] > thr and slopes[j + 2] > thr:
            return tv[j] - 2.0
    return None


def classify(ts, vs):
    n = len(ts)
    y = [math.log10(v) for v in vs]

    # 1. Floor readings: far below the operating level.
    floor = floor_flags(ts, y)

    # 2. Isolated glitches among the active readings.
    act = [i for i in range(n) if not floor[i]]
    glitch = set()
    for pos, i in enumerate(act):
        nb = []
        for j in act[max(0, pos - 3):pos]:
            nb.append(y[j])
        for j in act[pos + 1:pos + 4]:
            nb.append(y[j])
        if len(nb) < 3:
            continue
        m = median(nb)
        if abs(y[i] - m) > 0.35 and all(abs(v - m) <= 0.25 for v in nb):
            glitch.add(i)
    val = [i for i in act if i not in glitch]

    # 3. Rules A and B on the active readings (glitches keep timestamps).
    if len(act) < 15:
        return "insufficient_data", None
    if ts[act[-1]] - ts[act[0]] < 14.0:
        return "insufficient_data", None
    if len(val) < 15:
        return "insufficient_data", None

    tv = [ts[i] for i in val]
    yv = [y[i] for i in val]
    m = len(yv)
    r = rolling_median(yv, 7)
    base = median(r[:8])
    resid = [abs(a - b) for a, b in zip(yv, r)]
    sigma = 1.4826 * median(resid)
    if sigma < 0.005:
        sigma = 0.005

    # 4. Change-point search on the smoothed series: a step model (two
    # means) and a broken-line model (a slope change).
    sr = prefix_sums(r)
    srr = prefix_sums([v * v for v in r])
    null_sse = seg_sse(sr, srr, 0, m)
    best_step = None  # (improvement, k, shift)
    for k in range(6, m - 6):
        sse_step = seg_sse(sr, srr, 0, k) + seg_sse(sr, srr, k, m)
        imp = null_sse - sse_step
        shift = abs((sr[m] - sr[k]) / (m - k) - sr[k] / k)
        if best_step is None or imp > best_step[0]:
            best_step = (imp, k, shift)
    step_imp, step_k, step_shift = best_step
    broken = broken_line_best(tv, r)
    rise_k = broken[1] if broken else step_k
    end_level = median(r[-7:])
    step_thresh = max(0.04, 3.0 * sigma)
    rise_thresh = max(0.08, 5.0 * sigma)
    if step_shift < step_thresh and end_level - base < rise_thresh:
        return "no_change", None

    # 5. Shape of the smoothed trajectory decides the label.
    peak = max(r)
    post_early = median(r[step_k:step_k + 5])
    local_base = median(r[max(0, step_k - 8):step_k]) if step_k >= 3 else base
    if (peak - local_base >= 0.15
            and peak - end_level >= max(0.08, 0.4 * (peak - local_base))):
        elev = [j for j in range(step_k, m) if r[j] > local_base + 0.10]
        if len(elev) >= 4 and tv[elev[-1]] - tv[elev[0]] >= 2.0:
            label = "spike_recovery"
        else:
            return "no_change", None
    elif end_level - post_early > 0.10:
        label = "sustained_rise"
    else:
        label = "step_stable"

    # 6. Onset: a persistent jump for a step or a spike, the slope
    # trigger for a sustained rise.
    if label == "sustained_rise":
        onset = slope_trigger_onset(tv, r, rise_k)
        if onset is None:
            onset = tv[rise_k]
        k = next((j for j in range(m) if tv[j] >= onset), m - 1)
    else:
        pj = persistent_jump(tv, yv)
        if pj is None:
            onset = 0.5 * (tv[step_k - 1] + tv[step_k])
            k = step_k
        else:
            j = pj[1]
            onset = 0.5 * (tv[j] + tv[j + 1])
            k = j + 1


    # 7. Confirmation: enough readings on both sides of the onset.
    pre_n = k
    pre_span = tv[k - 1] - tv[0]
    post_n = m - k
    post_span = tv[-1] - tv[k]
    if pre_n < 6 or pre_span < 10.0:
        return "insufficient_data", None
    if post_n < 7 or post_span < 14.0:
        if abs(end_level - base) <= 0.12:
            return "no_change", None
        return "insufficient_data", None

    # Rule C: a departure only at the very end, 2-5 elevated readings.
    if 2 <= post_n <= 5:
        mid = 0.5 * (tv[k - 1] + tv[k])
        if tv[-1] - mid < 7.0:
            return "insufficient_data", None

    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.loads(fh.read())
        label, onset = classify(case["timestamps"], case["values"])
        if label in ("sustained_rise", "step_stable", "spike_recovery"):
            if onset is None:
                onset = float(case["timestamps"][0])
            onset = min(max(onset, case["timestamps"][0]),
                        case["timestamps"][-1])
        else:
            onset = None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
