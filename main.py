#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads JSON objects {"timestamps": [...], "values": [...]} from .in files in
MAKEFUN_INPUT_DIR (default /input) and writes {"label": ..., "onset_time": ...}
to matching .out files in MAKEFUN_OUTPUT_DIR (default /output).

Method (robust statistics in log space, since amplitudes are positive and
noise is multiplicative):

  1. Split active readings from low inactive floor readings at the lowest
     >=5x gap in sorted log values, with a guard so a genuine large step
     (both sides long enough to be a confirmed change) is not mistaken for
     a floor unless it sits >=8x below the upper level.
  2. Insufficient-data rules A (<15 active readings) and B (active span
     <14 days) take precedence. Glitches during active periods still count.
  3. Flag isolated glitches with a rolling-median / MAD filter; they are
     excluded from level analysis but kept for counting and timing.
  4. If two recurring operating levels alternate in time (two well
     separated clusters in log values, both present early and late),
     track the upper level only; a temporally separated cluster is
     change structure, not an operating level.
  5. Compare baseline (40th percentile of early level points), end level
     and windowed peak level to choose between no_change, step_stable,
     sustained_rise and spike_recovery. A spike must show a sustained
     elevated block and recovery toward baseline at point level.
  6. Refine onset at point level: best two-mean changepoint split, then
     walk back to the first sustained departure from baseline and report
     the midpoint of the bracketing readings.
  7. Rule C: a clear upward departure confined to the last 2-5 active
     readings (after glitch exclusion) whose tail span by the midpoint
     rule is <7 days is insufficient_data, unless it is a restart
     transient or a return to an earlier high regime.

Deterministic, standard library only, no network, no clock or randomness.
"""

import bisect
import json
import math
import os

LN5 = math.log(5.0)
LN8 = math.log(8.0)
LN3 = math.log(3.0)


def median(a):
    s = sorted(a)
    m = len(s)
    if m == 0:
        return 0.0
    h = m // 2
    return s[h] if m % 2 else 0.5 * (s[h - 1] + s[h])


def percentile_sorted(s, q):
    m = len(s)
    if m == 1:
        return s[0]
    pos = q * (m - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, m - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def mad_sigma(a, med):
    if not a:
        return 0.0
    return 1.4826 * median([abs(x - med) for x in a])


def diff_sigma(x):
    """Noise scale from consecutive differences (robust to level shifts)."""
    if len(x) < 4:
        return 0.05
    d = [x[i + 1] - x[i] for i in range(len(x) - 1)]
    return mad_sigma(d, median(d)) / math.sqrt(2.0)


def active_mask(t, lv):
    """True for active readings; low inactive floor readings are False."""
    n = len(lv)
    active = [True] * n
    for _ in range(2):
        cur = sorted((lv[i], i) for i in range(n) if active[i])
        vals = [c[0] for c in cur]
        split = None
        for k in range(1, len(vals)):
            if vals[k] - vals[k - 1] >= LN5 and k >= 2 and len(vals) - k >= 2:
                split = k
                break
        if split is None:
            break
        low = [cur[j][1] for j in range(split)]
        high = [cur[j][1] for j in range(split, len(cur))]
        gap = vals[split] - vals[split - 1]
        # Guard: the upper cluster must be temporally clustered (real
        # operating readings come in runs). Isolated high points are
        # glitches above a baseline, not an active level above a floor.
        high_set = set(high)
        clustered = sum(1 for i in high if (i - 1 in high_set) or (i + 1 in high_set))
        if clustered < 0.34 * len(high):
            break
        lt = [t[i] for i in low]
        ht = [t[i] for i in high]
        # Guard: a low cluster that is a temporal prefix, with both sides
        # long enough to form a confirmed change, may be a genuine large
        # step rather than a sensor floor -- unless it is >=8x below.
        if (gap < LN8 and max(lt) < min(ht) and len(low) >= 6 and len(high) >= 7
                and (max(lt) - min(lt)) >= 10.0 and (max(ht) - min(ht)) >= 14.0):
            break
        for i in low:
            active[i] = False
    return active


def glitch_flags(x):
    """Flag isolated spikes/dips in active log values (rolling median + MAD)."""
    n = len(x)
    flags = [False] * n
    if n < 7:
        return flags
    resid = []
    for i in range(n):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        resid.append(x[i] - median(x[lo:hi]))
    sig = mad_sigma(resid, median(resid))
    thr = max(6.0 * sig, LN3)
    cand = []
    for i in range(n):
        if abs(resid[i]) > thr:
            left = abs(resid[i - 1]) if i > 0 else 0.0
            right = abs(resid[i + 1]) if i < n - 1 else 0.0
            if abs(resid[i]) > 2.0 * max(left, right):
                cand.append((abs(resid[i]), i))
    cand.sort(reverse=True)
    for _, i in cand[:max(1, n // 20)]:
        flags[i] = True
    return flags


def upper_level_mask(t, x):
    """Detect two recurring operating levels via 2-means on log values. If
    the two clusters are well separated and both appear in the first and
    last thirds of the time span, return a mask keeping only the upper
    cluster (the level to track). A temporally separated cluster (step,
    rise or spike structure) keeps everything."""
    n = len(x)
    keep = [True] * n
    if n < 20:
        return keep
    s = sorted(x)
    c_lo = percentile_sorted(s, 0.25)
    c_hi = percentile_sorted(s, 0.75)
    if c_hi - c_lo < 1e-9:
        return keep
    assign = [0] * n
    for _ in range(50):
        changed = False
        for i in range(n):
            a = 0 if abs(x[i] - c_lo) <= abs(x[i] - c_hi) else 1
            if a != assign[i]:
                assign[i] = a
                changed = True
        lo_pts = [x[i] for i in range(n) if assign[i] == 0]
        hi_pts = [x[i] for i in range(n) if assign[i] == 1]
        if not lo_pts or not hi_pts:
            return keep
        c_lo = sum(lo_pts) / len(lo_pts)
        c_hi = sum(hi_pts) / len(hi_pts)
        if not changed:
            break
    if c_hi < c_lo:
        c_lo, c_hi = c_hi, c_lo
        assign = [1 - a for a in assign]
        lo_pts, hi_pts = hi_pts, lo_pts
    diff = c_hi - c_lo
    if diff < math.log(2.5):
        return keep
    within = max(mad_sigma(lo_pts, median(lo_pts)),
                 mad_sigma(hi_pts, median(hi_pts)))
    if within > diff / 2.5:
        return keep
    low_idx = [i for i in range(n) if assign[i] == 0]
    high_idx = [i for i in range(n) if assign[i] == 1]
    if len(low_idx) < 4 or len(low_idx) > 0.6 * n:
        return keep
    t0, t1 = t[0], t[-1]
    third = (t1 - t0) / 3.0

    def count_in(idxs, lo, hi):
        return sum(1 for i in idxs if lo <= t[i] <= hi)

    if (count_in(low_idx, t0, t0 + third) >= 2
            and count_in(low_idx, t1 - third, t1) >= 2
            and count_in(high_idx, t0, t0 + third) >= 2
            and count_in(high_idx, t1 - third, t1) >= 2):
        return [assign[i] == 1 for i in range(n)]
    return keep


def window_levels(t, x):
    """Robust level (70th percentile of log values) in sliding windows."""
    span = t[-1] - t[0]
    for width, min_pts in ((7.0 if span >= 28 else max(3.0, span / 6.0), 3),
                           (max(5.0, span / 5.0), 2),
                           (max(7.0, span / 3.0), 1)):
        step = width / 2.0
        centers = []
        levels = []
        c = t[0]
        while c < t[-1]:
            i0 = bisect.bisect_left(t, c)
            i1 = bisect.bisect_left(t, c + width)
            if i1 - i0 >= min_pts:
                levels.append(percentile_sorted(sorted(x[i0:i1]), 0.7))
                centers.append(c + width / 2.0)
            c += step
        if len(levels) >= 4:
            return centers, levels, width
    return [0.5 * (t[0] + t[-1])], [median(x)], span


def best_split(x, min_pre=6, min_post=5):
    """Index k minimising two-mean SSE of x[:k] and x[k:] (log space)."""
    n = len(x)
    if n < min_pre + min_post:
        return None
    pre = [0.0]
    pre2 = [0.0]
    for v in x:
        pre.append(pre[-1] + v)
        pre2.append(pre2[-1] + v * v)

    def sse(a, b):
        m = b - a
        s = pre[b] - pre[a]
        return (pre2[b] - pre2[a]) - s * s / m

    best = None
    bestk = None
    for k in range(min_pre, n - min_post + 1):
        c = sse(0, k) + sse(k, n)
        if best is None or c < best:
            best = c
            bestk = k
    return bestk


def first_departure(t, x, k, theta, max_back_days=None):
    """Smallest index j <= k whose next-4 median exceeds theta (the onset
    bracket is [t[j-1], t[j]]). Falls back to a short forward scan. The
    backward walk can be limited in days so pre-change wander cannot pull
    the onset far from the changepoint, and it never walks so far back
    that fewer than 6 readings spanning 9 days remain before the onset
    (a confirmed change needs at least that much baseline)."""
    n = len(x)

    def departed(j):
        seg = x[j:j + 4]
        return len(seg) >= 2 and median(seg) > theta

    j = k
    if not departed(j):
        j = None
        for cand in range(k, min(n - 1, k + 25)):
            if departed(cand):
                j = cand
                break
        if j is None:
            return k
    while j > 0 and departed(j - 1):
        if max_back_days is not None and t[k] - t[j - 1] > max_back_days:
            break
        if j - 1 < 6 or (j >= 2 and t[j - 2] - t[0] < 9.0):
            break
        j -= 1
    return j


def midpoint_onset(t, j):
    if j <= 0:
        return t[0]
    return 0.5 * (t[j - 1] + t[j])


def classify(t, v):
    n = len(t)
    lv = [math.log(max(val, 1e-300)) for val in v]
    mask = active_mask(t, lv)
    ta = [t[i] for i in range(n) if mask[i]]
    xa = [lv[i] for i in range(n) if mask[i]]

    # Rules A and B (glitches during active periods still count).
    if len(ta) < 15 or (ta and ta[-1] - ta[0] < 14.0):
        return "insufficient_data", None

    flags = glitch_flags(xa)
    # Analysis set: active readings minus glitches.
    t2 = [ta[i] for i in range(len(ta)) if not flags[i]]
    x2 = [xa[i] for i in range(len(xa)) if not flags[i]]
    if len(t2) < 10:  # pathological; fall back to all active readings
        t2, x2 = ta, xa
        flags = [False] * len(ta)

    # Level-bearing points: upper operating level only, if two alternate.
    up = upper_level_mask(t2, x2)
    tl = [t2[i] for i in range(len(t2)) if up[i]]
    xl = [x2[i] for i in range(len(x2)) if up[i]]
    if len(tl) < 12:
        tl, xl = t2, x2

    centers, levels, width = window_levels(tl, xl)
    m = len(levels)
    sm = [median(levels[max(0, i - 1):i + 2]) for i in range(m)]
    if m >= 4:
        d2 = [levels[i + 2] - 2 * levels[i + 1] + levels[i] for i in range(m - 2)]
        sig_l = mad_sigma(d2, median(d2)) / math.sqrt(6.0)
    else:
        sig_l = 0.03
    sig_l = min(max(sig_l, 0.015), 0.3)
    thresh = min(max(0.14, 4.5 * sig_l), 0.3)

    early = [xl[i] for i in range(len(tl)) if tl[i] <= tl[0] + 12.0]
    if len(early) < 5:
        early = xl[:min(8, len(xl))]
    late = [xl[i] for i in range(len(tl)) if tl[i] >= tl[-1] - 12.0]
    if len(late) < 5:
        late = xl[-min(8, len(xl)):]
    b0 = percentile_sorted(sorted(early), 0.4)
    b1 = percentile_sorted(sorted(late), 0.4)
    sig0 = min(max(diff_sigma(early), 0.02), 0.35)
    imax = max(range(m), key=lambda i: sm[i])
    bmax = sm[imax]
    persistent = b1 - b0
    peak = bmax - b0

    def rule_c():
        """Rule C: clear upward departure confined to the last 2-5 active
        readings (glitches excluded) with midpoint-rule tail span < 7d."""
        base = x2[:-5] if len(x2) > 12 else x2
        mu0 = median(base)
        sig = max(diff_sigma(base), 0.02)
        theta_c = mu0 + max(3.0 * sig, 0.18)
        elev = []
        for i in range(len(ta) - 1, -1, -1):
            if flags[i]:
                continue
            if xa[i] > theta_c:
                elev.append(i)
            else:
                break
        k = len(elev)
        if k < 2 or k > 5:
            return False
        first_elev = min(elev)
        if first_elev == 0:
            return False
        last_pre_t = ta[first_elev - 1]
        if ta[-1] - 0.5 * (last_pre_t + ta[first_elev]) >= 7.0:
            return False
        tail_level = median([xa[i] for i in elev])
        # Not a return to an earlier high regime.
        earlier = [sm[i] for i in range(m) if centers[i] < ta[first_elev] - width]
        if earlier and max(earlier) >= tail_level - 0.05:
            return False
        # Not a restart transient: long gap before, decaying tail.
        if ta[first_elev] - last_pre_t >= 5.0:
            seq = [xa[i] for i in sorted(elev)]
            if seq[0] - seq[-1] >= 0.15 and all(seq[j] >= seq[j + 1] - 1e-9
                                                for j in range(len(seq) - 1)):
                return False
        return True

    def try_spike():
        """Verify a spike: sustained elevated block, then recovery."""
        if peak < thresh or imax >= m - 2:
            return None
        # Half-height relative to the pre-peak point level (b0 can be
        # biased when early readings mix operating levels).
        pre_peak = [xl[i] for i in range(len(tl)) if tl[i] < centers[imax] - width]
        mu_pre0 = median(pre_peak) if len(pre_peak) >= 4 else b0
        half = mu_pre0 + 0.55 * (bmax - mu_pre0)
        bs = imax
        while bs > 0 and sm[bs - 1] > half:
            bs -= 1
        be = imax
        while be < m - 1 and sm[be + 1] > half:
            be += 1
        if be >= m - 1:
            return None  # no recovery windows after the block
        block_lo = centers[bs] - width / 2.0
        block_hi = centers[be] + width / 2.0
        in_block = [i for i in range(len(tl)) if block_lo <= tl[i] <= block_hi]
        if len(in_block) < 3 or (tl[in_block[-1]] - tl[in_block[0]]) < 2.0:
            return None
        after = [i for i in range(len(tl)) if tl[i] > block_hi]
        if len(after) < 3 or (tl[after[-1]] - tl[after[0]]) < 5.0:
            return None
        pre = [xl[i] for i in range(len(tl)) if tl[i] < block_lo]
        if len(pre) < 4:
            return None
        mu_pre = median(pre)
        block_level = median([xl[i] for i in in_block])
        rec_level = median([xl[i] for i in after])
        if block_level - mu_pre < thresh:
            return None
        if (rec_level - mu_pre) >= 0.45 * (block_level - mu_pre):
            return None  # did not recover most of the way
        post = [i for i in range(len(tl)) if tl[i] >= block_lo]
        if len(post) < 7 or (tl[post[-1]] - tl[post[0]]) < 14.0:
            return None
        theta = mu_pre + max(2.5 * sig0, 0.25 * (block_level - mu_pre))
        j = first_departure(tl, xl, post[0], theta, max_back_days=7.0)
        return midpoint_onset(tl, j)

    def try_persistent():
        """Step or sustained rise; returns (label, onset) or None."""
        k = best_split(xl)
        if k is None:
            return None
        if b1 - b0 < thresh:
            return None
        # Anchor the departure threshold to the pre-changepoint segment
        # (the early-segment baseline can drift before a late onset).
        mu0 = median(xl[:k])
        sig_pre = min(max(diff_sigma(xl[:k]), 0.02), 0.35)
        delta = b1 - mu0
        post_t0 = tl[k]
        third = (tl[-1] - post_t0) / 3.0
        first_third = [xl[i] for i in range(len(tl))
                       if post_t0 + 1.0 <= tl[i] < post_t0 + third]
        last_third = [xl[i] for i in range(len(tl)) if tl[i] >= post_t0 + 2 * third]
        rise = False
        if first_third and last_third:
            if median(last_third) - median(first_third) >= max(0.14, 4.0 * sig_l):
                rise = True
        if rise:
            theta = mu0 + max(2.0 * sig_pre, 0.05 * delta, 0.04)
            j = first_departure(tl, xl, k, theta)
            onset = midpoint_onset(tl, j)
            theta_last = theta
            j0, onset0 = j, onset
            # The split-anchored baseline sits partway into a gradual
            # rise when the onset is early, which stops the walk-back
            # late. Re-anchor to a local baseline just before the
            # current onset estimate and walk back again (a few rounds).
            for _ in range(3):
                # Very local baseline: the level just before the current
                # onset estimate (wider windows re-anchor to older
                # wander levels and chase their recoveries).
                seg_idx = []
                for width in (10.0, 20.0, 30.0):
                    seg_idx = [i for i in range(len(tl))
                               if onset - width <= tl[i] <= onset - 1.0]
                    if len(seg_idx) >= 5:
                        break
                if len(seg_idx) < 5:
                    break
                base = median([xl[i] for i in seg_idx])
                sig_b = min(max(diff_sigma([xl[i] for i in seg_idx]), 0.02), 0.35)
                theta_b = base + max(2.0 * sig_b, 0.05 * delta, 0.04)
                theta_last = theta_b
                jj = j
                while jj > 1 and tl[j] - tl[jj - 1] <= 20.0 \
                        and jj - 1 >= 6 and tl[jj - 2] - tl[0] >= 9.0:
                    seg6 = xl[jj - 1:jj + 5]
                    if len(seg6) >= 4 and median(seg6) > theta_b:
                        jj -= 1
                    else:
                        break
                if jj == j:
                    break
                j = jj
                onset = midpoint_onset(tl, j)
            # A genuine early rise keeps rising right after the walked-back
            # onset and sits on a flat baseline before it; pre-onset
            # wander does neither. If the level 8-16 days after the new
            # onset is not above the first 8 days, or the 25 days before
            # it already trend upward, the walk chased wander -- revert
            # to the split-anchored onset.
            if onset < onset0 - 1.0:
                revert = False
                w1 = [xl[i] for i in range(len(tl)) if onset <= tl[i] < onset + 8.0]
                w2 = [xl[i] for i in range(len(tl)) if onset + 8.0 <= tl[i] < onset + 16.0]
                if len(w1) >= 3 and len(w2) >= 3 and median(w2) - median(w1) < 0.06:
                    revert = True
                pre_idx = [i for i in range(len(tl)) if onset - 25.0 <= tl[i] < onset]
                if len(pre_idx) >= 6:
                    pts_t = [tl[i] for i in pre_idx]
                    pts_x = [xl[i] for i in pre_idx]
                    mt = sum(pts_t) / len(pts_t)
                    mx = sum(pts_x) / len(pts_x)
                    den = sum((x - mt) ** 2 for x in pts_t)
                    if den > 0:
                        slope = sum((pts_t[i] - mt) * (pts_x[i] - mx)
                                    for i in range(len(pts_t))) / den
                        if slope > 0.0045:
                            revert = True
                if revert:
                    j, onset, theta_last = j0, onset0, theta
            # Guard against pre-onset wander: the departure must be
            # sustained over the following days, not a brief excursion.
            while j < k:
                seg = [xl[i] for i in range(j, len(tl)) if tl[i] <= tl[j] + 12.0]
                if len(seg) >= 3 and median(seg) > theta_last:
                    break
                j += 1
            onset = midpoint_onset(tl, j)
        else:
            theta = mu0 + max(2.5 * sig_pre, 0.35 * delta)
            post_span = tl[-1] - tl[k]
            j = first_departure(tl, xl, k, theta,
                                max_back_days=max(4.0, 0.25 * post_span))
            onset = midpoint_onset(tl, j)
        # Confirmed-change minimums (with 1 day of slack for onset placement).
        pre_pts = [tt for tt in t2 if tt < onset]
        post_pts = [tt for tt in t2 if tt >= onset]
        if len(pre_pts) < 6 or (pre_pts[-1] - pre_pts[0]) < 9.0:
            return None
        if len(post_pts) < 7 or (post_pts[-1] - post_pts[0]) < 13.0:
            return None
        return ("sustained_rise" if rise else "step_stable"), onset

    # A peak well above the end level may be a spike (verified strictly);
    # a persistent shift is a step or a rise.
    if peak >= thresh and imax <= m - 3 and peak >= persistent + 0.5 * thresh:
        onset = try_spike()
        if onset is not None:
            return "spike_recovery", onset
    if persistent >= thresh:
        got = try_persistent()
        if got is not None:
            return got
    if peak >= thresh:
        onset = try_spike()
        if onset is not None:
            return "spike_recovery", onset
    if rule_c():
        return "insufficient_data", None
    return "no_change", None


def process_file(in_path, out_path):
    label, onset = "insufficient_data", None
    try:
        with open(in_path, "r", encoding="utf-8") as fh:
            data = json.loads(fh.read().strip())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        if len(t) == len(v) and len(t) >= 1:
            label, onset = classify(t, v)
    except Exception:
        label, onset = "insufficient_data", None
    if onset is not None:
        onset = round(float(onset), 4)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if name.endswith(".in"):
            process_file(os.path.join(in_dir, name),
                         os.path.join(out_dir, name[:-3] + ".out"))


if __name__ == "__main__":
    main()
