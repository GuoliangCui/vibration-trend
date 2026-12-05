"""Vibration Trend Classification and Onset Estimation.

Reads a JSON object {"timestamps": [...], "values": [...]} from each .in file
in MAKEFUN_INPUT_DIR (default /input) and writes {"label": ..., "onset_time": ...}
to the matching .out file in MAKEFUN_OUTPUT_DIR (default /output).

Method (pure standard library, deterministic, no network):
  1. Split off "floor" readings (inactive-period low readings) from the active
     readings via the largest multiplicative gap in the lower part of the
     sorted values, with a guard that keeps a genuine low baseline plateau
     (a step's lower level) from being mistaken for the floor.
  2. Apply the brief's insufficient_data rules A (<15 active readings) and
     B (active span < 14 days) on the active readings, glitches included.
  3. Build a robust level series (rolling medians) of the active readings,
     which suppresses isolated glitches and short transients.
  4. Find the first sustained upward departure from the baseline level that
     satisfies the brief's confirmation requirements (>=6 readings spanning
     >=10 days before onset, >=7 readings spanning >=14 days at/after onset).
  5. Classify the departure: recovery to baseline -> spike_recovery; a level
     that keeps rising after the transition -> sustained_rise; a new flat
     level -> step_stable. An unconfirmed clear departure in the last
     readings is rule C -> insufficient_data; anything else -> no_change.
"""

import json
import os
from statistics import median

CHANGE_LABELS = ("sustained_rise", "step_stable", "spike_recovery")


def _quantile(sorted_vals, q):
    if not sorted_vals:
        return 0.0
    idx = q * (len(sorted_vals) - 1)
    lo = int(idx)
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = idx - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def _rolling_median(vals, half):
    """Median of vals[max(0, i-half) .. i+half] for each i."""
    out = []
    n = len(vals)
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        out.append(median(vals[lo:hi]))
    return out


def _floor_split(ts, vs):
    """Return the active (timestamps, values) with floor readings removed.

    The floor cluster, when present, sits at the bottom of the sorted values,
    separated from the active values by a large multiplicative gap. We take
    the largest such gap in the lower 70% of the sorted values. A low cluster
    that is exactly a time prefix of the series and is itself substantial
    (>=15 readings spanning >=14 days, with a substantial series after it) is
    a genuine low operating baseline (the lower level of a step), not a
    floor, so no split is made then.
    """
    n = len(vs)
    if n < 4:
        return ts, vs
    order = sorted(range(n), key=lambda i: vs[i])
    sv = [vs[i] for i in order]
    limit = int(0.85 * n)
    best_i = -1
    best_ratio = 1.5
    for i in range(0, min(limit, n - 1)):
        if sv[i] > 0.0:
            ratio = sv[i + 1] / sv[i]
            if ratio >= best_ratio:
                low = sv[: i + 1]
                if len(low) >= 2 and low[-1] / low[0] <= 8.0:
                    best_i = i
                    best_ratio = ratio
    if best_i < 0:
        return ts, vs
    low_positions = sorted(order[: best_i + 1])
    is_prefix = low_positions == list(range(best_i + 1))
    if is_prefix:
        low_count = best_i + 1
        low_span = ts[best_i] - ts[0]
        hi_count = n - low_count
        hi_span = ts[-1] - ts[low_count] if hi_count else 0.0
        if low_count >= 15 and low_span >= 14.0 and hi_count >= 7 and hi_span >= 14.0:
            return ts, vs  # a real low baseline, not a floor
    floor_max = sv[best_i]
    ats = []
    avs = []
    for t, v in zip(ts, vs):
        if v > floor_max:
            ats.append(t)
            avs.append(v)
    if len(ats) < 4:
        return ts, vs
    return ats, avs


def _hinge_onset(ats, w, cross_idx):
    """Refine a rise's onset with a continuous flat-then-linear fit.

    A gradual rise crosses a decisive threshold late, and a baseline with
    several operating levels can cross it early; the hinge of the best
    two-piece fit (flat, then a line of non-negative slope) over the window
    around the crossing locates where the sustained climb actually began.
    Returns an index into ats/w, or cross_idx when no fit improves on it.
    """
    m = len(ats)
    end = min(m, cross_idx + 30)
    if end - 6 < 8:
        return cross_idx
    # Prefix sums over the fit window for O(1) candidate evaluation.
    pt = [0.0] * (end + 1)
    ptt = [0.0] * (end + 1)
    py = [0.0] * (end + 1)
    pyt = [0.0] * (end + 1)
    pyy = [0.0] * (end + 1)
    for j in range(end):
        t = ats[j]
        y = w[j]
        pt[j + 1] = pt[j] + t
        ptt[j + 1] = ptt[j] + t * t
        py[j + 1] = py[j] + y
        pyt[j + 1] = pyt[j] + y * t
        pyy[j + 1] = pyy[j] + y * y
    n_all = float(end)
    sy_all = py[end]
    syy_all = pyy[end]
    mean = sy_all / n_all
    sse_flat = syy_all - n_all * mean * mean
    best_c = -1
    best_sse = sse_flat
    lo_c = 6
    while lo_c < end and ats[lo_c] - ats[0] < 10.0:
        lo_c += 1
    hi_c = min(end - 4, cross_idx + 8)
    for c in range(lo_c, hi_c + 1):
        tau = ats[c]
        cnt = float(end - c)
        st = pt[end] - pt[c]
        stt = ptt[end] - ptt[c]
        sy_post = py[end] - py[c]
        syt = pyt[end] - pyt[c]
        su = st - cnt * tau
        suu = stt - 2.0 * tau * st + cnt * tau * tau
        suy = syt - tau * sy_post
        det = n_all * suu - su * su
        if det <= 1e-12:
            continue
        a = (sy_all * suu - su * suy) / det
        s = (n_all * suy - su * sy_all) / det
        if s < 0.0:
            continue
        sse = syy_all - a * sy_all - s * suy
        if sse < best_sse - 1e-9:
            best_sse = sse
            best_c = c
    if best_c < 0:
        return cross_idx
    return best_c


def _rise_onset(ats, w, cross_idx, b0, margin, s0):
    """Onset index for a sustained rise.

    The decisive crossing can be late (a gradual rise) or early (a baseline
    operating-level switch), so refine it with the hinge fit, then walk the
    result back over the climbing part of the transition: the walk stops at
    a flat stretch, since a plateau or regime is not the onset however long
    it lasts. The refined onset is accepted only when everything between
    it and the crossing is already part of the climb; if the level falls
    back to the baseline in between, the refinement was spurious (a rise
    whose first stage is a clean step) and the crossing stands.
    """
    j = _hinge_onset(ats, w, cross_idx)
    steps = 0
    while j - 1 >= 6 and steps < 30 and ats[j - 1] - ats[0] >= 10.0:
        end = j - 1
        start = max(0, end - 6)
        cnt = end - start + 1
        if cnt < 4:
            break
        window = w[start:end + 1]
        if max(window) - min(window) <= 0.35 * margin:
            break  # flat: plateau or regime, the climb has not started
        mt = sum(ats[start:end + 1]) / cnt
        mw = sum(window) / cnt
        sxx = sum((ats[p] - mt) ** 2 for p in range(start, end + 1))
        if sxx <= 1e-12:
            break
        sxy = sum((ats[p] - mt) * (w[p] - mw) for p in range(start, end + 1))
        if sxy <= 0.0:
            break
        j -= 1
        steps += 1
    if j >= cross_idx:
        return j
    foot = b0 + 0.2 * margin
    if all(w[p] > foot for p in range(j, cross_idx + 1)):
        return j
    return cross_idx


def _classify(ts, vs):
    n = len(ts)
    ats, avs = _floor_split(ts, vs)
    m = len(ats)

    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ats[-1] - ats[0] < 14.0:
        return "insufficient_data", None

    # Robust level series: median of a 7-reading window kills lone glitches
    # and most short transients while keeping real transitions sharp.
    w = _rolling_median(avs, 3)

    # Baseline from the first readings (a confirmable change leaves at least
    # 6 readings spanning 10 days before onset, so these are pre-change).
    # The window is long enough that a short transient inside it cannot
    # dominate the level statistics, but capped so an early change in a
    # long series stays out of it. The margin must cover not just local
    # noise but the baseline's own level spread: recurring operating levels
    # make the baseline wander, and a departure is only real once it clears
    # that whole envelope.
    k = min(max(6, m // 4), 40)
    base = w[:k]
    b0 = median(base)
    diffs = [abs(base[i + 1] - base[i]) for i in range(len(base) - 1)]
    s0 = (median(diffs) / 0.954) if diffs else 0.0
    if s0 <= 0.0:
        s0 = 0.02 * b0 if b0 > 0 else 1e-9
    spread = _quantile(sorted(base), 0.75) - b0
    if spread < 0.0:
        spread = 0.0
    margin = max(0.10 * b0, 3.0 * s0, 1.5 * spread + 2.0 * s0)
    depart = b0 + margin            # decisive departure level
    halfway = b0 + 0.5 * margin      # "back near baseline" level

    def elevated_run(i):
        """Length of the run of w > depart starting at i (small dips allowed)."""
        run = 0
        dips = 0
        j = i
        while j < m:
            if w[j] > depart:
                run += 1
                j += 1
            elif run >= 2 and dips < 1 and j + 1 < m and w[j + 1] > depart:
                dips += 1
                run += 1
                j += 1
            else:
                break
        return run

    # Scan for the first confirmable departure.
    onset_idx = -1
    i = 6
    while i < m:
        if w[i] > depart and ats[i] - ats[0] >= 10.0:
            run = elevated_run(i)
            if run >= 3:
                post_count = m - i
                post_span = ats[-1] - ats[i]
                if post_count >= 7 and post_span >= 14.0:
                    onset_idx = i
                    break
                # Unconfirmed departure: skip past this elevated run and
                # keep looking for a later, confirmable one.
                i += run
                continue
        i += 1

    if onset_idx < 0:
        # No confirmed change. A clear departure in the final readings may
        # be rule C (2-5 elevated readings at the very end, too recent to
        # confirm); a lone glitch or a return to an earlier level is not.
        j = m - 1
        tail = 0
        while j >= 0 and w[j] > depart:
            tail += 1
            j -= 1
        if 2 <= tail <= 5:
            first_tail = m - tail
            pre_t = ats[first_tail - 1] if first_tail >= 1 else ats[0]
            mid = 0.5 * (pre_t + ats[first_tail])
            earlier_max = max(avs[:first_tail]) if first_tail >= 1 else 0.0
            tail_max = max(avs[first_tail:])
            recent = ats[-1] - mid < 7.0
            if recent and tail_max > 1.05 * earlier_max:
                return "insufficient_data", None
        return "no_change", None

    i = onset_idx
    onset_time = ats[i]

    post_w = w[i:]
    post_t = ats[i:]
    tail_len = max(7, (m - i) // 3)
    tail_level = median(avs[m - tail_len:])

    # Spike: the level peaks and then recovers fully or mostly toward the
    # earlier baseline, and stays recovered for a real stretch of readings.
    peak_raw = max(avs[i:])
    recovered = False
    if peak_raw > b0:
        frac = (peak_raw - tail_level) / (peak_raw - b0)
        peak_idx = max(range(i, m), key=lambda p: avs[p])
        after = avs[peak_idx + 1:]
        line = b0 + 0.4 * (peak_raw - b0)
        back = sum(1 for x in after if x < line)
        if frac >= 0.65 and len(after) >= 5 and back >= 0.5 * len(after):
            recovered = True
    if recovered:
        return "spike_recovery", onset_time

    # Rise vs step: compare the level well after the transition with the
    # level at the end of the post-onset segment.
    span_p = post_t[-1] - post_t[0]
    early_vals = [x for x, t in zip(post_w, post_t)
                  if post_t[0] + 0.25 * span_p <= t <= post_t[0] + 0.55 * span_p]
    late_vals = [x for x, t in zip(post_w, post_t)
                 if t >= post_t[0] + 0.75 * span_p]
    if not early_vals:
        third = max(1, len(post_w) // 3)
        early_vals = post_w[third:2 * third] or post_w[:third]
    if not late_vals:
        late_vals = post_w[-max(1, len(post_w) // 4):]
    rise_gain = median(late_vals) - median(early_vals)
    if rise_gain > max(0.08 * b0, 2.5 * s0):
        onset_time = ats[_rise_onset(ats, w, i, b0, margin, s0)]
        return "sustained_rise", onset_time
    return "step_stable", onset_time


def solve(timestamps, values):
    label, onset = _classify(timestamps, values)
    if label in CHANGE_LABELS:
        onset = float(onset)
        lo = timestamps[0]
        hi = timestamps[-1]
        if onset < lo:
            onset = lo
        elif onset > hi:
            onset = hi
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        result = solve(data["timestamps"], data["values"])
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
