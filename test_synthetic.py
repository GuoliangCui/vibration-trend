"""Synthetic tests for main.py: generated series with known ground truth.

Each case checks the label and, for changes, that the reported onset lies
within the checker's tolerance: 4 days beyond the closed interval between
the raw readings bracketing the true onset. Run: python3 test_synthetic.py
"""

import random
import sys
import time

sys.path.insert(0, ".")
from main import solve

FAILS = []


def bracket_ok(ts, true_onset, got):
    if got is None:
        return False
    lo = ts[0]
    hi = ts[-1]
    for t in ts:
        if t == true_onset:
            lo = hi = t
            break
        if t < true_onset:
            lo = t
        else:
            hi = t
            break
    return lo - 4.0 - 1e-9 <= got <= hi + 4.0 + 1e-9


def check(name, ts, vs, want_label, true_onset=None):
    got = solve(ts, vs)
    ok = got["label"] == want_label
    detail = f"got {got['label']}"
    if want_label in ("sustained_rise", "step_stable", "spike_recovery"):
        ok = ok and bracket_ok(ts, true_onset, got["onset_time"])
        detail += f" onset={got['onset_time']} true={true_onset}"
    status = "ok " if ok else "FAIL"
    print(f"[{status}] {name}: want {want_label}, {detail}")
    if not ok:
        FAILS.append(name)


def daily(n_days, step=1.0):
    return [i * step for i in range(int(n_days / step) + 1)]


def noise(rng, level, frac):
    return level * (1.0 + rng.uniform(-frac, frac))


def series(ts, fn, rng, frac=0.03):
    return [max(1e-6, fn(t) * (1.0 + rng.uniform(-frac, frac))) for t in ts]


def main():
    rng = random.Random(20261205)

    # 1. flat with noise
    ts = daily(90)
    check("flat", ts, series(ts, lambda t: 5.0, rng), "no_change")

    # 2. flat with floor duty cycle (inactive low readings interleaved)
    ts = []
    vs = []
    t = 0.0
    i = 0
    while t <= 90:
        ts.append(round(t, 3))
        vs.append(0.05 if i % 3 == 0 else noise(rng, 2.0, 0.04))
        t += 0.9
        i += 1
    check("flat duty cycle", ts, vs, "no_change")

    # 3. linear rise from day 30
    ts = daily(90)
    check("linear rise", ts,
          series(ts, lambda t: 5.0 if t < 30 else 5.0 + (t - 30) / 6.0, rng),
          "sustained_rise", 30.0)

    # 4. accelerating rise from day 40
    ts = daily(90)
    check("accelerating rise", ts,
          series(ts, lambda t: 5.0 if t < 40 else 5.0 + (t - 40) ** 2 / 90.0, rng),
          "sustained_rise", 40.0)

    # 5. two-stage rise: step at 30, flat, rise from 60
    ts = daily(90)
    check("two-stage rise", ts,
          series(ts, lambda t: 5.0 if t < 30 else (8.0 if t < 60 else 8.0 + (t - 60) / 4.0), rng),
          "sustained_rise", 30.0)

    # 6. slowing rise from day 25 (fast then slow, still rising)
    ts = daily(90)
    import math
    check("slowing rise", ts,
          series(ts, lambda t: 5.0 if t < 25 else 5.0 + 6.0 * (1 - math.exp(-(t - 25) / 18.0)), rng),
          "sustained_rise", 25.0)

    # 7. abrupt step at 50
    ts = daily(90)
    check("abrupt step", ts,
          series(ts, lambda t: 5.0 if t < 50 else 9.0, rng),
          "step_stable", 50.0)

    # 8. ramp step over days 50-54
    ts = daily(90)
    check("ramp step", ts,
          series(ts, lambda t: 5.0 if t < 50 else (5.0 + (t - 50) if t < 54 else 9.0), rng),
          "step_stable", 50.0)

    # 9. step across an inactive gap (no readings days 41-54, floor at 47)
    ts = [float(i) for i in range(0, 41)] + [47.0] + [float(i) for i in range(55, 91)]
    vs = series(ts, lambda t: 0.05 if t == 47.0 else (5.0 if t < 47 else 9.0), rng)
    check("step across gap", ts, vs, "step_stable", 50.0)

    # 10. step with brief overshoot
    ts = daily(90)
    check("step overshoot", ts,
          series(ts, lambda t: 5.0 if t < 50 else (12.0 if t < 53 else 9.0), rng),
          "step_stable", 50.0)

    # 11. spike with full recovery
    ts = daily(90)
    check("spike full recovery", ts,
          series(ts, lambda t: 5.0 if t < 40 else (11.0 if t < 48 else 5.0), rng),
          "spike_recovery", 40.0)

    # 12. spike with partial (mostly) recovery
    ts = daily(90)
    check("spike mostly recovered", ts,
          series(ts, lambda t: 5.0 if t < 40 else (11.0 if t < 48 else 5.6), rng),
          "spike_recovery", 40.0)

    # 13. rule A: 10 active readings among many floor readings
    ts = []
    vs = []
    for d in range(0, 91, 3):
        ts.append(float(d))
        vs.append(0.04)
    for d in range(30, 40):
        ts.append(float(d) + 0.5)
        vs.append(noise(rng, 3.0, 0.03))
    pairs = sorted(zip(ts, vs))
    check("rule A few active", [p[0] for p in pairs], [p[1] for p in pairs],
          "insufficient_data")

    # 14. rule B: 30 active readings spanning 10 days only
    ts = [i * 0.35 for i in range(30)]
    check("rule B short span", ts, series(ts, lambda t: 3.0, rng),
          "insufficient_data")

    # 15. rule C: flat, then 3 elevated readings in the last 2 days
    ts = daily(90)
    vs = series(ts, lambda t: 5.0, rng)
    for idx in range(len(ts) - 3, len(ts)):
        vs[idx] = 8.0
    check("rule C tail departure", ts, vs, "insufficient_data")

    # 16. tail step with enough readings/span to confirm (not rule C)
    ts = daily(90)
    check("late confirmed step", ts,
          series(ts, lambda t: 5.0 if t < 70 else 9.0, rng),
          "step_stable", 70.0)

    # 17. isolated glitches on a flat series
    ts = daily(90)
    vs = series(ts, lambda t: 5.0, rng)
    vs[20] = 40.0
    vs[45] = 0.01
    vs[60] = 35.0
    check("glitches", ts, vs, "no_change")

    # 18. restart transient after a gap: 3 decaying high readings, then base
    ts = [float(i) for i in range(0, 31)] + [45.0, 46.0, 47.0] + [float(i) for i in range(48, 91)]
    def f18(t):
        if t == 45.0:
            return 9.0
        if t == 46.0:
            return 7.5
        if t == 47.0:
            return 6.2
        return 5.0
    check("restart transient", ts, series(ts, f18, rng), "no_change")

    # 19. negligible drift (+8% over the whole series)
    ts = daily(90)
    check("negligible drift", ts,
          series(ts, lambda t: 5.0 + 0.4 * t / 90.0, rng), "no_change")

    # 20. falling series (no downward label exists)
    ts = daily(90)
    check("falling", ts,
          series(ts, lambda t: 15.0 if t < 45 else 6.0, rng), "no_change")

    # 21. large series: 30000 readings with a step; also a timing check
    ts = [i * 0.03 for i in range(30000)]
    vs = series(ts, lambda t: 5.0 if t < 540 else 9.0, rng, 0.02)
    start = time.time()
    check("large 30000 step", ts, vs, "step_stable", 540.0)
    print(f"      large case solve time: {time.time() - start:.2f}s (cap 1.2s)")

    # 22. rise with floor gaps throughout
    ts = []
    vs = []
    t = 0.0
    i = 0
    while t <= 120:
        ts.append(round(t, 3))
        if i % 4 == 3:
            vs.append(0.05)
        else:
            base = 4.0 if t < 50 else 4.0 + (t - 50) / 5.0
            vs.append(noise(rng, base, 0.04))
        t += 1.0
        i += 1
    check("rise with floor gaps", ts, vs, "sustained_rise", 50.0)

    # 23. spike with heavy noise
    ts = daily(90)
    check("spike heavy noise", ts,
          series(ts, lambda t: 5.0 if t < 40 else (10.0 if t < 49 else 5.0), rng, 0.12),
          "spike_recovery", 40.0)

    # 24. small step (+25%) with noise, like dev-4
    ts = daily(90)
    check("small step", ts,
          series(ts, lambda t: 2.0 if t < 55 else 2.5, rng, 0.025),
          "step_stable", 55.0)

    # 25. weekly-cycle baseline (recurring levels) with a step
    ts = daily(90)
    check("cycle + step", ts,
          series(ts, lambda t: (6.0 if int(t) % 14 < 7 else 7.5) if t < 55 else 11.0, rng),
          "step_stable", 55.0)

    # 26. spike that does NOT recover (stays high) is a step, not a spike
    ts = daily(90)
    check("no recovery = step", ts,
          series(ts, lambda t: 5.0 if t < 40 else 10.0, rng),
          "step_stable", 40.0)

    print()
    if FAILS:
        print(f"{len(FAILS)} FAILING: {', '.join(FAILS)}")
        return 1
    print("all synthetic cases passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
