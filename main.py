#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line {"timestamps": [...], "values": [...]} from each
.in file in MAKEFUN_INPUT_DIR (default /input) and writes one UTF-8 JSON
line {"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13, standard library only.

Method (robust heuristic, all in log space where it matters):
  1. Split off low inactive ("floor") readings: a tight low cluster
     separated from the active values by a large log gap and at most ~15%
     of the active median level.
  2. Drop isolated sensor glitches (single readings far from both
     neighbours). Glitch timestamps still count as active timestamps for
     the insufficient_data rules, as the brief requires.
  3. Apply rules A (fewer than 15 active readings) and B (active span
     under 14 days) exactly as specified.
  4. Track the level as a rolling median over +-7 readings. A departure
     is a sustained rise of that level above the early baseline. A
     candidate level is rejected when it already appeared as a recurring
     operating level before the candidate (a level is "old" when more
     than 10% of the earlier readings exceed it); the scan then looks
     for a distinctly higher level. This separates genuine changes from
     recurring operating levels and brief transients, which decay.
  5. Classify the post-onset shape from the local pre-onset level, the
     end level, the mid-post level and the peak: a return toward the
     pre level after a clear peak is a spike_recovery; a flat elevated
     end is a step_stable; an end still clearly above the mid-post
     level is a sustained_rise.
  6. Rule C: a clear upward departure confined to the last 2-5 elevated
     readings, with the time condition from the brief, is
     insufficient_data -- unless the tail level was seen before (a
     return to an earlier high regime), the tail decays (a restart
     transient) or it follows a long inactive gap.
  7. Onset is the midpoint of the bracket between the last reading at
     or below the onset threshold (baseline + 85% of the way to the
     post-onset level) and the first reading above it.
"""
import json
import math
import os


# ---------------------------------------------------------------- helpers

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    if len(s) == 1:
        return s[0]
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


# ------------------------------------------------------- floor and glitch

def split_floor(ts, vs):
    """Boolean mask: True where the reading is a low inactive (floor)
    reading. A floor cluster is a low cluster separated from the active
    values by a large log gap and at most ~15% of the active median."""
    n = len(vs)
    order = sorted(range(n), key=lambda i: vs[i])
    logs = [math.log(vs[i]) for i in order]
    best_gap = 0.0
    best_idx = -1
    for i in range(n - 1):
        g = logs[i + 1] - logs[i]
        if g > best_gap:
            best_gap = g
            best_idx = i
    floor = [False] * n
    if best_idx >= 0 and best_gap >= math.log(2.5):
        lo = [vs[order[j]] for j in range(best_idx + 1)]
        hi = [vs[order[j]] for j in range(best_idx + 1, n)]
        # The active side must be a real population, not a lone spike:
        # otherwise a single huge glitch would invert the split.
        if (len(lo) >= 2 and len(hi) >= 10 and len(hi) >= 0.15 * n
                and lo and hi and median(lo) <= 0.15 * median(hi)):
            for j in range(best_idx + 1):
                floor[order[j]] = True
    return floor


def detect_glitches(vals):
    """Isolated single readings far from both neighbours. A real
    transition has inconsistent sides and is never flagged; a reading
    whose immediate neighbour is also elevated belongs to a recurring
    operating level, not a glitch."""
    n = len(vals)
    bad = [False] * n
    for i in range(n):
        lo = max(0, i - 5)
        hi = min(n, i + 6)
        neigh = [vals[j] for j in range(lo, hi) if j != i]
        if not neigh:
            continue
        m = median(neigh)
        if m <= 0:
            continue
        if vals[i] > 3.5 * m or vals[i] < 0.30 * m:
            left = [vals[j] for j in range(lo, i)]
            right = [vals[j] for j in range(i + 1, hi)]
            if left and right:
                lm, rm = median(left), median(right)
                if max(lm, rm) <= 2.0 * max(min(lm, rm), 1e-300):
                    # Isolated only if both immediate neighbours sit
                    # near the local median.
                    near = True
                    if i > 0 and not (vals[i - 1] <= 2.0 * m
                                       and vals[i - 1] >= 0.5 * m):
                        near = False
                    if i + 1 < n and not (vals[i + 1] <= 2.0 * m
                                           and vals[i + 1] >= 0.5 * m):
                        near = False
                    if near:
                        bad[i] = True
            else:
                bad[i] = True
    return bad


# ------------------------------------------------------------- rule C

def rule_c_or_no_change(clean, active, base):
    """Rule C: a clear upward departure confined to the last 2-5
    elevated readings is insufficient_data, unless the tail level was
    seen before, the tail decays (restart transient) or it follows a
    long inactive gap. Otherwise no_change."""
    ct = [c[0] for c in clean]
    cv = [c[1] for c in clean]
    m = len(clean)
    k0 = max(6, m // 5)
    early_hi = quantile(cv[:k0], 0.90)
    thr = base * 1.20
    k = 0
    j = m - 1
    while j >= 0 and cv[j] > thr:
        k += 1
        j -= 1
    if 2 <= k <= 5:
        tail = cv[m - k:]
        tail_med = median(tail)
        first_el = ct[m - k]
        last_pre = ct[m - k - 1] if m - k - 1 >= 0 else None
        decays = tail[-1] < 0.8 * tail[0]
        gap = (first_el - last_pre) if last_pre is not None else 0.0
        at = [a[0] for a in active]
        pre_act = [x for x in at if x < first_el]
        last_pre_act = pre_act[-1] if pre_act else first_el
        t_mid = 0.5 * (last_pre_act + first_el)
        if (tail_med > early_hi * 1.10 and not decays and gap <= 10.0
                and at[-1] - t_mid < 7.0):
            return "insufficient_data", None
    return "no_change", None


# -------------------------------------------------------------- classify

def classify(ts, vs):
    n = len(vs)
    if n == 0:
        return "insufficient_data", None
    floor = split_floor(ts, vs)
    active = [(ts[i], vs[i]) for i in range(n) if not floor[i]]
    # Rule A: fewer than 15 active readings (glitches count as active).
    if len(active) < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days (glitch timestamps count).
    if active[-1][0] - active[0][0] < 14.0:
        return "insufficient_data", None
    avals = [a[1] for a in active]
    gl = detect_glitches(avals)
    clean = [active[i] for i in range(len(active)) if not gl[i]]
    if len(clean) < 8:
        return "insufficient_data", None
    ct = [c[0] for c in clean]
    cv = [c[1] for c in clean]
    m = len(clean)

    k0 = max(6, m // 5)
    base = median(cv[:k0])
    if base <= 0:
        return "no_change", None
    log_base = math.log(base)

    # Rolling median level over +-7 readings, in log space.
    logs = [math.log(x) for x in cv]
    level = []
    for i in range(m):
        w = logs[max(0, i - 7):min(m, i + 8)]
        level.append(median(w))
    suf_max = [float("-inf")] * (m + 1)
    for i in range(m - 1, -1, -1):
        suf_max[i] = level[i] if level[i] > suf_max[i + 1] else suf_max[i + 1]

    # Departure scan: sustained rise of the level above the early
    # baseline, where the level must be new (not a recurring operating
    # level seen before the candidate).
    cand = None
    cur = log_base + math.log(1.12)
    i = 0
    while i < m:
        if level[i] > cur:
            ok = 0
            for j in range(i, min(m, i + 7)):
                if level[j] > log_base + math.log(1.06):
                    ok += 1
                else:
                    break
            if ok >= 5 and suf_max[i] > log_base + math.log(1.15):
                # Sustained level just after the transition (not the
                # transition windows themselves).
                tlev = math.exp(median(
                    level[min(m - 1, i + 3):min(m, i + 10)]))
                pre = cv[:i]
                # Old level? Reject when the level is barely above the
                # earlier upper quartile, or when it already recurred
                # as a separate operating level before the candidate
                # (two or more runs of readings above it; one run may
                # be a brief transient).
                runs = 0
                in_run = False
                for x in pre:
                    if x > tlev:
                        if not in_run:
                            runs += 1
                            in_run = True
                    else:
                        in_run = False
                old = (bool(pre)
                       and quantile(pre, 0.75) * 1.10 >= tlev) or runs >= 2
                if not old:
                    cand = i
                    break
                # Old level: look for a distinctly higher one next.
                cur = math.log(tlev) + math.log(1.10)
                i += 1
                continue
        i += 1

    if cand is None:
        return rule_c_or_no_change(clean, active, base)

    # A change confirmed only by a handful of tail readings may be rule C.
    post_n = m - cand
    post_span = ct[-1] - ct[cand]
    if post_n < 7 or post_span < 14.0:
        lab, _ = rule_c_or_no_change(clean, active, base)
        if lab == "insufficient_data":
            return lab, None

    # Local pre-onset level: median of readings in the 28 days before
    # the candidate (at least the last 12 readings). lp_hi, the 75th
    # percentile of the same window, tracks the top operating mode
    # when the baseline is bimodal; it is used for the spike check.
    pre_idx = [j for j in range(cand) if ct[cand] - ct[j] <= 28.0]
    if len(pre_idx) < 6:
        pre_idx = list(range(max(0, cand - 12), cand))
    pre_vals = [cv[j] for j in pre_idx]
    lp = median(pre_vals) if pre_idx else base
    lp_hi = quantile(pre_vals, 0.75) if pre_idx else base

    ke = max(5, m // 7)
    end_level = median(cv[-ke:])
    peak = math.exp(suf_max[cand])
    post = cv[cand:]
    mid_level = median(post[:max(1, len(post) // 2)])
    # Level just after onset (first 7 days): the reference for the
    # onset threshold. For a rise this stays well below the end level,
    # which would otherwise push the onset far too late.
    p7_vals = [cv[j] for j in range(cand, m)
               if ct[j] - ct[cand] <= 7.0]
    p7 = median(p7_vals) if len(p7_vals) >= 3 else median(post)

    if (peak >= lp_hi * 1.4 and end_level <= lp_hi * 1.35
            and end_level <= lp_hi + 0.4 * (peak - lp_hi)):
        label = "spike_recovery"
        p_level = peak
    elif end_level > lp * 1.10:
        if end_level > mid_level * 1.15:
            label = "sustained_rise"
        else:
            label = "step_stable"
        p_level = p7
    else:
        # The departure fizzled out: a transient, not a change.
        return "no_change", None

    # Onset: first reading above baseline + 85% of the way to the
    # post-onset level, confirmed by the following readings, bracketed
    # with the previous reading.
    thr = lp + 0.85 * (p_level - lp)
    onset = None
    start = max(0, cand - 12)
    for j in range(start, m):
        if cv[j] > thr:
            nxt = cv[j:min(m, j + 5)]
            if len(nxt) >= 3 and median(nxt) > lp * 1.08:
                onset = 0.5 * (ct[j - 1] + ct[j]) if j > 0 else ct[j]
                break
    if onset is None:
        onset = ct[cand]
    onset = min(max(onset, ct[0]), ct[-1])
    return label, onset


# ------------------------------------------------------------------ I/O

def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.loads(f.read().strip())
    ts = [float(x) for x in data["timestamps"]]
    vs = [float(x) for x in data["values"]]
    label, onset = classify(ts, vs)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if name.endswith(".in"):
            stem = name[:-3]
            process_file(os.path.join(in_dir, name),
                         os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
