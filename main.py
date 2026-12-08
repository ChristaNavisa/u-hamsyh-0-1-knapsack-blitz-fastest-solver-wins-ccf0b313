"""Exact 0/1 knapsack solver for the make.fun Knapsack Blitz bounty.

Reads one batch of cases from /input/<id>.in and writes one optimal total
value per case to /output/<id>.out.  Standard input is closed and standard
output is not read, so everything goes through those two files.

Method, chosen per case (every case meets at least one of the four bounds
in the rules, so the cheapest applicable method is always fast):

  * every usable item fits           -> the sum of the values;
  * n * W small                       -> DP over capacities, slice/map based;
  * n * total-value small             -> DP over values ("min weight for at
                                         least this value", monotone, so the
                                         answer comes from one bisect);
  * n <= 30                           -> meet in the middle, both halves
                                         pruned to non-dominated pairs.

Items heavier than W can never be used and items of value 0 never help,
so both are dropped before any method runs.  All arithmetic is exact
integers; there is no heuristic anywhere.
"""

import os
from bisect import bisect_right


def dp_capacity(items, cap):
    """Max value with total weight at most cap.

    dp[c] is the best value with weight at most c; it stays non-decreasing,
    so dp[cap] is the answer.  Each item updates the table with two
    C-speed passes: a shifted copy plus the value, then an element-wise max.
    """
    dp = [0] * (cap + 1)
    for w, v in items:
        top = cap + 1 - w
        dp[w:] = list(map(max, dp[w:], [x + v for x in dp[:top]]))
    return dp[cap]


def dp_value(items, cap, total_v):
    """Max value with total weight at most cap, via min weight per value.

    best[x] is the least weight reaching value at least x.  It stays
    non-decreasing in x, so the answer is one bisect at the end.
    """
    best = [cap + 1] * (total_v + 1)
    best[0] = 0
    for w, v in items:
        top = total_v + 1 - v
        cand = [w] * v
        cand += [x + w for x in best[:top]]
        best = list(map(min, best, cand))
    return bisect_right(best, cap) - 1


def _prune(pairs):
    """Drop every (weight, value) pair another pair beats or matches.

    Pairs are sorted by weight; for equal weights only the best value is
    kept, and across weights only pairs whose value beats every lighter
    pair's.  A dropped pair can never belong to an optimum: the pair that
    beats it is a different subset of the same half, so swapping it in
    keeps the other half untouched.
    """
    pairs.sort()
    kept = []
    top_value = -1
    i = 0
    total = len(pairs)
    while i < total:
        w, v = pairs[i]
        i += 1
        while i < total and pairs[i][0] == w:
            if pairs[i][1] > v:
                v = pairs[i][1]
            i += 1
        if v > top_value:
            top_value = v
            kept.append((w, v))
    return kept


def _half_pairs(items, cap):
    """All non-dominated (weight, value) pairs of a half's subsets.

    The pair list is pruned after each item while it stays small: on
    random data the frontier collapses to a few dozen pairs, so the
    doubling never blows up.  Once the list passes 1024 entries the
    frontier is genuinely large and pruning mid-way would only pay for
    repeated sorts, so it is left for the single prune at the end.
    """
    pairs = [(0, 0)]
    for w, v in items:
        pairs += [(pw + w, pv + v) for pw, pv in pairs if pw + w <= cap]
        if len(pairs) <= 1024:
            pairs = _prune(pairs)
    pairs = _prune(pairs)
    weights = [p[0] for p in pairs]
    values = [p[1] for p in pairs]
    return weights, values


def meet_in_middle(items, cap):
    """Exact optimum by splitting the items into two halves."""
    half = len(items) // 2
    left_w, left_v = _half_pairs(items[:half], cap)
    right_w, right_v = _half_pairs(items[half:], cap)
    if len(right_w) > len(left_w):
        left_w, right_w = right_w, left_w
        left_v, right_v = right_v, left_v
    best = 0
    for w, v in zip(right_w, right_v):
        i = bisect_right(left_w, cap - w) - 1
        if i >= 0:
            total = v + left_v[i]
            if total > best:
                best = total
    return best


def frontier(items, cap):
    """Pareto-frontier DP; fallback for cases outside the stated bounds."""
    states = [(0, 0)]
    for w, v in items:
        merged = states + [(sw + w, sv + v) for sw, sv in states
                           if sw + w <= cap]
        merged.sort()
        kept = []
        top_value = -1
        for sw, sv in merged:
            if sv > top_value:
                top_value = sv
                kept.append((sw, sv))
        states = kept
    return states[-1][1] if states else 0


def solve_one(items, cap):
    """Optimal total value of one case.

    items is a list of (weight, value) with weight >= 1 and value >= 0.
    """
    usable = []
    total_w = 0
    total_v = 0
    for w, v in items:
        if w > cap or v == 0:
            continue
        usable.append((w, v))
        total_w += w
        total_v += v
    if not usable:
        return 0
    if total_w <= cap:
        return total_v
    n = len(usable)
    cap_cost = n * (cap + 1)
    val_cost = n * (total_v + 1)
    if n <= 30:
        mitm_cost = (1 << (n // 2)) + (1 << (n - n // 2))
        if mitm_cost * 8 < cap_cost and mitm_cost * 8 < val_cost:
            return meet_in_middle(usable, cap)
    if cap_cost <= val_cost:
        if cap <= 4000000:
            return dp_capacity(usable, cap)
        return frontier(usable, cap)
    if total_v <= 4000000:
        return dp_value(usable, cap, total_v)
    return frontier(usable, cap)


def main():
    names = os.listdir("/input")
    name = names[0]
    with open(os.path.join("/input", name), "rb") as handle:
        nums = list(map(int, handle.read().split()))
    pos = 0
    cases = nums[pos]
    pos += 1
    out = []
    append = out.append
    for _ in range(cases):
        n, cap = nums[pos], nums[pos + 1]
        pos += 2
        items = []
        for _ in range(n):
            items.append((nums[pos], nums[pos + 1]))
            pos += 2
        append(str(solve_one(items, cap)))
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join("/output", out_name), "w") as handle:
        handle.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
