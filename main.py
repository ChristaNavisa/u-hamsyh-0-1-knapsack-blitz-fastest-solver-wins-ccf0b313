"""Exact 0/1 knapsack solver for the make.fun Knapsack Blitz bounty.

Reads one batch of cases from /input/<id>.in and writes one optimal total
value per case to /output/<id>.out.  Standard input is closed and standard
output is not read.

How a case is solved depends on what makes it cheap.  Every case in the
bounty meets at least one of four bounds, so the cheapest applicable method
is always fast:

  * every usable item fits in the capacity -> the sum of the values;
  * few usable items (at most 30) and a huge capacity or total value
    -> meet in the middle, both halves reduced to non-dominated pairs;
  * capacity work cheaper than value work
    -> a Pareto-frontier walk over (weight, value) states, heaviest
       items first so the frontier stays narrow, falling back to a
       plain capacity table if the frontier ever grows too wide;
  * value work cheaper than capacity work
    -> a min-weight-per-value table, processed group by group (items of
       equal value share one transition), picking per group the cheapest
       of three exact transitions: a sparse sweep over reachable values,
       a divide-and-conquer transition, or the plain per-item update.

Before any of that, items that can never be used are dropped (heavier
than the capacity, or worth nothing), and for each distinct weight only
the best few values are kept: at most floor(W / w) items of weight w can
fit in any solution, so the rest can never belong to an optimum.  All
arithmetic is exact integers; there is no heuristic anywhere.
"""

import os
from bisect import bisect_right

BIG = 1 << 62


def _prune(pairs):
    """Keep the non-dominated (weight, value) pairs of a sorted list.

    Pairs come in sorted by weight, values ascending inside an equal
    weight.  Only the best value per weight can survive, and across
    weights only a pair whose value beats every lighter pair's.
    """
    pairs.sort()
    kept = []
    top = -1
    i = 0
    total = len(pairs)
    while i < total:
        w, v = pairs[i]
        j = i + 1
        while j < total and pairs[j][0] == w:
            v = pairs[j][1]
            j += 1
        if v > top:
            top = v
            kept.append((w, v))
        i = j
    return kept


def _half_pairs(part, cap):
    """Non-dominated (weight, value) pairs of one half's subsets.

    Subsets are built by doubling.  While the list is small it is pruned
    after every item, which collapses it on ordinary data; once it passes
    512 entries pruning mid-way is abandoned (on correlated data it
    shrinks nothing and only pays for repeated sorts) and the list is
    kept sorted so the single final prune is a cheap linear merge.
    """
    pairs = [(0, 0)]
    pruning = True
    for w, v in part:
        j = bisect_right(pairs, (cap - w, BIG))
        pairs += [(pw + w, pv + v) for pw, pv in pairs[:j]]
        if pruning and len(pairs) <= 512:
            pairs = _prune(pairs)
        else:
            pruning = False
            pairs.sort()
    return _prune(pairs)


def _meet_in_middle(items, cap):
    """Exact optimum by splitting the items into two halves."""
    half = len(items) // 2
    left = _half_pairs(items[:half], cap)
    right = _half_pairs(items[half:], cap)
    if len(left) > len(right):
        left, right = right, left
    best = 0
    j = len(right) - 1
    for w, v in left:
        room = cap - w
        while j >= 0 and right[j][0] > room:
            j -= 1
        if j >= 0:
            total = v + right[j][1]
            if total > best:
                best = total
    return best


def _dp_capacity(items, cap):
    """Plain capacity table, one C-speed pass per item."""
    dp = [0] * (cap + 1)
    for w, v in items:
        top = cap + 1 - w
        dp[w:] = list(map(max, dp[w:], [x + v for x in dp[:top]]))
    return dp[cap]


def _frontier_capacity(items, cap):
    """Pareto-frontier walk; falls back to a capacity table if wide.

    states holds the non-dominated (weight, value) pairs reachable with
    the items processed so far, sorted by weight with strictly rising
    values, so the last state's value is the best so far.  If the
    frontier grows past a third of the capacity the table is cheaper,
    so the frontier is poured into a capacity table and the remaining
    items run through that instead.
    """
    states = [(0, 0)]
    limit = cap // 3
    if limit < 256:
        limit = 256
    n = len(items)
    # Heaviest first: heavy items combine into few states, so the
    # frontier stays narrow for most of the run and only widens late.
    for idx in range(n - 1, -1, -1):
        w, v = items[idx]
        j = bisect_right(states, (cap - w, BIG))
        new = [(sw + w, sv + v) for sw, sv in states[:j]]
        states = _prune(sorted(states + new))
        if len(states) > limit:
            dp = [0] * (cap + 1)
            prev_w = 0
            prev_v = 0
            for sw, sv in states:
                if sw > prev_w:
                    dp[prev_w:sw] = [prev_v] * (sw - prev_w)
                prev_w, prev_v = sw, sv
            dp[prev_w:] = [prev_v] * (cap + 1 - prev_w)
            for w2, v2 in items[:idx]:
                top = cap + 1 - w2
                dp[w2:] = list(map(max, dp[w2:], [x + v2 for x in dp[:top]]))
            return dp[cap]
    return states[-1][1] if states else 0


def _sparse_group(dp, v, prefix, total_v, xs):
    """One equal-value group, sweeping only reachable values.

    xs lists the values reachable before this group.  Taking j items of
    the group (value v each, lightest first) moves value x0 to x0 + j*v
    at extra weight prefix[j].  Returns the new table and how many
    values became reachable.
    """
    k = len(prefix) - 1
    new = dp[:]
    added = 0
    for x0 in xs:
        base = dp[x0]
        top = (total_v - x0) // v
        if top > k:
            top = k
        for j in range(1, top + 1):
            x = x0 + j * v
            cand = base + prefix[j]
            if cand < new[x]:
                if new[x] >= BIG:
                    added += 1
                new[x] = cand
    return new, added


def _dc_group(dp, v, prefix, total_v):
    """One equal-value group, via a divide-and-conquer transition.

    For residue r mod v the transition is a min-plus convolution of the
    old table with the convex prefix sums, so the argmin moves only
    forward as the target value grows; that monotonicity lets the
    transition be computed in O(V log V) instead of O(V k).
    """
    k = len(prefix) - 1
    new = dp[:]
    for r in range(v):
        xs = list(range(r, total_v + 1, v))
        total = len(xs)
        if total == 0:
            continue

        def solve(lo, hi, s_lo, s_hi):
            if lo > hi:
                return
            mid = (lo + hi) // 2
            t = mid
            x = xs[mid]
            best = BIG
            bs = None
            low_s = s_lo if s_lo > t - k else t - k
            high_s = t if t < s_hi else s_hi
            for s in range(low_s, high_s + 1):
                cand = dp[r + s * v] + prefix[t - s]
                if cand < best:
                    best = cand
                    bs = s
            if best < new[x]:
                new[x] = best
            if bs is None:
                solve(lo, mid - 1, s_lo, s_hi)
                solve(mid + 1, hi, s_lo, s_hi)
            else:
                solve(lo, mid - 1, s_lo, bs)
                solve(mid + 1, hi, bs, s_hi)

        solve(0, total - 1, 0, total - 1)
    return new


def _value_item(dp, w, v, total_v):
    """Plain per-item update of a min-weight-per-value table."""
    top = total_v + 1 - v
    dp[v:] = list(map(min, dp[v:], [x + w for x in dp[:top]]))
    return dp


def _value_dp(items, cap, total_v):
    """Min weight for every exact value, group by group.

    dp[x] is the least weight reaching value exactly x (BIG when
    unreachable).  Items sharing a value are handled as one group with
    prefix sums of their lightest weights first, and each group takes
    the cheapest of the three exact transitions by estimated cost.
    """
    groups = {}
    for w, v in items:
        groups.setdefault(v, []).append(w)
    dp = [BIG] * (total_v + 1)
    dp[0] = 0
    reach = 1
    for v, weights in groups.items():
        weights.sort()
        prefix = [0]
        for w in weights:
            prefix.append(prefix[-1] + w)
        k = len(weights)
        sparse_cost = reach * (k + 1) * 3 // 2 + total_v // 2
        dc_cost = total_v * ((total_v // v + 2).bit_length() + 1)
        item_cost = k * total_v * 7 // 10
        if sparse_cost < dc_cost and sparse_cost < item_cost:
            xs = [x for x in range(total_v + 1) if dp[x] < BIG]
            dp, added = _sparse_group(dp, v, prefix, total_v, xs)
            reach += added
        elif dc_cost < item_cost:
            dp = _dc_group(dp, v, prefix, total_v)
            reach = sum(1 for x in dp if x < BIG)
        else:
            for w in weights:
                dp = _value_item(dp, w, v, total_v)
            reach = sum(1 for x in dp if x < BIG)
    for x in range(total_v, -1, -1):
        if dp[x] <= cap:
            return x
    return 0


def _truncate(items, cap):
    """Keep, per distinct weight, only the values that can ever fit.

    At most cap // w items of weight w fit in any solution, so only the
    cap // w most valuable of them can belong to an optimum.  Returns
    the kept items sorted by weight, and their total value.
    """
    by_weight = {}
    for w, v in items:
        group = by_weight.get(w)
        if group is None:
            by_weight[w] = [v]
        else:
            group.append(v)
    kept = []
    total_v = 0
    for w in sorted(by_weight):
        values = by_weight[w]
        limit = cap // w
        if len(values) > limit:
            values.sort(reverse=True)
            values = values[:limit]
        for v in values:
            kept.append((w, v))
            total_v += v
    return kept, total_v


def _solve_case(items, cap, total_w, total_v):
    """Optimal total value of one case.

    items holds the usable (weight, value) pairs, weight >= 1, value > 0.
    """
    if not items:
        return 0
    if total_w <= cap:
        return total_v
    if len(items) > 64:
        items, total_v = _truncate(items, cap)
    n = len(items)
    cap_cost = n * (cap + 1)
    val_cost = n * (total_v + 1)
    if n <= 30:
        pairs = (1 << (n // 2)) + (1 << (n - n // 2))
        if pairs * 8 < cap_cost and pairs * 8 < val_cost:
            return _meet_in_middle(items, cap)
    if cap_cost <= val_cost:
        return _frontier_capacity(items, cap)
    return _value_dp(items, cap, total_v)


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
        if n >= 500 and sum(nums[pos:pos + 2 * n:2]) <= cap:
            # Every item fits: no item can be heavier than the total
            # weight, and zero-value items add nothing.  Answered with
            # C-speed slice sums, without building the item list.
            append(str(sum(nums[pos + 1:pos + 2 * n:2])))
            pos += 2 * n
            continue
        items = []
        total_w = 0
        total_v = 0
        free = 0
        for _ in range(n):
            w, v = nums[pos], nums[pos + 1]
            pos += 2
            if v == 0:
                continue
            if w == 0:
                free += v
                continue
            if w > cap:
                continue
            items.append((w, v))
            total_w += w
            total_v += v
        append(str(free + _solve_case(items, cap, total_w, total_v)))
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join("/output", out_name), "w") as handle:
        handle.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
