"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads one batch of cases from /input/<id>.in and writes one answer per
case to /output/<id>.out. For local runs, pass input and output paths
as the first two arguments.

Per case the solver picks the cheapest exact method for that case:

- every usable item fits: the answer is the sum of the values;
- tiny capacity (W <= 120): bounded knapsack grouped by weight, taking
  the best values first inside each weight class;
- tiny total value: a DP over values (minimum weight per value);
- tiny item count: meet in the middle with Pareto pruning;
- otherwise: Lagrangian core reduction. A dual multiplier from the
  fractional break item gives an upper bound; any item whose reduced
  profit is larger than the gap to a greedy lower bound is fixed in or
  out of every optimal solution (all in exact integer arithmetic).
  The small unfixed core is then solved by meet in the middle, a
  packed-integer DP over capacities, a DP over values, or a Pareto
  frontier DP, whichever is cheapest for that core.

Everything is exact integer arithmetic; the result is deterministic.
"""

import os
import sys
from bisect import bisect_right


def _grouped_dp(items, cap):
    """Exact bounded knapsack for small capacities.

    Items sharing a weight form one class; taking k of them must take
    the k largest values, so each class contributes a prefix-sum table.
    """
    groups = {}
    for w, v in items:
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    dp = [-1] * (cap + 1)
    dp[0] = 0
    for w, vals in groups.items():
        vals.sort(reverse=True)
        pref = [0]
        s = 0
        for v in vals:
            s += v
            pref.append(s)
        kmax = len(vals)
        lim = cap // w
        if kmax > lim:
            kmax = lim
        old = dp
        new = old[:]
        for c in range(cap + 1):
            best = new[c]
            maxk = c // w
            if maxk > kmax:
                maxk = kmax
            for k in range(1, maxk + 1):
                pv = old[c - k * w]
                if pv >= 0:
                    cand = pv + pref[k]
                    if cand > best:
                        best = cand
            new[c] = best
        dp = new
    return max(dp)


def _value_dp(items, cap, total_v):
    """Exact DP over values: dp[v] is the least weight reaching v."""
    inf = 10 ** 30
    dp = [inf] * (total_v + 1)
    dp[0] = 0
    for wi, vi in items:
        for v in range(total_v, vi - 1, -1):
            p = dp[v - vi]
            if p != inf:
                nw = p + wi
                if nw < dp[v]:
                    dp[v] = nw
    for v in range(total_v, -1, -1):
        if dp[v] <= cap:
            return v
    return 0


def _prune(pairs):
    """Sort (weight, value) pairs and drop dominated ones."""
    pr = []
    mv = -1
    for w, v in sorted(pairs):
        if pr and pr[-1][0] == w:
            pr[-1] = (w, v)
            mv = v
        elif v > mv:
            pr.append((w, v))
            mv = v
    return pr


def _enum_pruned(items, cap):
    """All Pareto-optimal (weight, value) subset pairs of items."""
    cur = [(0, 0)]
    for wi, vi in items:
        add = [(w + wi, v + vi) for (w, v) in cur if w + wi <= cap]
        cur = cur + add
        if len(cur) > 256:
            cur = _prune(cur)
    return _prune(cur)


def _mitm(items, cap):
    """Exact meet in the middle with Pareto pruning on both halves."""
    h = len(items) // 2
    left = _enum_pruned(items[:h], cap)
    right = _enum_pruned(items[h:], cap)
    rw = [w for w, _ in right]
    rv = [v for _, v in right]
    best = 0
    for w, v in left:
        i = bisect_right(rw, cap - w) - 1
        if i >= 0:
            t = v + rv[i]
            if t > best:
                best = t
    return best


def _swar_dp(items, cap, total_v):
    """Exact DP over capacities with packed-integer lanes.

    One big integer holds cap + 1 lanes of `lane` bits; lane w holds
    the best value at exact weight w, biased by one (0 = unreachable).
    The guard bit of each lane makes the lane-wise maximum exact.
    """
    maxv = 0
    for _, v in items:
        if v > maxv:
            maxv = v
    span = total_v + 1 + maxv
    bits = span.bit_length() + 1
    lane = ((bits + 7) // 8) * 8
    lanes = cap + 1
    total_bits = lanes * lane
    lane_bytes = lane // 8
    ones_pat = b"\x01" + b"\x00" * (lane_bytes - 1)
    guard_pat = b"\x00" * (lane_bytes - 1) + b"\x80"
    ones = int.from_bytes(ones_pat * lanes, "little")
    guard = int.from_bytes(guard_pat * lanes, "little")
    mask = (1 << total_bits) - 1
    lane_full = (1 << lane) - 1
    dp = 1
    for wi, vi in items:
        z = (dp << (wi * lane)) & mask
        cand = z + vi * ones
        nonzero = ((z | guard) - ones) & guard
        zmask = (((guard ^ nonzero) >> (lane - 1)) * lane_full) & mask
        cand &= ~zmask
        ge = ((dp | guard) - cand) & guard
        gmask = ((ge >> (lane - 1)) * lane_full) & mask
        dp = ((dp & gmask) | (cand & ~gmask)) & mask
    raw = dp.to_bytes((total_bits + 7) // 8, "little")
    best = 0
    for i in range(lanes):
        val = int.from_bytes(raw[i * lane_bytes:(i + 1) * lane_bytes],
                             "little")
        if val > best:
            best = val
    return best - 1


def _pareto(items, cap):
    """Exact DP over the Pareto frontier of (weight, value) pairs."""
    fr = [(0, 0)]
    for wi, vi in items:
        add = [(w + wi, v + vi) for (w, v) in fr if w + wi <= cap]
        merged = []
        i = 0
        j = 0
        nf = len(fr)
        na = len(add)
        while i < nf and j < na:
            if (fr[i][0], fr[i][1]) <= (add[j][0], add[j][1]):
                merged.append(fr[i])
                i += 1
            else:
                merged.append(add[j])
                j += 1
        if i < nf:
            merged.extend(fr[i:])
        if j < na:
            merged.extend(add[j:])
        pr = []
        mv = -1
        for w, v in merged:
            if pr and pr[-1][0] == w:
                pr[-1] = (w, v)
                mv = v
            elif v > mv:
                pr.append((w, v))
                mv = v
        fr = pr
    return fr[-1][1]


def _dispatch(core, cap):
    """Pick the cheapest exact engine for the unfixed core."""
    m = len(core)
    if m == 1:
        return core[0][1]
    total_v = 0
    for _, v in core:
        total_v += v
    if cap <= 120:
        return _grouped_dp(core, cap)
    if m * total_v <= 200000:
        return _value_dp(core, cap, total_v)
    if m <= 22:
        return _mitm(core, cap)
    maxv = 0
    for _, v in core:
        if v > maxv:
            maxv = v
    bits = (total_v + 1 + maxv).bit_length() + 1
    lane = ((bits + 7) // 8) * 8
    if (cap + 1) * lane <= 600000 and m * (cap + 1) <= 3000000:
        return _swar_dp(core, cap, total_v)
    if m <= 34:
        return _mitm(core, cap)
    if m * total_v <= 1000000:
        return _value_dp(core, cap, total_v)
    return _pareto(core, cap)


def _core_solve(items, cap):
    """Lagrangian core reduction, then the cheapest exact core engine.

    Items are ordered by value per weight. With the break item's
    density as the dual multiplier, the scaled bound is
    S = bv * cap + sum of positive scaled reduced profits, and an item
    is fixed in (out) when forcing it out (in) cannot reach the greedy
    lower bound. All arithmetic is exact integers.
    """
    order = sorted(items, key=lambda iv: iv[1] / iv[0], reverse=True)
    rem = cap
    gval = 0
    maxv = 0
    cw = 0
    bi = -1
    for i, (w, v) in enumerate(order):
        if v > maxv:
            maxv = v
        if w <= rem:
            rem -= w
            gval += v
        if bi < 0:
            if cw + w > cap:
                bi = i
            else:
                cw += w
    if bi < 0:
        return sum(v for _, v in items)
    lb = gval if gval > maxv else maxv
    bw, bv = order[bi]
    s = bv * cap
    diffs = []
    for w, v in order:
        d = v * bw - bv * w
        diffs.append(d)
        if d > 0:
            s += d
    wlb = bw * lb
    base = 0
    left = cap
    core = []
    for (w, v), d in zip(order, diffs):
        if d > 0:
            if s - d < wlb:
                base += v
                left -= w
            else:
                core.append((w, v))
        elif d < 0:
            if s + d < wlb:
                pass
            else:
                core.append((w, v))
        else:
            core.append((w, v))
    core = [(w, v) for (w, v) in core if w <= left]
    if not core:
        return base
    return base + _dispatch(core, left)


def _solve_case(items, cap):
    """Exact optimum for one case; items are usable with value > 0."""
    n = len(items)
    if n == 1:
        return items[0][1]
    if cap <= 120:
        return _grouped_dp(items, cap)
    total_v = 0
    for _, v in items:
        total_v += v
    if n * total_v <= 200000:
        return _value_dp(items, cap, total_v)
    if n <= 16:
        return _mitm(items, cap)
    return _core_solve(items, cap)


def main():
    argv = sys.argv
    if len(argv) > 2:
        in_path = argv[1]
        out_path = argv[2]
    else:
        names = os.listdir("/input")
        names.sort()
        name = names[0]
        in_path = os.path.join("/input", name)
        out_path = os.path.join("/output", name[:-3] + ".out")
    with open(in_path, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    p = 1
    out_lines = []
    for _ in range(t):
        n = nums[p]
        cap = nums[p + 1]
        p += 2
        items = []
        sw = 0
        sv = 0
        for _ in range(n):
            w = nums[p]
            v = nums[p + 1]
            p += 2
            if w <= cap and v > 0:
                items.append((w, v))
                sw += w
                sv += v
        if sw <= cap:
            out_lines.append(str(sv))
        else:
            out_lines.append(str(_solve_case(items, cap)))
    with open(out_path, "w") as f:
        f.write("\n".join(out_lines))
        f.write("\n")


if __name__ == "__main__":
    main()
