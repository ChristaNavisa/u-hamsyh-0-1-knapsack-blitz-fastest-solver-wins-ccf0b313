# 0/1 Knapsack Blitz — Fastest Solver Wins

Exact 0/1 knapsack solver in pure Python 3.13 standard library.

`main.py` reads one batch of cases from `/input/<id>.in` and writes one
optimal total value per case to `/output/<id>.out`.

## Method

Each case is solved by the cheapest exact method for its shape:

- every usable item fits → sum of the values;
- at most 30 usable items and a huge capacity or total value → meet in
  the middle, with both halves reduced to non-dominated (weight, value)
  pairs;
- capacity work cheaper than value work → a Pareto-frontier walk over
  (weight, value) states, with a fallback to a plain capacity table if
  the frontier ever grows too wide;
- value work cheaper than capacity work → a min-weight-per-value table,
  processed group by group (equal values share one transition), each
  group taking the cheapest of three exact transitions: a sparse sweep
  over reachable values, a divide-and-conquer transition (the argmin is
  monotone because the prefix sums are convex), or the plain per-item
  update.

Before any of that, unusable items are dropped (heavier than the
capacity, or worth nothing), and for each distinct weight only the
`floor(W / w)` most valuable items are kept — no solution can hold more
of that weight. All arithmetic is exact integers; there is no heuristic.
