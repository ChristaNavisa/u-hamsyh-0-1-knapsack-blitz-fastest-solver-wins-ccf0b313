# 0/1 Knapsack Blitz — Fastest Exact Solver

[![0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ChristaNavisa/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![Reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ChristaNavisa/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in Python 3.13, standard library only, built for
the [0/1 Knapsack Blitz bounty](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313):
it reads a batch of cases from `/input/<id>.in` and writes one optimal total
value per case to `/output/<id>.out`. No heuristics anywhere — every answer
is the exact optimum, and speed is the whole game after that.

## How it works

Each case is dispatched to the cheapest exact method for the bound it meets:

- **Every usable item fits** — the answer is the sum of the values.
- **`n * W` small** — DP over capacities, updated with slice/map passes.
- **`n * total-value` small** — DP over values ("least weight reaching at
  least this value", monotone, so the answer is a single bisect).
- **`n <= 30`** — meet in the middle; both halves are pruned to
  non-dominated (weight, value) pairs, incrementally while the frontier
  stays small.

Items heavier than `W` can never be used and items of value 0 never help,
so both are dropped before any method runs.

## Run it

```sh
python3 main.py
```

It reads the single file in `/input` and writes the answers to `/output`
with the same `<id>.out` name. Standard input is closed and standard
output is not read.

## Checks

- All 4 public examples in the kit pass byte-for-byte against
  `examples/reference/`.
- 783 randomized cross-checks against two independent references
  (subset enumeration and a dict-based Pareto frontier) across every
  regime in the rules — small, meet-in-the-middle, value-DP, capacity-DP,
  all-fit, and hand-made edge cases — with zero mismatches.
- Two runs over the practice example produce byte-identical output.
