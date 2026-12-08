# 0/1 Knapsack Blitz — Exact Solver r4

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/competitions/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ChristaNavisa/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rank.svg)](https://make.fun/competitions/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/ChristaNavisa/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/reward.svg)](https://make.fun/competitions/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13, standard library only, for the
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/competitions/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
bounty on make.fun.

## How it works

The program reads a batch of cases from `/input/<id>.in` and writes one
exact optimum per case to `/output/<id>.out`. For each case it picks the
cheapest exact method for that case:

- every usable item fits: the answer is the sum of the values;
- tiny capacity: bounded knapsack grouped by weight;
- tiny total value: a DP over values (least weight per value);
- tiny item count: meet in the middle with Pareto pruning;
- otherwise: Lagrangian core reduction — a dual multiplier from the
  fractional break item gives an upper bound, items whose reduced profit
  beats the gap to a greedy lower bound are fixed in or out of every
  optimal solution (exact integer arithmetic throughout), and the small
  unfixed core is solved by meet in the middle, a packed-integer DP over
  capacities, a DP over values, or a Pareto frontier DP.

No heuristics, no approximations: every answer is the exact optimum.
