# 0/1 Knapsack Blitz — exact hybrid solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/eggyjroot/makefun-knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/eggyjroot/makefun-knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry program for the make.fun bounty "0/1 Knapsack Blitz: Fastest Solver
Wins". Python 3.13, standard library only. Reads the batch from
`/input/<id>.in` (or `MAKEFUN_INPUT_DIR`), writes exact optima to
`/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`).

Per case: all-fit shortcut, usable filter with same-weight top-k
reduction, Martello–Toth reduced-cost fixing against the fractional
bound (with the U2 bound), then the core is solved by the cheapest
exact method — SWAR big-int DP over capacities or values (including a
10-op B10 lane), Pareto-frontier meet-in-the-middle, or multi-stage
Pisinger expanding-core fixing. A fitted frontier cost model with a
budgeted two-phase race dispatches between SWAR and MITM. Modules are
split per case class and imported lazily, so each timed run only pays
to compile the code its case class needs. MIT license.
