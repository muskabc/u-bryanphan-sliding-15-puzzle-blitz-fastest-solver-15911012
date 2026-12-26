# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun competition](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![make.fun rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/muskabc/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard)
[![make.fun reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/muskabc/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact solver for the 4x4 sliding puzzle: given one or more boards, it
prints the exact minimum number of single-tile slides needed to reach
the solved board for each, in order. Every answer is proven optimal
by the program's own exact search.

## Method

Additive (disjoint) pattern databases, precomputed offline and shipped
in `tables.txt` (deflated, base64 text). The 15 tiles are partitioned
into three groups of five in two ways (a "blocks" partition and a
"snake" partition). For each group, a table gives — for every
placement of its five tiles — half the excess of the group's
pattern-database value (the fewest moves of that group's tiles that
bring them home, minimised over the blank's starting cell) over the
group's Manhattan distance. Summing the three group values of a
partition gives an admissible lower bound, because every move slides
a tile of exactly one group. Reflecting the board in the main
diagonal gives two further partitions whose bounds are read from the
same tables, and the heuristic is the maximum of the four bounds.

The search is A* with buckets indexed by f = g + h, expanding rounds
of increasing f; inside a round, boards met within six moves of the
start are opened first and the rest in decreasing g, which reaches
the goal early in the final round. A pathmax correction keeps f from
decreasing along a path, and a best-g table prevents reopening a
board with no fewer moves made. The goal is accepted only when opened
from the lowest remaining f round, so no shorter solution can exist.

`tools/make_tables.py` regenerates `tables.txt` from scratch (0-1 BFS
over each group's abstract state space); it takes a few minutes and
is not run by the entry itself.

## Run it

In the grading environment the program reads the single file in
`/input` and writes answers to the matching file in `/output`.
Otherwise it reads boards from standard input and writes answers to
standard output:

```sh
python3 main.py < boards.txt
```

Input is boards back to back with no separator or count: each board
is four lines of four space-separated integers 0..15 (0 is the
blank). Output is one integer per board, in order.
