#!/usr/bin/env python3
"""Exact fastest solver for the 4x4 sliding puzzle (15-puzzle).

Method
------
Additive (disjoint) pattern databases, precomputed offline by
tools/make_tables.py and shipped in tables.txt (deflated, base64).

The 15 tiles are partitioned into three groups of five in two ways:

  blocks:  {1,2,5,6,9}  {3,4,7,8,12}   {10,11,13,14,15}
  snake:   {1,2,3,4,8}  {7,6,5,9,10}   {11,12,15,14,13}

For each group a table stores, for every placement of its five tiles,
half the excess of the group's pattern-database value over the group's
Manhattan distance.  The pattern-database value of a group is the
fewest moves of that group's tiles that bring them home, minimised
over the blank's starting cell (blank moves through other tiles are
free in the abstraction, and only moves of the group's own tiles are
counted).  Because the groups are disjoint, the three group values
add up to an admissible lower bound on the number of moves still
needed: every move of a real solution moves a tile of exactly one
group, and the projection of a solution onto a group is a walk in
that group's abstraction whose counted cost is the number of moves
of that group's tiles.

Reflecting the board in the main diagonal maps each partition to a
second partition of the tiles, and the same tables read on the
reflected board give that partition's additive bound.  The heuristic
is the maximum of the four resulting bounds (blocks, reflected
blocks, snake, reflected snake), hence admissible.

Search is A* with buckets indexed by f = g + h.  Rounds of increasing
f are expanded in turn; inside a round, boards met within six moves
of the start are opened first (in increasing g) and the rest in
decreasing g, which reaches the goal early in the final round.
A pathmax correction (a child's h is raised to at least the parent's
h minus one) keeps f from decreasing along a path despite the
heuristic being inconsistent, and a best-g table prevents opening a
board again with no fewer moves made.  The goal is accepted only
when it is opened from the lowest remaining f round, so no shorter
solution can exist: the answer is proven optimal by the search.

Input/output: in the grading environment the single file in /input
is read and the answers are written to the matching file in /output.
Otherwise boards are read from standard input and answers written to
standard output.  A file holds boards back to back, each four lines
of four integers 0..15 (0 is the blank); one answer per board is
written, in order.
"""

import base64
import os
import sys
import zlib

# Tile groups of the two stored partitions (three groups of five).
PARTITIONS = (
    ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15)),
    ((1, 2, 3, 4, 8), (7, 6, 5, 9, 10), (11, 12, 15, 14, 13)),
)

# Neighbouring cells of each cell, in a fixed order.
NEIGHBOURS = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    _ns = []
    if _r > 0:
        _ns.append(_p - 4)
    if _r < 3:
        _ns.append(_p + 4)
    if _c > 0:
        _ns.append(_p - 1)
    if _c < 3:
        _ns.append(_p + 1)
    NEIGHBOURS.append(tuple((nb, 4 * nb) for nb in _ns))
NEIGHBOURS = tuple(NEIGHBOURS)

# Manhattan distance of each tile from each cell: MD[tile][cell].
MD = tuple(
    tuple(abs(p // 4 - (t - 1) // 4) + abs(p % 4 - (t - 1) % 4)
          for p in range(16))
    for t in range(16)
)

# Reflection in the main diagonal: tile and cell maps (both involutions).
REFLECT_TILE = [0] + [((t - 1) % 4) * 4 + (t - 1) // 4 + 1
                      for t in range(1, 16)]
TRANSPOSE_CELL = [(p % 4) * 4 + p // 4 for p in range(16)]

# For each tile, its (group, digit shift) in each stored partition.
# A group's table index packs the five tile positions in base 16:
# position of the i-th tile of the group at bits 4*i.
INFO = [None] * 16
for _t in range(1, 16):
    _e = []
    for _part in PARTITIONS:
        for _gi, _grp in enumerate(_part):
            if _t in _grp:
                _e.append((_gi, 4 * _grp.index(_t)))
    INFO[_t] = tuple(_e)

GOAL_CODE = sum(t << (4 * (t - 1)) for t in range(1, 16))
TABLE_SIZE = 1 << 20
MAX_F = 160
MAX_G = 88


def load_tables():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "tables.txt")
    with open(path, "rb") as fh:
        raw = zlib.decompress(base64.b64decode(fh.read()))
    return [raw[i * TABLE_SIZE:(i + 1) * TABLE_SIZE] for i in range(6)]


def solve(board, tables):
    """Exact minimum number of single-tile slides solving `board`."""
    t00, t01, t02, t20, t21, t22 = tables
    pos = [0] * 16
    for p, t in enumerate(board):
        pos[t] = p
    md = 0
    for t in range(1, 16):
        md += MD[t][pos[t]]

    # Table indices for the four bounds.  Bounds 0 and 2 read the two
    # stored partitions directly; bounds 1 and 3 read the same tables
    # on the reflected board, which is the reflected partition's bound.
    codes = [[0, 0, 0] for _ in range(4)]
    for t in range(1, 16):
        (g0, s0), (g2, s2) = INFO[t]
        codes[0][g0] |= pos[t] << s0
        codes[2][g2] |= pos[t] << s2
        p_ref = TRANSPOSE_CELL[pos[REFLECT_TILE[t]]]
        codes[1][g0] |= p_ref << s0
        codes[3][g2] |= p_ref << s2
    sum0 = md + 2 * (t00[codes[0][0]] + t01[codes[0][1]] + t02[codes[0][2]])
    sum1 = md + 2 * (t00[codes[1][0]] + t01[codes[1][1]] + t02[codes[1][2]])
    sum2 = md + 2 * (t20[codes[2][0]] + t21[codes[2][1]] + t22[codes[2][2]])
    sum3 = md + 2 * (t20[codes[3][0]] + t21[codes[3][1]] + t22[codes[3][2]])
    h0 = max(sum0, sum1, sum2, sum3)

    code = 0
    for p, t in enumerate(board):
        code |= t << (4 * p)
    if code == GOAL_CODE:
        return 0

    # Node tuple: board code (4 bits per cell), blank cell, g, h,
    # Manhattan distance, the four partition sums, and the twelve
    # group table indices (three per bound).
    start = (code, pos[0], 0, h0, md, sum0, sum1, sum2, sum3,
             codes[0][0], codes[0][1], codes[0][2],
             codes[1][0], codes[1][1], codes[1][2],
             codes[2][0], codes[2][1], codes[2][2],
             codes[3][0], codes[3][1], codes[3][2])
    buckets = [[] for _ in range(MAX_F * MAX_G)]
    top = [-1] * MAX_F
    buckets[h0 * MAX_G].append(start)
    top[h0] = 0
    best = {code: 0}
    best_get = best.get

    f = h0
    while f < MAX_F:
        base = f * MAX_G
        phase = 0
        gsel = 0
        t = top[f]
        while True:
            if phase == 0:
                if gsel > 6:
                    phase = 1
                    t = top[f]
                    continue
                stack = buckets[base + gsel]
                if not stack:
                    gsel += 1
                    continue
            else:
                while t >= 7 and not buckets[base + t]:
                    t -= 1
                if t < 7:
                    break
                stack = buckets[base + t]
            node = stack.pop()
            (code, blank, g, h, md, s0, s1, s2, s3,
             c00, c01, c02, c10, c11, c12,
             c20, c21, c22, c30, c31, c32) = node
            if g > best_get(code, 999):
                continue
            if code == GOAL_CODE:
                return g
            ng = g + 1
            shift_blank = 4 * blank
            for nb, shift_nb in NEIGHBOURS[blank]:
                tile = (code >> shift_nb) & 15
                ncode = code - (tile << shift_nb) + (tile << shift_blank)
                if ng >= best_get(ncode, 999):
                    continue
                dmd = MD[tile][blank] - MD[tile][nb]
                nmd = md + dmd
                (g0, sh0), (g2, sh2) = INFO[tile]
                (g1, sh1), (g3, sh3) = INFO[REFLECT_TILE[tile]]
                d = blank - nb
                dr = TRANSPOSE_CELL[blank] - TRANSPOSE_CELL[nb]

                if g0 == 0:
                    nc = c00 + (d << sh0)
                    ns0 = s0 + dmd + 2 * (t00[nc] - t00[c00])
                    nc00, nc01, nc02 = nc, c01, c02
                elif g0 == 1:
                    nc = c01 + (d << sh0)
                    ns0 = s0 + dmd + 2 * (t01[nc] - t01[c01])
                    nc00, nc01, nc02 = c00, nc, c02
                else:
                    nc = c02 + (d << sh0)
                    ns0 = s0 + dmd + 2 * (t02[nc] - t02[c02])
                    nc00, nc01, nc02 = c00, c01, nc

                if g1 == 0:
                    nc = c10 + (dr << sh1)
                    ns1 = s1 + dmd + 2 * (t00[nc] - t00[c10])
                    nc10, nc11, nc12 = nc, c11, c12
                elif g1 == 1:
                    nc = c11 + (dr << sh1)
                    ns1 = s1 + dmd + 2 * (t01[nc] - t01[c11])
                    nc10, nc11, nc12 = c10, nc, c12
                else:
                    nc = c12 + (dr << sh1)
                    ns1 = s1 + dmd + 2 * (t02[nc] - t02[c12])
                    nc10, nc11, nc12 = c10, c11, nc

                if g2 == 0:
                    nc = c20 + (d << sh2)
                    ns2 = s2 + dmd + 2 * (t20[nc] - t20[c20])
                    nc20, nc21, nc22 = nc, c21, c22
                elif g2 == 1:
                    nc = c21 + (d << sh2)
                    ns2 = s2 + dmd + 2 * (t21[nc] - t21[c21])
                    nc20, nc21, nc22 = c20, nc, c22
                else:
                    nc = c22 + (d << sh2)
                    ns2 = s2 + dmd + 2 * (t22[nc] - t22[c22])
                    nc20, nc21, nc22 = c20, c21, nc

                if g3 == 0:
                    nc = c30 + (dr << sh3)
                    ns3 = s3 + dmd + 2 * (t20[nc] - t20[c30])
                    nc30, nc31, nc32 = nc, c31, c32
                elif g3 == 1:
                    nc = c31 + (dr << sh3)
                    ns3 = s3 + dmd + 2 * (t21[nc] - t21[c31])
                    nc30, nc31, nc32 = c30, nc, c32
                else:
                    nc = c32 + (dr << sh3)
                    ns3 = s3 + dmd + 2 * (t22[nc] - t22[c32])
                    nc30, nc31, nc32 = c30, c31, nc

                nh = ns0
                if ns1 > nh:
                    nh = ns1
                if ns2 > nh:
                    nh = ns2
                if ns3 > nh:
                    nh = ns3
                if nh < h - 1:
                    nh = h - 1

                best[ncode] = ng
                nf = ng + nh
                buckets[nf * MAX_G + ng].append(
                    (ncode, nb, ng, nh, nmd, ns0, ns1, ns2, ns3,
                     nc00, nc01, nc02, nc10, nc11, nc12,
                     nc20, nc21, nc22, nc30, nc31, nc32))
                if ng > top[nf]:
                    top[nf] = ng
                if phase == 1 and nf == f and ng > t:
                    t = ng
        f += 1
    raise RuntimeError("no solution found")


def main():
    in_path = None
    out_path = None
    if os.path.isdir("/input"):
        names = sorted(n for n in os.listdir("/input")
                       if n.endswith(".in"))
        if names:
            in_path = os.path.join("/input", names[0])
            out_path = os.path.join("/output", names[0][:-3] + ".out")
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()

    nums = [int(x) for x in data.split()]
    boards = [nums[i:i + 16] for i in range(0, len(nums) - 15, 16)]
    if boards:
        tables = load_tables()
        answers = [str(solve(board, tables)) for board in boards]
        text = "\n".join(answers) + "\n"
    else:
        text = ""

    if out_path is not None:
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
