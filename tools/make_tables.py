#!/usr/bin/env python3
"""Generate tables.txt: additive pattern-database tables for main.py.

For each of the six tile groups below (two partitions of the 15 tiles
into three groups of five), this builds the group's pattern database
by 0-1 BFS over the abstract state space (positions of the group's
five tiles plus the blank, packed in base 16).  In the abstraction a
move that slides one of the group's tiles costs 1 and a move that
slides any other tile costs 0, so the distance of an abstract state
is the fewest moves of the group's tiles that bring them home (with
the blank ending at its home cell; minimising over the blank's end
cell gives the same values here).

The shipped table for a group is indexed by the five tile positions
packed in base 16 (position of the i-th tile at bits 4*i, 2**20
entries).  Each entry is half the excess of the group's
pattern-database value, minimised over the blank's starting cell,
over the group's Manhattan distance.  The excess is always even and
non-negative, and the stored byte is at most 5.  Entries whose five
positions are not all distinct are never read and are stored as 0.

The six tables are concatenated, deflated with zlib and written to
tables.txt in the repository root as one unwrapped line of base64
text (plus a trailing newline), which main.py decodes in one read.
Running this script takes a few minutes; it is not run by the
entry itself.
"""

import base64
import os
import zlib
from collections import deque

GROUPS = (
    (1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15),
    (1, 2, 3, 4, 8), (7, 6, 5, 9, 10), (11, 12, 15, 14, 13),
)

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
    NEIGHBOURS.append(tuple(_ns))


def build_group_table(tiles):
    """Residual table (bytes, 2**20 entries) for one group of five."""
    # 0-1 BFS from the abstract goal: group tiles home, blank home.
    # Abstract state: blank at bits 0..3, i-th tile at bits 4+4*i.
    dist = bytearray(b"\xff") * (1 << 24)
    goal = 15
    for i, t in enumerate(tiles):
        goal |= (t - 1) << (4 + 4 * i)
    dist[goal] = 0
    queue = deque([goal])
    pop = queue.popleft
    append = queue.append
    appendleft = queue.appendleft
    while queue:
        s = pop()
        d = dist[s]
        blank = s & 15
        p0 = (s >> 4) & 15
        p1 = (s >> 8) & 15
        p2 = (s >> 12) & 15
        p3 = (s >> 16) & 15
        p4 = (s >> 20) & 15
        for nb in NEIGHBOURS[blank]:
            if nb == p0:
                ns = s + ((blank - nb) << 4) + (nb - blank)
                nd = d + 1
                if nd < dist[ns]:
                    dist[ns] = nd
                    append(ns)
            elif nb == p1:
                ns = s + ((blank - nb) << 8) + (nb - blank)
                nd = d + 1
                if nd < dist[ns]:
                    dist[ns] = nd
                    append(ns)
            elif nb == p2:
                ns = s + ((blank - nb) << 12) + (nb - blank)
                nd = d + 1
                if nd < dist[ns]:
                    dist[ns] = nd
                    append(ns)
            elif nb == p3:
                ns = s + ((blank - nb) << 16) + (nb - blank)
                nd = d + 1
                if nd < dist[ns]:
                    dist[ns] = nd
                    append(ns)
            elif nb == p4:
                ns = s + ((blank - nb) << 20) + (nb - blank)
                nd = d + 1
                if nd < dist[ns]:
                    dist[ns] = nd
                    append(ns)
            else:
                ns = s - blank + nb
                if d < dist[ns]:
                    dist[ns] = d
                    appendleft(ns)

    # Extract the shipped table: for each placement of the five tiles,
    # minimise the abstract distance over the blank's starting cell
    # and store half the excess over the group's Manhattan distance.
    md = [[abs(p // 4 - (t - 1) // 4) + abs(p % 4 - (t - 1) % 4)
           for p in range(16)] for t in tiles]
    out = bytearray(1 << 20)
    for code in range(1 << 20):
        p0 = code & 15
        p1 = (code >> 4) & 15
        p2 = (code >> 8) & 15
        p3 = (code >> 12) & 15
        p4 = (code >> 16) & 15
        if len({p0, p1, p2, p3, p4}) < 5:
            continue
        base = code << 4
        best = 255
        for b in range(16):
            if b == p0 or b == p1 or b == p2 or b == p3 or b == p4:
                continue
            v = dist[base | b]
            if v < best:
                best = v
        excess = best - (md[0][p0] + md[1][p1] + md[2][p2]
                         + md[3][p3] + md[4][p4])
        assert excess >= 0 and excess % 2 == 0
        out[code] = excess // 2
    return bytes(out)


def main():
    tables = []
    for tiles in GROUPS:
        print("building table for group", tiles, flush=True)
        tables.append(build_group_table(tiles))
    raw = b"".join(tables)
    encoded = base64.b64encode(zlib.compress(raw, 9)).decode("ascii")
    out_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "tables.txt")
    with open(out_path, "w", encoding="ascii") as fh:
        fh.write(encoded)
        fh.write("\n")
    print("wrote", out_path, len(encoded), "base64 characters")


if __name__ == "__main__":
    main()
