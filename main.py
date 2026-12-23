"""Nurikabe Blitz: fastest exact solver.

Bitboard solver: every set of cells is a Python int with one bit per cell
(bit r*C+c).  Propagation applies the nine standard Nurikabe deductions
(2x2 completion, cells beside two islands, full-island neighbours, island
room/reachability, single-exit islands, unreachable cells, black-group
reachability, single-exit black pieces, single-exit clueless white pieces)
to a fixpoint; search then guesses on the unfinished island with the
fewest spare reachable cells, white first, the branching order that keeps
the search tree small on hard puzzles.  Per-island adjacency and
reachability masks are cached across search nodes and only recomputed
for islands near a changed cell.
"""
import os
import sys
from functools import reduce
from operator import or_

sys.setrecursionlimit(10000)


def solve(R, C, clues):
    """clues: list of (cell_index, size) in reading order.
    Returns (white_mask, black_mask)."""
    N = R * C
    ALL = (1 << N) - 1
    NOT_FIRST = 0
    NOT_LAST = 0
    for r in range(R):
        base = r * C
        for c in range(C):
            if c:
                NOT_FIRST |= 1 << (base + c)
            if c < C - 1:
                NOT_LAST |= 1 << (base + c)
    TL = 0
    for r in range(R - 1):
        base = r * C
        for c in range(C - 1):
            TL |= 1 << (base + c)
    sizes = [s for _, s in clues]
    K = len(clues)
    total_white = sum(sizes)
    total_black = N - total_white
    NL = NOT_LAST
    NF = NOT_FIRST

    def expand(m):
        return (((m & NL) << 1) | ((m & NF) >> 1)
                | (m << C) | (m >> C)) & ALL

    def flood(seed, allowed):
        reach = seed
        frontier = seed
        while frontier:
            frontier = ((((frontier & NL) << 1)
                         | ((frontier & NF) >> 1)
                         | (frontier << C) | (frontier >> C)) & ALL
                        & allowed & ~reach)
            reach |= frontier
        return reach

    # State: islands, cur (island sizes), black, wu (clueless white),
    # adj/reach/spare caches with dirty flags.  propagate() mutates the
    # lists it is given and returns (state..., branch) or None on
    # contradiction; branch is (island_index_or_-1, cell_bit) or None
    # when the grid is complete.
    def propagate(islands, cur, black, wu, adj, reach, spare,
                  adj_dirty, reach_dirty, rb, rb_dirty,
                  changed_white, changed_black):
        def mark(cells, white_cells=0, black_cells=0):
            nonlocal rb_dirty
            if white_cells & rb or black_cells & ~rb:
                rb_dirty = 1
            if cells:
                zone = expand(cells) | cells
                for i in range(K):
                    if islands[i] & zone:
                        adj_dirty[i] = 1
                        reach_dirty[i] = 1
                    elif reach[i] & zone:
                        reach_dirty[i] = 1

        mark(changed_white | changed_black, changed_white, changed_black)
        white = reduce(or_, islands, 0)
        white_count = sum(cur)
        black_count = black.bit_count()
        wu_count = wu.bit_count()
        black_2x2_checked = -1

        while True:
            # --- cheap rules, to a fixpoint -------------------------------
            while True:
                unknown = ALL & ~white & ~black & ~wu
                forced_black = 0
                forced_white = 0
                seen_once = 0
                seen_twice = 0
                wu_assign = {}
                wu_taken = 0
                for i in range(K):
                    if adj_dirty[i]:
                        a = expand(islands[i])
                        adj[i] = a
                        adj_dirty[i] = 0
                        if a & white & ~islands[i]:
                            return None
                    else:
                        a = adj[i]
                    f = a & unknown
                    seen_twice |= seen_once & f
                    seen_once |= f
                    if cur[i] == sizes[i]:
                        forced_black |= f
                    wa = a & wu
                    if wa:
                        if wa & wu_taken:
                            return None
                        wu_taken |= wa
                        wu_assign[i] = wa
                forced_black |= seen_twice

                if black != black_2x2_checked:
                    black_2x2_checked = black
                    b = black
                    t = ((b & (b >> 1) & (b >> C))
                         | (b & (b >> 1) & (b >> (C + 1)))
                         | (b & (b >> C) & (b >> (C + 1)))
                         | ((b >> 1) & (b >> C) & (b >> (C + 1)))) & TL
                    if t:
                        cells = t | (t << 1) | (t << C) | (t << (C + 1))
                        forced_white |= cells & unknown

                if black_count == total_black:
                    forced_white |= unknown
                if white_count + wu_count == total_white:
                    forced_black |= unknown

                forced_black &= unknown
                forced_white &= unknown
                if forced_black & forced_white:
                    return None
                if not (forced_black or forced_white or wu_taken):
                    break
                black |= forced_black
                black_count += forced_black.bit_count()
                if black_count > total_black:
                    return None
                wu |= forced_white
                wu_count += forced_white.bit_count()
                if white_count + wu_count > total_white:
                    return None
                for i, wa in wu_assign.items():
                    islands[i] |= wa
                    cur[i] += wa.bit_count()
                    if cur[i] > sizes[i]:
                        return None
                    white |= wa
                    white_count += wa.bit_count()
                if wu_taken:
                    wu &= ~wu_taken
                    wu_count -= wu_taken.bit_count()
                mark(forced_black | forced_white | wu_taken,
                     forced_white, forced_black)

            unknown = ALL & ~white & ~black & ~wu
            if not unknown:
                # Validate the finished grid (clueless white has had its
                # chance to join an island in the cheap loop above).
                if wu or black_count != total_black:
                    return None
                for i in range(K):
                    if cur[i] != sizes[i]:
                        return None
                if black:
                    if flood(black & -black, black) != black:
                        return None
                    b = black
                    if b & (b >> 1) & (b >> C) & (b >> (C + 1)) & TL:
                        return None
                return (islands, cur, black, wu, adj, reach, spare,
                        adj_dirty, reach_dirty, rb, rb_dirty, None)

            # --- island reachability (rules 4, 5, 6) ---------------------
            adj_any = expand(white) & unknown
            base_allowed = (unknown & ~adj_any) | wu
            frontiers = [0] * K
            union_reach = 0
            assign = {}
            assign_taken = 0
            for i in range(K):
                need = sizes[i] - cur[i]
                frontier = adj[i] & unknown
                frontiers[i] = frontier
                if need == 0:
                    reach[i] = islands[i]
                    spare[i] = 0
                    reach_dirty[i] = 0
                elif reach_dirty[i]:
                    if not frontier:
                        return None
                    allowed = base_allowed | frontier
                    rch = islands[i]
                    layer = islands[i]
                    for _ in range(need):
                        layer = ((((layer & NL) << 1)
                                  | ((layer & NF) >> 1)
                                  | (layer << C) | (layer >> C)) & ALL
                                 & allowed & ~rch)
                        if not layer:
                            break
                        rch |= layer
                    reach[i] = rch
                    spare[i] = rch.bit_count() - sizes[i]
                    reach_dirty[i] = 0
                elif not frontier:
                    return None
                union_reach |= reach[i]
                if spare[i] < 0:
                    return None
                if need > 0:
                    forced = 0
                    if spare[i] == 0:
                        forced = reach[i] & (unknown | wu)
                    elif frontier & (frontier - 1) == 0:
                        forced = frontier  # rule 5: one way to grow
                    if forced:
                        if forced & assign_taken:
                            return None
                        assign_taken |= forced
                        assign[i] = forced
            if wu & ~union_reach:
                return None
            forced_black = unknown & ~union_reach
            forced_white = 0

            # --- black-group reachability (rule 7) -----------------------
            if black:
                if rb_dirty:
                    rb = flood(black, black | unknown)
                    rb_dirty = 0
                reach_b = rb
                rb_count = reach_b.bit_count()
                if rb_count < total_black:
                    return None
                forced_white |= unknown & ~reach_b
                if rb_count == total_black:
                    forced_black |= reach_b & unknown

            forced_black &= unknown
            forced_white &= unknown
            if forced_black & forced_white:
                return None
            if forced_black & assign_taken:
                return None
            forced_white &= ~assign_taken

            if not (forced_black or forced_white or assign_taken):
                # --- single-exit pieces (rules 8 and 9), only at a stall
                rest = black
                while rest:
                    comp = flood(rest & -rest, black)
                    rest &= ~comp
                    if comp.bit_count() < total_black:
                        f = expand(comp) & unknown
                        if not f:
                            return None
                        if f & (f - 1) == 0:
                            forced_black |= f
                rest = wu
                while rest:
                    comp = flood(rest & -rest, wu)
                    rest &= ~comp
                    f = expand(comp) & unknown
                    if not f:
                        return None
                    if f & (f - 1) == 0:
                        forced_white |= f
                if forced_black & forced_white:
                    return None
                if not (forced_black or forced_white):
                    # Stalled: unfinished island with fewest spare
                    # reachable cells (reading order on ties) among
                    # those with >1 frontier cell; guess its first
                    # frontier cell.  Else first open cell.
                    best = -1
                    best_spare = None
                    for i in range(K):
                        if cur[i] < sizes[i] \
                                and frontiers[i].bit_count() > 1:
                            if best_spare is None or spare[i] < best_spare:
                                best_spare = spare[i]
                                best = i
                    if best >= 0:
                        cell = frontiers[best] & -frontiers[best]
                        return (islands, cur, black, wu, adj, reach, spare,
                                adj_dirty, reach_dirty, rb, rb_dirty,
                                (best, cell))
                    cell = unknown & -unknown
                    return (islands, cur, black, wu, adj, reach, spare,
                            adj_dirty, reach_dirty, rb, rb_dirty,
                            (-1, cell))

            black |= forced_black
            black_count += forced_black.bit_count()
            if black_count > total_black:
                return None
            wu |= forced_white
            wu_count += forced_white.bit_count()
            if white_count + wu_count > total_white:
                return None
            for i, cells in assign.items():
                islands[i] |= cells
                cur[i] += cells.bit_count()
                if cur[i] > sizes[i]:
                    return None
            if assign_taken:
                white |= assign_taken
                white_count += assign_taken.bit_count()
                wu_count -= (assign_taken & wu).bit_count()
                wu &= ~assign_taken
            mark(forced_black | forced_white | assign_taken,
                 forced_white | assign_taken, forced_black)

    def search(islands, cur, black, wu, adj, reach, spare,
               adj_dirty, reach_dirty, rb, rb_dirty,
               changed_white, changed_black):
        state = propagate(islands, cur, black, wu, adj, reach, spare,
                          adj_dirty, reach_dirty, rb, rb_dirty,
                          changed_white, changed_black)
        if state is None:
            return None
        (islands, cur, black, wu, adj, reach, spare,
         adj_dirty, reach_dirty, rb, rb_dirty, branch) = state
        if branch is None:
            return reduce(or_, islands, 0), black
        idx, cell = branch

        def copies():
            return (islands[:], cur[:], adj[:], reach[:], spare[:],
                    bytearray(adj_dirty), bytearray(reach_dirty))

        # White first.
        isl, cu, ad, re_, sp, adir, rdir = copies()
        if idx >= 0:
            isl[idx] |= cell
            cu[idx] += 1
            got = search(isl, cu, black, wu, ad, re_, sp, adir, rdir,
                         rb, rb_dirty, cell, 0)
        else:
            got = search(isl, cu, black, wu | cell, ad, re_, sp,
                         adir, rdir, rb, rb_dirty, cell, 0)
        if got is not None:
            return got
        # Then black.
        isl, cu, ad, re_, sp, adir, rdir = copies()
        return search(isl, cu, black | cell, wu, ad, re_, sp,
                      adir, rdir, rb, rb_dirty, 0, cell)

    result = search([1 << idx for idx, _ in clues], [1] * K, 0, 0,
                    [0] * K, [0] * K, [0] * K,
                    bytearray(b"\x01" * K), bytearray(b"\x01" * K),
                    0, 1, 0, 0)
    if result is None:
        raise ValueError("no solution")
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in sorted(os.listdir(in_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        raise FileNotFoundError("no .in file in input directory")
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(x) for x in data]
    R, C = nums[0], nums[1]
    vals = nums[2:2 + R * C]
    clues = [(i, v) for i, v in enumerate(vals) if v > 0]
    white, black = solve(R, C, clues)
    rows = []
    for r in range(R):
        row = []
        base = r * C
        for c in range(C):
            row.append("#" if (black >> (base + c)) & 1 else ".")
        rows.append("".join(row))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
