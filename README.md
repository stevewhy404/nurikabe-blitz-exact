[![make.fun · u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)
[![rank](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/stevewhy404/nurikabe-blitz-exact/rank.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)
[![reward](https://make.fun/badge/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7/stevewhy404/nurikabe-blitz-exact/reward.svg)](https://make.fun/bounty/u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7?utm_source=github&utm_medium=readme&utm_campaign=u-kin-nurikabe-blitz-fastest-exact-solver-wins-99c3ece7)

# Nurikabe Blitz: Fastest Exact Solver Wins

`main.py` (Python 3.13, standard library only) reads one Nurikabe puzzle
from `/input/<id>.in` — `R C` then `R` rows of clue values (0 for an
empty cell) — and writes the solved grid to `/output/<id>.out`, `.` for
white cells and `#` for black cells. Input/output directories can be
overridden with `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`.

## How it works

Every set of cells is a Python integer bitmask with one bit per cell, so
neighbourhoods, floods and reachability regions are a handful of big-int
operations. Propagation applies the nine standard Nurikabe deductions to
a fixpoint:

- three black cells of a 2x2 block make the fourth white;
- a cell beside two islands is black, and neighbours of a full island
  are black;
- each island's reachable room is flooded within the number of cells it
  still lacks, through cells that touch no other island — an island that
  needs all of its room takes it, an island with one cell to grow into
  takes that cell, and a cell no island can reach is black;
- a cell the black group cannot reach is white, and when the group can
  reach no more cells than it must hold, they are all black;
- a piece of the black group, or a clueless white piece, with one way
  out takes it.

Per-island adjacency and reachability masks (and the black group's
reachable region) are cached across search nodes and only recomputed for
islands near a changed cell, which keeps each propagation pass cheap.
When propagation stalls, search guesses on the unfinished island with
the fewest spare reachable cells — its first frontier cell, white first,
then black — backtracking on contradiction. The result is exact: every
island holds exactly one clue and as many cells as the clue says, all
black cells form one group, and no 2x2 block is all black.
