# 64-Maze Blitz: Fastest Python Solver Wins

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/vickyair1/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/vickyair1/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Bounty: https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142

Exact shortest-path solver for batches of 2D grid mazes. Reads `/input/<id>.in`, writes one answer per maze to `/output/<id>.out`: the minimum number of 4-directional steps from `S` to `E`, or `-1` if unreachable.

## Approach

Hybrid bidirectional search, chosen per maze by frontier behaviour:

- **Bit-parallel bidirectional BFS** (default): the grid becomes a Python big-int bitset (stride `C+1`, newline bits act as the guard column). Each BFS layer is a handful of big-int shifts/ORs, expanding the smaller frontier first. Parsing uses `bytes.translate` + `int(..., 2)` at C speed.
- **Cell bidirectional BFS with corridor walking**: when both frontiers stay tiny (corridor mazes: serpentine, perfect mazes), the search converts to a flat bytearray state grid and walks single-cell frontiers step by step, which is several times faster than full-width bitset layers there.
- If a cell-phase frontier explodes (rooms opening up), it converts back to bitset mode.

Verified against a reference BFS on 1,600+ generated mazes (random, serpentine, perfect, pocket, edge cases) with zero mismatches, plus the kit's three examples.

Run: `python3 main.py` (file mode per the kit; falls back to stdin/stdout for the public sample).
