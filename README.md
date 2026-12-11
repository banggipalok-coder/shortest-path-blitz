# Packed CSR Bidirectional Dijkstra

[![Bounty](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![Rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/banggipalok-coder/shortest-path-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![Reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/banggipalok-coder/shortest-path-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Exact single-source shortest-path solver for large sparse directed graphs
with non-negative integer weights, built for the make.fun bounty
[u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6):
least CPU time among entries that answer every hidden case exactly wins.

## I/O

Input on stdin: `N M Q`, then M lines `u v w` (directed edge, weight w),
then Q lines `s t`. Output: one line per query with the exact minimum
distance from s to t, or `-1` when t is unreachable.

```bash
printf '3 2 1\n0 1 5\n1 2 7\n0 2\n' | python3 main.py
# 12
```

## How it is fast

- C-speed integer parsing (JSON scanner for large inputs, `map(int, ...)`
  for small ones, robust fallback for irregular spacing)
- CSR adjacency built by counting sort — flat `to`/`w` arrays, no per-edge
  tuple objects
- Packed-int heap entries `(distance << shift) | node` for cheap compares
- Queries grouped by source, early stop once every target settles
- Bidirectional Dijkstra per pair when sources barely repeat
- Dial bucket queue when edge weights are tiny (≤ 3)
- `os._exit(0)` to skip interpreter teardown of millions of objects

Verified against a Bellman-Ford reference on 400 random graphs (grouped,
bidirectional, Dial, 0/1 and huge weights, unreachable targets, 0- and
1-based node ids) plus a 20k-node/80k-edge case through the large-input
parse path.
