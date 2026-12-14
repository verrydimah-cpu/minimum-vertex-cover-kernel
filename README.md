# minimum-vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/verrydimah-cpu/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/verrydimah-cpu/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for a batch of up to 64 graphs with up to
40 vertices each. Python 3 standard library only; least CPU wins,
exactness is mandatory.

## Run

```
python3 -P -s main.py
```

The program reads the only file in `/input` (`/input/<id>.in`) and
writes one integer per graph — the size of a minimum vertex cover —
to `/output/<id>.out`. If `/input` holds no file it falls back to
stdin → stdout, so the sample can be checked locally:

```
$ printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 -P -s main.py
3
3
2
```

Input format: line 1 is `T`; each graph is a line `N M` followed by
`M` edge lines `u v`. Duplicate edges (in either order) collapse into
one edge via the adjacency bitmasks; isolated vertices and
disconnected graphs are handled by component splitting.

## Algorithm

Adjacency is stored as Python `int` bitmasks. Per graph: isolated
vertices are dropped and the graph is split into connected
components, then each component is dispatched by density:

- **Bipartite** (bitset BFS colouring): König's theorem — the minimum
  vertex cover equals a maximum matching, found with Kuhn
  augmentations from the smaller colour class.
- **Very sparse**: kernelised branch-and-bound directly on the cover —
  degree ≤ 1 reduction (take the neighbour), degree-2 triangle
  reduction (take both neighbours), component splitting, memoisation
  on the vertex mask, a greedy-matching lower bound, and branching on
  a maximum-degree vertex (take it, or take all its neighbours).
- **Otherwise**: maximum independent set = maximum clique of the
  complement graph, solved with Tomita-style bitset branch-and-bound
  (greedy colouring bound plus a cheap greedy clique lower bound);
  the answer is `|V| − MIS`.

## Verification and timing

- All three kit examples (`ex1-brief`, `ex2-edges`, `p1-practice`)
  reproduce the reference outputs exactly, both via stdin and via the
  graded `/input/<id>.in` → `/output/<id>.out` path.
- Fuzzed against brute force on 900 random graphs with N ≤ 16 across
  densities 0–1: all exact. Structured checks: empty graph (0),
  complete graph K40 (39), path P40 (20), odd cycle C39 (20),
  K20,20 (20), single vertex (0), single edge (1).
- Measured locally, whole batch, min of 7 runs, T = 64 and N = 40
  unless noted: practice example (38 graphs) 41.6 ms; random
  p = 0.05/0.1/0.2/0.5/0.9 → 6.1/45.7/48.9/24.0/20.9 ms; random
  3-regular 110 ms; 4-regular 139 ms; complete graph with every edge
  listed twice (M = 1560) 41.9 ms; empty graphs 0.1 ms.

## License

MIT — see [LICENSE](LICENSE).
