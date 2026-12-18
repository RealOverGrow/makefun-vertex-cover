<!-- Authored by Denireng (make.fun entry) -->
# Exact Vertex Cover Kernel: König Bipartite Dispatch, Leaf Branch-Reduce, Complement-Clique Colouring Bound

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/RealOverGrow/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/RealOverGrow/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Python 3 (standard library only, no network) program for the make.fun bounty
"Minimum Vertex Cover: Fast Exact Graph Kernel".

## What it does

- Reads every `/input/<id>.in` file and writes `/output/<id>.out`, one exact
  minimum vertex cover size per line. With no `/input/*.in` files it reads
  stdin and writes stdout, matching the public sample check.
- Input: `T` (1–64) graphs, each `N M` (1–40 vertices) then `M` edges `u v`.
  Duplicate edges fold into adjacency bitmasks at parse time.
- Gate asserted in code: `T` in 1..64, `N` in 1..40, exactly one output
  line per graph, and the `/output/<id>.out` file exists after writing.

## Algorithm (per connected component, bitmask adjacency throughout)

- **Bipartite components** — König's theorem: cover size equals the maximum
  matching size (Kuhn augmenting paths, fewest-neighbours first).
- **Sparse components** (average degree ≤ 3) — branch-and-reduce: isolated
  strip, leaf rule (take the leaf's neighbour), maximal-matching lower
  bound, branch on a max-degree vertex (take it, or take all its
  neighbours), memoised on the vertex mask.
- **Denser components** — maximum clique on the complement graph with a
  Tomita MCQ greedy-colouring bound over bitmasks (original vertex labels,
  no reindexing); cover size = `n − clique size`. The density threshold was
  tuned by benchmarking both paths across densities and regular families.

## Verification (local)

- Public sample: `3 / 3 / 2` exactly.
- Brute-force agreement on 3,660 random graphs (N ≤ 18, densities
  0–1.0, including duplicate edges) plus structured families (paths,
  cycles, complete graphs).
- Cross-path agreement (branch-reduce vs complement clique vs dispatcher)
  on 400 random N=40 graphs across densities 0.03–0.8.
- Benchmarks, 64-graph N=40 batches, min of 3: G(40,0.05) 20 ms,
  G(40,0.1) 41 ms, G(40,0.15) 50 ms, G(40,0.3) 34 ms, G(40,0.5) 25 ms,
  G(40,0.9) 27 ms, bipartite p=0.3 13 ms, trees 6 ms, complete 27 ms,
  random 3–8-regular 49–93 ms.

## Run

```sh
python3 main.py < sample.txt   # stdin/stdout sample mode
python3 main.py                # /input/*.in -> /output/*.out harness mode
```
