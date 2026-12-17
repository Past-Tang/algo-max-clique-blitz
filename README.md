# 64-Graph Max-Clique Blitz — Exact Python 3.13 Solver

[![Competition](https://make.fun/badge/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0.svg)](https://make.fun/c/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0)
[![Rank](https://make.fun/badge/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0/Past-Tang/algo-max-clique-blitz/rank.svg)](https://make.fun/c/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0)
[![Reward](https://make.fun/badge/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0/Past-Tang/algo-max-clique-blitz/reward.svg)](https://make.fun/c/u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0)

A pure Python 3.13 (standard library only, single-file `main.py`) exact Maximum Clique solver engineered for `u-tidy-panda-57-1115-64-graph-max-clique-blitz-c2e559b0` (up to 64 undirected simple graphs per batch, up to 48 vertices per graph).

## Algorithmic Architecture

1. **Zero-Import Startup & Adaptive C-Speed Parsing**
   - Imports only `os` (already preloaded by Python 3.13 startup).
   - Skips trivial graphs (`m == 0`, `m <= 2`, `K_n`, `K_n - e`) in $O(1)$ without constructing adjacency bitboards.
   - For small batches (`< 28 KB`), parses via zero-setup `map(int, raw.split())`.
   - For medium/large batches (`>= 28 KB`), packs the symmetric $48 \times 48$ adjacency matrix into a single carry-free 2304-bit integer via `sum(map(edge_table.__getitem__, lines))`, eliminating Python-level per-edge loops.

2. **Exact Graph Reductions & Trap-Resistant Lower Bounds**
   - Exact $O(n)$ handling for `max_deg <= 2` (paths, cycles, stars, triangles).
   - Exact universal (`deg == n - 1`) and degree-(`n - 2`) vertex dominance reduction (triggered only when `max_deg >= n - 2`), collapsing cocktail party graphs ($K_{2k} - M$) and near-complete cores in microseconds with zero search.
   - 3-seed greedy clique lower bound (`s1` = max-degree vertex, `s2` = max-degree non-neighbor of `s1` to capture planted cliques hidden beside denser random blocks, `s3` = max-degree outside `s1`'s clique).
   - Iterative $k$-core peeling (`deg < best`) plus post-core dominance reduction.

3. **Bitboard BBMC Search with Depth-0 Coloring & Adaptive Relabeling**
   - Depth-0 degree-descending first-fit coloring without relabeling immediately proves optimality whenever `num_colors <= best`.
   - Adaptive sparse-complement upper-triangle relabeling triggers only on large dense cores with a wide coloring gap (`nc - best >= 3`, `k >= 30`, density `> 0.58`), avoiding relabeling overhead on easy/sparse/Mycielski/planted graphs while accelerating dense cores.
   - 1-indexed `bit_length()` adjacency & precomputed positive complement bitboards (`_comp1`) bound as `LOAD_FAST` locals inside `expand()` (no `- 1` index subtraction, no `~` negative-integer allocations).
   - Exact `kmin == 1` instant edge upgrade (`if q != 0: best = depth + 2` and immediately strip a second color class), single-vertex `|q| == 1` fast path, independent-set color-class bitmask branching (`av_p ^= cm`), and inline `|np| <= 2` leaf evaluation.

## Usage

Runs as required by the `make.fun` `program/v1` harness:

```bash
python3.13 -P -s main.py
```

Reads `<MAKEFUN_INPUT_DIR>/<id>.in` (default `/input`) and writes deterministic LF-terminated exact clique sizes to `<MAKEFUN_OUTPUT_DIR>/<id>.out` (default `/output`).

## Verification & Benchmarks

- **Official local grade (`makefun grade-local --driver process`)**: `100/100` (`4/4` public cases passed, byte-identical L1 regrade).
- **Independent Bron-Kerbosch oracle fuzzing**: `1,275/1,275` graphs exact match (`0` mismatches) across public examples, 10-family synthetic hidden suite, adversarial traps, Mycielski, multipartite/Turán, planted/overlapping cliques, and cocktail party $K_{24}\dots K_{48} - M$.
- **Performance (Python 3.13.11, end-to-end parse + solve)**:
  - Public dev suite (4 cases, 80 graphs): `18.5 ms` total (~10–12× faster end-to-end than Carraghan-Pardalos reference `193 ms`).
  - Synthetic 10-family hidden suite (10 cases, 401 graphs, 174,552 edges): `82.6 ms` total (~30× faster than reference `>2,450 ms`).

## License

MIT — see [LICENSE](LICENSE).
