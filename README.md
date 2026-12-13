# Chromatic Blitz Exact Solver (Bitplane SWAR + Complement Matching)

[![make.fun · u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![rank](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/adityawirawan002/chromatic-blitz-swar/rank.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)
[![reward](https://make.fun/badge/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639/adityawirawan002/chromatic-blitz-swar/reward.svg)](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639)

Built for the [Chromatic Blitz: Fastest Graph Coloring Solver](https://make.fun/bounty/u-bryanphan-chromatic-blitz-fastest-graph-coloring-01127639) competition on [make.fun](https://make.fun/r/be7k9xzj).

Pure Python 3.13 (standard library only) exact chromatic number solver for undirected graphs with `1 <= N <= 32`.

## Key Techniques

1. **Connected & Complement Component Decomposition**: Splits $G$ into connected components ($\chi = \max_i \chi(C_i)$) and dense subgraphs into complement components ($\chi = \sum_i \chi(\bar{C}_i)$), removing universal vertices in $O(N)$.
2. **Exact Triangle-Free Complement Theorem**: When $\bar{G}[C]$ is triangle-free ($\alpha(G[C]) \le 2$), computes exact $\chi(G[C]) = |C| - \nu(\bar{G}[C])$ via bitmask Edmonds Blossom maximum matching in polynomial time.
3. **Tomita MCQ Lower Bound + Clique-Seeded Bitplane SWAR DSATUR Upper Bound**: Seeds exact max-clique search from top-3 degree vertices with color-threshold pruning, then computes a tight clique-seeded DSATUR upper bound.
4. **Zero-Loop 4/5-Bitplane SWAR $k$-Colorability**: Maintains saturation degrees across all 32 vertices in 4/5 integer bitplanes for $O(1)$ max-saturation selection, forced-color unit propagation, zero-impact color dominance, and $k$-core peeling without relabeling overhead.
5. **Fast Edge Parsing**: Uses `splitlines()` with a lazily initialized 32x32 edge lookup table (with whitespace fallback) to eliminate per-token `int()` overhead.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also supports stdin/stdout when `/input` is absent).
