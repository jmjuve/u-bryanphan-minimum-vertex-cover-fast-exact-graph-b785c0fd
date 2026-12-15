# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jmjuve/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/jmjuve/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of undirected graphs
(up to 64 graphs, up to 40 vertices each), in pure Python 3 standard
library with no network. `main.py` reads the batch from the single
file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes one integer per
graph, in input order, to the matching file in `/output`
(or `$MAKEFUN_OUTPUT_DIR`).

## How it works

- Adjacency is stored as Python integer bitmasks; duplicate and
  reversed edge lines collapse into the same bits.
- Each graph is split into connected components by bitmask BFS that
  two-colors on the way. Isolated vertices never enter a cover.
- Bipartite components (including all forests) are solved exactly by
  a maximum matching (Kuhn augmenting paths): by König's theorem its
  size is the minimum vertex cover.
- Other components first go through kernel reductions — vertices of
  degree at most 1, and degree-2 vertices whose neighbours are
  adjacent, belong to some maximum independent set — then the
  remaining core is solved as a maximum clique of the complement
  graph by bitmask branch and bound with a greedy-coloring bound
  (Tomita-style), a minimum-degree greedy incumbent, and a smarter
  clique-growth root coloring on sparse cores. The cover size is the
  component size minus the maximum independent set size.

Verified against brute force on thousands of random small graphs
(including bipartite graphs, trees, duplicates and empty graphs) and
on the kit's public examples; timed on random regular, dense,
bipartite, planted-cover, circulant, Kneser and Paley batches.
