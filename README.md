# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/casg7322-ui/vertex-cover-20261214/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/casg7322-ui/vertex-cover-20261214/reward.svg)

Exact minimum vertex cover sizes for a batch of up to 64 undirected
graphs (up to 40 vertices each), in pure Python (standard library
only). Entry for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
— least CPU wins.

## Algorithm

Minimum vertex cover = N − (maximum independent set), and a maximum
independent set of G is a maximum clique of the complement graph.

1. Split the graph into connected components (bitmask frontier
   expansion); independent sets add over components.
2. Kernelize: a vertex of degree 0 or 1 belongs to some maximum
   independent set, so take it and delete it with its neighbours,
   repeatedly.
3. If the remaining graph is bipartite, Koenig's theorem gives the
   answer from a maximum matching (Kuhn's augmenting paths), with
   two-colouring by bitmask BFS layers.
4. Otherwise run Tomita's MCS maximum-clique branch and bound on the
   complement: candidates are greedily coloured with bitmask colour
   classes and a branch is pruned when depth + colour cannot beat
   the best clique found. The lower bound is seeded by greedy
   independent-set passes in degree/natural/reverse orders, and
   sparse graphs are relabelled by reverse degeneracy order of the
   complement (core vertices first) before the search. Dense graphs
   skip the relabelling and build the (sparse) complement adjacency
   directly.

All adjacency is stored as Python integer bitmasks; duplicate edges
are absorbed by the bitmask representation.

## Run

The program reads the only `.in` file in `/input` (or
`$MAKEFUN_INPUT_DIR`) and writes the matching `.out` file to
`/output` (or `$MAKEFUN_OUTPUT_DIR`), one integer per graph:

```sh
python3 -P -s main.py
```

Input: line 1 is `T`; each graph is `N M` followed by `M` edge lines
`u v`. Output: the exact minimum vertex cover size per graph, in
input order.

## License

MIT — see [LICENSE](LICENSE).

Built with make.fun — join via my referral link:
https://make.fun/r/e0ar5hn0

Entry verified locally from a foreign working directory; output is deterministic across runs and written only inside the harness output folder.
