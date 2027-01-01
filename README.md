# lau-network-science

Unweighted-network analysis: generative models (Erdős–Rényi,
Barabási–Albert, Watts–Strogatz), centrality, community detection,
small-world and assortativity measures, epidemic simulation,
degree-distribution fits, and resilience/percolation. Graphs are
simple and unweighted; self-loops are refused by `add_edge`.

```toml
[dependencies]
lau-network-science = "0.2"
```

## Why it exists

What does this network look like — who is central, what are the
communities, how does a contagion or a failure spread on it? This
crate answers with the standard network-science toolkit on a
HashMap-adjacency graph. It is not the weighted-algorithm crate
(that is
[lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory),
with a different, incompatible `Graph` type), and its epidemic and
resilience outputs are simulations under stated rules, not fitted
forecasts. Corrections in the 0.2 line: betweenness normalisation
returned 2.0 for the centre of a 3-path (now 1.0); closeness now uses
the Wasserman–Faust correction for disconnected graphs; modularity
now counts non-adjacent pairs and Louvain weighs staying put against
moving; PageRank no longer loses the rank of isolated nodes and
eigenvector centrality settles on bipartite graphs; the mixing matrix
sums to 1 and the CCDF is P(K >= k); the critical threshold is 0, not
negative, when there is no giant component; the small-world sigma
uses L_random = ln n / ln <k>; erdos_renyi_gnm(0, m), zero-step
percolation and BFS from a missing node no longer panic; a graph
whose adjacency lists disagree fails to load.

## Theory

`Graph` is undirected simple (parallel edges collapse, self-loops
ignored); `DirectedGraph` is separate. Centrality conventions:
degree centrality `deg(v)/(n−1)`; betweenness by Brandes' algorithm,
normalised for undirected graphs by `(n−1)(n−2)` applied to the
ordered-pair sum, so values lie in `\[0, 1\]` and the centre of a
3-path is exactly 1; closeness is Wasserman–Faust,
`(reachable/(n−1)) · (reachable / Σ distances)`, 0 for isolated
vertices; eigenvector centrality is power iteration with L2
normalisation (bipartite graphs can oscillate; disconnected graphs
concentrate on one component — iteration count and tolerance are the
caller's); PageRank is the usual damped iteration. Communities:
`modularity` evaluates Newman's Q for a given partition; `louvain`
is phase-1 local moving only (no aggregation phase, ≤ 20 passes,
order-dependent), a heuristic that can stop short of the Louvain
optimum; `label_propagation` is seeded by node order and can return
different partitions run to run only through HashMap iteration —
treat outputs as samples, check Q. `nmi` is a simplified normalised
mutual information. Models: `erdos_renyi` G(n,p), `barabasi_albert`
preferential attachment, `watts_strogatz` rewiring — all use
thread-local randomness, so results are not reproducible across runs
unless the caller accepts distribution-level claims. Epidemics:
`sir_model`/`sis_model` are discrete-time stochastic simulations with
per-edge infection probability; `epidemic_threshold` is the
mean-field `⟨k⟩/⟨k²⟩` estimate. `power_law_fit` is a tail
heuristic whose KS distance uses the full model CDF, not Clauset-style
MLE with goodness-of-fit; `is_scale_free` was removed in 0.2 — a
fitted exponent is not evidence of a scale-free network.
Percolation/targeted-attack curves remove nodes/edges and track the
largest component.

## Worked example

Path 0—1—2: centre betweenness 1, endpoints 0; closeness of the
centre is 1 (distances 1+1, reachable 2 of 2), endpoints 2/3·… =
(2/2)·(2/3) ≈ 0.667 by Wasserman–Faust.

```rust
use lau_network_science::{betweenness_centrality, closeness_centrality, Graph};

let mut g = Graph::with_n_nodes(3);
g.add_edge(0, 1);
g.add_edge(1, 2);
let bc = betweenness_centrality(&g);
assert!((bc[&1] - 1.0).abs() < 1e-12);
assert!((bc[&0]).abs() < 1e-12);
let cc = closeness_centrality(&g);
assert!((cc[&1] - 1.0).abs() < 1e-12);
assert!((cc[&0] - 2.0 / 3.0).abs() < 1e-12);
```

## API guide

Modules: `graph`, `models`, `centrality`, `community`, `small_world`
(`average_path_length` over reachable pairs, clustering, transitivity,
small-world coefficient against the
configuration-model baseline (C_random = <k>/n,
L_random = ln n / ln <k>) — an approximation, labelled in code), `assortativity`, `epidemic`,
`degree_distribution`, `resilience`, `agent_network`. Root re-exports
the common functions. Results are `HashMap<usize, f64>` keyed by node
id. Failure handling: `watts_strogatz`, `sir_model` and
`sis_model` return `Option`; undefined measures (assortativity of a
zero-variance degree sequence, modularity naming a missing node, NMI
of unlike node sets, undefined small-world values) answer NaN instead
of inventing zeros; `AgentNetwork` round-trips as JSON. Betweenness is O(n·m); closeness O(n·(n+m)).

## Honest limitations

- Unweighted, simple graphs only; no multi-edges, no weights.
- Louvain is phase-1 only; label propagation and all generative /
  epidemic routines are stochastic without seed control.
- Power-law and small-world baselines are heuristics (above).
- HashMap adjacency: iteration order is not sorted; tie-sensitive
  outputs can vary.

## Not this? Look next

- Need weighted shortest paths/MST/flow/spectra? Use
  [lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory).
- Need homology of the network as a complex? Use
  [lau-algebraic-topology](https://github.com/SuperInstance/lau-algebraic-topology)
  (`network` module).
- Need reproducible seeded simulation? Seed control is not exposed;
  use a simulation framework.

## Goes with

Recipe: build/load `Graph` → centrality + communities → epidemic or
percolation stress test → compare partitions with `nmi`. Companions:
[lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory)
(weighted algorithms on the same edge list, converted explicitly) and
[lau-stochastic-processes](https://github.com/SuperInstance/lau-stochastic-processes)
(contagion as a Markov chain). Handoff types:
`HashMap<usize, f64>` centralities, `HashMap<usize, usize>` partitions.

## Help improve / expand

- Seedable RNG parameter for models/epidemics (additive variants);
  invariant: same seed, same graph.
- Louvain aggregation phase; done when Q on a two-clique graph matches
  the known optimum partition.
- A graph where normalised betweenness exceeds 1 falsifies the
  centrality claim — submit it.

## References

- Newman, M. E. J. (2018). *Networks*, 2nd ed. Oxford UP.
  (Centrality, modularity, epidemics, percolation.)
- Brandes, U. (2001). A faster algorithm for betweenness centrality.
  *J. Math. Sociol.* 25(2), 163–177.
- Wasserman, S. & Faust, K. (1994). *Social Network Analysis*.
  Cambridge UP. (Closeness correction.)

MIT. Dependencies: `nalgebra`, `rand`, `rand_distr`, `rayon`, `serde`.
