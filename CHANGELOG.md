# Changelog

## 0.2.0

Fixed
- Modularity now includes the pairs without an edge; Louvain weighs staying put against moving.
- Betweenness uses the usual scale (middle of a 3-path is 1, not 2).
- PageRank no longer loses the rank of isolated nodes. Eigenvector centrality settles on bipartite graphs.
- Power-law fit: the KS distance uses the full model CDF.
- Small-world sigma uses L_random = ln n / ln <k>.
- Mixing matrix sums to 1. CCDF is P(K >= k). Largest component of a graph without edges has one node.
- Critical threshold is 0, not negative, when there is no giant component.
- No panic from `erdos_renyi_gnm(0, m)`, percolation with 0 steps or BFS from a missing node.
- Loading a graph whose lists disagree is an error. `AgentNetwork` can be saved as JSON.

Changed
- `watts_strogatz`, `sir_model` and `sis_model` return `Option`.
- Assortativity, modularity with a missing node, NMI of unlike node sets and undefined small-world values are NaN.
- Removed `is_scale_free`: a fitted exponent is not evidence of a scale-free network.
- Removed the unused `nalgebra`, `rayon` and `rand_distr` dependencies.
