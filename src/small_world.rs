//! Small-world properties.

use crate::graph::Graph;

/// Average shortest path length in the graph (over the largest component).
pub fn average_path_length(graph: &Graph) -> f64 {
    let lc = graph.largest_component();
    let nodes = lc.nodes();
    let n = nodes.len();
    if n <= 1 {
        return 0.0;
    }

    let mut total = 0usize;
    let mut count = 0usize;
    for &node in &nodes {
        let dists = lc.bfs_distances(node);
        for (&other, &d) in &dists {
            if other != node {
                total += d;
                count += 1;
            }
        }
    }

    if count == 0 {
        return 0.0;
    }
    // Each pair counted twice
    total as f64 / count as f64
}

/// Local clustering coefficient for a single node.
pub fn local_clustering_coefficient(graph: &Graph, node: usize) -> f64 {
    let neighbors = graph.neighbors(node);
    let k = neighbors.len();
    if k < 2 {
        return 0.0;
    }

    let neighbor_set: std::collections::HashSet<usize> = neighbors.iter().copied().collect();
    let mut triangles = 0usize;
    for &u in &neighbors {
        for v in graph.neighbors(u) {
            if neighbor_set.contains(&v) {
                triangles += 1;
            }
        }
    }

    // Each triangle counted 2 times (u->v and v->u), divide by 2
    triangles as f64 / (k * (k - 1)) as f64
}

/// Global (average) clustering coefficient.
pub fn clustering_coefficient(graph: &Graph) -> f64 {
    let nodes = graph.nodes();
    if nodes.is_empty() {
        return 0.0;
    }

    let sum: f64 = nodes
        .iter()
        .map(|&n| local_clustering_coefficient(graph, n))
        .sum();
    sum / nodes.len() as f64
}

/// Transitivity (global clustering coefficient) — ratio of triangles to triplets.
pub fn transitivity(graph: &Graph) -> f64 {
    let nodes = graph.nodes();
    let mut triangles = 0usize;
    let mut triplets = 0usize;

    for &v in &nodes {
        let neighbors = graph.neighbors(v);
        let k = neighbors.len();
        if k < 2 {
            continue;
        }
        triplets += k * (k - 1) / 2;

        let _neighbor_set: std::collections::HashSet<usize> = neighbors.iter().copied().collect();
        for i in 0..neighbors.len() {
            for j in (i + 1)..neighbors.len() {
                if graph.has_edge(neighbors[i], neighbors[j]) {
                    triangles += 1;
                }
            }
        }
    }

    if triplets == 0 {
        return 0.0;
    }
    // triangles is counted once per vertex (3 times per actual triangle)
    // transitivity = 3 * actual_triangles / connected_triples = triangles / triplets
    triangles as f64 / triplets as f64
}

/// Small-world coefficient: sigma = (C/C_random) / (L/L_random).
///
/// The random graph is estimated, not sampled: C_random = <k>/(n-1) and
/// L_random = ln n / ln <k>. NaN when <k> is not above 1.
pub fn small_world_coefficient(graph: &Graph) -> f64 {
    small_world_metrics(graph).0
}

/// (sigma, C/C_random, L/L_random), with L taken over the largest component.
/// All three are NaN when the estimates are not defined.
pub fn small_world_metrics(graph: &Graph) -> (f64, f64, f64) {
    let unknown = (f64::NAN, f64::NAN, f64::NAN);
    let n = graph.node_count();
    if n < 2 {
        return unknown;
    }
    let mean_k = 2.0 * graph.edge_count() as f64 / n as f64;
    let l = average_path_length(graph);
    if mean_k <= 1.0 || l == 0.0 {
        return unknown;
    }
    let gamma = clustering_coefficient(graph) / (mean_k / (n - 1) as f64);
    let lambda = l / ((n as f64).ln() / mean_k.ln());
    (gamma / lambda, gamma, lambda)
}
