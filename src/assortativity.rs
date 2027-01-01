//! Assortativity and mixing patterns.

use crate::graph::Graph;
use std::collections::HashMap;

/// Degree assortativity coefficient (Pearson correlation of degrees at edge endpoints).
/// NaN, meaning not defined, when there are no edges or every edge end has the
/// same degree.
pub fn degree_assortativity(graph: &Graph) -> f64 {
    let edges = graph.edges();
    if edges.is_empty() {
        return f64::NAN;
    }

    let (mut sum_jk, mut sum, mut sum_sq) = (0u128, 0u128, 0u128);
    for &(u, v) in &edges {
        let j = graph.degree(u) as u128;
        let k = graph.degree(v) as u128;
        sum_jk += j * k;
        sum += j + k;
        sum_sq += j * j + k * k;
    }

    // Whole numbers until the division, so a zero spread is exactly zero.
    let m = edges.len() as u128;
    let num = (4 * m * sum_jk) as f64 - (sum * sum) as f64;
    let den = (2 * m * sum_sq) as f64 - (sum * sum) as f64;
    if den == 0.0 {
        return f64::NAN;
    }
    num / den
}

/// Mixing matrix: e\[i\]\[j\] = fraction of edges connecting degree i to degree j.
/// Returns (matrix, degree_values) where degree_values indexes the matrix.
pub fn mixing_matrix(graph: &Graph) -> (Vec<Vec<f64>>, Vec<usize>) {
    let edges = graph.edges();
    if edges.is_empty() {
        return (vec![], vec![]);
    }

    // Get unique degree values
    let mut degree_set: Vec<usize> = graph.nodes().iter().map(|&n| graph.degree(n)).collect();
    degree_set.sort();
    degree_set.dedup();

    let n = degree_set.len();
    let mut matrix = vec![vec![0usize; n]; n];
    let deg_idx: HashMap<usize, usize> = degree_set
        .iter()
        .enumerate()
        .map(|(i, &d)| (d, i))
        .collect();

    for &(u, v) in &edges {
        let du = graph.degree(u);
        let dv = graph.degree(v);
        let iu = deg_idx[&du];
        let iv = deg_idx[&dv];
        // Both directions, so the entries sum to one.
        matrix[iu][iv] += 1;
        matrix[iv][iu] += 1;
    }

    let total = 2.0 * edges.len() as f64;
    let float_matrix: Vec<Vec<f64>> = matrix
        .iter()
        .map(|row| row.iter().map(|&v| v as f64 / total).collect())
        .collect();

    (float_matrix, degree_set)
}

/// Average neighbor degree for each node.
pub fn average_neighbor_degree(graph: &Graph) -> HashMap<usize, f64> {
    let nodes = graph.nodes();
    nodes
        .into_iter()
        .map(|node| {
            let neighbors = graph.neighbors(node);
            if neighbors.is_empty() {
                (node, 0.0)
            } else {
                let sum: usize = neighbors.iter().map(|&nb| graph.degree(nb)).sum();
                (node, sum as f64 / neighbors.len() as f64)
            }
        })
        .collect()
}

/// knn(k): average nearest neighbor degree for nodes of degree k.
pub fn knn(graph: &Graph) -> HashMap<usize, f64> {
    let ann = average_neighbor_degree(graph);
    let mut groups: HashMap<usize, Vec<f64>> = HashMap::new();
    for (&node, &avg_nb_deg) in &ann {
        let k = graph.degree(node);
        groups.entry(k).or_default().push(avg_nb_deg);
    }
    groups
        .into_iter()
        .map(|(k, vals)| {
            let avg = vals.iter().sum::<f64>() / vals.len() as f64;
            (k, avg)
        })
        .collect()
}
