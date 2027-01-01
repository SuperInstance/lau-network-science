//! Community detection algorithms.

use crate::graph::Graph;
use std::collections::HashMap;

/// Compute modularity of a partition.
/// `membership[node] = community_id`. NaN when a node has no community.
pub fn modularity(graph: &Graph, membership: &HashMap<usize, usize>) -> f64 {
    let m = graph.edge_count() as f64;
    if m == 0.0 {
        return 0.0;
    }

    let nodes = graph.nodes();
    let mut k: HashMap<usize, f64> = HashMap::new();
    for &n in &nodes {
        k.insert(n, graph.degree(n) as f64);
    }

    // Per community: edge ends inside it, and the sum of its degrees.
    let mut inside = 0.0;
    let mut total: HashMap<usize, f64> = HashMap::new();
    for &u in &nodes {
        let Some(c) = membership.get(&u) else {
            return f64::NAN;
        };
        *total.entry(*c).or_insert(0.0) += k[&u];
        inside += graph
            .neighbors(u)
            .iter()
            .filter(|&v| membership.get(v) == Some(c))
            .count() as f64;
    }
    let expected: f64 = total.values().map(|t| t * t / (2.0 * m)).sum();
    (inside - expected) / (2.0 * m)
}

/// Louvain community detection (first phase only: single nodes move between
/// communities until none can gain, or after 100 rounds).
/// Returns a mapping from node to community ID.
pub fn louvain(graph: &Graph) -> HashMap<usize, usize> {
    let mut nodes = graph.nodes();
    nodes.sort_unstable();

    // Each node starts in its own community
    let mut membership: HashMap<usize, usize> =
        nodes.iter().enumerate().map(|(i, &n)| (n, i)).collect();

    let m = graph.edge_count() as f64;
    if m == 0.0 {
        return membership;
    }

    // Degree sum of each community.
    let mut total: Vec<f64> = nodes.iter().map(|&n| graph.degree(n) as f64).collect();
    let mut improved = true;
    let mut passes = 0;
    while improved && passes < 100 {
        improved = false;
        passes += 1;
        for &node in &nodes {
            let current = membership[&node];
            let ki = graph.degree(node) as f64;

            let mut links: std::collections::BTreeMap<usize, f64> = Default::default();
            for nb in graph.neighbors(node) {
                *links.entry(membership[&nb]).or_insert(0.0) += 1.0;
            }

            // Take the node out, then score every place it could go, its old
            // one included.
            total[current] -= ki;
            let gain = |c: usize, ki_in: f64| ki_in - total[c] * ki / (2.0 * m);
            let mut best = current;
            let mut best_gain = gain(current, links.get(&current).copied().unwrap_or(0.0));
            for (&c, &ki_in) in &links {
                let g = gain(c, ki_in);
                if g > best_gain + 1e-9 {
                    best_gain = g;
                    best = c;
                }
            }
            total[best] += ki;

            if best != current {
                membership.insert(node, best);
                improved = true;
            }
        }
    }

    renumber(&nodes, &mut membership);
    membership
}

fn renumber(nodes: &[usize], membership: &mut HashMap<usize, usize>) {
    let mut remap: HashMap<usize, usize> = HashMap::new();
    for node in nodes {
        let next = remap.len();
        let id = *remap.entry(membership[node]).or_insert(next);
        membership.insert(*node, id);
    }
}

/// Label propagation community detection.
pub fn label_propagation(graph: &Graph, max_iter: usize) -> HashMap<usize, usize> {
    let nodes = graph.nodes();
    if nodes.is_empty() {
        return HashMap::new();
    }

    let mut labels: HashMap<usize, usize> = HashMap::new();
    for (i, &node) in nodes.iter().enumerate() {
        labels.insert(node, i);
    }

    let mut rng = rand::thread_rng();
    use rand::seq::SliceRandom;

    for _ in 0..max_iter {
        let mut order = nodes.clone();
        order.shuffle(&mut rng);
        let mut changed = false;

        for &node in &order {
            let neighbors = graph.neighbors(node);
            if neighbors.is_empty() {
                continue;
            }

            // Count labels among neighbors
            let mut label_counts: HashMap<usize, usize> = HashMap::new();
            for &nb in &neighbors {
                *label_counts.entry(labels[&nb]).or_insert(0) += 1;
            }

            // Keep the label when it is already one of the most common.
            let top = label_counts.values().copied().max().unwrap_or(0);
            if label_counts.get(&labels[&node]) == Some(&top) {
                continue;
            }
            let mut tied: Vec<usize> = label_counts
                .into_iter()
                .filter(|&(_, count)| count == top)
                .map(|(label, _)| label)
                .collect();
            tied.sort_unstable();
            if let Some(&label) = tied.choose(&mut rng) {
                labels.insert(node, label);
                changed = true;
            }
        }

        if !changed {
            break;
        }
    }

    renumber(&nodes, &mut labels);
    labels
}

/// Get communities from membership map.
pub fn get_communities(membership: &HashMap<usize, usize>) -> Vec<Vec<usize>> {
    let mut communities: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&node, &comm) in membership {
        communities.entry(comm).or_default().push(node);
    }
    communities.into_values().collect()
}

/// Normalized mutual information between two partitions of the same nodes,
/// with the arithmetic mean of the entropies. NaN when there are no nodes or
/// the two maps do not cover the same nodes.
pub fn nmi(membership1: &HashMap<usize, usize>, membership2: &HashMap<usize, usize>) -> f64 {
    let nodes: Vec<usize> = membership1.keys().copied().collect();
    let n = nodes.len() as f64;
    if n == 0.0
        || membership1.len() != membership2.len()
        || !nodes.iter().all(|k| membership2.contains_key(k))
    {
        return f64::NAN;
    }

    // Get community sets
    let mut comms1: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut comms2: HashMap<usize, Vec<usize>> = HashMap::new();
    for &node in &nodes {
        if let Some(&c1) = membership1.get(&node) {
            comms1.entry(c1).or_default().push(node);
        }
        if let Some(&c2) = membership2.get(&node) {
            comms2.entry(c2).or_default().push(node);
        }
    }

    let mut h1 = 0.0;
    for comm in comms1.values() {
        let p = comm.len() as f64 / n;
        if p > 0.0 {
            h1 -= p * p.ln();
        }
    }

    let mut h2 = 0.0;
    for comm in comms2.values() {
        let p = comm.len() as f64 / n;
        if p > 0.0 {
            h2 -= p * p.ln();
        }
    }

    // One group on both sides is the same partition; on one side only it says nothing.
    if h1 == 0.0 || h2 == 0.0 {
        return if h1 == h2 { 1.0 } else { 0.0 };
    }

    // Compute MI
    let mut mi = 0.0;
    let _set2: std::collections::HashSet<usize> = comms2.keys().copied().collect();
    for c1_list in comms1.values() {
        let set1: std::collections::HashSet<usize> = c1_list.iter().copied().collect();
        for c2_list in comms2.values() {
            let set2_nodes: std::collections::HashSet<usize> = c2_list.iter().copied().collect();
            let inter = set1.intersection(&set2_nodes).count() as f64;
            if inter > 0.0 {
                let p_joint = inter / n;
                let p1 = set1.len() as f64 / n;
                let p2 = set2_nodes.len() as f64 / n;
                mi += p_joint * (p_joint / (p1 * p2)).ln();
            }
        }
    }

    2.0 * mi / (h1 + h2)
}
