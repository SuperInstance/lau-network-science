//! Regression tests. Graph values come from plain brute force or, where named,
//! networkx / scipy.
use lau_network_science::centrality::*;
use lau_network_science::community::*;
use lau_network_science::degree_distribution::*;
use lau_network_science::small_world::*;
use lau_network_science::*;
use std::collections::HashMap;

struct Rng(u64);
impl Rng {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        (self.0 >> 33) % n
    }
    fn graph(&mut self) -> Graph {
        let n = 2 + self.below(7) as usize;
        let mut g = Graph::with_n_nodes(n);
        for u in 0..n {
            for v in u + 1..n {
                if self.below(3) == 0 {
                    g.add_edge(u, v);
                }
            }
        }
        g
    }
}

fn graph(n: usize, edges: &[(usize, usize)]) -> Graph {
    let mut g = Graph::with_n_nodes(n);
    for &(u, v) in edges {
        g.add_edge(u, v);
    }
    g
}

#[test]
fn modularity_matches_the_double_sum() {
    let mut r = Rng(1);
    for _ in 0..300 {
        let g = r.graph();
        let n = g.node_count();
        let c: HashMap<usize, usize> = (0..n).map(|i| (i, r.below(3) as usize)).collect();
        let m = g.edge_count() as f64;
        if m == 0.0 {
            continue;
        }
        let mut q = 0.0;
        for i in 0..n {
            for j in 0..n {
                if c[&i] == c[&j] {
                    let a = if g.has_edge(i, j) { 1.0 } else { 0.0 };
                    q += a - (g.degree(i) * g.degree(j)) as f64 / (2.0 * m);
                }
            }
        }
        assert!((modularity(&g, &c) - q / (2.0 * m)).abs() < 1e-12);
    }
}

#[test]
fn betweenness_middle_of_a_path_is_one() {
    let b = betweenness_centrality(&graph(3, &[(0, 1), (1, 2)]));
    assert_eq!(b[&1], 1.0);
}

#[test]
fn pagerank_keeps_isolated_nodes_mass() {
    // networkx.pagerank, alpha 0.85
    let g = graph(6, &[(0, 1), (0, 2), (1, 2), (2, 3), (3, 4)]);
    let p = pagerank(&g, 0.85, 1000, 1e-12);
    let want = [
        0.186234744,
        0.186234744,
        0.275148581,
        0.206406669,
        0.116849048,
        0.029126214,
    ];
    for (i, w) in want.iter().enumerate() {
        assert!((p[&i] - w).abs() < 1e-8, "{i} {}", p[&i]);
    }
}

#[test]
fn eigenvector_of_a_star() {
    let c = eigenvector_centrality(&graph(4, &[(0, 1), (0, 2), (0, 3)]), 1000, 1e-12);
    assert!((c[&0] - 0.5f64.sqrt()).abs() < 1e-9, "{c:?}");
    assert!((c[&1] - (1.0f64 / 6.0).sqrt()).abs() < 1e-9, "{c:?}");
}

#[test]
fn ring_lattice_is_not_a_strong_small_world() {
    let g = watts_strogatz(100, 4, 0.0).unwrap();
    let s = small_world_coefficient(&g);
    let want = (0.5 / (4.0 / 99.0)) / (average_path_length(&g) / (100f64.ln() / 4f64.ln()));
    assert!((s - want).abs() < 1e-9, "{s} {want}");
}

#[test]
fn louvain_never_lowers_modularity() {
    let mut r = Rng(3);
    for _ in 0..300 {
        let g = r.graph();
        if g.edge_count() == 0 {
            continue;
        }
        let alone = (0..g.node_count()).map(|i| (i, i)).collect();
        let found = louvain(&g);
        assert!(modularity(&g, &found) >= modularity(&g, &alone) - 1e-12);
        // No single node can move to a neighbour's community and gain.
        for i in 0..g.node_count() {
            for j in g.neighbors(i) {
                let mut moved = found.clone();
                moved.insert(i, found[&j]);
                assert!(modularity(&g, &moved) <= modularity(&g, &found) + 1e-9);
            }
        }
    }
}

#[test]
fn power_law_fit_matches_scipy() {
    let mut degrees: Vec<usize> = [15, 9, 7, 5, 5, 4, 4, 4].to_vec();
    degrees.extend([3; 6]);
    degrees.extend([2; 14]);
    degrees.extend([1; 51]);
    // Havel-Hakimi
    let mut g = Graph::with_n_nodes(degrees.len());
    let mut left: Vec<(usize, usize)> = degrees.iter().copied().zip(0..).collect();
    loop {
        left.sort_by(|a, b| b.cmp(a));
        let (d, u) = left[0];
        if d == 0 {
            break;
        }
        left[0].0 = 0;
        for other in left.iter_mut().skip(1).take(d) {
            assert!(other.0 > 0);
            other.0 -= 1;
            g.add_edge(u, other.1);
        }
    }
    let (alpha, xmin) = power_law_fit(&g).unwrap();
    assert_eq!(xmin, 3);
    assert!((alpha - 2.751631793577718).abs() < 1e-5, "{alpha}");
}

#[test]
fn mixing_matrix_sums_to_one() {
    let (m, _) = mixing_matrix(&graph(4, &[(0, 1), (0, 2), (0, 3)]));
    let total: f64 = m.iter().flatten().sum();
    assert!((total - 1.0).abs() < 1e-12);
}

#[test]
fn ccdf_counts_degree_at_least_k() {
    let c = degree_ccdf(&graph(3, &[(0, 1), (1, 2)]));
    assert_eq!(c[0], (1, 1.0));
}

#[test]
fn hostile_parameters_do_not_panic() {
    erdos_renyi_gnm_zero();
    let _ = node_percolation(&graph(3, &[(0, 1)]), 0);
}

fn erdos_renyi_gnm_zero() {
    assert_eq!(
        lau_network_science::models::erdos_renyi_gnm(0, 3).node_count(),
        0
    );
}

#[test]
fn largest_component_of_isolated_nodes_is_one_node() {
    assert_eq!(graph(3, &[]).largest_component().node_count(), 1);
}

#[test]
fn undefined_values_are_not_numbers() {
    use lau_network_science::assortativity::degree_assortativity;
    let ring = graph(3, &[(0, 1), (1, 2), (0, 2)]);
    assert!(degree_assortativity(&ring).is_nan());
    let one: HashMap<usize, usize> = (0..3).map(|i| (i, 0)).collect();
    assert_eq!(nmi(&one, &one), 1.0);
    assert!(nmi(&one, &HashMap::new()).is_nan());
}
