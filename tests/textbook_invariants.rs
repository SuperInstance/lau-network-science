use lau_network_science::{betweenness_centrality, closeness_centrality, Graph};
#[test]
fn betweenness_normalised_to_unit_interval() {
    // Regression: centre of 3-path was 2.0.
    let mut g = Graph::with_n_nodes(5);
    for i in 0..4 {
        g.add_edge(i, i + 1);
    }
    let bc = betweenness_centrality(&g);
    assert!(bc.values().all(|v| *v >= 0.0 && *v <= 1.0 + 1e-12));
    assert!((bc[&2] - 2.0 / 3.0).abs() < 1e-12);
}
#[test]
fn closeness_disconnected_wasserman_faust() {
    let mut g = Graph::with_n_nodes(4);
    g.add_edge(0, 1);
    let cc = closeness_centrality(&g);
    // reachable 1 of 3, distance sum 1: (1/3)*(1/1) = 1/3
    assert!((cc[&0] - 1.0 / 3.0).abs() < 1e-12);
    assert_eq!(cc[&3], 0.0);
}
