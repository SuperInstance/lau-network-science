//! Degree distribution analysis.

use crate::graph::Graph;
use std::collections::HashMap;

/// Histogram of degrees.
pub fn degree_histogram(graph: &Graph) -> HashMap<usize, usize> {
    let mut hist: HashMap<usize, usize> = HashMap::new();
    for &node in graph.adjacency().keys() {
        *hist.entry(graph.degree(node)).or_insert(0) += 1;
    }
    hist
}

/// Complementary cumulative distribution function (CCDF) of degrees.
/// Returns sorted (degree, P(K >= degree)) pairs.
pub fn degree_ccdf(graph: &Graph) -> Vec<(usize, f64)> {
    let hist = degree_histogram(graph);
    let n = graph.node_count() as f64;
    if n == 0.0 {
        return vec![];
    }

    let mut degrees: Vec<usize> = hist.keys().copied().collect();
    degrees.sort();

    let total: usize = hist.values().sum();
    let mut ccdf = Vec::new();
    let mut cum = 0usize;
    for &d in &degrees {
        ccdf.push((d, (total - cum) as f64 / total as f64));
        cum += hist[&d];
    }
    ccdf
}

/// Fit a power-law to the degree distribution using maximum likelihood.
/// Returns (alpha, x_min) where P(k) ~ k^(-alpha) for k >= x_min.
///
/// The exponent is the closed-form approximation of Clauset, Shalizi and Newman
/// (eq. 3.7), which is rough for small x_min. x_min is picked by the smallest
/// Kolmogorov-Smirnov distance. No goodness-of-fit test is made: a result does
/// not show that the degrees follow a power law.
pub fn power_law_fit(graph: &Graph) -> Option<(f64, usize)> {
    let mut degrees: Vec<f64> = graph
        .nodes()
        .iter()
        .map(|&n| graph.degree(n) as f64)
        .filter(|&d| d > 0.0)
        .collect();
    degrees.sort_by(|a, b| a.partial_cmp(b).unwrap());

    if degrees.len() < 2 {
        return None;
    }

    let unique_mins: Vec<f64> = {
        let mut u: Vec<f64> = degrees.clone();
        u.dedup();
        u
    };

    let mut best_alpha = 0.0;
    let mut best_xmin = 0.0;
    let mut best_ks = f64::INFINITY;

    for &xmin in &unique_mins {
        let tail: Vec<f64> = degrees.iter().filter(|&&d| d >= xmin).copied().collect();
        let nt = tail.len();
        if nt < 2 || nt < degrees.len() / 10 {
            continue;
        } // need at least 10% of data in tail

        // MLE for discrete power law (Clauset et al.):
        // alpha = 1 + n / sum(ln(d / (xmin - 0.5)))
        let sum_log: f64 = tail.iter().map(|&d| (d / (xmin - 0.5)).ln()).sum();
        if sum_log <= 0.0 {
            continue;
        }
        let alpha = 1.0 + nt as f64 / sum_log;

        if !alpha.is_finite() || alpha <= 1.0 {
            continue;
        }

        // KS statistic
        let ks = compute_ks(&tail, alpha, xmin);
        if ks < best_ks {
            best_ks = ks;
            best_alpha = alpha;
            best_xmin = xmin;
        }
    }

    if best_alpha == 0.0 {
        return None;
    }
    Some((best_alpha, best_xmin as usize))
}

/// Largest gap between the data's CDF and the fitted one. `tail` is sorted.
fn compute_ks(tail: &[f64], alpha: f64, xmin: f64) -> f64 {
    let n = tail.len() as f64;
    let all = hurwitz_zeta(alpha, xmin);
    let model = |x: f64| 1.0 - hurwitz_zeta(alpha, x + 1.0) / all;

    let mut max_diff: f64 = 0.0;
    let mut seen = 0;
    while seen < tail.len() {
        let d = tail[seen];
        let before = seen as f64 / n;
        while seen < tail.len() && tail[seen] == d {
            seen += 1;
        }
        // Just below d, and at d.
        max_diff = max_diff
            .max((before - model(d - 1.0)).abs())
            .max((seen as f64 / n - model(d)).abs());
    }
    max_diff
}

/// Sum of k^(-s) for k = q, q + 1, ... with s > 1 (Euler-Maclaurin tail).
fn hurwitz_zeta(s: f64, q: f64) -> f64 {
    let head: f64 = (0..10).map(|i| (q + i as f64).powf(-s)).sum();
    let a = q + 10.0;
    head + a.powf(1.0 - s) / (s - 1.0) + 0.5 * a.powf(-s) + s * a.powf(-s - 1.0) / 12.0
        - s * (s + 1.0) * (s + 2.0) * a.powf(-s - 3.0) / 720.0
        + s * (s + 1.0) * (s + 2.0) * (s + 3.0) * (s + 4.0) * a.powf(-s - 5.0) / 30240.0
}

/// Gini coefficient of the degree distribution (measure of inequality).
pub fn degree_gini(graph: &Graph) -> f64 {
    let mut degrees: Vec<f64> = graph
        .nodes()
        .iter()
        .map(|&n| graph.degree(n) as f64)
        .collect();
    if degrees.is_empty() {
        return 0.0;
    }
    degrees.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let n = degrees.len() as f64;
    let mean = degrees.iter().sum::<f64>() / n;
    if mean == 0.0 {
        return 0.0;
    }

    let mut sum_diff = 0.0;
    for i in 0..degrees.len() {
        for j in 0..degrees.len() {
            sum_diff += (degrees[i] - degrees[j]).abs();
        }
    }

    sum_diff / (2.0 * n * n * mean)
}
