//! Parallel N(N-1)/2 3D-aware MCS matrix computation (Rayon) and optimal low-variance
//! RBFE perturbation network construction (`petgraph` + exact Sherman-Morrison Laplacian
//! A-optimal / D-optimal / LOMAP / Radial strategies).

use std::collections::{HashSet, VecDeque};
#[cfg(not(target_arch = "wasm32"))]
use std::time::Instant;

use petgraph::graph::{NodeIndex, UnGraph};
use petgraph::unionfind::UnionFind;
#[cfg(feature = "parallel")]
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{AtomMapError, Result};
use crate::mcs::{map_molecules, AtomMapping, McsConfig};
use crate::mol::{BondOrder, Molecule};
use crate::scoring::{score_mapping, EdgeScore, ScoringConfig};

/// Network topology optimization strategy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NetworkStrategy {
    /// Hi-Map / DiffNet-style A-optimal design: MST + greedy cycle-closure edges minimizing
    /// exact global MLE ligand variance `Tr(L^+)` via Sherman-Morrison rank-1 updates.
    AOptimal,
    /// D-optimal design: MST + greedy cycle-closure edges maximizing Fisher information volume
    /// `log det^+(L)` via exact `log(1 + w_e * b_e^T Sigma b_e)` updates.
    DOptimal,
    /// LOMAP-style graph: MST + highest-similarity cycle-closure edges closing leaves and
    /// enforcing bounded cycle length / diameter.
    Lomap,
    /// Hub-and-spoke radial network centered on a reference ligand (or highest mean-similarity
    /// medoid ligand), plus optional cycle-closure edges.
    Radial,
}

/// Configuration for RBFE perturbation graph construction.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NetworkConfig {
    pub strategy: NetworkStrategy,
    /// Minimum similarity score required for non-MST cycle-closure edges (MST always connects the graph).
    pub min_similarity: f64,
    /// Target edge multiplier relative to N ligands (e.g. `1.5` -> `ceil(1.5 * N)` edges, FEP+ default ~1.5-2.0).
    /// Overridden if `target_edges` is explicitly set.
    pub edge_redundancy: f64,
    /// Explicit total target number of perturbation edges (must be >= N - 1).
    pub target_edges: Option<usize>,
    /// Minimum degree per ligand when N >= 3 (`2` ensures every ligand participates in a closed
    /// thermodynamic cycle so no single failed edge ruins a ligand's ΔG estimate).
    pub min_degree: usize,
    /// Maximum allowed hop length for LOMAP cycle closures (default 6).
    pub max_cycle_len: usize,
    /// Optional center ligand name for `NetworkStrategy::Radial` (defaults to highest-similarity medoid).
    pub radial_center: Option<String>,
    /// If true, avoid charge-changing edges unless strictly required for connectivity.
    pub avoid_charge_changes: bool,
}

impl Default for NetworkConfig {
    fn default() -> Self {
        Self {
            strategy: NetworkStrategy::AOptimal,
            min_similarity: 0.10,
            edge_redundancy: 1.5,
            target_edges: None,
            min_degree: 2,
            max_cycle_len: 6,
            radial_center: None,
            avoid_charge_changes: true,
        }
    }
}

/// A full pairwise comparison between ligand `idx_a` and `idx_b` (`idx_a < idx_b`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PairwiseResult {
    pub idx_a: usize,
    pub idx_b: usize,
    pub mapping: AtomMapping,
    pub score: EdgeScore,
}

/// Selected perturbation edge in the final RBFE network.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PlannedEdge {
    pub idx_a: usize,
    pub idx_b: usize,
    pub ligand_a: String,
    pub ligand_b: String,
    /// Reason this edge was selected (`"mst"`, `"leaf_closure"`, `"a_optimal"`, `"d_optimal"`, `"lomap_cycle"`, `"radial_spoke"`).
    pub role: String,
    pub mapping: AtomMapping,
    pub score: EdgeScore,
}

/// Lightweight 2D-projected heavy-atom structure for interactive SVG core/dummy diff rendering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MolPreviewAtom {
    /// Original 0-based atom index in the molecule.
    pub idx: usize,
    /// Element symbol (e.g. "C", "N", "Cl").
    pub elem: String,
    /// Normalized 2D coordinates in `[0.08, 0.92]^2` projected onto the series' shared principal plane.
    pub xy: [f64; 2],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MolPreviewBond {
    /// Original 0-based atom index `u`.
    pub u: usize,
    /// Original 0-based atom index `v`.
    pub v: usize,
    /// Bond order code: 1 = single, 2 = double, 3 = triple, 4 = aromatic.
    pub order: u8,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MolPreview {
    pub atoms: Vec<MolPreviewAtom>,
    pub bonds: Vec<MolPreviewBond>,
}

/// Summary metadata for a ligand node in the perturbation network.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigandNode {
    pub idx: usize,
    pub name: String,
    pub formula: String,
    pub n_atoms: usize,
    pub n_heavy_atoms: usize,
    pub n_rings: usize,
    pub net_charge: i32,
    pub degree: usize,
    /// Predicted global MLE ΔG standard error `sqrt((L^+)_{ii})` (kcal/mol) under zero-mean gauge.
    pub predicted_mle_sigma_kcal: f64,
    /// Optional experimental ΔG parsed from SDF `r_exp_dg` / `exp_dg` tag.
    pub exp_dg_kcal: Option<f64>,
    /// 2D visualization coordinates (normalized spring layout).
    pub layout_xy: [f64; 2],
    /// Shared-plane 2D heavy-atom structure projection for interactive core/dummy visualization.
    pub structure_2d: MolPreview,
}

/// Global quality and topology metrics for the planned RBFE perturbation network.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NetworkMetrics {
    pub n_ligands: usize,
    pub n_all_pairs_evaluated: usize,
    pub n_edges: usize,
    pub n_fundamental_cycles: usize,
    pub n_bridge_edges: usize,
    pub min_degree: usize,
    pub max_degree: usize,
    pub mean_degree: f64,
    pub diameter: usize,
    pub mean_similarity: f64,
    pub min_similarity: f64,
    pub mean_heavy_dummies: f64,
    pub mean_heavy_rmsd_3d: f64,
    pub n_charge_changing_edges: usize,
    pub n_ring_breaking_edges: usize,
    pub n_chiral_inversion_edges: usize,
    /// Exact A-optimal objective `Tr(L^+) = sum_i Var(Delta G_i)` in (kcal/mol)^2.
    pub a_optimal_trace_var: f64,
    /// Root-mean-square predicted ligand MLE uncertainty `sqrt(Tr(L^+) / N)` in kcal/mol.
    pub rms_predicted_ligand_sigma_kcal: f64,
    /// Worst-case (maximum) predicted ligand MLE uncertainty in kcal/mol.
    pub max_predicted_ligand_sigma_kcal: f64,
    /// Wall-clock milliseconds spent on parallel all-pairs MCS.
    pub mcs_elapsed_ms: f64,
    /// Wall-clock milliseconds spent on network graph optimization.
    pub network_elapsed_ms: f64,
}

/// Complete RBFE perturbation network ready for RustFEP / PMX execution.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PerturbationNetwork {
    pub strategy: NetworkStrategy,
    pub ligands: Vec<LigandNode>,
    pub edges: Vec<PlannedEdge>,
    /// Fundamental thermodynamic cycles (each listed as a cycle of ligand names).
    pub cycles: Vec<Vec<String>>,
    pub metrics: NetworkMetrics,
}

/// Compute all `N*(N-1)/2` pairwise 3D-aware MCS atom mappings and LOMAP/Kartograf scores
/// (in parallel with Rayon on native targets, or sequentially on WebAssembly).
pub fn compute_all_pairs(
    molecules: &[Molecule],
    mcs_cfg: &McsConfig,
    score_cfg: &ScoringConfig,
) -> Vec<PairwiseResult> {
    let n = molecules.len();
    let mut pairs = Vec::with_capacity(n * n.saturating_sub(1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }

    #[cfg(feature = "parallel")]
    {
        pairs
            .into_par_iter()
            .map(|(i, j)| {
                let mapping = map_molecules(&molecules[i], &molecules[j], mcs_cfg);
                let score = score_mapping(&molecules[i], &molecules[j], &mapping, score_cfg);
                PairwiseResult {
                    idx_a: i,
                    idx_b: j,
                    mapping,
                    score,
                }
            })
            .collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        pairs
            .into_iter()
            .map(|(i, j)| {
                let mapping = map_molecules(&molecules[i], &molecules[j], mcs_cfg);
                let score = score_mapping(&molecules[i], &molecules[j], &mapping, score_cfg);
                PairwiseResult {
                    idx_a: i,
                    idx_b: j,
                    mapping,
                    score,
                }
            })
            .collect()
    }
}

/// Build an optimal low-variance RBFE perturbation network from a congeneric ligand series.
pub fn build_perturbation_network(
    molecules: &[Molecule],
    mcs_cfg: &McsConfig,
    score_cfg: &ScoringConfig,
    net_cfg: &NetworkConfig,
) -> Result<PerturbationNetwork> {
    let n = molecules.len();
    if n < 2 {
        return Err(AtomMapError::Network(
            "need at least 2 ligands to build a perturbation network".into(),
        ));
    }

    // 1. All-pairs MCS + scoring
    #[cfg(not(target_arch = "wasm32"))]
    let t_mcs = Instant::now();
    let all_pairs = compute_all_pairs(molecules, mcs_cfg, score_cfg);
    #[cfg(not(target_arch = "wasm32"))]
    let mcs_elapsed_ms = t_mcs.elapsed().as_secs_f64() * 1000.0;
    #[cfg(target_arch = "wasm32")]
    let mcs_elapsed_ms = 0.0;

    #[cfg(not(target_arch = "wasm32"))]
    let t_net = Instant::now();

    // Lookup table `(i, j) -> index in all_pairs`
    let mut pair_lookup = vec![vec![usize::MAX; n]; n];
    for (pidx, p) in all_pairs.iter().enumerate() {
        pair_lookup[p.idx_a][p.idx_b] = pidx;
        pair_lookup[p.idx_b][p.idx_a] = pidx;
    }

    let max_possible_edges = all_pairs.len();
    let default_target = ((n as f64 * net_cfg.edge_redundancy).ceil() as usize).max(n - 1);
    let target_edges = net_cfg
        .target_edges
        .unwrap_or(default_target)
        .max(n - 1)
        .min(max_possible_edges);

    let mut selected: Vec<(usize, &'static str)> = Vec::with_capacity(target_edges);
    let mut is_selected = vec![false; all_pairs.len()];
    let mut degrees = vec![0usize; n];

    // 2. Initial spanning tree (Kruskal MST or Radial Star)
    match net_cfg.strategy {
        NetworkStrategy::Radial => {
            let center = select_radial_center(molecules, &all_pairs, net_cfg.radial_center.as_deref())?;
            for j in 0..n {
                if j == center {
                    continue;
                }
                let pidx = pair_lookup[center][j];
                is_selected[pidx] = true;
                selected.push((pidx, "radial_spoke"));
                degrees[center] += 1;
                degrees[j] += 1;
            }
        }
        NetworkStrategy::AOptimal | NetworkStrategy::DOptimal | NetworkStrategy::Lomap => {
            // Sort candidate edges descending by similarity (breaking ties by smaller predicted sigma)
            let mut order: Vec<usize> = (0..all_pairs.len()).collect();
            order.sort_by(|&a, &b| {
                let pa = &all_pairs[a];
                let pb = &all_pairs[b];
                // Optionally deprioritize charge-changing edges so neutral clusters connect first
                let qa = if net_cfg.avoid_charge_changes {
                    pa.score.delta_net_charge
                } else {
                    0
                };
                let qb = if net_cfg.avoid_charge_changes {
                    pb.score.delta_net_charge
                } else {
                    0
                };
                qa.cmp(&qb)
                    .then_with(|| {
                        pb.score
                            .similarity
                            .partial_cmp(&pa.score.similarity)
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
                    .then_with(|| {
                        pa.score
                            .predicted_sigma_kcal
                            .partial_cmp(&pb.score.predicted_sigma_kcal)
                            .unwrap_or(std::cmp::Ordering::Equal)
                    })
            });

            let mut uf = UnionFind::new(n);
            for pidx in order {
                let p = &all_pairs[pidx];
                if uf.union(p.idx_a, p.idx_b) {
                    is_selected[pidx] = true;
                    selected.push((pidx, "mst"));
                    degrees[p.idx_a] += 1;
                    degrees[p.idx_b] += 1;
                    if selected.len() == n - 1 {
                        break;
                    }
                }
            }
        }
    }

    // 3. Build exact initial Moore-Penrose pseudoinverse Sigma = L^+ on the spanning tree in O(N^2)!
    let mut sigma = initial_tree_pseudoinverse(n, &selected, &all_pairs);

    // 4. Phase A: Close degree-1 leaves (when N >= 3 and min_degree >= 2) so every ligand
    //    participates in at least one closed thermodynamic cycle.
    let eff_min_deg = if n >= 3 { net_cfg.min_degree.min(n - 1) } else { 1 };
    if eff_min_deg >= 2 && selected.len() < target_edges {
        loop {
            if selected.len() >= target_edges {
                break;
            }
            // Find the lowest-degree node below eff_min_deg
            let leaf_opt = (0..n)
                .filter(|&u| degrees[u] < eff_min_deg)
                .min_by_key(|&u| degrees[u]);
            let Some(u) = leaf_opt else {
                break;
            };

            // Pick best unselected incident edge to u by strategy criterion
            let mut best_pidx = None;
            let mut best_gain = f64::NEG_INFINITY;
            for v in 0..n {
                if v == u {
                    continue;
                }
                let pidx = pair_lookup[u][v];
                if is_selected[pidx] {
                    continue;
                }
                let p = &all_pairs[pidx];
                if net_cfg.avoid_charge_changes && p.score.delta_net_charge > 0 {
                    // Only skip if neutral candidates exist (handled via fallback below)
                    continue;
                }
                let gain = evaluate_edge_gain(net_cfg.strategy, p, &sigma, n);
                // Slight preference for closing two leaves at once
                let bonus = if degrees[v] < eff_min_deg { 1.15 } else { 1.0 };
                let score = gain * bonus;
                if score > best_gain {
                    best_gain = score;
                    best_pidx = Some(pidx);
                }
            }
            // Fallback allowing charge-changing edge if no neutral candidate existed
            if best_pidx.is_none() {
                for (v, &pidx) in pair_lookup[u].iter().enumerate() {
                    if v == u {
                        continue;
                    }
                    if is_selected[pidx] {
                        continue;
                    }
                    let p = &all_pairs[pidx];
                    let gain = evaluate_edge_gain(net_cfg.strategy, p, &sigma, n);
                    if gain > best_gain {
                        best_gain = gain;
                        best_pidx = Some(pidx);
                    }
                }
            }

            if let Some(pidx) = best_pidx {
                let p = &all_pairs[pidx];
                is_selected[pidx] = true;
                selected.push((pidx, "leaf_closure"));
                degrees[p.idx_a] += 1;
                degrees[p.idx_b] += 1;
                sherman_morrison_update(&mut sigma, n, p.idx_a, p.idx_b, edge_weight(p));
            } else {
                break;
            }
        }
    }

    // 5. Phase B: Greedy cycle-closure augmentation up to `target_edges`
    let role_tag = match net_cfg.strategy {
        NetworkStrategy::AOptimal => "a_optimal",
        NetworkStrategy::DOptimal => "d_optimal",
        NetworkStrategy::Lomap => "lomap_cycle",
        NetworkStrategy::Radial => "radial_cycle",
    };

    while selected.len() < target_edges {
        // For LOMAP strategy, precompute current hop distances to prioritize short cycles
        let hop_dists = if net_cfg.strategy == NetworkStrategy::Lomap {
            Some(all_pairs_hop_distances(n, &selected, &all_pairs))
        } else {
            None
        };

        let mut best_pidx = None;
        let mut best_val = f64::NEG_INFINITY;

        for (pidx, p) in all_pairs.iter().enumerate() {
            if is_selected[pidx] {
                continue;
            }
            if p.score.similarity < net_cfg.min_similarity {
                continue;
            }
            if net_cfg.avoid_charge_changes && p.score.delta_net_charge > 0 {
                continue;
            }

            let val = match net_cfg.strategy {
                NetworkStrategy::AOptimal | NetworkStrategy::DOptimal | NetworkStrategy::Radial => {
                    evaluate_edge_gain(net_cfg.strategy, p, &sigma, n)
                }
                NetworkStrategy::Lomap => {
                    let hd = hop_dists.as_ref().unwrap()[p.idx_a][p.idx_b];
                    if hd >= net_cfg.max_cycle_len {
                        // Still allow long-cycle shortcuts that cut diameter!
                        p.score.similarity * (1.0 + 0.15 * hd as f64)
                    } else if hd >= 2 {
                        // Prefer high-similarity short cycles (triangles/quads)
                        p.score.similarity * (1.0 + 0.10 * (hd as f64 - 1.0))
                    } else {
                        p.score.similarity
                    }
                }
            };

            if val > best_val {
                best_val = val;
                best_pidx = Some(pidx);
            }
        }

        let Some(pidx) = best_pidx else {
            break;
        };
        let p = &all_pairs[pidx];
        is_selected[pidx] = true;
        selected.push((pidx, role_tag));
        degrees[p.idx_a] += 1;
        degrees[p.idx_b] += 1;
        sherman_morrison_update(&mut sigma, n, p.idx_a, p.idx_b, edge_weight(p));
    }

    // 6. Build petgraph UnGraph for topology audit (fundamental cycles, bridges, diameter)
    let mut graph: UnGraph<usize, usize> = UnGraph::new_undirected();
    let node_indices: Vec<NodeIndex> = (0..n).map(|i| graph.add_node(i)).collect();
    for (sel_i, &(pidx, _)) in selected.iter().enumerate() {
        let p = &all_pairs[pidx];
        graph.add_edge(node_indices[p.idx_a], node_indices[p.idx_b], sel_i);
    }

    let cycles = extract_fundamental_cycles(n, &selected, &all_pairs, molecules);
    let n_bridge_edges = count_bridges(n, &selected, &all_pairs);
    let hop_mat = all_pairs_hop_distances(n, &selected, &all_pairs);
    let diameter = hop_mat
        .iter()
        .flat_map(|row| row.iter())
        .copied()
        .filter(|&d| d < usize::MAX)
        .max()
        .unwrap_or(0);

    // 7. Compute 2D spring layout & shared-plane PCA 2D molecular previews for visualization
    let coords_2d = compute_spring_layout(n, &selected, &all_pairs);
    let previews_2d = compute_shared_plane_previews(molecules);

    // 8. Assemble LigandNode and PlannedEdge structs + Metrics
    let mut trace_var = 0.0_f64;
    let mut max_lig_sigma = 0.0_f64;
    let mut ligands = Vec::with_capacity(n);

    for i in 0..n {
        let var_i = sigma[i * n + i].max(0.0);
        trace_var += var_i;
        let sig_i = var_i.sqrt();
        if sig_i > max_lig_sigma {
            max_lig_sigma = sig_i;
        }
        let exp_dg_kcal = molecules[i]
            .properties
            .get("r_exp_dg")
            .or_else(|| molecules[i].properties.get("exp_dg"))
            .or_else(|| molecules[i].properties.get("Exp_dG"))
            .and_then(|v| v.trim().parse::<f64>().ok());

        ligands.push(LigandNode {
            idx: i,
            name: molecules[i].name.clone(),
            formula: molecules[i].formula(),
            n_atoms: molecules[i].num_atoms(),
            n_heavy_atoms: molecules[i].num_heavy_atoms(),
            n_rings: molecules[i].rings.len(),
            net_charge: molecules[i].net_formal_charge(),
            degree: degrees[i],
            predicted_mle_sigma_kcal: sig_i,
            exp_dg_kcal,
            layout_xy: coords_2d[i],
            structure_2d: previews_2d[i].clone(),
        });
    }

    let mut edges = Vec::with_capacity(selected.len());
    let mut sum_sim = 0.0;
    let mut min_sim = f64::INFINITY;
    let mut sum_dummies = 0.0;
    let mut sum_rmsd = 0.0;
    let mut n_charge_edges = 0usize;
    let mut n_ring_break_edges = 0usize;
    let mut n_chiral_edges = 0usize;

    for &(pidx, role) in &selected {
        let p = &all_pairs[pidx];
        sum_sim += p.score.similarity;
        if p.score.similarity < min_sim {
            min_sim = p.score.similarity;
        }
        sum_dummies += p.score.total_heavy_dummies as f64;
        sum_rmsd += p.mapping.heavy_rmsd_3d;
        if p.score.delta_net_charge > 0 {
            n_charge_edges += 1;
        }
        if p.mapping.n_ring_breaks > 0 {
            n_ring_break_edges += 1;
        }
        if p.mapping.n_chiral_inversions > 0 {
            n_chiral_edges += 1;
        }

        edges.push(PlannedEdge {
            idx_a: p.idx_a,
            idx_b: p.idx_b,
            ligand_a: molecules[p.idx_a].name.clone(),
            ligand_b: molecules[p.idx_b].name.clone(),
            role: role.to_string(),
            mapping: p.mapping.clone(),
            score: p.score.clone(),
        });
    }

    let n_edges = edges.len();
    let min_degree = degrees.iter().copied().min().unwrap_or(0);
    let max_degree = degrees.iter().copied().max().unwrap_or(0);
    let mean_degree = (2 * n_edges) as f64 / n as f64;
    #[cfg(not(target_arch = "wasm32"))]
    let network_elapsed_ms = t_net.elapsed().as_secs_f64() * 1000.0;
    #[cfg(target_arch = "wasm32")]
    let network_elapsed_ms = 0.0;

    // Ensure petgraph instance was validated
    debug_assert_eq!(graph.node_count(), n);
    debug_assert_eq!(graph.edge_count(), n_edges);

    let metrics = NetworkMetrics {
        n_ligands: n,
        n_all_pairs_evaluated: all_pairs.len(),
        n_edges,
        n_fundamental_cycles: cycles.len(),
        n_bridge_edges,
        min_degree,
        max_degree,
        mean_degree,
        diameter,
        mean_similarity: if n_edges > 0 { sum_sim / n_edges as f64 } else { 0.0 },
        min_similarity: if n_edges > 0 { min_sim } else { 0.0 },
        mean_heavy_dummies: if n_edges > 0 { sum_dummies / n_edges as f64 } else { 0.0 },
        mean_heavy_rmsd_3d: if n_edges > 0 { sum_rmsd / n_edges as f64 } else { 0.0 },
        n_charge_changing_edges: n_charge_edges,
        n_ring_breaking_edges: n_ring_break_edges,
        n_chiral_inversion_edges: n_chiral_edges,
        a_optimal_trace_var: trace_var,
        rms_predicted_ligand_sigma_kcal: (trace_var / n as f64).sqrt(),
        max_predicted_ligand_sigma_kcal: max_lig_sigma,
        mcs_elapsed_ms,
        network_elapsed_ms,
    };

    Ok(PerturbationNetwork {
        strategy: net_cfg.strategy,
        ligands,
        edges,
        cycles,
        metrics,
    })
}

#[inline]
fn edge_weight(p: &PairwiseResult) -> f64 {
    let s = p.score.predicted_sigma_kcal.max(1e-4);
    1.0 / (s * s)
}

/// Exact marginal variance reduction (A-optimal) or log-det gain (D-optimal) for adding edge `p`.
fn evaluate_edge_gain(
    strategy: NetworkStrategy,
    p: &PairwiseResult,
    sigma: &[f64],
    n: usize,
) -> f64 {
    let u = p.idx_a;
    let v = p.idx_b;
    let w = edge_weight(p);

    // Effective resistance alpha = Sigma_uu + Sigma_vv - 2 * Sigma_uv
    let alpha = (sigma[u * n + u] + sigma[v * n + v] - 2.0 * sigma[u * n + v]).max(0.0);
    let denom = 1.0 + w * alpha;

    match strategy {
        NetworkStrategy::AOptimal | NetworkStrategy::Radial => {
            // Exact Sherman-Morrison reduction in Tr(L^+): w * ||Sigma_u - Sigma_v||^2 / (1 + w * alpha)
            let mut norm_sq = 0.0_f64;
            let row_u = &sigma[u * n..(u + 1) * n];
            let row_v = &sigma[v * n..(v + 1) * n];
            for k in 0..n {
                let d = row_u[k] - row_v[k];
                norm_sq += d * d;
            }
            (w * norm_sq) / denom
        }
        NetworkStrategy::DOptimal => {
            // Exact Fisher information volume gain: log(1 + w * alpha)
            denom.ln()
        }
        NetworkStrategy::Lomap => p.score.similarity,
    }
}

/// Exact O(N^2) Moore-Penrose pseudoinverse `Sigma = L^+` of a weighted spanning tree:
/// `Sigma = -0.5 * J * R * J` where `R_{ij}` is the tree-path sum of `sigma_e^2 = 1 / w_e`.
fn initial_tree_pseudoinverse(
    n: usize,
    tree_edges: &[(usize, &str)],
    all_pairs: &[PairwiseResult],
) -> Vec<f64> {
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for &(pidx, _) in tree_edges {
        let p = &all_pairs[pidx];
        let r = 1.0 / edge_weight(p);
        adj[p.idx_a].push((p.idx_b, r));
        adj[p.idx_b].push((p.idx_a, r));
    }

    // Compute exact all-pairs resistance matrix R via BFS/DFS from each node on the tree
    let mut r_mat = vec![0.0_f64; n * n];
    let mut stack = Vec::with_capacity(n);
    let mut visited = vec![false; n];

    for src in 0..n {
        visited.fill(false);
        stack.clear();
        visited[src] = true;
        stack.push((src, 0.0_f64));
        while let Some((u, dist)) = stack.pop() {
            r_mat[src * n + u] = dist;
            for &(v, w) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    stack.push((v, dist + w));
                }
            }
        }
    }

    // Double-center R: Sigma = -0.5 * (R - row_mean - col_mean + grand_mean)
    let inv_n = 1.0 / n as f64;
    let mut row_means = vec![0.0_f64; n];
    let mut grand_sum = 0.0_f64;
    for i in 0..n {
        let mut s = 0.0;
        for j in 0..n {
            s += r_mat[i * n + j];
        }
        row_means[i] = s * inv_n;
        grand_sum += s;
    }
    let grand_mean = grand_sum * inv_n * inv_n;

    let mut sigma = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            sigma[i * n + j] =
                -0.5 * (r_mat[i * n + j] - row_means[i] - row_means[j] + grand_mean);
        }
    }
    sigma
}

/// Exact O(N^2) Sherman-Morrison rank-1 update of `Sigma = L^+` when adding edge `(u, v)` of weight `w`.
fn sherman_morrison_update(sigma: &mut [f64], n: usize, u: usize, v: usize, w: f64) {
    let mut z = vec![0.0_f64; n];
    for k in 0..n {
        z[k] = sigma[u * n + k] - sigma[v * n + k];
    }
    let alpha = (z[u] - z[v]).max(0.0);
    let scale = w / (1.0 + w * alpha);
    for i in 0..n {
        let zi = z[i] * scale;
        let row = &mut sigma[i * n..(i + 1) * n];
        for j in 0..n {
            row[j] -= zi * z[j];
        }
    }
}

fn select_radial_center(
    molecules: &[Molecule],
    all_pairs: &[PairwiseResult],
    requested: Option<&str>,
) -> Result<usize> {
    if let Some(name) = requested {
        if let Some(idx) = molecules.iter().position(|m| m.name == name) {
            return Ok(idx);
        }
        return Err(AtomMapError::Network(format!(
            "radial center ligand '{}' not found in input library",
            name
        )));
    }
    // Medoid: ligand with highest sum of similarities to all other ligands
    let n = molecules.len();
    let mut sums = vec![0.0_f64; n];
    for p in all_pairs {
        sums[p.idx_a] += p.score.similarity;
        sums[p.idx_b] += p.score.similarity;
    }
    let best = (0..n)
        .max_by(|&a, &b| {
            sums[a]
                .partial_cmp(&sums[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .unwrap_or(0);
    Ok(best)
}

fn all_pairs_hop_distances(
    n: usize,
    selected: &[(usize, &str)],
    all_pairs: &[PairwiseResult],
) -> Vec<Vec<usize>> {
    let mut adj = vec![Vec::new(); n];
    for &(pidx, _) in selected {
        let p = &all_pairs[pidx];
        adj[p.idx_a].push(p.idx_b);
        adj[p.idx_b].push(p.idx_a);
    }
    let mut dists = vec![vec![usize::MAX; n]; n];
    let mut q = VecDeque::with_capacity(n);
    for (s, dist_row) in dists.iter_mut().enumerate() {
        dist_row[s] = 0;
        q.clear();
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            let du = dist_row[u];
            for &v in &adj[u] {
                if dist_row[v] == usize::MAX {
                    dist_row[v] = du + 1;
                    q.push_back(v);
                }
            }
        }
    }
    dists
}

/// Extract a fundamental cycle basis via BFS spanning tree + shortest path per chord edge.
fn extract_fundamental_cycles(
    n: usize,
    selected: &[(usize, &str)],
    all_pairs: &[PairwiseResult],
    molecules: &[Molecule],
) -> Vec<Vec<String>> {
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (ei, &(pidx, _)) in selected.iter().enumerate() {
        let p = &all_pairs[pidx];
        adj[p.idx_a].push((p.idx_b, ei));
        adj[p.idx_b].push((p.idx_a, ei));
    }

    let mut parent = vec![usize::MAX; n];
    let mut visited = vec![false; n];
    let mut tree_edges: HashSet<usize> = HashSet::new();
    let mut q = VecDeque::new();

    for start in 0..n {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            for &(v, ei) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    parent[v] = u;
                    tree_edges.insert(ei);
                    q.push_back(v);
                }
            }
        }
    }

    // For each non-tree edge (u, v), find shortest cycle through (u, v) in the full graph without that edge
    let mut cycles = Vec::new();
    for (ei, &(pidx, _)) in selected.iter().enumerate() {
        if tree_edges.contains(&ei) {
            continue;
        }
        let p = &all_pairs[pidx];
        let u = p.idx_a;
        let v = p.idx_b;
        // BFS from u to v avoiding edge ei
        let mut prev = vec![usize::MAX; n];
        let mut seen = vec![false; n];
        let mut bq = VecDeque::new();
        seen[u] = true;
        bq.push_back(u);
        while let Some(cur) = bq.pop_front() {
            if cur == v {
                break;
            }
            for &(nxt, e2) in &adj[cur] {
                if e2 == ei || seen[nxt] {
                    continue;
                }
                seen[nxt] = true;
                prev[nxt] = cur;
                bq.push_back(nxt);
            }
        }
        if seen[v] {
            let mut path = Vec::new();
            let mut cur = v;
            while cur != usize::MAX {
                path.push(molecules[cur].name.clone());
                if cur == u {
                    break;
                }
                cur = prev[cur];
            }
            path.reverse();
            cycles.push(path);
        }
    }
    cycles
}

/// Count bridge edges (edges not lying on any cycle) via Tarjan's O(V + E) algorithm.
fn count_bridges(n: usize, selected: &[(usize, &str)], all_pairs: &[PairwiseResult]) -> usize {
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (ei, &(pidx, _)) in selected.iter().enumerate() {
        let p = &all_pairs[pidx];
        adj[p.idx_a].push((p.idx_b, ei));
        adj[p.idx_b].push((p.idx_a, ei));
    }
    let mut disc = vec![0usize; n];
    let mut low = vec![0usize; n];
    let mut timer = 0usize;
    let mut bridges = 0usize;

    fn dfs(
        u: usize,
        parent_edge: usize,
        adj: &[Vec<(usize, usize)>],
        disc: &mut [usize],
        low: &mut [usize],
        timer: &mut usize,
        bridges: &mut usize,
    ) {
        *timer += 1;
        disc[u] = *timer;
        low[u] = *timer;
        for &(v, ei) in &adj[u] {
            if ei == parent_edge {
                continue;
            }
            if disc[v] == 0 {
                dfs(v, ei, adj, disc, low, timer, bridges);
                low[u] = low[u].min(low[v]);
                if low[v] > disc[u] {
                    *bridges += 1;
                }
            } else {
                low[u] = low[u].min(disc[v]);
            }
        }
    }

    for i in 0..n {
        if disc[i] == 0 {
            dfs(i, usize::MAX, &adj, &mut disc, &mut low, &mut timer, &mut bridges);
        }
    }
    bridges
}

/// Deterministic Fruchterman-Reingold spring layout in `[0.08, 0.92]^2` for interactive HTML rendering.
fn compute_spring_layout(
    n: usize,
    selected: &[(usize, &str)],
    all_pairs: &[PairwiseResult],
) -> Vec<[f64; 2]> {
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![[0.5, 0.5]];
    }

    // Initialize evenly on a circle
    let mut pos: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let theta = 2.0 * std::f64::consts::PI * (i as f64) / (n as f64);
            [0.5 + 0.35 * theta.cos(), 0.5 + 0.35 * theta.sin()]
        })
        .collect();

    let k = (0.7 / (n as f64).sqrt()).max(0.08);
    let k2 = k * k;
    let iters = 180usize;

    for iter in 0..iters {
        let mut disp = vec![[0.0_f64; 2]; n];

        // Repulsive forces
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = pos[i][0] - pos[j][0];
                let dy = pos[i][1] - pos[j][1];
                let d2 = (dx * dx + dy * dy).max(1e-6);
                let d = d2.sqrt();
                let f = k2 / d;
                let fx = (dx / d) * f;
                let fy = (dy / d) * f;
                disp[i][0] += fx;
                disp[i][1] += fy;
                disp[j][0] -= fx;
                disp[j][1] -= fy;
            }
        }

        // Attractive forces along selected edges (weighted by similarity)
        for &(pidx, _) in selected {
            let p = &all_pairs[pidx];
            let u = p.idx_a;
            let v = p.idx_b;
            let dx = pos[u][0] - pos[v][0];
            let dy = pos[u][1] - pos[v][1];
            let d = (dx * dx + dy * dy).sqrt().max(1e-4);
            let w = 0.6 + 0.8 * p.score.similarity;
            let f = (d * d / k) * w;
            let fx = (dx / d) * f;
            let fy = (dy / d) * f;
            disp[u][0] -= fx;
            disp[u][1] -= fy;
            disp[v][0] += fx;
            disp[v][1] += fy;
        }

        // Mild gravity toward center
        for i in 0..n {
            disp[i][0] += (0.5 - pos[i][0]) * 0.05;
            disp[i][1] += (0.5 - pos[i][1]) * 0.05;
        }

        let temp = 0.12 * (1.0 - (iter as f64) / (iters as f64 + 1.0));
        for i in 0..n {
            let mag = (disp[i][0] * disp[i][0] + disp[i][1] * disp[i][1]).sqrt().max(1e-6);
            let step = mag.min(temp);
            pos[i][0] += (disp[i][0] / mag) * step;
            pos[i][1] += (disp[i][1] / mag) * step;
        }
    }

    // Normalize bounding box to [0.10, 0.90]
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for p in &pos {
        min_x = min_x.min(p[0]);
        max_x = max_x.max(p[0]);
        min_y = min_y.min(p[1]);
        max_y = max_y.max(p[1]);
    }
    let span_x = (max_x - min_x).max(1e-6);
    let span_y = (max_y - min_y).max(1e-6);
    for p in &mut pos {
        p[0] = 0.10 + 0.80 * (p[0] - min_x) / span_x;
        p[1] = 0.10 + 0.80 * (p[1] - min_y) / span_y;
    }
    pos
}

/// Project every ligand's heavy atoms onto the shared 2D principal plane of the aligned
/// congeneric series (via exact 3x3 symmetric Jacobi PCA), preserving aspect ratio and
/// identical spatial orientation across all ligands for side-by-side core/dummy inspection.
fn compute_shared_plane_previews(molecules: &[Molecule]) -> Vec<MolPreview> {
    // 1. Collect global centroid of all heavy atoms across the series
    let mut mean = [0.0_f64; 3];
    let mut count = 0usize;
    for mol in molecules {
        for a in &mol.atoms {
            if a.element.is_heavy() {
                mean[0] += a.coords[0];
                mean[1] += a.coords[1];
                mean[2] += a.coords[2];
                count += 1;
            }
        }
    }
    if count == 0 {
        return molecules
            .iter()
            .map(|_| MolPreview {
                atoms: Vec::new(),
                bonds: Vec::new(),
            })
            .collect();
    }
    for m in &mut mean {
        *m /= count as f64;
    }

    // 2. Build 3x3 covariance matrix
    let mut cov = [[0.0_f64; 3]; 3];
    for mol in molecules {
        for a in &mol.atoms {
            if a.element.is_heavy() {
                let d = [
                    a.coords[0] - mean[0],
                    a.coords[1] - mean[1],
                    a.coords[2] - mean[2],
                ];
                #[allow(clippy::needless_range_loop)]
        for r in 0..3 {
                    for c in 0..3 {
                        cov[r][c] += d[r] * d[c];
                    }
                }
            }
        }
    }

    // 3. Exact 3x3 Jacobi eigendecomposition to get top 2 principal axes (e1, e2)
    let (evals, evecs) = jacobi_3x3(cov);
    let mut order = [0usize, 1, 2];
    order.sort_by(|&a, &b| {
        evals[b]
            .partial_cmp(&evals[a])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let axis_x = [evecs[0][order[0]], evecs[1][order[0]], evecs[2][order[0]]];
    let axis_y = [evecs[0][order[1]], evecs[1][order[1]], evecs[2][order[1]]];

    // 4. Project all heavy atoms onto (axis_x, axis_y) and find shared global isotropic scale
    let mut raw_proj: Vec<Vec<(usize, String, [f64; 2])>> = Vec::with_capacity(molecules.len());
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;

    for mol in molecules {
        let mut pts = Vec::new();
        for a in &mol.atoms {
            if a.element.is_heavy() {
                let d = [
                    a.coords[0] - mean[0],
                    a.coords[1] - mean[1],
                    a.coords[2] - mean[2],
                ];
                let px = d[0] * axis_x[0] + d[1] * axis_x[1] + d[2] * axis_x[2];
                let py = d[0] * axis_y[0] + d[1] * axis_y[1] + d[2] * axis_y[2];
                min_x = min_x.min(px);
                max_x = max_x.max(px);
                min_y = min_y.min(py);
                max_y = max_y.max(py);
                pts.push((a.idx, a.element.symbol().to_string(), [px, py]));
            }
        }
        raw_proj.push(pts);
    }

    let cx = 0.5 * (min_x + max_x);
    let cy = 0.5 * (min_y + max_y);
    let span = (max_x - min_x).max(max_y - min_y).max(1e-6);

    let mut out = Vec::with_capacity(molecules.len());
    for (mol, pts) in molecules.iter().zip(raw_proj) {
        let atoms: Vec<MolPreviewAtom> = pts
            .into_iter()
            .map(|(idx, elem, [px, py])| {
                let nx = 0.5 + 0.82 * (px - cx) / span;
                let ny = 0.5 - 0.82 * (py - cy) / span; // flip y for SVG top-down
                MolPreviewAtom {
                    idx,
                    elem,
                    xy: [
                        (nx * 10000.0).round() / 10000.0,
                        (ny * 10000.0).round() / 10000.0,
                    ],
                }
            })
            .collect();

        let bonds: Vec<MolPreviewBond> = mol
            .bonds
            .iter()
            .filter(|b| mol.atoms[b.u].element.is_heavy() && mol.atoms[b.v].element.is_heavy())
            .map(|b| {
                let order = if b.is_aromatic || b.order == BondOrder::Aromatic {
                    4
                } else {
                    match b.order {
                        BondOrder::Single => 1,
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                        BondOrder::Aromatic => 4,
                        BondOrder::Other => 1,
                    }
                };
                MolPreviewBond {
                    u: b.u,
                    v: b.v,
                    order,
                }
            })
            .collect();

        out.push(MolPreview { atoms, bonds });
    }
    out
}

fn jacobi_3x3(mut a: [[f64; 3]; 3]) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..40 {
        // Pick largest off-diagonal element
        let pairs = [(0, 1), (0, 2), (1, 2)];
        let mut p = 0;
        let mut q = 1;
        let mut max_val = 0.0_f64;
        for &(i, j) in &pairs {
            if a[i][j].abs() > max_val {
                max_val = a[i][j].abs();
                p = i;
                q = j;
            }
        }
        if max_val < 1e-12 {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        #[allow(clippy::needless_range_loop)]
        for r in 0..3 {
            if r != p && r != q {
                let arp = a[r][p];
                let arq = a[r][q];
                a[r][p] = c * arp - s * arq;
                a[p][r] = a[r][p];
                a[r][q] = s * arp + c * arq;
                a[q][r] = a[r][q];
            }
        }
        for row in &mut v {
            let vrp = row[p];
            let vrq = row[q];
            row[p] = c * vrp - s * vrq;
            row[q] = s * vrp + c * vrq;
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
}
