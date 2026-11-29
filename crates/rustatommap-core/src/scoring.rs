//! LOMAP / Kartograf-inspired perturbation difficulty scoring and edge variance prediction
//! for RBFE perturbation network construction.

use serde::{Deserialize, Serialize};

use crate::mcs::AtomMapping;
use crate::mol::Molecule;

/// Configurable weights for the LOMAP/Kartograf-style perturbation similarity scorer.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScoringConfig {
    /// Exponential decay coefficient `beta` for heavy dummy atoms:
    /// `S_mcsr = exp(-beta_mcsr * (n_heavy_A + n_heavy_B - 2 * n_heavy_MCS))`.
    /// Default: `0.10` (standard LOMAP rule).
    pub beta_mcsr: f64,
    /// Penalty multiplier per unit of net formal charge difference `|Q_A - Q_B|`.
    /// Default: `0.10` (strongly discourages charge-changing edges in PME RBFE).
    pub charge_change_factor: f64,
    /// Exponential decay per mapped heavy-atom element transmutation (e.g. C -> N).
    pub beta_element_change: f64,
    /// Exponential decay per mapped heavy-atom hybridization change (e.g. sp2 -> sp3).
    pub beta_hybridization_change: f64,
    /// Exponential decay per unmapped (appearing/disappearing) complete ring.
    pub beta_unmapped_ring: f64,
    /// Penalty multiplier per broken ring (if `complete_rings_only` was disabled).
    pub ring_break_factor: f64,
    /// Weight of 3D Gaussian spatial overlap in the composite similarity score `[0, 1]`.
    pub weight_3d_overlap: f64,
    /// Base RBFE standard error `sigma_0` (kcal/mol) for an ideal perturbation (`S = 1.0`).
    pub base_sigma_kcal: f64,
    /// Exponential variance growth factor `alpha` in `sigma_ij = sigma_0 * exp(alpha * (1 - S_ij))`.
    pub sigma_growth_alpha: f64,
}

impl Default for ScoringConfig {
    fn default() -> Self {
        Self {
            beta_mcsr: 0.10,
            charge_change_factor: 0.10,
            beta_element_change: 0.06,
            beta_hybridization_change: 0.12,
            beta_unmapped_ring: 0.12,
            ring_break_factor: 0.15,
            weight_3d_overlap: 0.35,
            base_sigma_kcal: 0.15,
            sigma_growth_alpha: 2.8,
        }
    }
}

/// Complete pairwise perturbation score & diagnostics for an edge `ligand_a -> ligand_b`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EdgeScore {
    /// Composite similarity score `S_ij` in `(0.0, 1.0]` (higher = easier, lower variance).
    pub similarity: f64,
    /// LOMAP MCSR heavy-atom core similarity `exp(-beta * n_heavy_dummies)`.
    pub mcsr_score: f64,
    /// 3D Gaussian overlap score in `(0.0, 1.0]`.
    pub spatial_3d_score: f64,
    /// Chemical compatibility score (elements, hybridization, rings, charge, chirality).
    pub chemistry_score: f64,
    /// Net formal charge change `|Q_B - Q_A|`.
    pub delta_net_charge: i32,
    /// Total unmapped heavy atoms (`n_heavy_dummy_a + n_heavy_dummy_b`).
    pub total_heavy_dummies: usize,
    /// Number of unmapped rings across both ligands.
    pub unmapped_rings: usize,
    /// Predicted RBFE edge standard error `sigma_ij` in kcal/mol (used for A/D-optimal design).
    pub predicted_sigma_kcal: f64,
    /// Recommended RustFEP λ-window count (`rustfep run --fixed-k` / pilot guidance).
    pub recommended_windows: usize,
}

/// Score a computed `AtomMapping` between `mol_a` and `mol_b`.
pub fn score_mapping(
    mol_a: &Molecule,
    mol_b: &Molecule,
    mapping: &AtomMapping,
    cfg: &ScoringConfig,
) -> EdgeScore {
    let total_heavy_dummies = mapping.n_heavy_dummy_a + mapping.n_heavy_dummy_b;
    let delta_net_charge = (mol_b.net_formal_charge() - mol_a.net_formal_charge()).abs();

    // Count unmapped rings in A and B
    let unmapped_rings =
        count_unmapped_rings(mol_a, &mapping.heavy_pairs, true)
            + count_unmapped_rings(mol_b, &mapping.heavy_pairs, false);

    if mapping.n_heavy_mapped == 0 {
        let similarity = 1e-4;
        let predicted_sigma_kcal =
            cfg.base_sigma_kcal * (cfg.sigma_growth_alpha * (1.0 - similarity)).exp() * 2.5;
        return EdgeScore {
            similarity,
            mcsr_score: 0.0,
            spatial_3d_score: 0.0,
            chemistry_score: 0.0,
            delta_net_charge,
            total_heavy_dummies,
            unmapped_rings,
            predicted_sigma_kcal,
            recommended_windows: 20,
        };
    }

    // 1. LOMAP MCSR heavy dummy atom rule
    let mcsr_score = (-cfg.beta_mcsr * total_heavy_dummies as f64).exp();

    // 2. 3D overlap score (Kartograf-inspired)
    let spatial_3d_score = mapping.overlap_3d.clamp(1e-4, 1.0);

    // 3. Chemistry & topological integrity rule
    let mut chemistry_score = (-cfg.beta_element_change * mapping.n_element_changes as f64
        - cfg.beta_hybridization_change * mapping.n_hybridization_changes as f64
        - cfg.beta_unmapped_ring * unmapped_rings as f64)
        .exp();

    if delta_net_charge > 0 {
        chemistry_score *= cfg.charge_change_factor.powi(delta_net_charge);
    }
    if mapping.n_ring_breaks > 0 {
        chemistry_score *= cfg.ring_break_factor.powi(mapping.n_ring_breaks as i32);
    }
    if mapping.n_chiral_inversions > 0 {
        chemistry_score *= 0.05;
    }

    // Geometric-blended composite similarity in (0, 1]
    // MCSR * chemistry * (spatial_3d ^ weight_3d_overlap)
    let spatial_factor = spatial_3d_score.powf(cfg.weight_3d_overlap);
    let similarity = (mcsr_score * chemistry_score * spatial_factor).clamp(1e-4, 1.0);

    // Predicted edge uncertainty sigma_ij (kcal/mol)
    let mut predicted_sigma_kcal =
        cfg.base_sigma_kcal * (cfg.sigma_growth_alpha * (1.0 - similarity)).exp();
    if delta_net_charge > 0 {
        predicted_sigma_kcal *= 1.8_f64.powi(delta_net_charge);
    }

    // Heuristic recommended RustFEP λ-window count based on perturbation difficulty
    let recommended_windows = if similarity >= 0.75 {
        6
    } else if similarity >= 0.55 {
        8
    } else if similarity >= 0.35 {
        12
    } else if similarity >= 0.20 {
        16
    } else {
        20
    };

    EdgeScore {
        similarity,
        mcsr_score,
        spatial_3d_score,
        chemistry_score,
        delta_net_charge,
        total_heavy_dummies,
        unmapped_rings,
        predicted_sigma_kcal,
        recommended_windows,
    }
}

fn count_unmapped_rings(
    mol: &Molecule,
    heavy_pairs: &[(usize, usize)],
    is_side_a: bool,
) -> usize {
    let mut mapped = vec![false; mol.atoms.len()];
    for &(a, b) in heavy_pairs {
        let idx = if is_side_a { a } else { b };
        mapped[idx] = true;
    }
    mol.rings
        .iter()
        .filter(|r| !r.atoms.iter().all(|&a| mapped[a]))
        .count()
}
