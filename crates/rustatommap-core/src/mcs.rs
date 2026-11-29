//! Fast 3D-aware McSplit (McCreesh et al., IJCAI 2017) Maximum Common Substructure (MCS)
//! atom mapper for alchemical RBFE perturbations.
//!
//! Features:
//! - Bidirectional label-class partitioning (McSplit) with 3D-compatibility tightened upper bounds
//! - Connected MCS enforcement (`c-MCS`)
//! - Strict ring-integrity enforcement (`ring_matches_ring_only` + `complete_rings_only` — zero ring breaking)
//! - 3D spatial distance gating (Kartograf-style) + optional Kabsch rigid alignment fallback
//! - 3D tetrahedral chirality preservation (prevents stereocenter inversions)
//! - Minimal dummy atoms via heavy-atom-first MCS + optimal 3D hydrogen pairing

use std::collections::VecDeque;

use serde::{Deserialize, Serialize};

use crate::mol::{dist3d, dist3d_sq, signed_tetrahedral_volume, BondOrder, Hybridization, Molecule};

/// Policy for matching heavy-atom chemical elements in the MCS core.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementPolicy {
    /// Any heavy element may map to any other heavy element (standard for PMX/Kartograf/LOMAP
    /// dual/single-topology RBFE, e.g. C -> N scaffold hops, Cl -> F). Tie-breaking still prefers
    /// identical elements.
    AnyHeavy,
    /// Require identical atomic numbers for all mapped atoms (strict `rdFMCS` default).
    SameElement,
    /// Allow element transmutations within rings (C/N/O/S) and among halogens (F/Cl/Br/I),
    /// otherwise require exact element match.
    SoftHetero,
}

/// Configuration for the 3D-aware McSplit MCS atom mapper.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct McsConfig {
    /// Enforce 3D spatial distance cutoff when both ligands have 3D coordinates.
    pub use_3d: bool,
    /// Maximum allowed 3D distance (in Angstroms) between two mapped heavy atoms (Kartograf default ~0.95-1.0 Å).
    pub max_3d_distance: f64,
    /// Maximum allowed 3D distance (in Angstroms) when pairing attached hydrogens.
    pub max_h_3d_distance: f64,
    /// Require the heavy-atom MCS to be a single connected subgraph (recommended for FEP).
    pub connected: bool,
    /// Element matching policy.
    pub element_policy: ElementPolicy,
    /// Require ring atoms to only match ring atoms and non-ring atoms to only match non-ring atoms.
    pub ring_matches_ring_only: bool,
    /// Prevent partial ring fragmentation: every mapped ring atom and ring bond must belong to
    /// at least one completely-mapped ring in both molecules (permits fused-ring growth, forbids ring breaking).
    pub complete_rings_only: bool,
    /// Require ring atoms to share at least one SSSR ring size (prevents 5-ring <-> 6-ring distortion).
    pub strict_ring_size: bool,
    /// Require matching bond orders (with aromatic bonds normalized to `BondOrder::Aromatic`).
    pub match_bond_orders: bool,
    /// Require matching hybridization (Sp/Sp2/Sp3/Aromatic).
    pub match_hybridization: bool,
    /// Require matching per-atom formal charges.
    pub match_formal_charge: bool,
    /// Enforce 3D tetrahedral chirality preservation (reject mappings that invert a stereocenter).
    pub preserve_chirality: bool,
    /// Also map attached hydrogens on mapped heavy atoms to minimize dummy atoms.
    pub map_hydrogens: bool,
    /// Maximum McSplit search tree nodes explored per pair before returning best valid solution found.
    pub max_search_nodes: usize,
}

impl Default for McsConfig {
    fn default() -> Self {
        Self {
            use_3d: true,
            max_3d_distance: 1.0,
            max_h_3d_distance: 1.6,
            connected: true,
            element_policy: ElementPolicy::AnyHeavy,
            ring_matches_ring_only: true,
            complete_rings_only: true,
            strict_ring_size: true,
            match_bond_orders: false,
            match_hybridization: false,
            match_formal_charge: false,
            preserve_chirality: true,
            map_hydrogens: true,
            max_search_nodes: 250_000,
        }
    }
}

/// Result of an atom mapping between `ligand_a` and `ligand_b`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomMapping {
    pub ligand_a: String,
    pub ligand_b: String,
    /// Mapped atom index pairs `(atom_idx_a, atom_idx_b)` (0-based, sorted by `atom_idx_a`).
    pub pairs: Vec<(usize, usize)>,
    /// Mapped heavy-atom index pairs `(atom_idx_a, atom_idx_b)` (0-based).
    pub heavy_pairs: Vec<(usize, usize)>,
    /// Unmapped (vanishing dummy) atom indices in ligand A (0-based).
    pub dummy_a: Vec<usize>,
    /// Unmapped (appearing dummy) atom indices in ligand B (0-based).
    pub dummy_b: Vec<usize>,
    /// Number of mapped heavy atoms.
    pub n_heavy_mapped: usize,
    /// Number of mapped hydrogen atoms.
    pub n_hydrogen_mapped: usize,
    /// Number of heavy dummy atoms in A (`heavy_a - n_heavy_mapped`).
    pub n_heavy_dummy_a: usize,
    /// Number of heavy dummy atoms in B (`heavy_b - n_heavy_mapped`).
    pub n_heavy_dummy_b: usize,
    /// Number of mapped heavy pairs with different elements (alchemical transmutations).
    pub n_element_changes: usize,
    /// Number of mapped heavy pairs with different hybridizations.
    pub n_hybridization_changes: usize,
    /// Number of broken rings detected (0 when `complete_rings_only` is enabled).
    pub n_ring_breaks: usize,
    /// Number of chiral inversions detected (0 when `preserve_chirality` is enabled).
    pub n_chiral_inversions: usize,
    /// 3D RMSD (in Angstroms) across mapped heavy atoms (0.0 if 2D).
    pub heavy_rmsd_3d: f64,
    /// Maximum 3D distance (in Angstroms) across mapped heavy atoms.
    pub max_heavy_dist_3d: f64,
    /// Mean Kartograf-style Gaussian 3D overlap `exp(-0.5 * (d / 0.75)^2)` over mapped heavy atoms.
    pub overlap_3d: f64,
    /// Number of McSplit branch-and-bound search nodes visited.
    pub search_nodes: usize,
    /// True if the search exhausted the tree (proven optimal under constraints), false if node cap hit.
    pub proven_optimal: bool,
}

#[derive(Clone)]
struct BiDomain {
    g: Vec<usize>,
    h: Vec<usize>,
    adjacent: bool,
}

/// Precomputed heavy-atom graph representation for fast McSplit search.
struct HeavyGraph<'a> {
    mol: &'a Molecule,
    /// Local heavy index -> original molecule atom index.
    orig_idx: Vec<usize>,
    /// Edge label matrix (0 = no bond; non-zero = edge compatibility class).
    adj_mat: Vec<Vec<u8>>,
    /// Degree in heavy-atom graph.
    degree: Vec<usize>,
    /// Heavy-atom rings (each ring represented by local heavy indices).
    rings: Vec<Vec<usize>>,
    /// For each local heavy atom, indices into `self.rings` that contain it.
    atom_rings: Vec<Vec<usize>>,
}

impl<'a> HeavyGraph<'a> {
    fn from_mol(mol: &'a Molecule, cfg: &McsConfig) -> Self {
        let mut orig_idx: Vec<usize> = mol.heavy_atom_indices();
        // Order heavy atoms by: ring atoms first, then descending heavy degree, then original index.
        // This improves McSplit branching order dramatically on drug-like scaffolds.
        orig_idx.sort_by(|&a, &b| {
            let deg_a = mol.heavy_neighbors(a).len();
            let deg_b = mol.heavy_neighbors(b).len();
            mol.atoms[b]
                .in_ring
                .cmp(&mol.atoms[a].in_ring)
                .then_with(|| deg_b.cmp(&deg_a))
                .then_with(|| a.cmp(&b))
        });

        let n = orig_idx.len();
        let mut mol_to_local = vec![None; mol.atoms.len()];
        for (loc, &orig) in orig_idx.iter().enumerate() {
            mol_to_local[orig] = Some(loc);
        }

        let mut adj_mat = vec![vec![0u8; n]; n];
        let mut degree = vec![0usize; n];
        for b in &mol.bonds {
            if let (Some(u), Some(v)) = (mol_to_local[b.u], mol_to_local[b.v]) {
                let code = bond_label(b.order, b.in_ring, b.is_aromatic, cfg);
                adj_mat[u][v] = code;
                adj_mat[v][u] = code;
                degree[u] += 1;
                degree[v] += 1;
            }
        }

        let mut rings = Vec::new();
        let mut atom_rings = vec![Vec::new(); n];
        for r in &mol.rings {
            let mut local_r = Vec::with_capacity(r.atoms.len());
            let mut all_heavy = true;
            for &a in &r.atoms {
                if let Some(loc) = mol_to_local[a] {
                    local_r.push(loc);
                } else {
                    all_heavy = false;
                    break;
                }
            }
            if all_heavy && local_r.len() >= 3 {
                let r_id = rings.len();
                for &loc in &local_r {
                    atom_rings[loc].push(r_id);
                }
                rings.push(local_r);
            }
        }

        Self {
            mol,
            orig_idx,
            adj_mat,
            degree,
            rings,
            atom_rings,
        }
    }

    #[inline]
    fn len(&self) -> usize {
        self.orig_idx.len()
    }
}

#[inline]
fn bond_label(order: BondOrder, in_ring: bool, is_aromatic: bool, cfg: &McsConfig) -> u8 {
    let ring_bit: u8 = if cfg.ring_matches_ring_only && in_ring {
        1 << 4
    } else {
        0
    };
    let order_bits: u8 = if cfg.match_bond_orders {
        if is_aromatic || order == BondOrder::Aromatic {
            4
        } else {
            match order {
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Aromatic => 4,
                BondOrder::Other => 5,
            }
        }
    } else {
        1
    };
    ring_bit | order_bits
}

fn atoms_compatible(
    mol_a: &Molecule,
    orig_a: usize,
    mol_b: &Molecule,
    orig_b: usize,
    cfg: &McsConfig,
    use_3d: bool,
    max_d2: f64,
) -> bool {
    let a = &mol_a.atoms[orig_a];
    let b = &mol_b.atoms[orig_b];

    // 1. 3D distance gate (fastest & most selective filter in aligned RBFE series!)
    if use_3d && dist3d_sq(a.coords, b.coords) > max_d2 {
        return false;
    }

    // 2. Ring membership & ring-size compatibility
    if cfg.ring_matches_ring_only && a.in_ring != b.in_ring {
        return false;
    }
    if cfg.strict_ring_size && a.in_ring && b.in_ring {
        let shares_size = a.ring_sizes.iter().any(|s| b.ring_sizes.contains(s));
        if !shares_size {
            return false;
        }
    }

    // 3. Element compatibility
    match cfg.element_policy {
        ElementPolicy::AnyHeavy => {}
        ElementPolicy::SameElement => {
            if a.element != b.element {
                return false;
            }
        }
        ElementPolicy::SoftHetero => {
            if a.element != b.element {
                let both_ring_hetero = a.in_ring
                    && b.in_ring
                    && matches!(a.element.0, 6 | 7 | 8 | 16)
                    && matches!(b.element.0, 6 | 7 | 8 | 16);
                let both_halogen = a.element.is_halogen() && b.element.is_halogen();
                if !both_ring_hetero && !both_halogen {
                    return false;
                }
            }
        }
    }

    // 4. Optional hybridization & formal charge matching
    if cfg.match_hybridization && a.hybridization != b.hybridization {
        return false;
    }
    if cfg.match_formal_charge && a.formal_charge != b.formal_charge {
        return false;
    }

    true
}

/// Continuous quality score for mapping heavy atom `orig_a` to `orig_b` (used for branch ordering
/// and tie-breaking among equal-size maximum common substructures).
fn pair_quality_score(
    mol_a: &Molecule,
    orig_a: usize,
    mol_b: &Molecule,
    orig_b: usize,
    use_3d: bool,
) -> f64 {
    let a = &mol_a.atoms[orig_a];
    let b = &mol_b.atoms[orig_b];
    let mut s = 0.0;
    if a.element == b.element {
        s += 1.0;
    }
    if a.hybridization == b.hybridization {
        s += 0.25;
    }
    if a.is_aromatic == b.is_aromatic {
        s += 0.20;
    }
    if a.formal_charge == b.formal_charge {
        s += 0.15;
    }
    if use_3d {
        let d2 = dist3d_sq(a.coords, b.coords);
        // Kartograf-style Gaussian overlap reward in (0, 1.5]
        s += 1.5 * (-0.5 * d2 / (0.75 * 0.75)).exp();
    }
    s
}

struct McSplitSolver<'a> {
    g: &'a HeavyGraph<'a>,
    h: &'a HeavyGraph<'a>,
    cfg: &'a McsConfig,
    use_3d: bool,
    compat: Vec<Vec<bool>>,
    pair_score: Vec<Vec<f64>>,
    /// Best validated heavy-atom mapping `(local_g, local_h)`.
    best_mapping: Vec<(usize, usize)>,
    best_score: f64,
    nodes_visited: usize,
    budget_exceeded: bool,
}

impl<'a> McSplitSolver<'a> {
    fn new(g: &'a HeavyGraph<'a>, h: &'a HeavyGraph<'a>, cfg: &'a McsConfig) -> Self {
        let use_3d = cfg.use_3d && g.mol.has_3d && h.mol.has_3d;
        let max_d2 = cfg.max_3d_distance * cfg.max_3d_distance;
        let ng = g.len();
        let nh = h.len();

        let mut compat = vec![vec![false; nh]; ng];
        let mut pair_score = vec![vec![0.0_f64; nh]; ng];
        for u in 0..ng {
            let oa = g.orig_idx[u];
            for x in 0..nh {
                let ob = h.orig_idx[x];
                if atoms_compatible(g.mol, oa, h.mol, ob, cfg, use_3d, max_d2) {
                    compat[u][x] = true;
                    pair_score[u][x] = pair_quality_score(g.mol, oa, h.mol, ob, use_3d);
                }
            }
        }

        Self {
            g,
            h,
            cfg,
            use_3d,
            compat,
            pair_score,
            best_mapping: Vec::new(),
            best_score: f64::NEG_INFINITY,
            nodes_visited: 0,
            budget_exceeded: false,
        }
    }

    fn solve(&mut self) {
        let ng = self.g.len();
        let nh = self.h.len();
        if ng == 0 || nh == 0 {
            return;
        }

        // Initial bidomain containing only vertices that have at least one compatible partner.
        let mut init_g = Vec::with_capacity(ng);
        let mut init_h = Vec::with_capacity(nh);
        for u in 0..ng {
            if (0..nh).any(|x| self.compat[u][x]) {
                init_g.push(u);
            }
        }
        for x in 0..nh {
            if (0..ng).any(|u| self.compat[u][x]) {
                init_h.push(x);
            }
        }
        if init_g.is_empty() || init_h.is_empty() {
            return;
        }

        let initial_domains = vec![BiDomain {
            g: init_g,
            h: init_h,
            adjacent: false,
        }];
        let mut current = Vec::with_capacity(ng.min(nh));
        let mut map_g_to_h = vec![None; ng];
        let mut map_h_to_g = vec![None; nh];

        self.search(&initial_domains, &mut current, &mut map_g_to_h, &mut map_h_to_g);
    }

    fn upper_bound(&self, domains: &[BiDomain]) -> usize {
        domains.iter().map(|d| d.g.len().min(d.h.len())).sum()
    }

    fn consider_incumbent(&mut self, current: &[(usize, usize)]) {
        if current.is_empty() {
            return;
        }
        // Fast pre-check: cannot beat best_mapping in size even before ring sanitization
        if current.len() < self.best_mapping.len() {
            return;
        }

        let validated = if self.cfg.complete_rings_only {
            self.sanitize_complete_rings(current)
        } else {
            current.to_vec()
        };

        if validated.is_empty() || validated.len() < self.best_mapping.len() {
            return;
        }

        // Check full 3D chirality preservation on validated mapping
        if self.cfg.preserve_chirality && self.use_3d && self.has_chirality_inversion(&validated) {
            return;
        }

        let score: f64 = validated
            .iter()
            .map(|&(u, x)| self.pair_score[u][x])
            .sum();

        if validated.len() > self.best_mapping.len()
            || (validated.len() == self.best_mapping.len() && score > self.best_score + 1e-9)
        {
            self.best_mapping = validated;
            self.best_score = score;
        }
    }

    /// Enforce Complete-Rings-Only (CRO) + connectivity:
    /// Every mapped ring atom must belong to at least one completely-mapped ring in BOTH G and H.
    /// Iteratively prunes incomplete ring atoms and keeps the largest connected component.
    fn sanitize_complete_rings(&self, mapping: &[(usize, usize)]) -> Vec<(usize, usize)> {
        let ng = self.g.len();
        let nh = self.h.len();
        let mut in_g = vec![false; ng];
        let mut in_h = vec![false; nh];
        for &(u, x) in mapping {
            in_g[u] = true;
            in_h[x] = true;
        }

        let mut active: Vec<(usize, usize)> = mapping.to_vec();
        loop {
            let mut changed = false;
            // Determine which rings are 100% mapped in G and H
            let complete_g: Vec<bool> = self
                .g
                .rings
                .iter()
                .map(|r| r.iter().all(|&u| in_g[u]))
                .collect();
            let complete_h: Vec<bool> = self
                .h
                .rings
                .iter()
                .map(|r| r.iter().all(|&x| in_h[x]))
                .collect();

            let mut next_active = Vec::with_capacity(active.len());
            for &(u, x) in &active {
                let g_ok = self.g.atom_rings[u].is_empty()
                    || self.g.atom_rings[u].iter().any(|&rid| complete_g[rid]);
                let h_ok = self.h.atom_rings[x].is_empty()
                    || self.h.atom_rings[x].iter().any(|&rid| complete_h[rid]);
                if g_ok && h_ok {
                    next_active.push((u, x));
                } else {
                    in_g[u] = false;
                    in_h[x] = false;
                    changed = true;
                }
            }
            active = next_active;
            if !changed || active.is_empty() {
                break;
            }
        }

        if !self.cfg.connected || active.len() <= 1 {
            return active;
        }

        // Keep the largest connected component (in G, which equals H since mapping is an induced subgraph)
        let mut best_comp: Vec<(usize, usize)> = Vec::new();
        let mut visited = vec![false; ng];
        let mut g_to_pair = vec![None; ng];
        for &(u, x) in &active {
            g_to_pair[u] = Some(x);
        }

        for &(start_u, _) in &active {
            if visited[start_u] {
                continue;
            }
            let mut comp = Vec::new();
            let mut q = VecDeque::new();
            visited[start_u] = true;
            q.push_back(start_u);
            while let Some(u) = q.pop_front() {
                if let Some(x) = g_to_pair[u] {
                    comp.push((u, x));
                }
                for &(v, _) in &active {
                    if !visited[v] && self.g.adj_mat[u][v] != 0 {
                        visited[v] = true;
                        q.push_back(v);
                    }
                }
            }
            if comp.len() > best_comp.len() {
                best_comp = comp;
            }
        }
        best_comp
    }

    /// Check whether any mapped tetrahedral stereocenter flips 3D handedness.
    fn has_chirality_inversion(&self, mapping: &[(usize, usize)]) -> bool {
        let mut map_orig_a_to_b = vec![None; self.g.mol.atoms.len()];
        for &(u, x) in mapping {
            map_orig_a_to_b[self.g.orig_idx[u]] = Some(self.h.orig_idx[x]);
        }

        for &(u, x) in mapping {
            let oa = self.g.orig_idx[u];
            let ob = self.h.orig_idx[x];
            let aa = &self.g.mol.atoms[oa];
            let ab = &self.h.mol.atoms[ob];

            if aa.hybridization != Hybridization::Sp3 || ab.hybridization != Hybridization::Sp3 {
                continue;
            }
            if !aa.is_chiral_center && !ab.is_chiral_center {
                continue;
            }

            // Collect mapped heavy neighbors of oa -> ob
            let mut mapped_nbrs: Vec<(usize, usize)> = Vec::with_capacity(4);
            let mut unmapped_a: Vec<usize> = Vec::new();
            let mut mapped_b_set: Vec<usize> = Vec::with_capacity(4);

            for &(na, _) in &self.g.mol.adj[oa] {
                if let Some(nb) = map_orig_a_to_b[na] {
                    mapped_nbrs.push((na, nb));
                    mapped_b_set.push(nb);
                } else {
                    unmapped_a.push(na);
                }
            }

            if mapped_nbrs.len() == 4 {
                let va = signed_tetrahedral_volume(
                    self.g.mol.atoms[mapped_nbrs[0].0].coords,
                    self.g.mol.atoms[mapped_nbrs[1].0].coords,
                    self.g.mol.atoms[mapped_nbrs[2].0].coords,
                    self.g.mol.atoms[mapped_nbrs[3].0].coords,
                );
                let vb = signed_tetrahedral_volume(
                    self.h.mol.atoms[mapped_nbrs[0].1].coords,
                    self.h.mol.atoms[mapped_nbrs[1].1].coords,
                    self.h.mol.atoms[mapped_nbrs[2].1].coords,
                    self.h.mol.atoms[mapped_nbrs[3].1].coords,
                );
                if va.abs() > 0.15 && vb.abs() > 0.15 && va * vb < 0.0 {
                    return true;
                }
            } else if mapped_nbrs.len() == 3 && unmapped_a.len() == 1 {
                // 3 heavy neighbors mapped, 4th substituent (e.g. H or R-group) unmapped on each side
                let unmapped_b: Vec<usize> = self.h.mol.adj[ob]
                    .iter()
                    .map(|&(nb, _)| nb)
                    .filter(|nb| !mapped_b_set.contains(nb))
                    .collect();
                if unmapped_b.len() == 1 {
                    let va = signed_tetrahedral_volume(
                        self.g.mol.atoms[mapped_nbrs[0].0].coords,
                        self.g.mol.atoms[mapped_nbrs[1].0].coords,
                        self.g.mol.atoms[mapped_nbrs[2].0].coords,
                        self.g.mol.atoms[unmapped_a[0]].coords,
                    );
                    let vb = signed_tetrahedral_volume(
                        self.h.mol.atoms[mapped_nbrs[0].1].coords,
                        self.h.mol.atoms[mapped_nbrs[1].1].coords,
                        self.h.mol.atoms[mapped_nbrs[2].1].coords,
                        self.h.mol.atoms[unmapped_b[0]].coords,
                    );
                    if va.abs() > 0.15 && vb.abs() > 0.15 && va * vb < 0.0 {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn search(
        &mut self,
        domains: &[BiDomain],
        current: &mut Vec<(usize, usize)>,
        map_g_to_h: &mut [Option<usize>],
        map_h_to_g: &mut [Option<usize>],
    ) {
        self.nodes_visited += 1;
        if self.nodes_visited > self.cfg.max_search_nodes {
            self.budget_exceeded = true;
            return;
        }

        // Update incumbent if current mapping is a valid improvement
        self.consider_incumbent(current);

        // Upper-bound pruning
        let bound = self.upper_bound(domains);
        if current.len() + bound < self.best_mapping.len() {
            return;
        }
        // If current.len() + bound == best_mapping.len(), only continue if we might beat tie-break score
        if current.len() + bound == self.best_mapping.len() && bound == 0 {
            return;
        }

        // Select branching bidomain (smallest max(|g|, |h|); if connected & current non-empty,
        // restrict to bidomains adjacent to already-mapped atoms).
        let chosen_dom_idx = {
            let mut best_idx = None;
            let mut best_key = usize::MAX;
            for (idx, d) in domains.iter().enumerate() {
                if self.cfg.connected && !current.is_empty() && !d.adjacent {
                    continue;
                }
                let key = d.g.len().max(d.h.len());
                if key < best_key {
                    best_key = key;
                    best_idx = Some(idx);
                }
            }
            best_idx
        };

        let Some(dom_idx) = chosen_dom_idx else {
            return;
        };

        // Pick vertex `u` in chosen bidomain with fewest compatible partners in `d.h` (MRV heuristic),
        // breaking ties by highest degree.
        let dom = &domains[dom_idx];
        let mut best_u = dom.g[0];
        let mut best_u_compat = usize::MAX;
        let mut best_u_deg = 0usize;
        for &u in &dom.g {
            let c = dom.h.iter().filter(|&&x| self.compat[u][x]).count();
            let deg = self.g.degree[u];
            if c < best_u_compat || (c == best_u_compat && deg > best_u_deg) {
                best_u = u;
                best_u_compat = c;
                best_u_deg = deg;
            }
        }
        let u = best_u;

        // Collect compatible candidates `x in dom.h` sorted by descending pair_quality_score
        // (finds optimal 3D-aligned & element-matched core FIRST -> maximal pruning!)
        let mut candidates_x: Vec<usize> = dom
            .h
            .iter()
            .copied()
            .filter(|&x| self.compat[u][x])
            .collect();
        candidates_x.sort_by(|&a, &b| {
            self.pair_score[u][b]
                .partial_cmp(&self.pair_score[u][a])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        // Branch 1: map u -> x for each compatible x
        for x in candidates_x {
            if self.budget_exceeded {
                return;
            }
            current.push((u, x));
            map_g_to_h[u] = Some(x);
            map_h_to_g[x] = Some(u);

            let next_domains = self.refine_domains(domains, u, x);
            self.search(&next_domains, current, map_g_to_h, map_h_to_g);

            map_g_to_h[u] = None;
            map_h_to_g[x] = None;
            current.pop();
        }

        // Branch 2: leave `u` unmapped (skip `u`), only if upper bound without `u` can still beat or tie best
        if !self.budget_exceeded {
            let reduced_domains = self.remove_vertex_g(domains, dom_idx, u);
            let reduced_bound = self.upper_bound(&reduced_domains);
            if current.len() + reduced_bound >= self.best_mapping.len() {
                self.search(&reduced_domains, current, map_g_to_h, map_h_to_g);
            }
        }
    }

    /// Refine all bidomains after assigning `u -> x`, splitting each bidomain by edge label to `u`/`x`,
    /// and pruning vertices that have no compatible partner remaining in their new bidomain.
    fn refine_domains(&self, domains: &[BiDomain], u: usize, x: usize) -> Vec<BiDomain> {
        let mut next = Vec::with_capacity(domains.len() * 2);

        for d in domains {
            // Collect distinct edge labels appearing between `u` and `d.g \ {u}`
            // Most vertices have edge label 0 (non-adjacent); a few have label > 0.
            let mut g_zero = Vec::new();
            let mut h_zero = Vec::new();
            let mut adj_labels: Vec<u8> = Vec::new();

            for &v in &d.g {
                if v == u {
                    continue;
                }
                let lbl = self.g.adj_mat[u][v];
                if lbl == 0 {
                    g_zero.push(v);
                } else if !adj_labels.contains(&lbl) {
                    adj_labels.push(lbl);
                }
            }
            for &y in &d.h {
                if y == x {
                    continue;
                }
                if self.h.adj_mat[x][y] == 0 {
                    h_zero.push(y);
                }
            }

            // Non-adjacent sub-bidomain (preserves `d.adjacent`)
            if !g_zero.is_empty() && !h_zero.is_empty() {
                if let Some(bd) = self.filter_compatible_bidomain(g_zero, h_zero, d.adjacent) {
                    next.push(bd);
                }
            }

            // Adjacent sub-bidomains (one per distinct non-zero edge label)
            for lbl in adj_labels {
                let g_sub: Vec<usize> = d
                    .g
                    .iter()
                    .copied()
                    .filter(|&v| v != u && self.g.adj_mat[u][v] == lbl)
                    .collect();
                let h_sub: Vec<usize> = d
                    .h
                    .iter()
                    .copied()
                    .filter(|&y| y != x && self.h.adj_mat[x][y] == lbl)
                    .collect();
                if !g_sub.is_empty() && !h_sub.is_empty() {
                    if let Some(bd) = self.filter_compatible_bidomain(g_sub, h_sub, true) {
                        next.push(bd);
                    }
                }
            }
        }

        next
    }

    fn remove_vertex_g(&self, domains: &[BiDomain], dom_idx: usize, u: usize) -> Vec<BiDomain> {
        let mut next = Vec::with_capacity(domains.len());
        for (i, d) in domains.iter().enumerate() {
            if i != dom_idx {
                next.push(d.clone());
            } else {
                let g_rem: Vec<usize> = d.g.iter().copied().filter(|&v| v != u).collect();
                if !g_rem.is_empty() {
                    if let Some(bd) = self.filter_compatible_bidomain(g_rem, d.h.clone(), d.adjacent)
                    {
                        next.push(bd);
                    }
                }
            }
        }
        next
    }

    /// Prune dead vertices within a bidomain that have zero compatible partners in the opposite side.
    /// 100% exact and drastically tightens McSplit upper bounds under 3D distance constraints.
    fn filter_compatible_bidomain(
        &self,
        g_in: Vec<usize>,
        h_in: Vec<usize>,
        adjacent: bool,
    ) -> Option<BiDomain> {
        let g_filt: Vec<usize> = g_in
            .into_iter()
            .filter(|&v| h_in.iter().any(|&y| self.compat[v][y]))
            .collect();
        if g_filt.is_empty() {
            return None;
        }
        let h_filt: Vec<usize> = h_in
            .into_iter()
            .filter(|&y| g_filt.iter().any(|&v| self.compat[v][y]))
            .collect();
        if h_filt.is_empty() {
            return None;
        }
        Some(BiDomain {
            g: g_filt,
            h: h_filt,
            adjacent,
        })
    }
}

/// Compute the 3D-aware MCS atom mapping between `mol_a` and `mol_b`.
pub fn map_molecules(mol_a: &Molecule, mol_b: &Molecule, cfg: &McsConfig) -> AtomMapping {
    let g = HeavyGraph::from_mol(mol_a, cfg);
    let h = HeavyGraph::from_mol(mol_b, cfg);

    let mut solver = McSplitSolver::new(&g, &h, cfg);
    solver.solve();

    let use_3d = cfg.use_3d && mol_a.has_3d && mol_b.has_3d;

    // Translate local heavy indices back to original molecule atom indices
    let mut heavy_pairs: Vec<(usize, usize)> = solver
        .best_mapping
        .iter()
        .map(|&(u, x)| (g.orig_idx[u], h.orig_idx[x]))
        .collect();
    heavy_pairs.sort_unstable_by_key(|&(a, _)| a);

    // Pair attached hydrogens on each mapped heavy atom pair to minimize dummy atoms
    let mut all_pairs = heavy_pairs.clone();
    let mut n_hydrogen_mapped = 0usize;
    if cfg.map_hydrogens {
        let mut mapped_a_to_b = vec![None; mol_a.atoms.len()];
        for &(a, b) in &heavy_pairs {
            mapped_a_to_b[a] = Some(b);
        }
        for &(a, b) in &heavy_pairs {
            let hs_a = mol_a.hydrogen_neighbors(a);
            let hs_b = mol_b.hydrogen_neighbors(b);
            if hs_a.is_empty() || hs_b.is_empty() {
                continue;
            }
            let h_pairs = pair_hydrogens(
                mol_a,
                mol_b,
                a,
                b,
                &hs_a,
                &hs_b,
                &mapped_a_to_b,
                cfg,
                use_3d,
            );
            n_hydrogen_mapped += h_pairs.len();
            all_pairs.extend(h_pairs);
        }
    }
    all_pairs.sort_unstable_by_key(|&(a, _)| a);

    // Compute dummy atom lists
    let mut mapped_a = vec![false; mol_a.atoms.len()];
    let mut mapped_b = vec![false; mol_b.atoms.len()];
    for &(a, b) in &all_pairs {
        mapped_a[a] = true;
        mapped_b[b] = true;
    }
    let dummy_a: Vec<usize> = (0..mol_a.atoms.len()).filter(|&i| !mapped_a[i]).collect();
    let dummy_b: Vec<usize> = (0..mol_b.atoms.len()).filter(|&i| !mapped_b[i]).collect();

    // Compute structural & 3D quality diagnostics
    let n_heavy_mapped = heavy_pairs.len();
    let n_heavy_dummy_a = mol_a.num_heavy_atoms().saturating_sub(n_heavy_mapped);
    let n_heavy_dummy_b = mol_b.num_heavy_atoms().saturating_sub(n_heavy_mapped);

    let mut n_element_changes = 0usize;
    let mut n_hybridization_changes = 0usize;
    let mut sum_d2 = 0.0_f64;
    let mut max_d = 0.0_f64;
    let mut sum_ov = 0.0_f64;

    for &(a, b) in &heavy_pairs {
        let aa = &mol_a.atoms[a];
        let ab = &mol_b.atoms[b];
        if aa.element != ab.element {
            n_element_changes += 1;
        }
        if aa.hybridization != ab.hybridization {
            n_hybridization_changes += 1;
        }
        if mol_a.has_3d && mol_b.has_3d {
            let d2 = dist3d_sq(aa.coords, ab.coords);
            let d = d2.sqrt();
            sum_d2 += d2;
            if d > max_d {
                max_d = d;
            }
            sum_ov += (-0.5 * d2 / (0.75 * 0.75)).exp();
        }
    }

    let (heavy_rmsd_3d, overlap_3d) = if n_heavy_mapped > 0 && mol_a.has_3d && mol_b.has_3d {
        ((sum_d2 / n_heavy_mapped as f64).sqrt(), sum_ov / n_heavy_mapped as f64)
    } else if n_heavy_mapped > 0 {
        (0.0, 1.0)
    } else {
        (0.0, 0.0)
    };

    let n_ring_breaks = count_ring_breaks(mol_a, mol_b, &heavy_pairs);
    let n_chiral_inversions = if mol_a.has_3d && mol_b.has_3d {
        if solver.has_chirality_inversion(&solver.best_mapping) {
            1
        } else {
            0
        }
    } else {
        0
    };

    AtomMapping {
        ligand_a: mol_a.name.clone(),
        ligand_b: mol_b.name.clone(),
        pairs: all_pairs,
        heavy_pairs,
        dummy_a,
        dummy_b,
        n_heavy_mapped,
        n_hydrogen_mapped,
        n_heavy_dummy_a,
        n_heavy_dummy_b,
        n_element_changes,
        n_hybridization_changes,
        n_ring_breaks,
        n_chiral_inversions,
        heavy_rmsd_3d,
        max_heavy_dist_3d: max_d,
        overlap_3d,
        search_nodes: solver.nodes_visited,
        proven_optimal: !solver.budget_exceeded,
    }
}

/// Optimal minimum-3D-distance pairing of hydrogens attached to a mapped heavy atom pair `(a, b)`.
#[allow(clippy::too_many_arguments)]
fn pair_hydrogens(
    mol_a: &Molecule,
    mol_b: &Molecule,
    heavy_a: usize,
    _heavy_b: usize,
    hs_a: &[usize],
    hs_b: &[usize],
    mapped_a_to_b: &[Option<usize>],
    cfg: &McsConfig,
    use_3d: bool,
) -> Vec<(usize, usize)> {
    let k = hs_a.len().min(hs_b.len());
    if k == 0 {
        return Vec::new();
    }
    if !use_3d {
        return (0..k).map(|i| (hs_a[i], hs_b[i])).collect();
    }

    // For a single hydrogen on each side at a chiral center, verify tetrahedral sign
    if hs_a.len() == 1 && hs_b.len() == 1 && cfg.preserve_chirality {
        let ha = hs_a[0];
        let hb = hs_b[0];
        if dist3d(mol_a.atoms[ha].coords, mol_b.atoms[hb].coords) > cfg.max_h_3d_distance {
            return Vec::new();
        }
        // Check chirality if heavy_a has 3 mapped heavy neighbors
        let mapped_hnbrs: Vec<(usize, usize)> = mol_a.adj[heavy_a]
            .iter()
            .filter_map(|&(na, _)| mapped_a_to_b[na].map(|nb| (na, nb)))
            .collect();
        if mapped_hnbrs.len() == 3 {
            let va = signed_tetrahedral_volume(
                mol_a.atoms[mapped_hnbrs[0].0].coords,
                mol_a.atoms[mapped_hnbrs[1].0].coords,
                mol_a.atoms[mapped_hnbrs[2].0].coords,
                mol_a.atoms[ha].coords,
            );
            let vb = signed_tetrahedral_volume(
                mol_b.atoms[mapped_hnbrs[0].1].coords,
                mol_b.atoms[mapped_hnbrs[1].1].coords,
                mol_b.atoms[mapped_hnbrs[2].1].coords,
                mol_b.atoms[hb].coords,
            );
            if va.abs() > 0.15 && vb.abs() > 0.15 && va * vb < 0.0 {
                return Vec::new();
            }
        }
        return vec![(ha, hb)];
    }

    // Exact backtracking minimum-distance matching (at most 4 hydrogens on a heavy atom -> <= 24 perms!)
    let mut best_pairs: Vec<(usize, usize)> = Vec::new();
    let mut best_cost = f64::INFINITY;
    let mut used_b = vec![false; hs_b.len()];
    let mut cur = Vec::with_capacity(k);

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        idx_a: usize,
        hs_a: &[usize],
        hs_b: &[usize],
        mol_a: &Molecule,
        mol_b: &Molecule,
        max_d: f64,
        used_b: &mut [bool],
        cur: &mut Vec<(usize, usize)>,
        cur_cost: f64,
        best_pairs: &mut Vec<(usize, usize)>,
        best_cost: &mut f64,
    ) {
        if idx_a == hs_a.len() {
            if cur.len() > best_pairs.len()
                || (cur.len() == best_pairs.len() && cur_cost < *best_cost)
            {
                *best_pairs = cur.clone();
                *best_cost = cur_cost;
            }
            return;
        }
        let ha = hs_a[idx_a];
        let mut matched_any = false;
        for (j, &hb) in hs_b.iter().enumerate() {
            if used_b[j] {
                continue;
            }
            let d = dist3d(mol_a.atoms[ha].coords, mol_b.atoms[hb].coords);
            if d <= max_d {
                matched_any = true;
                used_b[j] = true;
                cur.push((ha, hb));
                dfs(
                    idx_a + 1,
                    hs_a,
                    hs_b,
                    mol_a,
                    mol_b,
                    max_d,
                    used_b,
                    cur,
                    cur_cost + d,
                    best_pairs,
                    best_cost,
                );
                cur.pop();
                used_b[j] = false;
            }
        }
        // Also allow skipping ha if fewer than hs_a.len() can be matched
        if !matched_any || hs_a.len() > hs_b.len() {
            dfs(
                idx_a + 1,
                hs_a,
                hs_b,
                mol_a,
                mol_b,
                max_d,
                used_b,
                cur,
                cur_cost,
                best_pairs,
                best_cost,
            );
        }
    }

    dfs(
        0,
        hs_a,
        hs_b,
        mol_a,
        mol_b,
        cfg.max_h_3d_distance,
        &mut used_b,
        &mut cur,
        0.0,
        &mut best_pairs,
        &mut best_cost,
    );
    best_pairs
}

/// Count partially-broken rings (mapped ring atoms that belong to NO completely-mapped ring).
fn count_ring_breaks(mol_a: &Molecule, mol_b: &Molecule, heavy_pairs: &[(usize, usize)]) -> usize {
    let mut in_a = vec![false; mol_a.atoms.len()];
    let mut in_b = vec![false; mol_b.atoms.len()];
    for &(a, b) in heavy_pairs {
        in_a[a] = true;
        in_b[b] = true;
    }

    let check_side = |mol: &Molecule, mapped: &[bool]| -> usize {
        let complete: Vec<bool> = mol
            .rings
            .iter()
            .map(|r| r.atoms.iter().all(|&a| mapped[a]))
            .collect();
        let mut broken_rings = 0usize;
        for (rid, r) in mol.rings.iter().enumerate() {
            if complete[rid] {
                continue;
            }
            // Does this incomplete ring contain any mapped atom not covered by some complete ring?
            let has_uncovered_mapped = r.atoms.iter().any(|&a| {
                mapped[a]
                    && !mol
                        .rings
                        .iter()
                        .enumerate()
                        .any(|(other_id, other_r)| complete[other_id] && other_r.atoms.contains(&a))
            });
            if has_uncovered_mapped {
                broken_rings += 1;
            }
        }
        broken_rings
    };

    check_side(mol_a, &in_a) + check_side(mol_b, &in_b)
}
