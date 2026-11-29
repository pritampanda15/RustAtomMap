//! Chemical perception: ring perception (relevant small rings / SSSR),
//! Hückel aromaticity perception (handling Kekulized SDFs), hybridization,
//! and 3D tetrahedral stereocenter detection.

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};

use crate::mol::{signed_tetrahedral_volume, BondOrder, Hybridization, Molecule, Ring};

const MAX_RING_SIZE: usize = 12;

/// Run full chemical perception on a molecule in-place.
pub fn perceive_molecule(mol: &mut Molecule) {
    perceive_rings(mol);
    perceive_aromaticity(mol);
    perceive_hybridization(mol);
    perceive_chirality(mol);
}

/// Find relevant small rings (union of shortest cycles through each bond in the 2-core,
/// excluding composite outer envelopes spanned by strictly smaller cycles).
fn perceive_rings(mol: &mut Molecule) {
    let n = mol.atoms.len();
    let m = mol.bonds.len();
    if n < 3 || m < 3 {
        return;
    }

    // 1. Compute 2-core by iteratively pruning degree <= 1 vertices (heavy atoms only;
    //    hydrogens cannot participate in rings in standard organic ligands).
    let mut deg = vec![0usize; n];
    let mut active = vec![false; n];
    for (i, a) in mol.atoms.iter().enumerate() {
        if a.element.is_heavy() {
            active[i] = true;
        }
    }
    for b in &mol.bonds {
        if active[b.u] && active[b.v] {
            deg[b.u] += 1;
            deg[b.v] += 1;
        }
    }
    let mut queue = VecDeque::new();
    for i in 0..n {
        if active[i] && deg[i] <= 1 {
            queue.push_back(i);
        }
    }
    while let Some(u) = queue.pop_front() {
        if !active[u] {
            continue;
        }
        active[u] = false;
        for &(v, _) in &mol.adj[u] {
            if active[v] {
                deg[v] -= 1;
                if deg[v] <= 1 {
                    queue.push_back(v);
                }
            }
        }
    }

    // 2. For each active bond e=(u, v), find ALL shortest simple paths between u and v
    //    not using e (up to length MAX_RING_SIZE - 1).
    let mut candidate_cycles: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    let mut seen_bond_sets: HashSet<Vec<usize>> = HashSet::new();

    for b in &mol.bonds {
        if !active[b.u] || !active[b.v] {
            continue;
        }
        let paths = shortest_paths_excluding_edge(mol, &active, b.u, b.v, b.idx, MAX_RING_SIZE - 1);
        for path_atoms in paths {
            // Convert atom path into bond list + edge b
            let mut bond_indices = Vec::with_capacity(path_atoms.len());
            bond_indices.push(b.idx);
            let mut ok = true;
            for w in path_atoms.windows(2) {
                if let Some(bidx) = mol.bond_between(w[0], w[1]) {
                    bond_indices.push(bidx);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let mut key = bond_indices.clone();
            key.sort_unstable();
            if seen_bond_sets.insert(key) {
                candidate_cycles.push((path_atoms, bond_indices));
            }
        }
    }

    // 3. Sort candidate cycles by size ascending and filter out any cycle that is a GF(2)
    //    XOR combination of strictly smaller rings (eliminates outer envelopes of fused/bridged rings).
    candidate_cycles.sort_by_key(|(atoms, _)| atoms.len());

    let mut basis: Vec<Vec<u64>> = Vec::new();
    let words = m.div_ceil(64);
    let mut accepted_rings: Vec<Ring> = Vec::new();

    // Group by cycle length so symmetric equal-length rings (like bicyclo[2.2.2]octane)
    // are all tested against the basis of strictly smaller rings.
    let mut idx = 0;
    while idx < candidate_cycles.len() {
        let cur_len = candidate_cycles[idx].0.len();
        let mut group_end = idx;
        while group_end < candidate_cycles.len() && candidate_cycles[group_end].0.len() == cur_len {
            group_end += 1;
        }

        let mut new_vectors = Vec::new();
        for (atoms, bonds) in &candidate_cycles[idx..group_end] {
            let vec = bonds_to_bitvec(bonds, words);
            if !is_in_gf2_span(&vec, &basis) {
                accepted_rings.push(Ring {
                    atoms: atoms.clone(),
                    bonds: bonds.clone(),
                    is_aromatic: false,
                });
                new_vectors.push(vec);
            }
        }
        for vec in new_vectors {
            insert_gf2_basis(vec, &mut basis);
        }
        idx = group_end;
    }

    // 4. Populate atom & bond ring metadata.
    for ring in &accepted_rings {
        let rsize = ring.atoms.len();
        for &a in &ring.atoms {
            mol.atoms[a].in_ring = true;
            if !mol.atoms[a].ring_sizes.contains(&rsize) {
                mol.atoms[a].ring_sizes.push(rsize);
            }
        }
        for &bidx in &ring.bonds {
            mol.bonds[bidx].in_ring = true;
            if !mol.bonds[bidx].ring_sizes.contains(&rsize) {
                mol.bonds[bidx].ring_sizes.push(rsize);
            }
        }
    }
    for a in &mut mol.atoms {
        a.ring_sizes.sort_unstable();
    }
    for b in &mut mol.bonds {
        b.ring_sizes.sort_unstable();
    }
    mol.rings = accepted_rings;
}

fn shortest_paths_excluding_edge(
    mol: &Molecule,
    active: &[bool],
    start: usize,
    goal: usize,
    excluded_bond: usize,
    max_depth: usize,
) -> Vec<Vec<usize>> {
    let n = mol.atoms.len();
    let mut dist = vec![usize::MAX; n];
    let mut parents: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut q = VecDeque::new();

    dist[start] = 0;
    q.push_back(start);

    while let Some(u) = q.pop_front() {
        let d = dist[u];
        if d >= max_depth || d >= dist[goal] {
            continue;
        }
        for &(v, bidx) in &mol.adj[u] {
            if bidx == excluded_bond || !active[v] {
                continue;
            }
            if dist[v] == usize::MAX {
                dist[v] = d + 1;
                parents[v].push(u);
                q.push_back(v);
            } else if dist[v] == d + 1 {
                parents[v].push(u);
            }
        }
    }

    if dist[goal] == usize::MAX {
        return Vec::new();
    }

    // Reconstruct shortest paths (cap at 8 to stay bounded on pathological graphs)
    let mut results = Vec::new();
    let mut cur = vec![goal];
    fn backtrack(
        node: usize,
        start: usize,
        parents: &[Vec<usize>],
        cur: &mut Vec<usize>,
        results: &mut Vec<Vec<usize>>,
    ) {
        if results.len() >= 8 {
            return;
        }
        if node == start {
            let mut p = cur.clone();
            p.reverse();
            results.push(p);
            return;
        }
        for &p in &parents[node] {
            cur.push(p);
            backtrack(p, start, parents, cur, results);
            cur.pop();
        }
    }
    backtrack(goal, start, &parents, &mut cur, &mut results);
    results
}

fn bonds_to_bitvec(bonds: &[usize], words: usize) -> Vec<u64> {
    let mut v = vec![0u64; words];
    for &b in bonds {
        v[b / 64] |= 1u64 << (b % 64);
    }
    v
}

fn highest_bit(v: &[u64]) -> Option<usize> {
    for (w_idx, &word) in v.iter().enumerate().rev() {
        if word != 0 {
            let bit = 63 - word.leading_zeros() as usize;
            return Some(w_idx * 64 + bit);
        }
    }
    None
}

fn xor_assign(dst: &mut [u64], src: &[u64]) {
    for (a, b) in dst.iter_mut().zip(src.iter()) {
        *a ^= *b;
    }
}

fn is_in_gf2_span(vec: &[u64], basis: &[Vec<u64>]) -> bool {
    let mut v = vec.to_vec();
    for b in basis {
        if let Some(hb) = highest_bit(b) {
            if (v[hb / 64] >> (hb % 64)) & 1 == 1 {
                xor_assign(&mut v, b);
            }
        }
    }
    v.iter().all(|&w| w == 0)
}

fn insert_gf2_basis(mut v: Vec<u64>, basis: &mut Vec<Vec<u64>>) {
    for b in basis.iter() {
        if let Some(hb) = highest_bit(b) {
            if (v[hb / 64] >> (hb % 64)) & 1 == 1 {
                xor_assign(&mut v, b);
            }
        }
    }
    if highest_bit(&v).is_some() {
        basis.push(v);
        // Keep sorted by highest bit descending for clean reduction
        basis.sort_by_key(|b| std::cmp::Reverse(highest_bit(b)));
    }
}

/// Perceive aromatic rings & atoms, supporting both pre-marked aromatic bonds
/// and Kekulized structures (e.g. Schrödinger SDFs).
fn perceive_aromaticity(mol: &mut Molecule) {
    // 1. Honor explicit aromatic bonds already present in the input (MOL2 / aromatic SDF).
    for b in &mut mol.bonds {
        if b.order == BondOrder::Aromatic {
            b.is_aromatic = true;
            mol.atoms[b.u].is_aromatic = true;
            mol.atoms[b.v].is_aromatic = true;
        }
    }

    // 2. Evaluate each ring of size 5, 6, or 7 via Hückel's (4n+2) rule.
    let n_rings = mol.rings.len();
    let mut ring_is_arom = vec![false; n_rings];

    for (r_idx, ring) in mol.rings.iter().enumerate() {
        let k = ring.atoms.len();
        if ring.bonds.iter().all(|&b| mol.bonds[b].is_aromatic) {
            ring_is_arom[r_idx] = true;
            continue;
        }
        if !(5..=7).contains(&k) {
            continue;
        }
        if is_ring_huckel_aromatic(mol, &ring.atoms, &ring.bonds) {
            ring_is_arom[r_idx] = true;
        }
    }

    // 3. Apply aromatic flags to accepted rings, their atoms, and their bonds.
    for (r_idx, is_arom) in ring_is_arom.into_iter().enumerate() {
        if is_arom {
            mol.rings[r_idx].is_aromatic = true;
            let atoms = mol.rings[r_idx].atoms.clone();
            let bonds = mol.rings[r_idx].bonds.clone();
            for a in atoms {
                mol.atoms[a].is_aromatic = true;
            }
            for b in bonds {
                mol.bonds[b].is_aromatic = true;
                mol.bonds[b].order = BondOrder::Aromatic;
            }
        }
    }
}

fn is_ring_huckel_aromatic(mol: &Molecule, ring_atoms: &[usize], ring_bonds: &[usize]) -> bool {
    let ring_bond_set: HashSet<usize> = ring_bonds.iter().copied().collect();
    let mut pi_electrons: i32 = 0;

    for &a_idx in ring_atoms {
        let atom = &mol.atoms[a_idx];
        let z = atom.element.0;
        let q = atom.formal_charge;

        // Only classic conjugated elements can form organic aromatic rings
        if !matches!(z, 5 | 6 | 7 | 8 | 15 | 16 | 34) {
            return false;
        }

        let mut in_ring_double_or_arom = 0usize;
        let mut exo_double_to_electroneg = false;
        let mut total_bond_order_sum = 0.0_f64;

        for &(nbr, bidx) in &mol.adj[a_idx] {
            let b = &mol.bonds[bidx];
            total_bond_order_sum += b.order.numeric();
            if ring_bond_set.contains(&bidx) {
                if matches!(b.order, BondOrder::Double | BondOrder::Aromatic) {
                    in_ring_double_or_arom += 1;
                } else if b.order == BondOrder::Triple {
                    return false;
                }
            } else if matches!(b.order, BondOrder::Double | BondOrder::Aromatic) {
                // Fused ring bridgehead double bond (e.g. naphthalene/indole Kekulé resonance)
                if mol.atoms[nbr].in_ring {
                    in_ring_double_or_arom += 1;
                } else {
                    // Exocyclic double bond to O, S, N (e.g., 2-pyridone, purinone)
                    let nz = mol.atoms[nbr].element.0;
                    if matches!(nz, 7 | 8 | 16) {
                        exo_double_to_electroneg = true;
                    } else {
                        return false;
                    }
                }
            } else if b.order == BondOrder::Triple {
                return false;
            }
        }

        let contrib: Option<i32> = match z {
            6 => {
                // Carbon
                if in_ring_double_or_arom >= 1 {
                    Some(1)
                } else if exo_double_to_electroneg {
                    // Carbonyl carbon in pyridone/tropolone contributes 0 pi electrons
                    Some(0)
                } else if q == 1 {
                    Some(0) // tropylium cation
                } else if q == -1 {
                    Some(2) // cyclopentadienyl anion
                } else {
                    None // sp3 CH2 breaks conjugation!
                }
            }
            7 | 15 => {
                // Nitrogen / Phosphorus
                if in_ring_double_or_arom >= 1 {
                    // Pyridine-like N= or N+ (pyridinium / N-oxide)
                    Some(1)
                } else if q == 0 && total_bond_order_sum <= 3.1 {
                    // Pyrrole-like -NH- or -N(R)- contributes lone pair (2 pi e-)
                    Some(2)
                } else {
                    None
                }
            }
            8 | 16 | 34 => {
                // Oxygen / Sulfur / Selenium
                if in_ring_double_or_arom >= 1 && q == 1 {
                    Some(1) // pyrylium
                } else if q == 0 && mol.adj[a_idx].len() == 2 {
                    // Furan / thiophene heteroatom contributes 2 pi electrons
                    Some(2)
                } else {
                    None
                }
            }
            5 => {
                // Boron (empty p orbital)
                Some(0)
            }
            _ => None,
        };

        match contrib {
            Some(c) => pi_electrons += c,
            None => return false,
        }
    }

    // Hückel 4n + 2 rule: 2, 6, 10
    pi_electrons >= 2 && (pi_electrons - 2) % 4 == 0
}

fn perceive_hybridization(mol: &mut Molecule) {
    let n = mol.atoms.len();
    for i in 0..n {
        if mol.atoms[i].element.is_hydrogen() {
            mol.atoms[i].hybridization = Hybridization::Other;
            continue;
        }
        if mol.atoms[i].is_aromatic {
            mol.atoms[i].hybridization = Hybridization::Aromatic;
            continue;
        }
        let mut n_double = 0usize;
        let mut n_triple = 0usize;
        for &(_, bidx) in &mol.adj[i] {
            match mol.bonds[bidx].order {
                BondOrder::Double => n_double += 1,
                BondOrder::Triple => n_triple += 1,
                _ => {}
            }
        }
        mol.atoms[i].hybridization = if n_triple >= 1 || n_double >= 2 {
            Hybridization::Sp
        } else if n_double == 1 {
            Hybridization::Sp2
        } else {
            Hybridization::Sp3
        };
    }
}

/// Detect tetrahedral stereocenters using both topological substituent distinction
/// (2-hop Weisfeiler-Lehman invariants) and 3D non-planarity.
fn perceive_chirality(mol: &mut Molecule) {
    let n = mol.atoms.len();
    if n < 5 {
        return;
    }

    // Compute 3-iteration Weisfeiler-Lehman color invariants for topological symmetry breaking
    let mut colors: Vec<u64> = mol
        .atoms
        .iter()
        .map(|a| {
            ((a.element.0 as u64) << 24)
                | ((mol.adj[a.idx].len() as u64) << 16)
                | ((a.is_aromatic as u64) << 8)
                | ((a.in_ring as u64) << 4)
                | ((a.formal_charge as i32 + 8) as u64)
        })
        .collect();

    for _ in 0..3 {
        let mut next = vec![0u64; n];
        for i in 0..n {
            let mut nbr_cols: Vec<u64> = mol.adj[i]
                .iter()
                .map(|&(v, bidx)| {
                    let bo = match mol.bonds[bidx].order {
                        BondOrder::Single => 1u64,
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                        BondOrder::Aromatic => 4,
                        BondOrder::Other => 5,
                    };
                    colors[v].wrapping_mul(0x9E3779B97F4A7C15).wrapping_add(bo)
                })
                .collect();
            nbr_cols.sort_unstable();
            let mut h = colors[i].wrapping_mul(0xBF58476D1CE4E5B9);
            for nc in nbr_cols {
                h ^= nc.wrapping_add(0x9E3779B97F4A7C15).wrapping_add(h << 6).wrapping_add(h >> 2);
            }
            next[i] = h;
        }
        colors = next;
    }

    // Re-compress colors into canonical ranks
    let mut rank_map: HashMap<u64, usize> = HashMap::new();
    let sorted_unique: BTreeSet<u64> = colors.iter().copied().collect();
    for (r, c) in sorted_unique.into_iter().enumerate() {
        rank_map.insert(c, r);
    }

    for i in 0..n {
        let atom = &mol.atoms[i];
        if atom.element.is_hydrogen() || atom.hybridization != Hybridization::Sp3 {
            continue;
        }
        let nbrs: Vec<usize> = mol.adj[i].iter().map(|&(v, _)| v).collect();
        if nbrs.len() != 4 {
            // Also honor explicit SDF parity flag if hydrogens are implicit (degree 3)
            if nbrs.len() == 3 && matches!(atom.sdf_stereo_parity, 1 | 2) {
                mol.atoms[i].is_chiral_center = true;
            }
            continue;
        }

        // Check topological distinctness of the 4 neighbors
        let mut nbr_ranks = [0usize; 4];
        for (k, &v) in nbrs.iter().enumerate() {
            nbr_ranks[k] = rank_map[&colors[v]];
        }
        let unique_ranks: HashSet<usize> = nbr_ranks.into_iter().collect();
        let distinct_4 = unique_ranks.len() == 4;

        // Also check 3D tetrahedral volume so flat sp3-like artifacts aren't marked chiral
        let non_coplanar = if mol.has_3d {
            let vol = signed_tetrahedral_volume(
                mol.atoms[nbrs[0]].coords,
                mol.atoms[nbrs[1]].coords,
                mol.atoms[nbrs[2]].coords,
                mol.atoms[nbrs[3]].coords,
            );
            vol.abs() > 0.15
        } else {
            true
        };

        if (distinct_4 && non_coplanar) || (matches!(atom.sdf_stereo_parity, 1 | 2) && non_coplanar)
        {
            mol.atoms[i].is_chiral_center = true;
        }
    }
}
