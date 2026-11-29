//! Comprehensive unit and integration tests for `rustatommap-core`:
//! - Ring perception & Hückel aromaticity (monocyclic, fused, bridged, acyclic)
//! - SDF V2000/V3000, MOL2, PDB parsers
//! - 3D-aware McSplit MCS: ring-breaking prevention, fused-ring growth, 3D distance gating,
//!   3D chirality preservation, minimal dummy atoms & hydrogen pairing
//! - Exactness of O(N^2) tree pseudoinverse + Sherman-Morrison Laplacian updates
//! - Perturbation network strategies (A-optimal, D-optimal, LOMAP, Radial) & charge-change avoidance
//! - End-to-end Schrödinger TYK2 16-ligand benchmark + RustFEP/PMX export validation

use std::collections::{BTreeMap, HashSet};
use std::path::PathBuf;

use rustatommap_core::export::{
    build_rustfep_edge_stubs, format_graphviz_dot, format_pmx_pairs1, format_pmx_pairs2,
    format_rustfep_edges_csv,
};
use rustatommap_core::mcs::{map_molecules, ElementPolicy, McsConfig};
use rustatommap_core::mol::{Atom, Bond, BondOrder, Element, Hybridization, Molecule};
use rustatommap_core::network::{build_perturbation_network, NetworkConfig, NetworkStrategy};
use rustatommap_core::parser::{load_molecules, mol2::parse_mol2_str, pdb::parse_pdb_str, sdf::parse_sdf_str};
use rustatommap_core::report::generate_html_report;
use rustatommap_core::scoring::{score_mapping, ScoringConfig};

fn make_atom(idx: usize, elem: Element, coords: [f64; 3], charge: i8) -> Atom {
    Atom {
        idx,
        name: format!("{}{}", elem.symbol(), idx + 1),
        element: elem,
        coords,
        formal_charge: charge,
        is_aromatic: false,
        in_ring: false,
        ring_sizes: Vec::new(),
        hybridization: Hybridization::Other,
        is_chiral_center: false,
        sdf_stereo_parity: 0,
    }
}

fn make_bond(idx: usize, u: usize, v: usize, order: BondOrder) -> Bond {
    Bond {
        idx,
        u,
        v,
        order,
        in_ring: false,
        is_aromatic: order == BondOrder::Aromatic,
        ring_sizes: Vec::new(),
    }
}

/// Build a regular planar hexagon benzene ring (Kekulized alternating 1/2 bonds) at radius 1.4 Å.
fn build_benzene(name: &str, z_offset: f64) -> Molecule {
    let mut atoms = Vec::new();
    let r = 1.40;
    for i in 0..6 {
        let ang = (i as f64) * std::f64::consts::PI / 3.0;
        atoms.push(make_atom(
            i,
            Element::C,
            [r * ang.cos(), r * ang.sin(), z_offset],
            0,
        ));
    }
    let bonds = vec![
        make_bond(0, 0, 1, BondOrder::Double),
        make_bond(1, 1, 2, BondOrder::Single),
        make_bond(2, 2, 3, BondOrder::Double),
        make_bond(3, 3, 4, BondOrder::Single),
        make_bond(4, 4, 5, BondOrder::Double),
        make_bond(5, 5, 0, BondOrder::Single),
    ];
    Molecule::new(name.into(), atoms, bonds, BTreeMap::new())
}

/// Build Kekulized naphthalene sharing atoms 0 and 1 with `build_benzene` (exact 3D overlap on ring 1).
fn build_naphthalene(name: &str) -> Molecule {
    let mut atoms = Vec::new();
    let r = 1.40;
    // Ring 1: identical coordinates to build_benzene
    for i in 0..6 {
        let ang = (i as f64) * std::f64::consts::PI / 3.0;
        atoms.push(make_atom(i, Element::C, [r * ang.cos(), r * ang.sin(), 0.0], 0));
    }
    // Ring 2 fused across bond (0, 1): shift center along edge midpoint outward
    let dx = 2.42487;
    let dy = 1.40;
    let extra_coords = [
        [r * (0.0_f64).cos() + dx * 0.5, r * (0.0_f64).sin() + dy * 0.5 - 1.2, 0.0],
        [dx + 0.7, dy - 1.2, 0.0],
        [dx + 0.7, dy + 0.2, 0.0],
        [r * (std::f64::consts::PI / 3.0).cos() + dx * 0.5, r * (std::f64::consts::PI / 3.0).sin() + dy * 0.5, 0.0],
    ];
    for (k, c) in extra_coords.iter().enumerate() {
        atoms.push(make_atom(6 + k, Element::C, *c, 0));
    }
    // Kekulé form where the shared bridge (0, 1) is SINGLE (hardest test for fused Hückel perception!)
    let bonds = vec![
        make_bond(0, 0, 1, BondOrder::Single),
        make_bond(1, 1, 2, BondOrder::Double),
        make_bond(2, 2, 3, BondOrder::Single),
        make_bond(3, 3, 4, BondOrder::Double),
        make_bond(4, 4, 5, BondOrder::Single),
        make_bond(5, 5, 0, BondOrder::Double),
        make_bond(6, 0, 6, BondOrder::Single),
        make_bond(7, 6, 7, BondOrder::Double),
        make_bond(8, 7, 8, BondOrder::Single),
        make_bond(9, 8, 9, BondOrder::Double),
        make_bond(10, 9, 1, BondOrder::Single),
    ];
    Molecule::new(name.into(), atoms, bonds, BTreeMap::new())
}

#[test]
fn test_ring_and_fused_aromatic_perception() {
    let benz = build_benzene("benzene", 0.0);
    assert_eq!(benz.rings.len(), 1);
    assert!(benz.rings[0].is_aromatic);
    assert!(benz.atoms.iter().all(|a| a.in_ring && a.is_aromatic));

    let naph = build_naphthalene("naphthalene");
    // Must detect exactly 2 six-membered rings (NOT the 10-membered outer envelope!)
    assert_eq!(naph.rings.len(), 2);
    assert!(naph.rings.iter().all(|r| r.atoms.len() == 6));
    assert!(
        naph.rings.iter().all(|r| r.is_aromatic),
        "Both rings of Kekulized naphthalene (even with single bridge bond) must be aromatic"
    );
}

#[test]
fn test_ring_breaking_prevention_and_fused_ring_growth() {
    let cfg = McsConfig::default();

    // 1. Cyclohexane (6-ring) vs open n-hexane chain placed at identical 3D coords:
    //    With ring_matches_ring_only + complete_rings_only, ZERO ring atoms may map to chain atoms!
    let mut ring_atoms = Vec::new();
    let mut chain_atoms = Vec::new();
    for i in 0..6 {
        let ang = (i as f64) * std::f64::consts::PI / 3.0;
        let p = [1.5 * ang.cos(), 1.5 * ang.sin(), if i % 2 == 0 { 0.25 } else { -0.25 }];
        ring_atoms.push(make_atom(i, Element::C, p, 0));
        chain_atoms.push(make_atom(i, Element::C, p, 0));
    }
    let ring_bonds = vec![
        make_bond(0, 0, 1, BondOrder::Single),
        make_bond(1, 1, 2, BondOrder::Single),
        make_bond(2, 2, 3, BondOrder::Single),
        make_bond(3, 3, 4, BondOrder::Single),
        make_bond(4, 4, 5, BondOrder::Single),
        make_bond(5, 5, 0, BondOrder::Single),
    ];
    let chain_bonds = vec![
        make_bond(0, 0, 1, BondOrder::Single),
        make_bond(1, 1, 2, BondOrder::Single),
        make_bond(2, 2, 3, BondOrder::Single),
        make_bond(3, 3, 4, BondOrder::Single),
        make_bond(4, 4, 5, BondOrder::Single),
    ];
    let cyc = Molecule::new("cyclohexane".into(), ring_atoms, ring_bonds, BTreeMap::new());
    let hex = Molecule::new("hexane".into(), chain_atoms, chain_bonds, BTreeMap::new());

    let m = map_molecules(&cyc, &hex, &cfg);
    assert_eq!(m.n_heavy_mapped, 0, "Cyclohexane ring must NOT map onto open hexane chain");
    assert_eq!(m.n_ring_breaks, 0);

    // 2. Phenyl -> Naphthalene fused ring growth: all 6 benzene atoms map cleanly, 0 ring breaks!
    let benz = build_benzene("benzene", 0.0);
    let naph = build_naphthalene("naphthalene");
    let m_fused = map_molecules(&benz, &naph, &cfg);
    assert_eq!(m_fused.n_heavy_mapped, 6);
    assert_eq!(m_fused.n_ring_breaks, 0);
    assert!(m_fused.heavy_rmsd_3d < 1e-6);

    // 3. Partial 3D ring shift: if 1 atom of benzene B is shifted 2.5 Å (> 1.0 Å cutoff),
    //    complete_rings_only must refuse to break the 6-ring into a 5-atom broken fragment!
    let mut benz_broken = build_benzene("benzene_shifted", 0.0);
    benz_broken.atoms[5].coords[2] = 2.5;
    let m_partial = map_molecules(&benz, &benz_broken, &cfg);
    assert_eq!(
        m_partial.n_heavy_mapped, 0,
        "Complete-rings-only must reject a 5/6 partially mapped broken ring"
    );
    assert_eq!(m_partial.n_ring_breaks, 0);
}

#[test]
fn test_3d_chirality_preservation_rejects_enantiomer_inversion() {
    // Construct two enantiomers of C(F)(Cl)(Br)(H) with identical 3D positions for C, Cl, Br,
    // while F and H are swapped across the plane (mirror inversion of tetrahedral center).
    let build_enantiomer = |name: &str, flip: bool| -> Molecule {
        let z_sign = if flip { -1.0 } else { 1.0 };
        let atoms = vec![
            make_atom(0, Element::C, [0.0, 0.0, 0.0], 0),
            make_atom(1, Element::CL, [1.5, 0.0, -0.4], 0),
            make_atom(2, Element::BR, [-0.8, 1.3, -0.4], 0),
            make_atom(3, Element::F, [-0.5, -1.0, 0.9 * z_sign], 0),
            make_atom(4, Element::H, [-0.2, -0.4, -0.9 * z_sign], 0),
        ];
        let bonds = vec![
            make_bond(0, 0, 1, BondOrder::Single),
            make_bond(1, 0, 2, BondOrder::Single),
            make_bond(2, 0, 3, BondOrder::Single),
            make_bond(3, 0, 4, BondOrder::Single),
        ];
        Molecule::new(name.into(), atoms, bonds, BTreeMap::new())
    };

    let r_en = build_enantiomer("R_enantiomer", false);
    let s_en = build_enantiomer("S_enantiomer", true);
    assert!(r_en.atoms[0].is_chiral_center);
    assert!(s_en.atoms[0].is_chiral_center);

    // Disable 3D distance cutoff so topology alone would happily map C->C, Cl->Cl, Br->Br, F->F,
    // which would INVERT the tetrahedral stereocenter!
    let mut cfg = McsConfig {
        max_3d_distance: 5.0, // generous 3D distance so F(z=+0.9) and F(z=-0.9) are within 1.8 Å
        element_policy: ElementPolicy::SameElement,
        preserve_chirality: true,
        ..Default::default()
    };

    let m_safe = map_molecules(&r_en, &s_en, &cfg);
    // Cannot map all 4 heavy atoms (C + Cl + Br + F) because that inverts the chiral center!
    assert!(
        m_safe.n_heavy_mapped < 4,
        "Chirality guard must prevent mapping all 4 heavy atoms across inverted enantiomers (got {})",
        m_safe.n_heavy_mapped
    );
    assert_eq!(m_safe.n_chiral_inversions, 0);

    // When chirality guard is disabled, all 4 heavy atoms map and inversion is reported
    cfg.preserve_chirality = false;
    let m_unsafe = map_molecules(&r_en, &s_en, &cfg);
    assert_eq!(m_unsafe.n_heavy_mapped, 4);
    assert_eq!(m_unsafe.n_chiral_inversions, 1);
}

#[test]
fn test_parsers_mol2_pdb_v3000() {
    let mol2 = r#"@<TRIPOS>MOLECULE
ethanol
 3 2 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
 1 C1 0.000 0.000 0.000 C.3 1 LIG 0.0
 2 C2 1.520 0.000 0.000 C.3 1 LIG 0.0
 3 O1 2.100 1.250 0.000 O.3 1 LIG 0.0
@<TRIPOS>BOND
 1 1 2 1
 2 2 3 1
"#;
    let mols = parse_mol2_str(mol2, "test").unwrap();
    assert_eq!(mols.len(), 1);
    assert_eq!(mols[0].name, "ethanol");
    assert_eq!(mols[0].num_heavy_atoms(), 3);
    assert_eq!(mols[0].bonds.len(), 2);

    let pdb = "\
HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C  \n\
HETATM    2  C2  LIG A   1       1.520   0.000   0.000  1.00  0.00           C  \n\
HETATM    3  O1  LIG A   1       2.100   1.250   0.000  1.00  0.00           O  \n\
END\n";
    let pdb_mol = parse_pdb_str(pdb, "ethanol_pdb").unwrap();
    assert_eq!(pdb_mol.num_heavy_atoms(), 3);
    assert_eq!(pdb_mol.bonds.len(), 2, "Distance-based PDB bond perception should infer 2 bonds");

    let v3000 = "\
v3000_mol
  RustAtomMap
  3D
  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 2 N 1.4 0.0 0.0 0 CHG=1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
";
    let v3_mols = parse_sdf_str(v3000, "v3").unwrap();
    assert_eq!(v3_mols.len(), 1);
    assert_eq!(v3_mols[0].net_formal_charge(), 1);
    assert_eq!(v3_mols[0].bonds.len(), 1);
}

#[test]
fn test_tyk2_real_dataset_all_strategies_and_rustfep_exports() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let sdf_path = manifest_dir.join("../../benchmarks/tyk2_ligands.sdf");
    if !sdf_path.is_file() {
        return; // Allow running tests cleanly even if optional benchmark SDF is absent
    }

    let mols = load_molecules(&sdf_path).expect("failed to load TYK2 SDF");
    assert_eq!(mols.len(), 16);

    let mcs_cfg = McsConfig::default();
    let score_cfg = ScoringConfig::default();

    // Compare MST-only (15 edges) vs A-optimal (24 edges) -> A-optimal MUST strictly cut variance Tr(L^+)!
    let mst_only = build_perturbation_network(
        &mols,
        &mcs_cfg,
        &score_cfg,
        &NetworkConfig {
            strategy: NetworkStrategy::AOptimal,
            target_edges: Some(15),
            min_degree: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(mst_only.edges.len(), 15);
    assert_eq!(mst_only.metrics.n_fundamental_cycles, 0);

    for strategy in [
        NetworkStrategy::AOptimal,
        NetworkStrategy::DOptimal,
        NetworkStrategy::Lomap,
        NetworkStrategy::Radial,
    ] {
        let net = build_perturbation_network(
            &mols,
            &mcs_cfg,
            &score_cfg,
            &NetworkConfig {
                strategy,
                edge_redundancy: 1.5,
                min_degree: 2,
                ..Default::default()
            },
        )
        .unwrap();

        assert_eq!(net.metrics.n_ligands, 16);
        assert_eq!(net.metrics.n_all_pairs_evaluated, 120);
        assert_eq!(net.edges.len(), 24);
        assert_eq!(net.metrics.n_fundamental_cycles, 9); // E - N + 1 = 24 - 16 + 1 = 9
        assert!(net.metrics.min_degree >= 2);
        assert_eq!(net.metrics.n_ring_breaking_edges, 0);
        assert_eq!(net.metrics.n_chiral_inversion_edges, 0);
        assert_eq!(net.metrics.n_charge_changing_edges, 0);

        if strategy != NetworkStrategy::Radial {
            assert!(
                net.metrics.a_optimal_trace_var < mst_only.metrics.a_optimal_trace_var,
                "Cycle-closure network {:?} must strictly reduce global MLE variance vs MST",
                strategy
            );
        }

        // Verify exact bijection on every edge's atom mapping and PMX export format
        for e in &net.edges {
            let mut seen_a = HashSet::new();
            let mut seen_b = HashSet::new();
            for &(a, b) in &e.mapping.pairs {
                assert!(seen_a.insert(a), "Duplicate atom A in mapping");
                assert!(seen_b.insert(b), "Duplicate atom B in mapping");
            }
            let p1 = format_pmx_pairs1(&e.mapping);
            let p2 = format_pmx_pairs2(&e.mapping);
            assert_eq!(p1.lines().count(), e.mapping.pairs.len());
            assert_eq!(p2.lines().count(), e.mapping.pairs.len());
        }

        // Verify RustFEP PerturbationEdge JSON stubs, CSV, DOT, and HTML report
        let stubs = build_rustfep_edge_stubs(&net);
        assert_eq!(stubs.len(), 24);
        assert!(stubs.iter().all(|s| s.sigma_kcal > 0.0));
        let csv = format_rustfep_edges_csv(&net);
        assert_eq!(csv.lines().count(), 25); // header + 24 edges
        let dot = format_graphviz_dot(&net);
        assert!(dot.contains("RBFE_Perturbation_Network"));
        let html = generate_html_report(&net);
        assert!(html.contains("RustAtomMap"));
        assert!(html.contains("<svg id=\"net-svg\""));
    }

    // Verify exactness of A-optimal Tr(L^+) vs direct scoring consistency
    let e0 = &mst_only.edges[0];
    let rescored = score_mapping(&mols[e0.idx_a], &mols[e0.idx_b], &e0.mapping, &score_cfg);
    assert!((rescored.similarity - e0.score.similarity).abs() < 1e-12);
}

#[test]
fn test_charge_change_avoidance_in_network() {
    // 4 ligands: 3 neutral benzenes + 1 protonated (+1) pyridine-like ring.
    // Neutral ligands should connect preferentially to each other rather than through the charged ligand.
    let mut l0 = build_benzene("neut_0", 0.0);
    let mut l1 = build_benzene("neut_1", 0.05);
    let mut l2 = build_benzene("neut_2", 0.10);
    let mut l3 = build_benzene("charged_3", 0.02);
    l3.atoms[0].element = Element::N;
    l3.atoms[0].formal_charge = 1;
    // Re-perceive
    l0 = Molecule::new(l0.name, l0.atoms, l0.bonds, BTreeMap::new());
    l1 = Molecule::new(l1.name, l1.atoms, l1.bonds, BTreeMap::new());
    l2 = Molecule::new(l2.name, l2.atoms, l2.bonds, BTreeMap::new());
    l3 = Molecule::new(l3.name, l3.atoms, l3.bonds, BTreeMap::new());

    let mols = vec![l0, l1, l2, l3];
    let net = build_perturbation_network(
        &mols,
        &McsConfig::default(),
        &ScoringConfig::default(),
        &NetworkConfig {
            strategy: NetworkStrategy::AOptimal,
            target_edges: Some(3), // MST only: should have AT MOST 1 charge-changing edge!
            min_degree: 1,
            avoid_charge_changes: true,
            ..Default::default()
        },
    )
    .unwrap();

    assert_eq!(
        net.metrics.n_charge_changing_edges, 1,
        "MST must minimize charge-changing edges to the unavoidable minimum of 1"
    );
}

#[test]
fn test_sherman_morrison_laplacian_pseudoinverse_exactness() {
    // Verify that our O(N^2) tree pseudoinverse + Sherman-Morrison updates match
    // the exact Moore-Penrose pseudoinverse L^+ = (L + (1/N) 11^T)^{-1} - (1/N) 11^T
    // to machine precision (< 1e-11) on the 16-ligand TYK2 A-optimal network!
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let sdf_path = manifest_dir.join("../../benchmarks/tyk2_ligands.sdf");
    if !sdf_path.is_file() {
        return;
    }
    let mols = load_molecules(&sdf_path).unwrap();
    let net = build_perturbation_network(
        &mols,
        &McsConfig::default(),
        &ScoringConfig::default(),
        &NetworkConfig::default(),
    )
    .unwrap();

    let n = net.ligands.len();
    let inv_n = 1.0 / n as f64;
    // Build A = L + (1/N) 11^T
    let mut a = vec![vec![inv_n; n]; n];
    for e in &net.edges {
        let w = 1.0 / (e.score.predicted_sigma_kcal * e.score.predicted_sigma_kcal);
        a[e.idx_a][e.idx_a] += w;
        a[e.idx_b][e.idx_b] += w;
        a[e.idx_a][e.idx_b] -= w;
        a[e.idx_b][e.idx_a] -= w;
    }

    // Gauss-Jordan invert A
    let mut inv = vec![vec![0.0; n]; n];
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for col in 0..n {
        let mut pivot = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[pivot][col].abs() {
                pivot = r;
            }
        }
        a.swap(col, pivot);
        inv.swap(col, pivot);
        let div = a[col][col];
        for j in 0..n {
            a[col][j] /= div;
            inv[col][j] /= div;
        }
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r][col];
            for j in 0..n {
                a[r][j] -= f * a[col][j];
                inv[r][j] -= f * inv[col][j];
            }
        }
    }

    // Exact L^+ = A^{-1} - (1/N) 11^T
    let mut exact_trace = 0.0;
    for (i, inv_row) in inv.iter().enumerate() {
        let exact_var_i = inv_row[i] - inv_n;
        exact_trace += exact_var_i;
        let exact_sig_i = exact_var_i.sqrt();
        let diff = (exact_sig_i - net.ligands[i].predicted_mle_sigma_kcal).abs();
        assert!(
            diff < 1e-11,
            "Ligand {} sigma mismatch: exact={}, sherman_morrison={}, diff={}",
            net.ligands[i].name,
            exact_sig_i,
            net.ligands[i].predicted_mle_sigma_kcal,
            diff
        );
    }
    assert!(
        (exact_trace - net.metrics.a_optimal_trace_var).abs() < 1e-11,
        "Tr(L^+) mismatch: exact={}, got={}",
        exact_trace,
        net.metrics.a_optimal_trace_var
    );
}

