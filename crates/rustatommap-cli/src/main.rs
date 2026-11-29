//! `rustatommap` CLI: Fast 3D-aware MCS atom mapper & RBFE perturbation graph builder for RustFEP.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand, ValueEnum};

use rustatommap_core::export::{
    export_rustfep_campaign, format_graphviz_dot, write_pmx_edge_dir,
};
use rustatommap_core::mcs::{map_molecules, ElementPolicy, McsConfig};
use rustatommap_core::network::{
    build_perturbation_network, compute_all_pairs, NetworkConfig, NetworkStrategy,
};
use rustatommap_core::parser::{load_molecules, load_single_molecule};
use rustatommap_core::report::generate_html_report;
use rustatommap_core::scoring::{score_mapping, ScoringConfig};

#[derive(Parser)]
#[command(
    name = "rustatommap",
    version,
    about = "RustAtomMap: Fast 3D-aware McSplit MCS atom mapper & optimal RBFE perturbation graph builder for RustFEP"
)]
struct Cli {
    /// Number of Rayon worker threads (default: all logical CPU cores)
    #[arg(long, global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliElementPolicy {
    AnyHeavy,
    SameElement,
    SoftHetero,
}

impl From<CliElementPolicy> for ElementPolicy {
    fn from(v: CliElementPolicy) -> Self {
        match v {
            CliElementPolicy::AnyHeavy => ElementPolicy::AnyHeavy,
            CliElementPolicy::SameElement => ElementPolicy::SameElement,
            CliElementPolicy::SoftHetero => ElementPolicy::SoftHetero,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliStrategy {
    AOptimal,
    DOptimal,
    Lomap,
    Radial,
}

impl From<CliStrategy> for NetworkStrategy {
    fn from(v: CliStrategy) -> Self {
        match v {
            CliStrategy::AOptimal => NetworkStrategy::AOptimal,
            CliStrategy::DOptimal => NetworkStrategy::DOptimal,
            CliStrategy::Lomap => NetworkStrategy::Lomap,
            CliStrategy::Radial => NetworkStrategy::Radial,
        }
    }
}

#[derive(clap::Args, Clone)]
struct McsArgs {
    /// Disable 3D spatial distance cutoff (run pure 2D topological McSplit MCS)
    #[arg(long)]
    ignore_3d: bool,
    /// Maximum 3D distance (Å) between mapped heavy atoms (Kartograf-style)
    #[arg(long, default_value_t = 1.0)]
    max_3d_dist: f64,
    /// Maximum 3D distance (Å) when pairing attached hydrogens
    #[arg(long, default_value_t = 1.6)]
    max_h_3d_dist: f64,
    /// Heavy-atom element matching policy
    #[arg(long, value_enum, default_value_t = CliElementPolicy::AnyHeavy)]
    elements: CliElementPolicy,
    /// Allow partial ring breaking (NOT recommended for alchemical FEP)
    #[arg(long)]
    allow_ring_breaking: bool,
    /// Allow mapping rings of different sizes (e.g. 5-ring <-> 6-ring)
    #[arg(long)]
    allow_ring_size_change: bool,
    /// Require strict bond-order matching (aromatic bonds are normalized)
    #[arg(long)]
    match_bond_orders: bool,
    /// Require strict hybridization matching (Sp/Sp2/Sp3/Aromatic)
    #[arg(long)]
    match_hybridization: bool,
    /// Allow stereocenter chirality inversions (NOT recommended for FEP)
    #[arg(long)]
    allow_chirality_flip: bool,
    /// Do not map attached hydrogen atoms (heavy-atom core only)
    #[arg(long)]
    no_hydrogens: bool,
    /// Maximum McSplit branch-and-bound nodes explored per ligand pair
    #[arg(long, default_value_t = 250_000)]
    max_nodes: usize,
}

impl McsArgs {
    fn to_config(&self) -> McsConfig {
        McsConfig {
            use_3d: !self.ignore_3d,
            max_3d_distance: self.max_3d_dist,
            max_h_3d_distance: self.max_h_3d_dist,
            connected: true,
            element_policy: self.elements.into(),
            ring_matches_ring_only: !self.allow_ring_breaking,
            complete_rings_only: !self.allow_ring_breaking,
            strict_ring_size: !self.allow_ring_size_change,
            match_bond_orders: self.match_bond_orders,
            match_hybridization: self.match_hybridization,
            match_formal_charge: false,
            preserve_chirality: !self.allow_chirality_flip,
            map_hydrogens: !self.no_hydrogens,
            max_search_nodes: self.max_nodes,
        }
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Compute the 3D-aware McSplit MCS atom mapping between two ligands (SDF, MOL2, or PDB)
    Map {
        /// First ligand file (state A)
        lig_a: PathBuf,
        /// Second ligand file (state B)
        lig_b: PathBuf,
        #[command(flatten)]
        mcs: McsArgs,
        /// Optional output directory to emit PMX pairs1.dat, pairs2.dat, and score.dat
        #[arg(long)]
        pmx_dir: Option<PathBuf>,
        /// Optional output path for structured JSON mapping + score
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Compute all N(N-1)/2 3D-aware MCS mappings and solve for an optimal low-variance RBFE perturbation network
    Network {
        /// Input multi-ligand file (.sdf / .mol2) or multiple individual ligand files
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        #[command(flatten)]
        mcs: McsArgs,
        /// Perturbation graph optimization strategy
        #[arg(long, value_enum, default_value_t = CliStrategy::AOptimal)]
        strategy: CliStrategy,
        /// Target edge count multiplier relative to N ligands (e.g. 1.5 -> ceil(1.5*N) edges)
        #[arg(long, default_value_t = 1.5)]
        redundancy: f64,
        /// Explicit target number of edges (overrides --redundancy)
        #[arg(long)]
        target_edges: Option<usize>,
        /// Minimum degree per ligand (2 guarantees every ligand lies on a closed cycle)
        #[arg(long, default_value_t = 2)]
        min_degree: usize,
        /// Minimum similarity score for optional cycle-closure edges
        #[arg(long, default_value_t = 0.10)]
        min_similarity: f64,
        /// Center ligand name when using --strategy radial
        #[arg(long)]
        radial_center: Option<String>,
        /// Output directory for full RustFEP campaign bundle (rustfep_network.json, rustfep_edges.json/csv, network.dot, pmx_mappings/)
        #[arg(long)]
        out_dir: Option<PathBuf>,
        /// Write self-contained interactive HTML network & atom-mapping report to this path
        #[arg(long)]
        html: Option<PathBuf>,
        /// Write GraphViz DOT file to this path
        #[arg(long)]
        dot: Option<PathBuf>,
    },

    /// Compute the full N x N pairwise similarity & MCS size matrix across a ligand series
    Matrix {
        /// Input multi-ligand file (.sdf / .mol2) or individual ligand files
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        #[command(flatten)]
        mcs: McsArgs,
        /// Output CSV file for the N x N similarity matrix
        #[arg(long)]
        csv: Option<PathBuf>,
        /// Output JSON file for all N(N-1)/2 pairwise mappings & scores
        #[arg(long)]
        json: Option<PathBuf>,
    },

    /// Inspect and validate ligands (formula, heavy atoms, rings, aromaticity, formal charge, chiral centers, 3D coords)
    Inspect {
        /// Input ligand file(s)
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
    },
}

fn load_all_inputs(paths: &[PathBuf]) -> Result<Vec<rustatommap_core::Molecule>> {
    let mut all = Vec::new();
    for p in paths {
        let mols = load_molecules(p)
            .with_context(|| format!("failed to parse ligands from '{}'", p.display()))?;
        all.extend(mols);
    }
    if all.is_empty() {
        bail!("no molecules loaded from input files");
    }
    Ok(all)
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    if let Some(n) = cli.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .context("failed to configure Rayon thread pool")?;
    }

    match cli.command {
        Commands::Map {
            lig_a,
            lig_b,
            mcs,
            pmx_dir,
            json,
        } => {
            let mol_a = load_single_molecule(&lig_a)?;
            let mol_b = load_single_molecule(&lig_b)?;
            let mcs_cfg = mcs.to_config();
            let score_cfg = ScoringConfig::default();

            let t0 = Instant::now();
            let mapping = map_molecules(&mol_a, &mol_b, &mcs_cfg);
            let score = score_mapping(&mol_a, &mol_b, &mapping, &score_cfg);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

            println!("=== RustAtomMap Pairwise 3D-MCS ===");
            println!(
                "Pair          : {} ({} heavy, Q={:+}) -> {} ({} heavy, Q={:+})",
                mol_a.name,
                mol_a.num_heavy_atoms(),
                mol_a.net_formal_charge(),
                mol_b.name,
                mol_b.num_heavy_atoms(),
                mol_b.net_formal_charge()
            );
            println!(
                "Mapped Core   : {} heavy + {} H = {} total mapped atoms",
                mapping.n_heavy_mapped,
                mapping.n_hydrogen_mapped,
                mapping.pairs.len()
            );
            println!(
                "Dummy Atoms   : {} heavy A, {} heavy B ({} total heavy dummies)",
                mapping.n_heavy_dummy_a, mapping.n_heavy_dummy_b, score.total_heavy_dummies
            );
            println!(
                "3D Alignment  : RMSD = {:.4} Å | Max dist = {:.4} Å | 3D overlap = {:.4}",
                mapping.heavy_rmsd_3d, mapping.max_heavy_dist_3d, mapping.overlap_3d
            );
            println!(
                "Integrity     : {} element swaps | {} ring breaks | {} chiral flips",
                mapping.n_element_changes, mapping.n_ring_breaks, mapping.n_chiral_inversions
            );
            println!(
                "RBFE Score    : S = {:.4} | Pred. σ = {:.3} kcal/mol | Rec. λ-windows = {}",
                score.similarity, score.predicted_sigma_kcal, score.recommended_windows
            );
            println!(
                "Performance   : {:.3} ms ({} McSplit nodes, {})",
                elapsed_ms,
                mapping.search_nodes,
                if mapping.proven_optimal {
                    "proven optimal"
                } else {
                    "node-budget capped"
                }
            );

            if let Some(dir) = pmx_dir {
                write_pmx_edge_dir(&dir, &mapping, &score)?;
                println!("Wrote PMX mapping files to {}", dir.display());
            }
            if let Some(jpath) = json {
                let payload = serde_json::json!({
                    "mapping": mapping,
                    "score": score,
                    "elapsed_ms": elapsed_ms,
                });
                fs::write(&jpath, serde_json::to_string_pretty(&payload)?)?;
                println!("Wrote JSON mapping to {}", jpath.display());
            }
        }

        Commands::Network {
            inputs,
            mcs,
            strategy,
            redundancy,
            target_edges,
            min_degree,
            min_similarity,
            radial_center,
            out_dir,
            html,
            dot,
        } => {
            let mols = load_all_inputs(&inputs)?;
            let mcs_cfg = mcs.to_config();
            let score_cfg = ScoringConfig::default();
            let net_cfg = NetworkConfig {
                strategy: strategy.into(),
                min_similarity,
                edge_redundancy: redundancy,
                target_edges,
                min_degree,
                max_cycle_len: 6,
                radial_center,
                avoid_charge_changes: true,
            };

            let net = build_perturbation_network(&mols, &mcs_cfg, &score_cfg, &net_cfg)?;
            let m = &net.metrics;

            println!("=== RustAtomMap RBFE Perturbation Network ===");
            println!(
                "Series        : {} ligands ({} all-pairs evaluated via Rayon)",
                m.n_ligands, m.n_all_pairs_evaluated
            );
            println!(
                "Strategy      : {:?} -> {} edges | {} fundamental cycles | {} bridge edges",
                net.strategy, m.n_edges, m.n_fundamental_cycles, m.n_bridge_edges
            );
            println!(
                "Topology      : deg min/mean/max = {}/{:.2}/{} | diameter = {}",
                m.min_degree, m.mean_degree, m.max_degree, m.diameter
            );
            println!(
                "Perturbations : mean S = {:.3} (min {:.3}) | mean heavy dummies = {:.1} | mean 3D RMSD = {:.3} Å",
                m.mean_similarity, m.min_similarity, m.mean_heavy_dummies, m.mean_heavy_rmsd_3d
            );
            println!(
                "Safety Guards : {} charge-changing | {} ring-breaking | {} chiral-inversion edges",
                m.n_charge_changing_edges, m.n_ring_breaking_edges, m.n_chiral_inversion_edges
            );
            println!(
                "Variance Opt  : Tr(L+) = {:.4} | RMS ligand σ = {:.3} kcal/mol | Max ligand σ = {:.3} kcal/mol",
                m.a_optimal_trace_var,
                m.rms_predicted_ligand_sigma_kcal,
                m.max_predicted_ligand_sigma_kcal
            );
            println!(
                "Timing        : MCS = {:.2} ms | Graph = {:.2} ms | Total = {:.2} ms",
                m.mcs_elapsed_ms,
                m.network_elapsed_ms,
                m.mcs_elapsed_ms + m.network_elapsed_ms
            );

            println!("\nPlanned Perturbation Edges:");
            println!(
                "{:<16} {:<16} {:<13} {:>6} {:>7} {:>9} {:>7} {:>6}",
                "Ligand A", "Ligand B", "Role", "Sim", "Pred σ", "HeavyMCS", "Dummies", "λ-Win"
            );
            for e in &net.edges {
                println!(
                    "{:<16} {:<16} {:<13} {:>6.3} {:>7.3} {:>9} {:>7} {:>6}",
                    e.ligand_a,
                    e.ligand_b,
                    e.role,
                    e.score.similarity,
                    e.score.predicted_sigma_kcal,
                    e.mapping.n_heavy_mapped,
                    e.score.total_heavy_dummies,
                    e.score.recommended_windows
                );
            }

            if let Some(dir) = out_dir {
                export_rustfep_campaign(&dir, &net)?;
                println!(
                    "\nExported RustFEP campaign bundle (rustfep_network.json, rustfep_edges.json/csv, network.dot, pmx_mappings/) to {}",
                    dir.display()
                );
            }
            if let Some(hpath) = html {
                fs::write(&hpath, generate_html_report(&net))?;
                println!("Wrote interactive HTML report to {}", hpath.display());
            }
            if let Some(dpath) = dot {
                fs::write(&dpath, format_graphviz_dot(&net))?;
                println!("Wrote GraphViz DOT to {}", dpath.display());
            }
        }

        Commands::Matrix {
            inputs,
            mcs,
            csv,
            json,
        } => {
            let mols = load_all_inputs(&inputs)?;
            let mcs_cfg = mcs.to_config();
            let score_cfg = ScoringConfig::default();

            let t0 = Instant::now();
            let results = compute_all_pairs(&mols, &mcs_cfg, &score_cfg);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let n = mols.len();

            let mut mat = vec![vec![1.0_f64; n]; n];
            for r in &results {
                mat[r.idx_a][r.idx_b] = r.score.similarity;
                mat[r.idx_b][r.idx_a] = r.score.similarity;
            }

            println!(
                "Computed {} pairwise 3D-MCS mappings across {} ligands in {:.2} ms ({:.2} pairs/sec)",
                results.len(),
                n,
                elapsed_ms,
                results.len() as f64 / (elapsed_ms / 1000.0).max(1e-9)
            );

            if let Some(cpath) = csv {
                let mut out = String::from("ligand");
                for m in &mols {
                    let _ = write!(out, ",{}", m.name);
                }
                out.push('\n');
                for (i, row) in mat.iter().enumerate() {
                    out.push_str(&mols[i].name);
                    for &val in row {
                        let _ = write!(out, ",{:.4}", val);
                    }
                    out.push('\n');
                }
                fs::write(&cpath, out)?;
                println!("Wrote similarity matrix CSV to {}", cpath.display());
            }
            if let Some(jpath) = json {
                fs::write(&jpath, serde_json::to_string_pretty(&results)?)?;
                println!("Wrote all-pairs JSON to {}", jpath.display());
            }
        }

        Commands::Inspect { inputs } => {
            let mols = load_all_inputs(&inputs)?;
            println!(
                "{:<18} {:<14} {:>5} {:>5} {:>5} {:>5} {:>6} {:>4}",
                "Ligand", "Formula", "Atoms", "Heavy", "Rings", "AromR", "Charge", "Chrl"
            );
            for m in &mols {
                let arom_rings = m.rings.iter().filter(|r| r.is_aromatic).count();
                let chiral = m.atoms.iter().filter(|a| a.is_chiral_center).count();
                println!(
                    "{:<18} {:<14} {:>5} {:>5} {:>5} {:>5} {:>+6} {:>4}",
                    m.name,
                    m.formula(),
                    m.num_atoms(),
                    m.num_heavy_atoms(),
                    m.rings.len(),
                    arom_rings,
                    m.net_formal_charge(),
                    chiral
                );
            }
        }
    }

    Ok(())
}
