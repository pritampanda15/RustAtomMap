//! `rustatommap-core`: Fast 3D-aware McSplit MCS atom mapper and optimal low-variance
//! RBFE perturbation network builder designed to plug straight into `RustFEP`.

pub mod error;
pub mod export;
pub mod mcs;
pub mod mol;
pub mod network;
pub mod parser;
pub mod perception;
pub mod report;
pub mod scoring;

pub use error::{AtomMapError, Result};
pub use mcs::{map_molecules, AtomMapping, ElementPolicy, McsConfig};
pub use mol::{Atom, Bond, BondOrder, Element, Hybridization, Molecule, Ring};
pub use network::{
    build_perturbation_network, compute_all_pairs, LigandNode, NetworkConfig, NetworkMetrics,
    NetworkStrategy, PairwiseResult, PerturbationNetwork, PlannedEdge,
};
pub use parser::{load_molecules, load_single_molecule, parse_molecules_str};
pub use scoring::{score_mapping, EdgeScore, ScoringConfig};
