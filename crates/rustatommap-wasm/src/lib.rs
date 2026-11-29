//! WebAssembly bindings (`wasm-bindgen`) for `rustatommap-core`.
//!
//! Enables 100% client-side, zero-upload processing of `.sdf`, `.mol`, `.mol2`, and `.pdb`
//! congeneric ligand libraries directly in the browser on GitHub Pages.

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use rustatommap_core::mcs::{ElementPolicy, McsConfig};
use rustatommap_core::network::{build_perturbation_network, NetworkConfig, NetworkStrategy};
use rustatommap_core::parser::parse_molecules_str;
use rustatommap_core::scoring::ScoringConfig;

#[derive(Deserialize)]
struct InputFile {
    name: String,
    content: String,
}

#[derive(Deserialize)]
#[serde(default)]
struct WasmOptions {
    strategy: String,
    redundancy: f64,
    min_degree: usize,
    use_3d: bool,
    max_3d_distance: f64,
    element_policy: String,
    complete_rings_only: bool,
    preserve_chirality: bool,
    radial_center: Option<String>,
}

impl Default for WasmOptions {
    fn default() -> Self {
        Self {
            strategy: "a_optimal".into(),
            redundancy: 1.5,
            min_degree: 2,
            use_3d: true,
            max_3d_distance: 1.0,
            element_policy: "any_heavy".into(),
            complete_rings_only: true,
            preserve_chirality: true,
            radial_center: None,
        }
    }
}

/// Return crate version string.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Parse one or more uploaded ligand files (`.sdf`, `.mol`, `.mol2`, `.pdb`) and solve the
/// full N(N-1)/2 3D-aware McSplit MCS + optimal RBFE perturbation network.
///
/// - `files_json`: JSON array of `{ "name": "ligands.sdf", "content": "..." }`
/// - `options_json`: JSON object matching `WasmOptions` (or `"{}"` for defaults)
///
/// Returns the serialized `PerturbationNetwork` JSON string.
#[wasm_bindgen]
pub fn solve_network_json(files_json: &str, options_json: &str) -> Result<String, JsValue> {
    let files: Vec<InputFile> = serde_json::from_str(files_json)
        .map_err(|e| JsValue::from_str(&format!("Invalid files payload: {}", e)))?;

    if files.is_empty() {
        return Err(JsValue::from_str("No ligand files provided."));
    }

    let opts: WasmOptions = if options_json.trim().is_empty() {
        WasmOptions::default()
    } else {
        serde_json::from_str(options_json)
            .map_err(|e| JsValue::from_str(&format!("Invalid options JSON: {}", e)))?
    };

    let mut molecules = Vec::new();
    for f in &files {
        let mut parsed = parse_molecules_str(&f.content, &f.name)
            .map_err(|e| JsValue::from_str(&format!("Failed to parse '{}': {}", f.name, e)))?;
        molecules.append(&mut parsed);
    }

    if molecules.len() < 2 {
        return Err(JsValue::from_str(&format!(
            "Need at least 2 ligands to build a perturbation network (parsed {} ligand).",
            molecules.len()
        )));
    }

    let element_policy = match opts.element_policy.as_str() {
        "same_element" => ElementPolicy::SameElement,
        "soft_hetero" => ElementPolicy::SoftHetero,
        _ => ElementPolicy::AnyHeavy,
    };

    let strategy = match opts.strategy.as_str() {
        "d_optimal" => NetworkStrategy::DOptimal,
        "lomap" => NetworkStrategy::Lomap,
        "radial" => NetworkStrategy::Radial,
        _ => NetworkStrategy::AOptimal,
    };

    let mcs_cfg = McsConfig {
        use_3d: opts.use_3d,
        max_3d_distance: opts.max_3d_distance.clamp(0.2, 20.0),
        max_h_3d_distance: (opts.max_3d_distance + 0.6).clamp(0.8, 20.0),
        connected: true,
        element_policy,
        ring_matches_ring_only: opts.complete_rings_only,
        complete_rings_only: opts.complete_rings_only,
        strict_ring_size: opts.complete_rings_only,
        match_bond_orders: false,
        match_hybridization: false,
        match_formal_charge: false,
        preserve_chirality: opts.preserve_chirality,
        map_hydrogens: true,
        max_search_nodes: 200_000,
    };

    let score_cfg = ScoringConfig::default();
    let net_cfg = NetworkConfig {
        strategy,
        min_similarity: 0.10,
        edge_redundancy: opts.redundancy.clamp(1.0, 4.0),
        target_edges: None,
        min_degree: opts.min_degree.clamp(1, 4),
        max_cycle_len: 6,
        radial_center: opts.radial_center.filter(|s| !s.trim().is_empty()),
        avoid_charge_changes: true,
    };

    let net = build_perturbation_network(&molecules, &mcs_cfg, &score_cfg, &net_cfg)
        .map_err(|e| JsValue::from_str(&format!("Network solver error: {}", e)))?;

    serde_json::to_string(&net)
        .map_err(|e| JsValue::from_str(&format!("JSON serialization error: {}", e)))
}
