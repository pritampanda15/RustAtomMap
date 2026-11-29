//! Exporters for RustFEP (`PerturbationEdge` JSON/CSV, campaign manifest),
//! PMX (`pairs1.dat`, `pairs2.dat`, `score.dat`), and GraphViz DOT.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::Result;
use crate::mcs::AtomMapping;
use crate::network::{PerturbationNetwork, PlannedEdge};
use crate::scoring::EdgeScore;

/// Exact schema of `rustfep_core::network::PerturbationEdge` for drop-in RustFEP compatibility.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RustFepEdgeStub {
    pub ligand_a: String,
    pub ligand_b: String,
    /// Placeholder `0.0` until populated by `rustfep analyze` / `rustfep run`.
    pub ddg_kcal: f64,
    /// Predicted RBFE edge standard error from RustAtomMap (kcal/mol).
    pub sigma_kcal: f64,
}

/// Format PMX `pairs1.dat` (1-based `idx_a idx_b` per mapped atom pair).
pub fn format_pmx_pairs1(mapping: &AtomMapping) -> String {
    let mut out = String::with_capacity(mapping.pairs.len() * 12);
    for &(a, b) in &mapping.pairs {
        let _ = writeln!(out, "{} {}", a + 1, b + 1);
    }
    out
}

/// Format PMX `pairs2.dat` (1-based `idx_b idx_a` per mapped atom pair).
pub fn format_pmx_pairs2(mapping: &AtomMapping) -> String {
    let mut out = String::with_capacity(mapping.pairs.len() * 12);
    for &(a, b) in &mapping.pairs {
        let _ = writeln!(out, "{} {}", b + 1, a + 1);
    }
    out
}

/// Format PMX `score.dat` with dissimilarity (`1 - similarity`) and diagnostics.
pub fn format_pmx_score(mapping: &AtomMapping, score: &EdgeScore) -> String {
    format!(
        "Score: {:.6}\nSimilarity: {:.6}\nHeavyMapped: {}\nHydrogenMapped: {}\nHeavyDummiesA: {}\nHeavyDummiesB: {}\nHeavyRMSD3D: {:.4}\nPredictedSigmaKcal: {:.4}\nRecommendedWindows: {}\n",
        1.0 - score.similarity,
        score.similarity,
        mapping.n_heavy_mapped,
        mapping.n_hydrogen_mapped,
        mapping.n_heavy_dummy_a,
        mapping.n_heavy_dummy_b,
        mapping.heavy_rmsd_3d,
        score.predicted_sigma_kcal,
        score.recommended_windows,
    )
}

/// Write PMX-compatible `pairs1.dat`, `pairs2.dat`, and `score.dat` into `dir`.
pub fn write_pmx_edge_dir(dir: &Path, mapping: &AtomMapping, score: &EdgeScore) -> Result<()> {
    fs::create_dir_all(dir)?;
    fs::write(dir.join("pairs1.dat"), format_pmx_pairs1(mapping))?;
    fs::write(dir.join("pairs2.dat"), format_pmx_pairs2(mapping))?;
    fs::write(dir.join("score.dat"), format_pmx_score(mapping, score))?;
    Ok(())
}

/// Format `rustfep_edges.csv` (header + one row per selected perturbation edge).
pub fn format_rustfep_edges_csv(net: &PerturbationNetwork) -> String {
    let mut out = String::from(
        "ligand_a,ligand_b,ddg_kcal,sigma_kcal,similarity,heavy_mapped,heavy_dummies,heavy_rmsd_3d,delta_charge,recommended_windows,role\n",
    );
    for e in &net.edges {
        let _ = writeln!(
            out,
            "{},{},0.0000,{:.4},{:.4},{},{},{:.4},{},{},{}",
            e.ligand_a,
            e.ligand_b,
            e.score.predicted_sigma_kcal,
            e.score.similarity,
            e.mapping.n_heavy_mapped,
            e.score.total_heavy_dummies,
            e.mapping.heavy_rmsd_3d,
            e.score.delta_net_charge,
            e.score.recommended_windows,
            e.role
        );
    }
    out
}

/// Build `PerturbationEdge` stubs directly deserializable by `rustfep network`.
pub fn build_rustfep_edge_stubs(net: &PerturbationNetwork) -> Vec<RustFepEdgeStub> {
    net.edges
        .iter()
        .map(|e| RustFepEdgeStub {
            ligand_a: e.ligand_a.clone(),
            ligand_b: e.ligand_b.clone(),
            ddg_kcal: 0.0,
            sigma_kcal: e.score.predicted_sigma_kcal,
        })
        .collect()
}

/// Format a GraphViz DOT representation of the perturbation graph.
pub fn format_graphviz_dot(net: &PerturbationNetwork) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "graph RBFE_Perturbation_Network {{");
    let _ = writeln!(out, "  layout=neato;");
    let _ = writeln!(out, "  overlap=false;");
    let _ = writeln!(out, "  splines=true;");
    let _ = writeln!(
        out,
        "  node [shape=box, style=\"rounded,filled\", fillcolor=\"#1e293b\", fontcolor=\"#f8fafc\", color=\"#38bdf8\", fontname=\"Helvetica\"];"
    );
    let _ = writeln!(out, "  edge [fontname=\"Helvetica\", fontsize=10];");

    for lig in &net.ligands {
        let _ = writeln!(
            out,
            "  \"{}\" [label=\"{}\\n(deg={}, σ={:.2})\"];",
            lig.name, lig.name, lig.degree, lig.predicted_mle_sigma_kcal
        );
    }

    for e in &net.edges {
        let color = if e.score.similarity >= 0.70 {
            "#22c55e"
        } else if e.score.similarity >= 0.45 {
            "#f59e0b"
        } else {
            "#ef4444"
        };
        let style = if e.role == "mst" || e.role == "radial_spoke" {
            "solid"
        } else {
            "dashed"
        };
        let _ = writeln!(
            out,
            "  \"{}\" -- \"{}\" [label=\"S={:.2} (d={}, {}w)\", color=\"{}\", style=\"{}\", penwidth={:.2}];",
            e.ligand_a,
            e.ligand_b,
            e.score.similarity,
            e.score.total_heavy_dummies,
            e.score.recommended_windows,
            color,
            style,
            1.2 + 2.2 * e.score.similarity
        );
    }
    let _ = writeln!(out, "}}");
    out
}

/// Write a complete RustFEP-ready campaign directory containing:
/// - `rustfep_network.json` (full network + atom mappings + metrics)
/// - `rustfep_edges.json` (`PerturbationEdge` array directly readable by `rustfep network`)
/// - `rustfep_edges.csv` (tabular edge plan with recommended λ-windows)
/// - `network.dot` (GraphViz diagram)
/// - `pmx_mappings/<ligA>__<ligB>/{pairs1.dat, pairs2.dat, score.dat}`
pub fn export_rustfep_campaign(out_dir: &Path, net: &PerturbationNetwork) -> Result<()> {
    fs::create_dir_all(out_dir)?;

    let full_json = serde_json::to_string_pretty(net).map_err(|e| {
        crate::error::AtomMapError::InvalidInput(format!("JSON serialization failed: {}", e))
    })?;
    fs::write(out_dir.join("rustfep_network.json"), full_json)?;

    let stubs = build_rustfep_edge_stubs(net);
    let stubs_json = serde_json::to_string_pretty(&stubs).map_err(|e| {
        crate::error::AtomMapError::InvalidInput(format!("JSON serialization failed: {}", e))
    })?;
    fs::write(out_dir.join("rustfep_edges.json"), stubs_json)?;

    fs::write(out_dir.join("rustfep_edges.csv"), format_rustfep_edges_csv(net))?;
    fs::write(out_dir.join("network.dot"), format_graphviz_dot(net))?;

    let pmx_root = out_dir.join("pmx_mappings");
    for edge in &net.edges {
        let edge_folder = format!("{}__{}", sanitize_filename(&edge.ligand_a), sanitize_filename(&edge.ligand_b));
        write_pmx_edge_dir(&pmx_root.join(edge_folder), &edge.mapping, &edge.score)?;
    }

    Ok(())
}

fn sanitize_filename(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' || c == '.' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// Export a single edge's summary as pretty JSON.
pub fn format_edge_json(edge: &PlannedEdge) -> Result<String> {
    serde_json::to_string_pretty(edge).map_err(|e| {
        crate::error::AtomMapError::InvalidInput(format!("JSON serialization failed: {}", e))
    })
}
