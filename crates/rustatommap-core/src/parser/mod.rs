//! Molecular file parsers: SDF/MOL (V2000 & V3000), Tripos MOL2, and PDB.

pub mod mol2;
pub mod pdb;
pub mod sdf;

use std::fs;
use std::path::Path;

use crate::error::{AtomMapError, Result};
use crate::mol::Molecule;

/// Auto-detect format from file extension/content and parse one or more molecules from a string.
/// Works identically on native targets and WebAssembly (`wasm32-unknown-unknown`).
pub fn parse_molecules_str(content: &str, filename_or_name: &str) -> Result<Vec<Molecule>> {
    let path = Path::new(filename_or_name);
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase())
        .unwrap_or_default();

    let default_name = path
        .file_stem()
        .and_then(|s| s.to_str())
        .filter(|s| !s.is_empty())
        .unwrap_or("ligand");

    match ext.as_str() {
        "sdf" | "sd" | "mol" => sdf::parse_sdf_str(content, default_name),
        "mol2" => mol2::parse_mol2_str(content, default_name),
        "pdb" | "ent" => Ok(vec![pdb::parse_pdb_str(content, default_name)?]),
        _ => {
            // Content-based fallback sniffing
            if content.contains("@<TRIPOS>MOLECULE") {
                mol2::parse_mol2_str(content, default_name)
            } else if content.contains("V2000") || content.contains("V3000") {
                sdf::parse_sdf_str(content, default_name)
            } else if content.contains("ATOM  ") || content.contains("HETATM") {
                Ok(vec![pdb::parse_pdb_str(content, default_name)?])
            } else {
                Err(AtomMapError::Parse {
                    format: ext,
                    message: format!(
                        "unsupported molecular file format for '{}'; expected .sdf, .mol, .mol2, or .pdb",
                        filename_or_name
                    ),
                })
            }
        }
    }
}

/// Auto-detect format from file extension and load one or more molecules from disk.
pub fn load_molecules(path: &Path) -> Result<Vec<Molecule>> {
    let content = fs::read_to_string(path)?;
    let name_str = path.to_string_lossy();
    parse_molecules_str(&content, &name_str)
}

/// Load a single molecule from a file (errors if the file is empty; returns the first molecule).
pub fn load_single_molecule(path: &Path) -> Result<Molecule> {
    let mut mols = load_molecules(path)?;
    if mols.is_empty() {
        return Err(AtomMapError::Parse {
            format: "molecule".into(),
            message: format!("no molecules found in '{}'", path.display()),
        });
    }
    Ok(mols.remove(0))
}
