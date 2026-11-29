//! Tripos MOL2 multi-molecule parser.

use std::collections::BTreeMap;

use crate::error::{AtomMapError, Result};
use crate::mol::{Atom, Bond, BondOrder, Element, Hybridization, Molecule};

pub fn parse_mol2_str(content: &str, default_name: &str) -> Result<Vec<Molecule>> {
    let mut mols = Vec::new();
    let chunks: Vec<&str> = content.split("@<TRIPOS>MOLECULE").collect();

    for (chunk_idx, chunk) in chunks.iter().enumerate().skip(1) {
        let mut section = "MOLECULE";
        let mut mol_lines = Vec::new();
        let mut atom_lines = Vec::new();
        let mut bond_lines = Vec::new();

        for raw in chunk.lines() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if let Some(sec) = line.strip_prefix("@<TRIPOS>") {
                section = sec.trim();
                continue;
            }
            match section {
                "MOLECULE" => mol_lines.push(line),
                "ATOM" => atom_lines.push(line),
                "BOND" => bond_lines.push(line),
                _ => {}
            }
        }

        let name = mol_lines
            .first()
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("{}_{}", default_name, chunk_idx));

        let mut atoms = Vec::with_capacity(atom_lines.len());
        let mut id_to_idx = BTreeMap::new();

        for line in atom_lines {
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() < 6 {
                continue;
            }
            let atom_id: usize = toks[0].parse().map_err(|_| AtomMapError::Parse {
                format: "MOL2".into(),
                message: format!("invalid atom id in '{}'", line),
            })?;
            let atom_name = toks[1].to_string();
            let x: f64 = toks[2].parse().unwrap_or(0.0);
            let y: f64 = toks[3].parse().unwrap_or(0.0);
            let z: f64 = toks[4].parse().unwrap_or(0.0);
            let sybyl = toks[5];
            let elem_sym = sybyl.split('.').next().unwrap_or(sybyl);
            let element = Element::from_symbol(elem_sym).ok_or_else(|| AtomMapError::Parse {
                format: "MOL2".into(),
                message: format!("unknown SYBYL element '{}' in '{}'", sybyl, line),
            })?;

            // Infer formal charge from SYBYL types when explicit (e.g. N.4, O.co2, etc.)
            let formal_charge = match sybyl {
                "N.4" => 1,
                _ => 0,
            };

            let idx = atoms.len();
            id_to_idx.insert(atom_id, idx);
            atoms.push(Atom {
                idx,
                name: atom_name,
                element,
                coords: [x, y, z],
                formal_charge,
                is_aromatic: sybyl.ends_with(".ar"),
                in_ring: false,
                ring_sizes: Vec::new(),
                hybridization: Hybridization::Other,
                is_chiral_center: false,
                sdf_stereo_parity: 0,
            });
        }

        let mut bonds = Vec::with_capacity(bond_lines.len());
        for line in bond_lines {
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() < 4 {
                continue;
            }
            let a1: usize = toks[1].parse().unwrap_or(0);
            let a2: usize = toks[2].parse().unwrap_or(0);
            let btype = toks[3].to_ascii_lowercase();
            let order = match btype.as_str() {
                "1" | "am" => BondOrder::Single,
                "2" => BondOrder::Double,
                "3" => BondOrder::Triple,
                "ar" => BondOrder::Aromatic,
                _ => BondOrder::Other,
            };
            if let (Some(&u), Some(&v)) = (id_to_idx.get(&a1), id_to_idx.get(&a2)) {
                bonds.push(Bond {
                    idx: bonds.len(),
                    u,
                    v,
                    order,
                    in_ring: false,
                    is_aromatic: order == BondOrder::Aromatic,
                    ring_sizes: Vec::new(),
                });
            }
        }

        if !atoms.is_empty() {
            mols.push(Molecule::new(name, atoms, bonds, BTreeMap::new()));
        }
    }

    Ok(mols)
}
