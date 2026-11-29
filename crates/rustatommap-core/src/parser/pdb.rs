//! PDB ligand parser supporting ATOM/HETATM records, CONECT records,
//! and covalent-radius distance-based bond perception when CONECT is absent.

use std::collections::{BTreeMap, HashSet};

use crate::error::{AtomMapError, Result};
use crate::mol::{dist3d, Atom, Bond, BondOrder, Element, Hybridization, Molecule};

pub fn parse_pdb_str(content: &str, default_name: &str) -> Result<Molecule> {
    let mut atoms = Vec::new();
    let mut serial_to_idx: BTreeMap<usize, usize> = BTreeMap::new();
    let mut bond_pairs: HashSet<(usize, usize)> = HashSet::new();

    for raw in content.lines() {
        let line = raw.trim_end_matches('\r');
        if line.starts_with("ATOM  ") || line.starts_with("HETATM") {
            if line.len() < 54 {
                continue;
            }
            let serial: usize = line[6..11].trim().parse().unwrap_or(atoms.len() + 1);
            let atom_name = line[12..16].trim().to_string();
            let x: f64 = line[30..38].trim().parse().map_err(|_| AtomMapError::Parse {
                format: "PDB".into(),
                message: format!("invalid x coord in '{}'", line),
            })?;
            let y: f64 = line[38..46].trim().parse().map_err(|_| AtomMapError::Parse {
                format: "PDB".into(),
                message: format!("invalid y coord in '{}'", line),
            })?;
            let z: f64 = line[46..54].trim().parse().map_err(|_| AtomMapError::Parse {
                format: "PDB".into(),
                message: format!("invalid z coord in '{}'", line),
            })?;

            let elem_raw = if line.len() >= 78 {
                line[76..78].trim()
            } else {
                ""
            };
            let element = Element::from_symbol(elem_raw)
                .or_else(|| infer_element_from_pdb_name(&atom_name))
                .ok_or_else(|| AtomMapError::Parse {
                    format: "PDB".into(),
                    message: format!(
                        "cannot determine element for atom '{}' (col 77-78: '{}')",
                        atom_name, elem_raw
                    ),
                })?;

            let formal_charge = if line.len() >= 80 {
                parse_pdb_charge(&line[78..80])
            } else {
                0
            };

            let idx = atoms.len();
            serial_to_idx.insert(serial, idx);
            atoms.push(Atom {
                idx,
                name: atom_name,
                element,
                coords: [x, y, z],
                formal_charge,
                is_aromatic: false,
                in_ring: false,
                ring_sizes: Vec::new(),
                hybridization: Hybridization::Other,
                is_chiral_center: false,
                sdf_stereo_parity: 0,
            });
        } else if line.starts_with("CONECT") {
            let mut serials = Vec::new();
            let mut pos = 6;
            while pos < line.len() {
                let end = (pos + 5).min(line.len());
                if let Ok(s) = line[pos..end].trim().parse::<usize>() {
                    serials.push(s);
                }
                pos += 5;
            }
            if serials.len() >= 2 {
                if let Some(&u) = serial_to_idx.get(&serials[0]) {
                    for &s2 in &serials[1..] {
                        if let Some(&v) = serial_to_idx.get(&s2) {
                            if u != v {
                                let pair = if u < v { (u, v) } else { (v, u) };
                                bond_pairs.insert(pair);
                            }
                        }
                    }
                }
            }
        }
    }

    if atoms.is_empty() {
        return Err(AtomMapError::Parse {
            format: "PDB".into(),
            message: "no ATOM/HETATM records found".into(),
        });
    }

    // If CONECT records are absent, infer covalent bonds from interatomic distances.
    if bond_pairs.is_empty() {
        let n = atoms.len();
        for i in 0..n {
            for j in (i + 1)..n {
                let d = dist3d(atoms[i].coords, atoms[j].coords);
                let max_d = atoms[i].element.covalent_radius()
                    + atoms[j].element.covalent_radius()
                    + 0.40;
                if d >= 0.4 && d <= max_d {
                    // Avoid spurious H-H bonds
                    if atoms[i].element.is_hydrogen() && atoms[j].element.is_hydrogen() {
                        continue;
                    }
                    bond_pairs.insert((i, j));
                }
            }
        }
    }

    let mut pairs_sorted: Vec<(usize, usize)> = bond_pairs.into_iter().collect();
    pairs_sorted.sort_unstable();
    let bonds: Vec<Bond> = pairs_sorted
        .into_iter()
        .enumerate()
        .map(|(idx, (u, v))| Bond {
            idx,
            u,
            v,
            order: BondOrder::Single,
            in_ring: false,
            is_aromatic: false,
            ring_sizes: Vec::new(),
        })
        .collect();

    Ok(Molecule::new(
        default_name.to_string(),
        atoms,
        bonds,
        BTreeMap::new(),
    ))
}

fn infer_element_from_pdb_name(name: &str) -> Option<Element> {
    let trimmed = name.trim_matches(|c: char| c.is_ascii_digit() || c == ' ');
    if trimmed.len() >= 2 {
        let two = &trimmed[0..2];
        if matches!(
            two.to_ascii_uppercase().as_str(),
            "CL" | "BR" | "SI" | "SE" | "NA" | "MG" | "ZN" | "FE" | "CA"
        ) {
            if let Some(e) = Element::from_symbol(two) {
                return Some(e);
            }
        }
    }
    if let Some(ch) = trimmed.chars().next() {
        Element::from_symbol(&ch.to_string())
    } else {
        None
    }
}

fn parse_pdb_charge(s: &str) -> i8 {
    let t = s.trim();
    if t.len() == 2 {
        let b = t.as_bytes();
        if b[0].is_ascii_digit() && (b[1] == b'+' || b[1] == b'-') {
            let mag = (b[0] - b'0') as i8;
            return if b[1] == b'+' { mag } else { -mag };
        }
        if b[1].is_ascii_digit() && (b[0] == b'+' || b[0] == b'-') {
            let mag = (b[1] - b'0') as i8;
            return if b[0] == b'+' { mag } else { -mag };
        }
    }
    0
}
