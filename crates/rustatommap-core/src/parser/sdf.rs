//! MDL SDF / MOL parser supporting both V2000 and V3000 records, formal charges
//! (`M  CHG` and atom-line charge codes), stereochemistry flags, and SD data properties.

use std::collections::BTreeMap;

use crate::error::{AtomMapError, Result};
use crate::mol::{Atom, Bond, BondOrder, Element, Hybridization, Molecule};

/// Parse one or more molecules from an SDF or MOL text buffer.
pub fn parse_sdf_str(content: &str, default_name: &str) -> Result<Vec<Molecule>> {
    let mut molecules = Vec::new();
    let mut lines: Vec<&str> = Vec::new();
    let mut record_idx = 0usize;

    for raw_line in content.lines() {
        let line = raw_line.trim_end_matches('\r');
        if line.trim() == "$$$$" {
            if lines.iter().any(|l| !l.trim().is_empty()) {
                record_idx += 1;
                let fallback = format!("{}_{}", default_name, record_idx);
                molecules.push(parse_single_sdf_record(&lines, &fallback)?);
            }
            lines.clear();
        } else {
            lines.push(line);
        }
    }

    // Handle single .mol or SDF missing trailing $$$$
    if lines.iter().any(|l| !l.trim().is_empty()) {
        let fallback = if record_idx == 0 {
            default_name.to_string()
        } else {
            format!("{}_{}", default_name, record_idx + 1)
        };
        molecules.push(parse_single_sdf_record(&lines, &fallback)?);
    }

    Ok(molecules)
}

fn parse_single_sdf_record(lines: &[&str], fallback_name: &str) -> Result<Molecule> {
    if lines.len() < 4 {
        return Err(AtomMapError::Parse {
            format: "SDF".into(),
            message: format!("record too short ({} lines)", lines.len()),
        });
    }

    let raw_title = lines[0].trim();
    let mut name = if raw_title.is_empty() {
        fallback_name.to_string()
    } else {
        raw_title.to_string()
    };

    let counts_line = lines[3];
    let (mut atoms, mut bonds, next_idx) = if counts_line.contains("V3000") {
        parse_v3000_block(lines, 4)?
    } else {
        parse_v2000_block(lines, counts_line)?
    };

    // Parse SD data tags (> <PROP_NAME>) after M  END
    let mut properties = BTreeMap::new();
    let mut i = next_idx;
    while i < lines.len() {
        let l = lines[i].trim();
        if l.starts_with('>') {
            if let (Some(open), Some(close)) = (l.find('<'), l.rfind('>')) {
                if close > open + 1 {
                    let key = l[open + 1..close].trim().to_string();
                    i += 1;
                    let mut val_lines = Vec::new();
                    while i < lines.len() && !lines[i].trim().is_empty() {
                        val_lines.push(lines[i].trim());
                        i += 1;
                    }
                    let val = val_lines.join("\n");
                    if name == fallback_name
                        && (key.eq_ignore_ascii_case("title")
                            || key.eq_ignore_ascii_case("name")
                            || key.eq_ignore_ascii_case("s_m_title"))
                        && !val.is_empty()
                    {
                        name = val.clone();
                    }
                    properties.insert(key, val);
                    continue;
                }
            }
        }
        i += 1;
    }

    // Assign clean default atom names (e.g. C1, N2, Cl3)
    let mut elem_counts: BTreeMap<u8, usize> = BTreeMap::new();
    for a in &mut atoms {
        if a.name.is_empty() {
            let c = elem_counts.entry(a.element.0).or_insert(0);
            *c += 1;
            a.name = format!("{}{}", a.element.symbol(), *c);
        }
    }

    // Re-index bonds cleanly
    for (idx, b) in bonds.iter_mut().enumerate() {
        b.idx = idx;
    }

    Ok(Molecule::new(name, atoms, bonds, properties))
}

fn parse_v2000_block(lines: &[&str], counts_line: &str) -> Result<(Vec<Atom>, Vec<Bond>, usize)> {
    // Fixed-width columns 0..3 = n_atoms, 3..6 = n_bonds, with whitespace fallback
    let (n_atoms, n_bonds) = if counts_line.len() >= 6 {
        let na = counts_line[0..3].trim().parse::<usize>();
        let nb = counts_line[3..6].trim().parse::<usize>();
        match (na, nb) {
            (Ok(a), Ok(b)) => (a, b),
            _ => {
                let toks: Vec<&str> = counts_line.split_whitespace().collect();
                if toks.len() < 2 {
                    return Err(AtomMapError::Parse {
                        format: "SDF-V2000".into(),
                        message: format!("invalid counts line: '{}'", counts_line),
                    });
                }
                (
                    toks[0].parse().map_err(|_| AtomMapError::Parse {
                        format: "SDF-V2000".into(),
                        message: format!("bad atom count in '{}'", counts_line),
                    })?,
                    toks[1].parse().map_err(|_| AtomMapError::Parse {
                        format: "SDF-V2000".into(),
                        message: format!("bad bond count in '{}'", counts_line),
                    })?,
                )
            }
        }
    } else {
        return Err(AtomMapError::Parse {
            format: "SDF-V2000".into(),
            message: format!("counts line too short: '{}'", counts_line),
        });
    };

    if lines.len() < 4 + n_atoms + n_bonds {
        return Err(AtomMapError::Parse {
            format: "SDF-V2000".into(),
            message: format!(
                "expected at least {} lines for {} atoms and {} bonds, got {}",
                4 + n_atoms + n_bonds,
                n_atoms,
                n_bonds,
                lines.len()
            ),
        });
    }

    let mut atoms = Vec::with_capacity(n_atoms);
    for idx in 0..n_atoms {
        let line = lines[4 + idx];
        let (x, y, z, sym, chg_code, stereo_parity) = parse_v2000_atom_line(line)?;
        let element = Element::from_symbol(&sym).ok_or_else(|| AtomMapError::Parse {
            format: "SDF-V2000".into(),
            message: format!("unknown element '{}' on atom {}", sym, idx + 1),
        })?;
        let formal_charge = match chg_code {
            1 => 3,
            2 => 2,
            3 => 1,
            5 => -1,
            6 => -2,
            7 => -3,
            _ => 0,
        };
        atoms.push(Atom {
            idx,
            name: String::new(),
            element,
            coords: [x, y, z],
            formal_charge,
            is_aromatic: false,
            in_ring: false,
            ring_sizes: Vec::new(),
            hybridization: Hybridization::Other,
            is_chiral_center: false,
            sdf_stereo_parity: stereo_parity,
        });
    }

    let mut bonds = Vec::with_capacity(n_bonds);
    for bidx in 0..n_bonds {
        let line = lines[4 + n_atoms + bidx];
        let (a1, a2, order_code) = parse_v2000_bond_line(line)?;
        if a1 == 0 || a2 == 0 || a1 > n_atoms || a2 > n_atoms {
            return Err(AtomMapError::Parse {
                format: "SDF-V2000".into(),
                message: format!("bond atom index out of bounds: {} - {}", a1, a2),
            });
        }
        let order = match order_code {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            4 => BondOrder::Aromatic,
            _ => BondOrder::Other,
        };
        bonds.push(Bond {
            idx: bidx,
            u: a1 - 1,
            v: a2 - 1,
            order,
            in_ring: false,
            is_aromatic: order == BondOrder::Aromatic,
            ring_sizes: Vec::new(),
        });
    }

    // Parse M  CHG and M  END lines
    let mut i = 4 + n_atoms + n_bonds;
    let mut seen_m_chg = false;
    while i < lines.len() {
        let l = lines[i];
        if let Some(rest) = l.strip_prefix("M  CHG") {
            // Per MDL spec, M  CHG overrides atom-block charge codes
            if !seen_m_chg {
                for a in &mut atoms {
                    a.formal_charge = 0;
                }
                seen_m_chg = true;
            }
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if let Ok(cnt) = toks.first().copied().unwrap_or("0").parse::<usize>() {
                for k in 0..cnt {
                    let ai_idx = 1 + 2 * k;
                    let q_idx = 2 + 2 * k;
                    if q_idx < toks.len() {
                        if let (Ok(ai), Ok(q)) =
                            (toks[ai_idx].parse::<usize>(), toks[q_idx].parse::<i8>())
                        {
                            if ai >= 1 && ai <= atoms.len() {
                                atoms[ai - 1].formal_charge = q;
                            }
                        }
                    }
                }
            }
        } else if l.starts_with("M  END") {
            i += 1;
            break;
        }
        i += 1;
    }

    Ok((atoms, bonds, i))
}

fn parse_v2000_atom_line(line: &str) -> Result<(f64, f64, f64, String, u8, u8)> {
    // Standard fixed-width V2000:
    // 0..10 x, 10..20 y, 20..30 z, 31..34 symbol, 36..39 charge, 39..42 stereo parity
    if line.len() >= 34 {
        let fx = line[0..10].trim().parse::<f64>();
        let fy = line[10..20].trim().parse::<f64>();
        let fz = line[20..30].trim().parse::<f64>();
        let sym = line[31..34.min(line.len())].trim().to_string();
        if let (Ok(x), Ok(y), Ok(z)) = (fx, fy, fz) {
            if !sym.is_empty() {
                let chg = if line.len() >= 39 {
                    line[36..39].trim().parse::<u8>().unwrap_or(0)
                } else {
                    0
                };
                let parity = if line.len() >= 42 {
                    line[39..42].trim().parse::<u8>().unwrap_or(0)
                } else {
                    0
                };
                return Ok((x, y, z, sym, chg, parity));
            }
        }
    }
    // Whitespace fallback
    let toks: Vec<&str> = line.split_whitespace().collect();
    if toks.len() < 4 {
        return Err(AtomMapError::Parse {
            format: "SDF-V2000".into(),
            message: format!("malformed atom line: '{}'", line),
        });
    }
    let x = toks[0].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad x coord in '{}'", line),
    })?;
    let y = toks[1].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad y coord in '{}'", line),
    })?;
    let z = toks[2].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad z coord in '{}'", line),
    })?;
    let sym = toks[3].to_string();
    let chg = toks.get(5).and_then(|s| s.parse().ok()).unwrap_or(0);
    let parity = toks.get(6).and_then(|s| s.parse().ok()).unwrap_or(0);
    Ok((x, y, z, sym, chg, parity))
}

fn parse_v2000_bond_line(line: &str) -> Result<(usize, usize, u8)> {
    if line.len() >= 9 {
        let a1 = line[0..3].trim().parse::<usize>();
        let a2 = line[3..6].trim().parse::<usize>();
        let bo = line[6..9].trim().parse::<u8>();
        if let (Ok(u), Ok(v), Ok(o)) = (a1, a2, bo) {
            return Ok((u, v, o));
        }
    }
    let toks: Vec<&str> = line.split_whitespace().collect();
    if toks.len() < 3 {
        return Err(AtomMapError::Parse {
            format: "SDF-V2000".into(),
            message: format!("malformed bond line: '{}'", line),
        });
    }
    let u = toks[0].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad bond a1 in '{}'", line),
    })?;
    let v = toks[1].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad bond a2 in '{}'", line),
    })?;
    let o = toks[2].parse().map_err(|_| AtomMapError::Parse {
        format: "SDF-V2000".into(),
        message: format!("bad bond order in '{}'", line),
    })?;
    Ok((u, v, o))
}

fn parse_v3000_block(lines: &[&str], start: usize) -> Result<(Vec<Atom>, Vec<Bond>, usize)> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut id_to_idx: BTreeMap<usize, usize> = BTreeMap::new();
    let mut in_atom = false;
    let mut in_bond = false;
    let mut i = start;

    while i < lines.len() {
        let l = lines[i].trim();
        if l.starts_with("M  END") {
            i += 1;
            break;
        }
        if let Some(rest) = l.strip_prefix("M  V30") {
            let body = rest.trim();
            if body == "BEGIN ATOM" {
                in_atom = true;
                i += 1;
                continue;
            } else if body == "END ATOM" {
                in_atom = false;
                i += 1;
                continue;
            } else if body == "BEGIN BOND" {
                in_bond = true;
                i += 1;
                continue;
            } else if body == "END BOND" {
                in_bond = false;
                i += 1;
                continue;
            }

            if in_atom {
                let toks: Vec<&str> = body.split_whitespace().collect();
                if toks.len() >= 5 {
                    let atom_id: usize = toks[0].parse().map_err(|_| AtomMapError::Parse {
                        format: "SDF-V3000".into(),
                        message: format!("bad V3000 atom id: '{}'", body),
                    })?;
                    let sym = toks[1];
                    let x: f64 = toks[2].parse().unwrap_or(0.0);
                    let y: f64 = toks[3].parse().unwrap_or(0.0);
                    let z: f64 = toks[4].parse().unwrap_or(0.0);
                    let mut formal_charge: i8 = 0;
                    let mut stereo_parity: u8 = 0;
                    for tok in &toks[5..] {
                        if let Some(v) = tok.strip_prefix("CHG=") {
                            formal_charge = v.parse().unwrap_or(0);
                        } else if let Some(v) = tok.strip_prefix("CFG=") {
                            stereo_parity = v.parse().unwrap_or(0);
                        }
                    }
                    let element = Element::from_symbol(sym).ok_or_else(|| AtomMapError::Parse {
                        format: "SDF-V3000".into(),
                        message: format!("unknown element '{}' in V3000", sym),
                    })?;
                    let idx = atoms.len();
                    id_to_idx.insert(atom_id, idx);
                    atoms.push(Atom {
                        idx,
                        name: String::new(),
                        element,
                        coords: [x, y, z],
                        formal_charge,
                        is_aromatic: false,
                        in_ring: false,
                        ring_sizes: Vec::new(),
                        hybridization: Hybridization::Other,
                        is_chiral_center: false,
                        sdf_stereo_parity: stereo_parity,
                    });
                }
            } else if in_bond {
                let toks: Vec<&str> = body.split_whitespace().collect();
                if toks.len() >= 4 {
                    let order_code: u8 = toks[1].parse().unwrap_or(1);
                    let a1_id: usize = toks[2].parse().unwrap_or(0);
                    let a2_id: usize = toks[3].parse().unwrap_or(0);
                    if let (Some(&u), Some(&v)) = (id_to_idx.get(&a1_id), id_to_idx.get(&a2_id)) {
                        let order = match order_code {
                            1 => BondOrder::Single,
                            2 => BondOrder::Double,
                            3 => BondOrder::Triple,
                            4 => BondOrder::Aromatic,
                            _ => BondOrder::Other,
                        };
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
            }
        }
        i += 1;
    }

    Ok((atoms, bonds, i))
}
