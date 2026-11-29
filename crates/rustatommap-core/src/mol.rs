//! Core molecular graph representation with 3D coordinates, ring membership,
//! aromaticity, hybridization, and tetrahedral chirality metadata.

use std::collections::BTreeMap;
use serde::{Deserialize, Serialize};

/// Chemical element identified by atomic number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct Element(pub u8);

impl Element {
    pub const H: Element = Element(1);
    pub const B: Element = Element(5);
    pub const C: Element = Element(6);
    pub const N: Element = Element(7);
    pub const O: Element = Element(8);
    pub const F: Element = Element(9);
    pub const SI: Element = Element(14);
    pub const P: Element = Element(15);
    pub const S: Element = Element(16);
    pub const CL: Element = Element(17);
    pub const BR: Element = Element(35);
    pub const I: Element = Element(53);

    pub fn from_symbol(raw: &str) -> Option<Self> {
        let s = raw.trim();
        if s.is_empty() {
            return None;
        }
        // Normalize case: first char upper, rest lower
        let mut chars = s.chars();
        let first = chars.next()?.to_ascii_uppercase();
        let rest: String = chars.map(|c| c.to_ascii_lowercase()).collect();
        let norm = format!("{}{}", first, rest);
        let z = match norm.as_str() {
            "H" | "D" | "T" => 1,
            "He" => 2,
            "Li" => 3,
            "Be" => 4,
            "B" => 5,
            "C" => 6,
            "N" => 7,
            "O" => 8,
            "F" => 9,
            "Ne" => 10,
            "Na" => 11,
            "Mg" => 12,
            "Al" => 13,
            "Si" => 14,
            "P" => 15,
            "S" => 16,
            "Cl" => 17,
            "Ar" => 18,
            "K" => 19,
            "Ca" => 20,
            "Ti" => 22,
            "V" => 23,
            "Cr" => 24,
            "Mn" => 25,
            "Fe" => 26,
            "Co" => 27,
            "Ni" => 28,
            "Cu" => 29,
            "Zn" => 30,
            "Ga" => 31,
            "Ge" => 32,
            "As" => 33,
            "Se" => 34,
            "Br" => 35,
            "Kr" => 36,
            "Rb" => 37,
            "Sr" => 38,
            "Mo" => 42,
            "Ru" => 44,
            "Rh" => 45,
            "Pd" => 46,
            "Ag" => 47,
            "Cd" => 48,
            "Sn" => 50,
            "Sb" => 51,
            "Te" => 52,
            "I" => 53,
            "Xe" => 54,
            "Cs" => 55,
            "Ba" => 56,
            "Pt" => 78,
            "Au" => 79,
            "Hg" => 80,
            "Pb" => 82,
            "Bi" => 83,
            _ => return None,
        };
        Some(Element(z))
    }

    pub fn symbol(self) -> &'static str {
        match self.0 {
            1 => "H",
            2 => "He",
            3 => "Li",
            4 => "Be",
            5 => "B",
            6 => "C",
            7 => "N",
            8 => "O",
            9 => "F",
            10 => "Ne",
            11 => "Na",
            12 => "Mg",
            13 => "Al",
            14 => "Si",
            15 => "P",
            16 => "S",
            17 => "Cl",
            18 => "Ar",
            19 => "K",
            20 => "Ca",
            22 => "Ti",
            23 => "V",
            24 => "Cr",
            25 => "Mn",
            26 => "Fe",
            27 => "Co",
            28 => "Ni",
            29 => "Cu",
            30 => "Zn",
            31 => "Ga",
            32 => "Ge",
            33 => "As",
            34 => "Se",
            35 => "Br",
            36 => "Kr",
            37 => "Rb",
            38 => "Sr",
            42 => "Mo",
            44 => "Ru",
            45 => "Rh",
            46 => "Pd",
            47 => "Ag",
            48 => "Cd",
            50 => "Sn",
            51 => "Sb",
            52 => "Te",
            53 => "I",
            54 => "Xe",
            55 => "Cs",
            56 => "Ba",
            78 => "Pt",
            79 => "Au",
            80 => "Hg",
            82 => "Pb",
            83 => "Bi",
            _ => "X",
        }
    }

    #[inline]
    pub fn is_hydrogen(self) -> bool {
        self.0 == 1
    }

    #[inline]
    pub fn is_heavy(self) -> bool {
        self.0 > 1
    }

    #[inline]
    pub fn is_halogen(self) -> bool {
        matches!(self.0, 9 | 17 | 35 | 53)
    }

    /// Covalent radius in Angstroms (Cordero et al., 2008) for PDB bond perception.
    pub fn covalent_radius(self) -> f64 {
        match self.0 {
            1 => 0.31,
            5 => 0.84,
            6 => 0.76,
            7 => 0.71,
            8 => 0.66,
            9 => 0.57,
            14 => 1.11,
            15 => 1.07,
            16 => 1.05,
            17 => 1.02,
            34 => 1.20,
            35 => 1.20,
            53 => 1.39,
            _ => 1.25,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
    Aromatic,
    Other,
}

impl BondOrder {
    pub fn numeric(self) -> f64 {
        match self {
            BondOrder::Single => 1.0,
            BondOrder::Double => 2.0,
            BondOrder::Triple => 3.0,
            BondOrder::Aromatic => 1.5,
            BondOrder::Other => 1.0,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Hybridization {
    Sp,
    Sp2,
    Sp3,
    Aromatic,
    Other,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Atom {
    /// 0-based atom index in the molecule.
    pub idx: usize,
    /// Optional atom name (e.g. from PDB/MOL2, or generated like `C1`).
    pub name: String,
    pub element: Element,
    /// 3D Cartesian coordinates in Angstroms.
    pub coords: [f64; 3],
    pub formal_charge: i8,
    /// Perceived chemical properties (populated by `perception::perceive_molecule`).
    pub is_aromatic: bool,
    pub in_ring: bool,
    /// Sorted unique sizes of SSSR/fundamental rings containing this atom.
    pub ring_sizes: Vec<usize>,
    pub hybridization: Hybridization,
    /// True if this heavy atom is a tetrahedral stereocenter (4 neighbors, non-coplanar,
    /// with at least 3 distinct heavy/topological substituents or explicit 3D tetrahedral geometry).
    pub is_chiral_center: bool,
    /// Optional MDL parity from SDF file (0=none, 1=odd, 2=even, 3=either).
    pub sdf_stereo_parity: u8,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Bond {
    pub idx: usize,
    pub u: usize,
    pub v: usize,
    pub order: BondOrder,
    pub in_ring: bool,
    pub is_aromatic: bool,
    pub ring_sizes: Vec<usize>,
}

/// An elementary ring (cycle in the molecular graph).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Ring {
    /// Ordered cycle of atom indices.
    pub atoms: Vec<usize>,
    /// Bond indices belonging to this ring.
    pub bonds: Vec<usize>,
    pub is_aromatic: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Molecule {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
    /// Smallest Set of Smallest Rings (SSSR) / fundamental small rings (size <= 12).
    pub rings: Vec<Ring>,
    /// Adjacency list: `adj[u]` holds `(neighbor_atom_idx, bond_idx)`.
    pub adj: Vec<Vec<(usize, usize)>>,
    /// Arbitrary metadata properties (e.g., SDF data block tags like `r_exp_dg`).
    pub properties: BTreeMap<String, String>,
    /// Whether the molecule carries non-degenerate 3D coordinates.
    pub has_3d: bool,
}

impl Molecule {
    pub fn new(
        name: String,
        atoms: Vec<Atom>,
        bonds: Vec<Bond>,
        properties: BTreeMap<String, String>,
    ) -> Self {
        let n = atoms.len();
        let mut adj = vec![Vec::new(); n];
        for b in &bonds {
            if b.u < n && b.v < n {
                adj[b.u].push((b.v, b.idx));
                adj[b.v].push((b.u, b.idx));
            }
        }
        let has_3d = detect_has_3d(&atoms);
        let mut mol = Self {
            name,
            atoms,
            bonds,
            rings: Vec::new(),
            adj,
            properties,
            has_3d,
        };
        crate::perception::perceive_molecule(&mut mol);
        mol
    }

    pub fn num_atoms(&self) -> usize {
        self.atoms.len()
    }

    pub fn num_heavy_atoms(&self) -> usize {
        self.atoms.iter().filter(|a| a.element.is_heavy()).count()
    }

    pub fn heavy_atom_indices(&self) -> Vec<usize> {
        self.atoms
            .iter()
            .filter(|a| a.element.is_heavy())
            .map(|a| a.idx)
            .collect()
    }

    pub fn net_formal_charge(&self) -> i32 {
        self.atoms.iter().map(|a| a.formal_charge as i32).sum()
    }

    /// Find bond index between atoms `u` and `v`, if any.
    #[inline]
    pub fn bond_between(&self, u: usize, v: usize) -> Option<usize> {
        self.adj[u]
            .iter()
            .find(|&&(nbr, _)| nbr == v)
            .map(|&(_, bidx)| bidx)
    }

    /// Heavy-atom neighbors of atom `u`.
    pub fn heavy_neighbors(&self, u: usize) -> Vec<usize> {
        self.adj[u]
            .iter()
            .map(|&(nbr, _)| nbr)
            .filter(|&nbr| self.atoms[nbr].element.is_heavy())
            .collect()
    }

    /// Hydrogen neighbors of atom `u`.
    pub fn hydrogen_neighbors(&self, u: usize) -> Vec<usize> {
        self.adj[u]
            .iter()
            .map(|&(nbr, _)| nbr)
            .filter(|&nbr| self.atoms[nbr].element.is_hydrogen())
            .collect()
    }

    /// Molecular formula (Hill system: C first, H second, then alphabetical).
    pub fn formula(&self) -> String {
        let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        for a in &self.atoms {
            *counts.entry(a.element.symbol()).or_insert(0) += 1;
        }
        let mut out = String::new();
        if let Some(c) = counts.remove("C") {
            out.push('C');
            if c > 1 {
                out.push_str(&c.to_string());
            }
            if let Some(h) = counts.remove("H") {
                out.push('H');
                if h > 1 {
                    out.push_str(&h.to_string());
                }
            }
        }
        for (sym, cnt) in counts {
            out.push_str(sym);
            if cnt > 1 {
                out.push_str(&cnt.to_string());
            }
        }
        out
    }

    /// Geometric centroid of heavy atoms.
    pub fn heavy_centroid(&self) -> [f64; 3] {
        let mut sum = [0.0; 3];
        let mut count = 0usize;
        for a in &self.atoms {
            if a.element.is_heavy() {
                sum[0] += a.coords[0];
                sum[1] += a.coords[1];
                sum[2] += a.coords[2];
                count += 1;
            }
        }
        if count == 0 {
            return [0.0; 3];
        }
        let inv = 1.0 / count as f64;
        [sum[0] * inv, sum[1] * inv, sum[2] * inv]
    }
}

/// Squared Euclidean distance between two 3D points.
#[inline]
pub fn dist3d_sq(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

/// Euclidean distance between two 3D points in Angstroms.
#[inline]
pub fn dist3d(a: [f64; 3], b: [f64; 3]) -> f64 {
    dist3d_sq(a, b).sqrt()
}

/// Signed tetrahedral volume determinant for center `c` and 4 neighbors `[p0, p1, p2, p3]`:
/// `det([p1 - p0, p2 - p0, p3 - p0])` — or equivalently using vectors from center `c`:
/// positive / negative sign encodes 3D handedness (chirality).
#[inline]
pub fn signed_tetrahedral_volume(p0: [f64; 3], p1: [f64; 3], p2: [f64; 3], p3: [f64; 3]) -> f64 {
    let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
    let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
    let c = [p3[0] - p0[0], p3[1] - p0[1], p3[2] - p0[2]];
    a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn detect_has_3d(atoms: &[Atom]) -> bool {
    if atoms.len() < 2 {
        return false;
    }
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    let mut spread_sq = 0.0_f64;
    let p0 = atoms[0].coords;
    for a in atoms {
        z_min = z_min.min(a.coords[2]);
        z_max = z_max.max(a.coords[2]);
        spread_sq = spread_sq.max(dist3d_sq(p0, a.coords));
    }
    // Non-degenerate coordinates (allow planar 3D molecules too as long as not all zero,
    // and prefer z-spread > 1e-4 or significant 3D extent).
    spread_sq > 1e-4 && (z_max - z_min > 1e-4 || spread_sq > 1.0)
}
