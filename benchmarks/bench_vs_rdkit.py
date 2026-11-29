#!/usr/bin/env python3
"""Head-to-head benchmark: RustAtomMap (3D-aware McSplit + Rayon + A-Optimal petgraph)
vs Python/RDKit (`rdFMCS.FindMCS` with ringMatchesRingOnly + completeRingsOnly).

Tests:
  1. Real 16-ligand Schrödinger JACS TYK2 dataset (120 pairs)
  2. Generated 50-ligand 3D-aligned congeneric series (1,225 pairs)
  3. Generated 100-ligand 3D-aligned congeneric series (4,950 pairs)
"""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys
import time
from typing import List

from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

ROOT = pathlib.Path(__file__).resolve().parents[1]
RUST_BIN = ROOT / "target" / "release" / "rustatommap"
TYK2_SDF = ROOT / "benchmarks" / "tyk2_ligands.sdf"
OUT_DIR = ROOT / "benchmarks" / "out"


def build_congeneric_series_sdf(n_ligands: int, out_sdf: pathlib.Path) -> List[Chem.Mol]:
    """Generate a realistic 3D-aligned congeneric kinase-inhibitor series derived from
    the TYK2 2,6-dichlorophenyl-amide-pyridine-amide core with diverse R-groups
    (halogens, alkyls, cycloalkyls, heterocycles, alkoxy, cyano, sulfonamide-like)."""
    base_mols = [m for m in Chem.SDMolSupplier(str(TYK2_SDF), removeHs=False) if m is not None]
    # Use the 16 real TYK2 3D ligands + systematic R-group & scaffold-hop perturbations preserving 3D core
    # For N > 16, generate distinct chemical variants via RDKit core-constrained 3D embedding
    # onto the real TYK2 core so all N ligands are genuinely distinct molecules in aligned 3D space!
    template = base_mols[3]  # ejm_31 (core + methyl amide)
    core_query = Chem.MolFromSmarts("c1([F,Cl])cccc([F,Cl])c1C(=O)Nc2ccnc(NC(=O))c2")
    tmatch = template.GetSubstructMatch(core_query)
    tconf = template.GetConformer()

    r_groups = [
        "C", "CC", "CCC", "C(C)C", "C(C)(C)C", "CC(C)C", "CF", "C(F)F", "C(F)(F)F",
        "CO", "COC", "CCO", "CCOC", "CN", "CNC", "CN(C)C", "C#N", "CC#N", "CCl", "CBr",
        "C1CC1", "C1CCC1", "C1CCCC1", "C1CCCCC1", "C1CCOC1", "C1CCOCC1", "C1CCNCC1",
        "C1CC1F", "C1CC1Cl", "C1CC1C", "C1CC1C#N", "C1CC1OC", "C1CC1(F)F",
        "c1ccccc1", "c1ccncc1", "c1cccnc1", "c1cncnc1", "c1ccoc1", "c1ccsc1",
        "c1ccc(F)cc1", "c1ccc(Cl)cc1", "c1ccc(C)cc1", "c1ccc(OC)cc1", "c1ccc(C#N)cc1",
        "c1cc(F)ccc1", "c1cc(Cl)ccc1", "c1cc(C)ccc1", "c1cc(OC)ccc1", "c1cc(CF)ccc1",
        "Cc1ccccc1", "Cc1ccncc1", "Cc1ccoc1", "Cc1ccsc1", "Cc1ccc(F)cc1",
        "CC1CC1", "CC1CCC1", "CC1CCCC1", "CC1CCCCC1", "CC1CCOC1",
        "OC", "OCC", "OC(C)C", "OC1CC1", "OC1CCC1", "OC1CCCC1",
        "NC", "NCC", "NC(C)C", "NC1CC1", "NC1CCC1", "N(C)C", "N1CCCC1", "N1CCCCC1", "N1CCOCC1",
        "C(C)F", "C(C)O", "C(C)OC", "C(C)N", "C(C)C#N", "CC(F)F", "CC(F)(F)F",
        "c1c(F)cccc1F", "c1c(F)cc(F)cc1", "c1cc(F)c(F)cc1", "c1ccc(CF)cc1",
        "c1cc(C#N)ccc1", "c1ccc(O)cc1", "c1ccc(N)cc1", "c1ccc(Br)cc1",
        "C1(C)CC1", "C1(F)CC1", "C1(C)CCC1", "C1(C)CCCC1", "C1(O)CCC1", "C1(O)CCCC1",
        "CC(=O)C", "CC(=O)N", "CC(=O)OC", "CCS(=O)(=O)C", "CS(=O)(=O)C",
        "c1nccs1", "c1ncco1", "c1cn[nH]c1", "c1cc[nH]c1", "c1nc2ccccc2[nH]1",
    ]
    core_variants = [
        "Clc1cccc(Cl)c1C(=O)Nc1ccnc(NC(=O){R})c1",
        "Fc1cccc(Cl)c1C(=O)Nc1ccnc(NC(=O){R})c1",
        "Clc1ccc(F)c(Cl)c1C(=O)Nc1ccnc(NC(=O){R})c1",
        "Clc1ccc(C)c(Cl)c1C(=O)Nc1ccnc(NC(=O){R})c1",
        "Fc1cccc(F)c1C(=O)Nc1ccnc(NC(=O){R})c1",
    ]

    generated: List[Chem.Mol] = []
    for m in base_mols[:n_ligands]:
        generated.append(m)

    idx = 0
    for cv in core_variants:
        for rg in r_groups:
            if len(generated) >= n_ligands:
                break
            smi = cv.replace("{R}", rg)
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mol = Chem.AddHs(mol)
            match = mol.GetSubstructMatch(core_query)
            if not match or len(match) != len(tmatch):
                continue
            try:
                cmap = {ma: tconf.GetAtomPosition(ta) for ma, ta in zip(match, tmatch)}
                res = AllChem.EmbedMolecule(mol, coordMap=cmap, randomSeed=2026 + idx, maxAttempts=40)
                if res != 0:
                    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
                rmsd = AllChem.AlignMol(mol, template, atomMap=list(zip(match, tmatch)))
                if rmsd > 0.85:
                    continue
            except Exception:
                continue
            idx += 1
            mol.SetProp("_Name", f"lig_{len(generated)+1:03d}")
            generated.append(mol)
        if len(generated) >= n_ligands:
            break

    out_sdf.parent.mkdir(parents=True, exist_ok=True)
    w = Chem.SDWriter(str(out_sdf))
    for m in generated:
        w.write(m)
    w.close()
    return generated


def bench_rdkit_mcs(mols: List[Chem.Mol], sample_limit: int | None = None) -> tuple[float, int, float]:
    """Run standard Python/RDKit rdFMCS (ringMatchesRingOnly + completeRingsOnly, heavy atoms)
    as used in LOMAP/OpenFE Python workflows. If sample_limit is set, measures exact pairs up to
    sample_limit and reports both actual and extrapolated full N(N-1)/2 time."""
    heavy_mols = [Chem.RemoveHs(m) for m in mols]
    n = len(heavy_mols)
    all_pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    total_pairs = len(all_pairs)
    eval_pairs = all_pairs if sample_limit is None else all_pairs[:sample_limit]

    t0 = time.perf_counter()
    total_mcs_atoms = 0
    for i, j in eval_pairs:
        res = rdFMCS.FindMCS(
            [heavy_mols[i], heavy_mols[j]],
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            atomCompare=rdFMCS.AtomCompare.CompareAnyHeavyAtom,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            timeout=5,
        )
        total_mcs_atoms += res.numAtoms
    elapsed = time.perf_counter() - t0
    est_full = elapsed * (total_pairs / len(eval_pairs))
    mean_mcs = total_mcs_atoms / max(1, len(eval_pairs))
    return est_full, len(eval_pairs), mean_mcs


def bench_rustatommap(sdf_path: pathlib.Path, out_dir: pathlib.Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    proc = subprocess.run(
        [
            str(RUST_BIN),
            "network",
            str(sdf_path),
            "--strategy",
            "a-optimal",
            "--redundancy",
            "1.5",
            "--out-dir",
            str(out_dir),
            "--html",
            str(out_dir / "report.html"),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    wall_ms = (time.perf_counter() - t0) * 1000.0
    net = json.loads((out_dir / "rustfep_network.json").read_text())
    net["wall_ms"] = wall_ms
    return net


def main():
    if not RUST_BIN.is_file():
        print(f"ERROR: build release binary first: {RUST_BIN}", file=sys.stderr)
        sys.exit(1)

    datasets = [
        ("TYK2 (16 ligs)", 16, TYK2_SDF, None),
        ("Series-50 (50 ligs)", 50, OUT_DIR / "series_50.sdf", 200),
        ("Series-100 (100 ligs)", 100, OUT_DIR / "series_100.sdf", 200),
    ]

    print(f"{'Dataset':<22} {'Pairs':>6} {'RDKit (s)':>11} {'RustAtomMap (ms)':>17} {'Speedup':>10} {'Edges':>6} {'Cycles':>7} {'RMS σ':>8}")
    print("-" * 96)

    for label, n, sdf_path, rdkit_sample in datasets:
        if n == 16:
            mols = [m for m in Chem.SDMolSupplier(str(TYK2_SDF), removeHs=False) if m is not None]
        else:
            mols = build_congeneric_series_sdf(n, sdf_path)
        n_pairs = len(mols) * (len(mols) - 1) // 2

        rdkit_s, evaluated, _ = bench_rdkit_mcs(mols, sample_limit=rdkit_sample)
        rust_net = bench_rustatommap(sdf_path, OUT_DIR / f"bench_{n}")
        m = rust_net["metrics"]
        rust_ms = m["mcs_elapsed_ms"] + m["network_elapsed_ms"]
        speedup = (rdkit_s * 1000.0) / max(rust_ms, 1e-6)
        suffix = "*" if rdkit_sample is not None else ""

        print(
            f"{label:<22} {n_pairs:>6} {rdkit_s:>10.2f}{suffix} {rust_ms:>14.2f} ms {speedup:>9.1f}x "
            f"{m['n_edges']:>6} {m['n_fundamental_cycles']:>7} {m['rms_predicted_ligand_sigma_kcal']:>8.3f}"
        )

    print("\n* RDKit time for 50 & 100 ligands extrapolated from 200 pairs; RustAtomMap ran ALL N(N-1)/2 pairs + A-optimal network + PMX/RustFEP export.")


if __name__ == "__main__":
    main()
