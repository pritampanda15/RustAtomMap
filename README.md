# RustAtomMap

**Fast 3D-aware McSplit MCS atom mapper, interactive RBFE perturbation studio, and optimal low-variance perturbation graph builder — built as the companion frontend to [RustFEP](https://github.com/pritampanda15/RustFEP).**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Rust](https://img.shields.io/badge/Rust-2021-orange.svg)](Cargo.toml)
[![Companion to RustFEP](https://img.shields.io/badge/Companion%20to-RustFEP-0071e3.svg)](https://github.com/pritampanda15/RustFEP)

---

## Why RustAtomMap?

Before launching a Relative Binding Free Energy (RBFE) campaign in **[RustFEP](https://github.com/pritampanda15/RustFEP)** / GROMACS / PMX on a congeneric series of 50–100 ligands, you must:
1. Compute all $N(N-1)/2$ Maximum Common Substructure (MCS) atom mappings while enforcing **zero ring-breaking**, **3D spatial overlap**, **tetrahedral chirality preservation**, and **minimal dummy atoms**.
2. Solve for an **optimal low-variance perturbation network** (maximum spanning tree + closed thermodynamic cycles, analogous to LOMAP / Kartograf / Hi-Map / DiffNet).

In Python (`RDKit` / `LOMAP` / `Kartograf`), this preprocessing step routinely consumes minutes to an hour. **RustAtomMap** replaces it with a pure-Rust, parallel **3D-aware McSplit branch-and-bound MCS solver** (`rayon`) paired with an **exact $O(N^2)$ Sherman-Morrison Laplacian pseudoinverse optimizer** (`petgraph`), finishing 100 ligands (4,950 pairs) in **~41 ms** and emitting files that plug straight into **RustFEP** and **PMX**.

```text
Ligands (.sdf / .mol2 / .pdb)
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ RustAtomMap: Parallel N(N-1)/2 3D-Aware McSplit MCS    │
│  • Ring-integrity (complete-rings-only, no ring break) │
│  • 3D spatial cutoff + Gaussian overlap (Kartograf)    │
│  • 3D tetrahedral chirality preservation               │
│  • Minimal dummies + exact 3D hydrogen pairing         │
└───────────────────────────┬────────────────────────────┘
                            ▼
┌────────────────────────────────────────────────────────┐
│ Optimal RBFE Perturbation Graph (petgraph + L^+)       │
│  • Kruskal MST + leaf cycle closure (min degree ≥ 2)   │
│  • Exact A-Optimal Tr(L^+) / D-Optimal / LOMAP / Radial│
│  • Charge-change avoidance & fundamental cycle basis   │
└───────────────────────────┬────────────────────────────┘
                            ▼
  pmx_mappings/*/pairs1.dat ──▶ pmx ligandHybrid ──▶ rustfep split-itp ──▶ rustfep run
  rustfep_edges.json / .csv ─────────────────────────────────────────────▶ rustfep network
  docs/index.html (Interactive Apple-HIG Perturbation Studio & RustFEP Pipeline UI)
```

---

## Interactive Perturbation Network Studio (Apple-HIG UI)

Every `rustatommap network --html <path>` run emits a zero-dependency, self-contained **interactive perturbation studio** (with a live pre-generated TYK2 benchmark demo included at [`docs/index.html`](docs/index.html)):

- **Interactive Perturbation Graph Canvas**: Drag any ligand node, scroll-zoom & pan, search ligands, switch edge metric badges (`Similarity`, `Dummies`, `Pred. σ`, `λ-Windows`), and toggle between **Light** and **Dark** appearance.
- **Side-by-Side 2D Core/Dummy Molecular Diff**: Projects all aligned 3D poses onto the series' shared principal plane via exact $3 \times 3$ Jacobi PCA so clicking any edge displays Ligand A and Ligand B in the **same orientation** — with mapped MCS core highlighted in green, element transmutations in blue, vanishing A dummies in red, and appearing B dummies in orange.
- **Fundamental Thermodynamic Cycle Highlighter**: Click any cycle pill to illuminate that exact closed loop on the network with animated flow.
- **"Feed into RustFEP" Interactive Pipeline Tab**: Generates edge-specific copy-ready commands (`rustatommap network` → `pmx ligandHybrid` → `rustfep split-itp` → `rustfep run` → `rustfep network`) plus one-click downloads of `rustfep_edges.json`, `rustfep_edges.csv`, `pairs1.dat`, and `network.dot`.

Open [`docs/index.html`](docs/index.html) locally in any browser (or enable GitHub Pages on `/docs`) to explore the 16-ligand Schrödinger TYK2 perturbation network interactively.

---

## How to Feed RustAtomMap Directly Into [RustFEP](https://github.com/pritampanda15/RustFEP)

**RustAtomMap** is designed as the zero-bottleneck upstream partner to **[RustFEP](https://github.com/pritampanda15/RustFEP)** — replacing slow Python `pmx atomMapping` + manual edge-list scripting with one sub-second command:

### Step 1 — Compute All-Pairs 3D MCS & Optimal RBFE Network (`rustatommap`)
```bash
rustatommap network benchmarks/tyk2_ligands.sdf \
    --strategy a-optimal \
    --redundancy 1.5 \
    --min-degree 2 \
    --out-dir campaign \
    --html campaign/report.html
```
This writes a RustFEP-ready campaign bundle in `campaign/`:
- `campaign/pmx_mappings/<ligA>__<ligB>/{pairs1.dat, pairs2.dat, score.dat}` — drop-in 1-based PMX atom mappings.
- `campaign/rustfep_edges.json` — JSON array matching `rustfep_core::network::PerturbationEdge` (`ligand_a`, `ligand_b`, `ddg_kcal`, `sigma_kcal`).
- `campaign/rustfep_edges.csv` — planned edges with predicted $\hat{\sigma}_{ij}$ and recommended RustFEP $\lambda$-window counts (`recommended_windows`).
- `campaign/rustfep_network.json` — full machine-readable manifest (atom mappings, dummy lists, fundamental cycles, A-optimal variance metrics).
- `campaign/report.html` — interactive perturbation studio UI.

### Step 2 — Build Hybrid Dual-Topology Systems (Skipping Slow `pmx atomMapping`)
In [`RustFEP/benchmarks/tyk2/run_tyk2_benchmark.py`](https://github.com/pritampanda15/RustFEP/blob/main/benchmarks/tyk2/run_tyk2_benchmark.py), replace the `pmx atomMapping` call with RustAtomMap's precomputed `pairs1.dat`:
```bash
pmx ligandHybrid \
    -i1 ligA_clean.pdb -i2 ligB_clean.pdb \
    -itp1 ligA_clean.itp -itp2 ligB_clean.itp \
    -pairs campaign/pmx_mappings/ligA__ligB/pairs1.dat \
    -oA mergedA.pdb -oB mergedB.pdb -oitp merged.itp
```

### Step 3 — Split Hybrid `.itp` & Run Closed-Loop Adaptive FEP in RustFEP
Use `rustfep split-itp` to split `A → B` into safe `A → I` and `I → B` legs (zero net-charge drift + hybrid exclusions), then run closed-loop adaptive or HREX FEP using RustAtomMap's `recommended_windows`:
```bash
rustfep split-itp merged.itp --out-dir edges/ligA__ligB/legs

rustfep run \
    --top edges/ligA__ligB/topol.top \
    --gro edges/ligA__ligB/start.gro \
    --workdir edges/ligA__ligB/fep_run \
    --mode adaptive \
    --pilot-windows 8 \
    --target-overlap 0.15 \
    --target-sigma 0.20
```

### Step 4 — Solve Global Weighted MLE & Thermodynamic Cycle Closures in RustFEP
Once `rustfep analyze` produces $\Delta\Delta G_{ij} \pm \sigma_{ij}$ for each edge in `campaign/rustfep_edges.json`, pass it directly to `rustfep network`:
```bash
rustfep network campaign/rustfep_edges.json \
    --cycle-threshold 1.0 \
    --anchor "ejm_42=-9.82" \
    --json campaign/mle_results.json
```

---

## Head-to-Head Benchmark vs. Python/RDKit

Measured via [`benchmarks/bench_vs_rdkit.py`](benchmarks/bench_vs_rdkit.py) comparing `rustatommap network` (all $N(N-1)/2$ 3D-aware McSplit mappings + LOMAP/Kartograf scoring + A-optimal perturbation network + RustFEP/PMX export) against Python `RDKit 2026.03.1` (`rdFMCS.FindMCS` with `ringMatchesRingOnly=True, completeRingsOnly=True` on heavy atoms alone):

| Dataset | Ligands | All Pairs $N(N-1)/2$ | Python / RDKit `rdFMCS` | **RustAtomMap** | Speedup | Planned Edges | Closed Cycles | Mean Core | Mean 3D RMSD | RMS Pred. $\sigma$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Schrödinger TYK2** *(real)* | 16 | 120 | 1.88 s | **3.14 ms** | **599×** | 24 | 9 | 21.1 heavy | 0.116 Å | 0.294 kcal/mol |
| **Congeneric Series-50** | 50 | 1,225 | 27.40 s* | **17.56 ms** | **1,561×** | 75 | 26 | 21.8 heavy | 0.147 Å | 0.257 kcal/mol |
| **Congeneric Series-100** | 100 | 4,950 | 126.51 s* | **41.15 ms** | **3,075×** | 150 | 51 | 22.4 heavy | 0.143 Å | 0.236 kcal/mol |

*\*RDKit timings for 50 and 100 ligands extrapolated from 200 pairs; RustAtomMap evaluated **all** $N(N-1)/2$ pairs plus graph optimization and file export, with 0 ring breaks, 0 chiral inversions, 0 charge-changing edges, and 0 unmapped edges.*

---

## Key Capabilities

1. **Chemical Perception & Multi-Format Parsing**: Multi-molecule **SDF/MOL** (V2000 & V3000, `M  CHG`, SD tags), **Tripos MOL2**, and **PDB** (`CONECT` + covalent-radius distance bond perception). Relevant small-ring perception (GF(2) independence) + Hückel $4n+2$ aromaticity (monocyclic & fused bicyclic) + 3D tetrahedral chirality perception.
2. **3D-Aware McSplit Branch-and-Bound MCS**: Bidirectional label-class partitioning (McCreesh et al., IJCAI 2017) with 3D-compatibility domain tightening, strict `complete_rings_only` (no ring breaking, clean fused-ring growth), 3D chirality preservation, and optimal minimum-3D-distance hydrogen pairing.
3. **Exact $O(N^2)$ A-Optimal / D-Optimal Perturbation Graph Builder**: Exact tree pseudoinverse $\Sigma = L^+ = -\frac{1}{2} J R J$ plus exact Sherman-Morrison rank-1 updates (verified to `< 1e-11` against direct Gauss-Jordan inversion) supporting `a-optimal`, `d-optimal`, `lomap`, and `radial` layouts.

---

## Quickstart

```bash
git clone https://github.com/pritampanda15/RustAtomMap.git
cd RustAtomMap
cargo test --workspace
cargo build --release

# Inspect a ligand series
./target/release/rustatommap inspect benchmarks/tyk2_ligands.sdf

# Build an A-optimal RBFE perturbation network + RustFEP bundle + interactive UI
./target/release/rustatommap network benchmarks/tyk2_ligands.sdf \
    --strategy a-optimal --redundancy 1.5 --min-degree 2 \
    --out-dir tyk2_campaign --html tyk2_campaign/report.html

# Pairwise 3D-aware atom mapping (PMX output)
./target/release/rustatommap map ligA.sdf ligB.sdf --pmx-dir edge_A_B/pmx --json edge_A_B/map.json

# Full N x N similarity matrix
./target/release/rustatommap matrix benchmarks/tyk2_ligands.sdf --csv sim_matrix.csv
```

---

## Repository Structure

```text
RustAtomMap/
├── Cargo.toml
├── docs/
│   └── index.html              # Live Apple-HIG Interactive Perturbation Studio (TYK2 demo)
├── crates/
│   ├── rustatommap-core/
│   │   └── src/
│   │       ├── mol.rs          # Molecule, Atom, Bond, Element, Ring, 3D geometry helpers
│   │       ├── perception.rs   # Relevant small rings (GF(2)), Hückel aromaticity, chirality
│   │       ├── parser/         # SDF (V2000/V3000), MOL2, and PDB parsers
│   │       ├── mcs.rs          # 3D-aware McSplit MCS + ring-integrity + chirality + H pairing
│   │       ├── scoring.rs      # LOMAP / Kartograf similarity & predicted edge sigma
│   │       ├── network.rs      # Rayon all-pairs + petgraph MST + Sherman-Morrison A/D-optimal graph + 2D PCA preview
│   │       ├── export.rs       # RustFEP JSON/CSV, PMX pairs.dat/score.dat, GraphViz DOT
│   │       └── report.rs       # Self-contained Apple-HIG interactive HTML5/SVG perturbation studio
│   └── rustatommap-cli/
│       └── src/main.rs         # `rustatommap` CLI (`map`, `network`, `matrix`, `inspect`)
└── benchmarks/
    ├── tyk2_ligands.sdf        # 16-ligand Schrödinger JACS TYK2 benchmark series (from RustFEP)
    └── bench_vs_rdkit.py       # Head-to-head benchmark vs Python/RDKit (16, 50, 100 ligands)
```
