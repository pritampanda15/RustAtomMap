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

## Live Online Studio (Zero-Install WebAssembly on GitHub Pages)

**[RustAtomMap Studio](https://pritampanda15.github.io/RustAtomMap/)** runs the real Rust 3D-aware McSplit + A-Optimal Perturbation Graph engine **100% client-side in WebAssembly** (`crates/rustatommap-wasm` → `docs/pkg`, 339 KB optimized `.wasm` binary) — **zero uploads, zero server, zero installation**:

- **Drag & Drop Your Own Ligands Live**: Drop any multi-ligand `.sdf`, `.mol2`, or individual `.pdb` / `.mol` files directly onto the page (or click **Load TYK2 Sample**).
- **Real-Time Strategy & Parameter Tuning**: Switch between `A-Optimal (Tr L⁺)`, `D-Optimal`, `LOMAP`, and `Radial`, adjust edge redundancy (`1.0×`–`2.5×`), 3D distance cutoff (`0.8–2.0 Å` or `2D Only`), element policy, ring-integrity, and chirality preservation — and re-solve live in milliseconds.
- **Interactive Apple-HIG Perturbation Graph**: Drag ligand nodes, scroll-zoom & pan, search ligands, switch edge labels (`Similarity`, `Dummies`, `Pred. σ`, `λ-Windows`), toggle **Light / Dark** mode, and click any **Fundamental Cycle** pill to animate that closed thermodynamic loop.
- **Side-by-Side 2D Core/Dummy Molecular Diff**: Projects all aligned 3D poses onto the series' shared principal plane via exact $3 \times 3$ Jacobi PCA so clicking any edge displays Ligand A and Ligand B in the **same orientation** — with mapped MCS core in green, element transmutations in blue, vanishing A dummies in red, and appearing B dummies in orange.
- **One-Click RustFEP Campaign Download**: Click **Download RustFEP Bundle** (`setup_rustfep_campaign.sh`) to materialize every edge's `pmx_mappings/<ligA>__<ligB>/{pairs1.dat, pairs2.dat, score.dat}` plus `rustfep_edges.json` and `rustfep_edges.csv` locally — without even installing Rust.

> **Run locally:** `python3 -m http.server 8080 --directory docs` and open `http://localhost:8080`.  
> **GitHub Pages:** `.github/workflows/pages.yml` automatically compiles `crates/rustatommap-wasm` and deploys `docs/` on every push to `main` (in GitHub repo **Settings → Pages**, set **Source** to *GitHub Actions* or *Deploy from branch `main` `/docs`*).  
> **CLI users** running `rustatommap network my_series.sdf --html report.html` also get the exact same Apple-HIG interactive report as a single self-contained file.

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
├── .github/workflows/pages.yml # Automated WASM build & GitHub Pages deployment
├── docs/
│   ├── index.html              # Live Apple-HIG Drag-and-Drop WebAssembly Studio
│   ├── pkg/                    # Compiled rustatommap-wasm WebAssembly bundle (339 KB)
│   └── samples/tyk2_ligands.sdf
├── crates/
│   ├── rustatommap-core/       # Pure-Rust, WASM-compatible 3D MCS & A-Optimal graph engine
│   ├── rustatommap-cli/        # Native Rayon-parallel HPC CLI (`rustatommap`)
│   └── rustatommap-wasm/       # wasm-bindgen crate powering the live GitHub Pages Studio
└── benchmarks/
    ├── tyk2_ligands.sdf        # 16-ligand Schrödinger JACS TYK2 benchmark series (from RustFEP)
    └── bench_vs_rdkit.py       # Head-to-head benchmark vs Python/RDKit (16, 50, 100 ligands)
```
