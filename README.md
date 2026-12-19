# hMPV Pre-F × I53-50 60-mer Self-Assembling Nanoparticle Vaccine Design

> 🌐 **Language**: **English** | [简体中文](README.zh-CN.md)  
> 📂 **Computational Protein & Vaccine Design Portfolio (`Rainbow-Maidang`)**: [1. Thermostability Pipeline](https://github.com/Rainbow-Maidang/ProteinMPNN-Stability-Pipeline) · [2. Epitope Scaffold Design](https://github.com/Rainbow-Maidang/hMPV-Epitope-Scaffold-Design) · **3. 60-mer Nanoparticle Vaccine (Current)**


[![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)](https://www.python.org/)
[![PyRosetta](https://img.shields.io/badge/PyRosetta-4-orange.svg)](https://www.pyrosetta.org/)
[![RFdiffusion](https://img.shields.io/badge/RFdiffusion-C3%20Symmetry-green.svg)](https://github.com/RosettaCommons/RFdiffusion)
[![SolubleMPNN](https://img.shields.io/badge/SolubleMPNN-C3%20Tied-teal.svg)](https://github.com/dauparas/ProteinMPNN)
[![AlphaFold3](https://img.shields.io/badge/AlphaFold3-5--Seed%20Audit-purple.svg)](https://alphafoldserver.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **End-to-end computational structure-based vaccine engineering pipeline** displaying 20 trimers (60 copies) of prefusion-stabilized Human Metapneumovirus F glycoprotein (**hMPV Pre-F**, 2nd-gen `DS-CavEs2` / `7SEM` & `5WB0`) on the **I53-50** two-component icosahedral nanoparticle cage (`7SGE`), inspired by clinical C3-to-C3 nanoparticle vaccines (*Cell* 2019 `DS-Cav1-I53-50`, AstraZeneca `IVX-A12`, `SKYCovione`).
>
> *All structural templates and sequences used in this repository are strictly derived from public RCSB PDB entries (`7SGE`, `5WB0`, `7SEM`, `7TL0`, `7TJQ`, `1GCM`).*

---

## 3D Structural Showcase

| Full 180-Chain 60-mer Nanoparticle (`45.51 nm`, `dZ = 18 Å, dTheta = 30°`) | Double-Anchored AF3 C3 Tripod (`V5_1_s5`, `ipTM=0.80`) vs *Cell* 2019 Ctrl (`V3`, `ipTM=0.71`) |
| :---: | :---: |
| ![60-mer Nanoparticle Cover](figures/chimerax_60mer_cover.png) | ![AI Tripod vs Broken Control](figures/chimerax_v5_vs_v3_tripod.png) |
| *20× hMPV Pre-F trimers (blue), 20× I53-50A (teal), 12× I53-50B (silver); 60/60 full-Fab accessible* | *Discrete AlphaFold pLDDT coloring: AI Tripod shows 0 yellow/0 orange intact C3 convergence vs 2+1 trimer rupture (`68.4 Å`) in V3* |

---

## Executive Summary & Key Engineering Wins

1. **Phase 1–2 | Icosahedral 60-mer Geometry & Lymph-Node Size Optimization (`132` Poses)**:
   - Identified two hidden structural constraints on `I53-50A`: a **`ΔR = 20.49 Å`** C3-to-C3 radial mismatch (`I53-50A` N-term `R = 28.76 Å` vs hMPV Pre-F C-term `R = 8.27 Å`) and an elevated central dome (`Res 105`, `+7.0 Å` above `Res 1`) that causes severe dome piercing at `dZ = 6–15 Å` (`DomeClr = 1.3–3.4 Å`).
   - Locked the golden pose **`dZ = 18 Å, dTheta = 30°`**: outer diameter **`45.51 nm`** (squarely inside the `25–50 nm` optimal lymph-node drainage window), `DomeClr = 4.16 Å`, inter-trimer glycan clearance **`58.34 Å`**, and BCR cross-linking spacing **`8.91 nm`** (Site III, inside the `5–10 nm` B-cell receptor activation window).
2. **Phase 3 | Crowded-Surface 70 Å Full-Length Fab Steric Audit**:
   - Grafted full-length 70 Å Fab (`7SEM`, `RMSD = 0.49 Å`) onto three major neutralizing epitopes — **SAN32-2 (Site Ø)**, **SAN27-14 (Site V)**, and **MPE8 (Site III)** — proving **0 clashes and 60/60 (100%) simultaneous full-Fab saturation** on the crowded 60-mer lattice.
3. **Phase 4A | Mammalian Secretory Engineering via PyRosetta Symmetric ΔCys Scan**:
   - Eliminated unpaired free cysteines (`C79`, `C103`) on `I53-50A` to prevent disulfide-mediated ER aggregation while preserving the true native disulfide (`C168–C206`, `2.04 Å`).
   - PyRosetta fixed-backbone symmetric trimer scan independently re-derived **`C79A/C103A` (`-0.22 REU` trimer / `-0.07 REU/subunit`)** as the **ONLY** stabilizing mutation out of 5 tested variants (matching *Cell* 2019 `I53-50A1.1`).
4. **Phase 4B | 3-Round RFdiffusion C3 Steric Boundary Ablation (`v1` → `v2` → `v3`)**:
   - **v1 (`125 aa` half-barrel crop + `24 aa`)**: `0/12` pass — full-body post-audit caught **12/12 downward TIM-barrel cavity diving** (`Z_min = -20.2 Å`, `I53_Cl = 27–45`).
   - **v3 (`206 aa` full-barrel + `45 aa` hub)**: `0/8` pass — `I53_Cl = 0/8`, but excess length overfilled the compact `dZ = 18 Å` collar and collided **8/8 upward into unmodeled Pre-F `19..452`** (`Z_max = 29.4–40.3 Å`).
   - **v2 (`206 aa` full-barrel + `20 aa` C3 tripod)**: **`8/8 (100%)` PASS** (`MotifRMSD = 0.15–0.18 Å`, `Helix = 75–85%`, `Z = [+0.3, +17.4] Å`, **0 clashes below & 0 clashes above**).
5. **Phase 4C–5 | C3-Tied SolubleMPNN & Double-Anchored `GCN4-pII` AlphaFold3 6-Way Showdown**:
   - Diagnosed **AlphaFold3's viral fusion protein MSA fold-switching bias** on full-length Pre-F (wild-type viral F MSAs overwhelm point mutations and collapse both `5WB0` and crystal-verified `7SEM DS-CavEs2` into the thermodynamic-minimum Post-F spear).
   - Designed an unbiased, zero-viral-MSA **Double-Anchored Collar Assay** by phase-matching a parallel C3 `GCN4-pII` coiled-coil cap (`1GCM`, exact 3D `Cα-Cβ` heptad register alignment) onto Pre-F stalk `453..472`.
   - Across 5 AF3 diffusion seeds, our AI C3 rigid tripod champion **`V5_1_s5` (`ENKKKTKILETLEKNKEKFE`)** swept all human-engineered linkers: **`ipTM = 0.80` (`5-seed 0.792 ± 0.004`)**, **0 yellow / 0 orange residues (`0/0`)**, **Linker `pLDDT = 86.8 / 81.2`**, and **`Apex-iPAE = 7.38 Å`** — outperforming *Cell* 2019 `V3_HelixExt16` (`0.71`, `2+1` trimer rupture at `68.4 Å`), `V1_Flex12` (`0.73`, `2+1` rupture at `77.2 Å`), and `V4_RigidEAAAK15` (`0.74`, `64` yellow buckled residues).

---

## Visual Summary

### 1. End-to-End Pipeline Summary (Phases 2–5)
![Pipeline Summary](figures/hmpv_i53_50_pipeline_summary.png)

### 2. Phase 5 Fine-Grained Double-Anchored AlphaFold3 Showdown
![Phase 5 AF3 Showdown](figures/phase5_gcn4_af3_showdown.png)

---

## Quantitative Results

### Phase 4A: PyRosetta Symmetric Trimer ΔCys Scan (`I53-50A`)
| Variant | Res 79 | Res 103 | Trimer ΔΔG (REU) | Per-Subunit ΔΔG (REU) | Assessment |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `WT_7SGE` | `C` | `C` | `+0.00` | `+0.00` | Baseline (2 free Cys) |
| `C79A_C103A` | `A` | `A` | `-0.22` | `-0.07` | **ONLY Stabilizing (Recommended)** |
| `C79S_C103S` | `S` | `S` | `+12.71` | `+4.24` | Destabilizing |
| `C79A_C103S` | `A` | `S` | `+5.12` | `+1.71` | Acceptable |
| `C79S_C103A` | `S` | `A` | `+7.13` | `+2.38` | Acceptable |
| `C79V_C103A` | `V` | `A` | `+55.47` | `+18.49` | Destabilizing |

### Phase 4B: 3-Round RFdiffusion C3 Geometric Boundary Ablation
| Round | Input Context | Linker Length | Zero-Clash Pass Rate | Axial Z-Range (Å) | Key Failure / Success Mode |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **v1** | Half TIM-barrel (`1..125`) | `24 aa` | `0 / 12` | `[-20.2, +12.0]` | Downward cavity-diving into unmodeled `126..206` (`I53_Cl = 27–45`) |
| **v2** | **Full TIM-barrel (`1..206`)** | **`20 aa`** | **`8 / 8 (100%)`** | **`[+0.3, +17.4]`** | **Exact steric sweet spot (`75–85%` helix, `0` lower & `0` upper clashes)** |
| **v3** | Full TIM-barrel (`1..206`) | `45 aa` | `0 / 8` | `[+0.2, +40.3]` | `0` lower clash, but overfills `dZ = 18 Å` collar (`Head_Cl = 6–48`) |

### Phase 5: Double-Anchored `GCN4-pII` AlphaFold3 6-Way Benchmark (`n = 5` Seeds)
| Construct | Type | AF3 Top-0 `ipTM` | 5-Seed `ipTM` (Mean ± SD) | `pTM` | Cross-Domain `mPAE` | Apex `iPAE` | Linker `pLDDT` (Mean/Min) | `<70 / <50` Res | Apex Max Dist | Topology Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `GCN4_V3_HelixExt16` | Human | 0.71 | 0.698 ± 0.012 | 0.75 | 26.30 Å | 22.85 Å | 57.5 / 21.0 | 123 / 36 | 68.4 Å | `2+1_Rupture` |
| `GCN4_V1_Flex12` | Human | 0.73 | 0.596 ± 0.150 | 0.76 | 24.99 Å | 22.51 Å | 35.9 / 22.1 | 115 / 48 | 77.2 Å | `2+1_Rupture` |
| `GCN4_V4_RigidEAAAK15` | Human | 0.74 | 0.740 ± 0.000 | 0.76 | 26.22 Å | 12.09 Å | 69.7 / 59.9 | 64 / 0 | 15.1 Å | `Buckled_Yellow` |
| `GCN4_V5_0_s7` | AI | 0.73 | 0.732 ± 0.004 | 0.76 | 25.19 Å | 8.27 Å | 77.6 / 70.9 | 0 / 0 | 15.2 Å | `Intact_C3_Tripod` |
| `GCN4_V5_7_s1` | AI | 0.78 | 0.774 ± 0.005 | 0.80 | 20.62 Å | 7.45 Å | 86.0 / 80.1 | 0 / 0 | 15.1 Å | `Intact_C3_Tripod` |
| **`GCN4_V5_1_s5`** | AI | **0.80** | **0.792 ± 0.004** | 0.81 | **20.51 Å** | **7.38 Å** | **86.8 / 81.2** | **0 / 0** | 15.0 Å | **`Intact_C3_Tripod`** |

### Final Production Vaccine Candidates (`DS-CavEs2 — AI Tripod — I53-50A_C79A_C103A`)
| Candidate | AI C3 Tripod Linker (`20 aa`) | Protomer MW | 60-mer MW (180-chain + Glycans) | `pI` | Net Charge (pH 7.4) | Linker `GRAVY` | Cys / Disulfides / Free | Linker Met / Deam |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CHAMPION_V5_1_s5`** | `ENKKKTKILETLEKNKEKFE` | `74.1 kDa` | `5.72 MDa` | `5.88` | `-4.8` | `-1.915` | `20 / 10 SS / 0 free` | `0 / 0` |
| **`BACKUP_V5_7_s1`** | `LKDKEKRRLEELGELSKTNE` | `74.0 kDa` | `5.72 MDa` | `5.63` | `-6.8` | `-1.790` | `20 / 10 SS / 0 free` | `0 / 0` |

Full production sequences are available in [`results/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta`](results/FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta).

---


### Phase 5B Methodological Control: Atomic Proof of AF3 MSA-Driven Post-F Collapse (`15` Models)

To rigorously justify why linker mechanics must be benchmarked via the viral-MSA-free **`GCN4-pII` Double-Anchored Collar Assay** rather than naive full-length Pre-F AF3 folding, we ran 3 full-length glycosylated controls (`3×F2 + 3×[DS-CavEs2_F1—Linker—I53-50A_C79A_C103A] + 9 core N-glycans`, `2,085` tokens, plus full-length `7SEM MPE8 Fab`, `2,529` tokens; 15 diffusion models total, see [`results/phase5b_full_length_af3_diagnostic.csv`](results/phase5b_full_length_af3_diagnostic.csv)):

| Full-Length AF3 Job (`n=5` Models Each) | vs Pre-F (`5WB0`) | vs Post-F (`5L1X`) | `T127C–N153C` | `T365C–V463C` | `I53-50A C168–C206` | `F472` Tri-Side | Intact `I53-50A` Trimer (`<2.5 Å`) | Coaxial Tilt | `MPE8 Fab` `ipTM` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `full_dscaves2_backup_v5_7_s1_9gly` | `49.9–50.5 Å` | **`0.67–1.05 Å`** | `38.2–40.7 Å` | `117.8–118.7 Å` | **`1.72–1.95 Å`** | `22.2–22.7 Å` | 2/5 (1.84 Å) | `1.2–1.9°` | `—` |
| `full_dscaves2_champion_v5_1_s5_9gly` | `50.1–50.2 Å` | **`0.70–1.06 Å`** | `38.3–39.1 Å` | `117.5–119.1 Å` | **`1.77–1.95 Å`** | `22.0–23.0 Å` | 1/5 (2.13 Å) | `1.0–2.5°` | `—` |
| `full_dscaves2_champion_v5_1_s5_plus_mpe8_fab` | `50.0–50.3 Å` | **`0.62–1.30 Å`** | `38.3–40.8 Å` | `117.5–118.5 Å` | **`1.59–1.98 Å`** | `22.2–22.9 Å` | 0/5 (pulled by +8.2 Å) | `1.2–3.7°` | `0.10 (5/5 reject)` |

- **Internal Control Proving Algorithm Bias**: Across all 15/15 models, AF3 cleanly preserved `I53-50A`'s native disulfide (`C168–C206 = 1.59–1.98 Å`), yet ripped apart the crystal-verified `DS-CavEs2` engineered disulfides (`T127C–N153C = 38.2–40.8 Å`, `T365C–V463C = 117.5–119.1 Å`) and collapsed all 15/15 models onto the thermodynamic-minimum Post-F 6-helix bundle (`5L1X CA RMSD = 0.62–1.30 Å`).
- **Self-Consistent Biophysical Chain**: Post-F refolding destroys the Pre-F-specific Site III epitope (so `MPE8 Fab` accurately refuses binding at `ipTM = 0.10`, 5/5) and expands the `F472` stalk triangle from `14.3 Å` (Pre-F) to `22.0–23.0 Å` (`+8.2 Å`). This artificial `+8.2 Å` outward strain explains why the `I53-50A` trimer was pulled open in 4/5 seeds of `V5_1_s5` (`1/5` intact at `2.13 Å`) and 3/5 seeds of `V5_7_s1` (`2/5` intact at `1.84–1.89 Å`), while coaxial C3 alignment still stayed within `1.0°–2.5°` — making `V5_1_s5` and `V5_7_s1` a complementary primary/backup candidate pair.

---


### Environment & Portability

```bash
pip install -r requirements.txt
export HMPV_NP_PROJ=/path/to/your/workspace   # defaults to current directory '.'
```

*(External engines: PyRosetta-4 for Phase 4A ΔCys scan, RFdiffusion for Phase 4B, ProteinMPNN/SolubleMPNN for Phase 4C, and AlphaFold Server for Phase 5.)*

## Repository Structure

```text
hMPV-PreF-I53-50-Nanoparticle-Vaccine/
├── README.md
├── LICENSE
├── requirements.txt                           # Lightweight Python deps (numpy, biopython, matplotlib)
├── figures/
│   ├── hmpv_i53_50_pipeline_summary.png       # 4-panel Phase 2-5 publication summary (300 DPI)
│   ├── phase5_gcn4_af3_showdown.png           # 3-panel Phase 5 fine-grained AF3 audit (300 DPI)
│   ├── chimerax_60mer_cover.png               # ChimeraX 6 Å smooth 180-chain 60-mer cover render
│   └── chimerax_v5_vs_v3_tripod.png           # ChimeraX side-by-side AI Tripod vs Cell 2019 Ctrl
├── results/
│   ├── i53_50_geometry.json                   # Phase 1 icosahedral cage metrics
│   ├── phase2_grid_scan.csv                   # 132-pose (dZ, dTheta) 60-mer grid scan
│   ├── phase3_ab_accessibility_audit.csv      # 70 A full-Fab 60/60 accessibility audit
│   ├── dcys_pyrosetta_ddg.csv                 # PyRosetta symmetric trimer dCys ddG table
│   ├── fusion_constructs_developability.csv   # Baseline V1-V4 developability metrics
│   ├── v2_backbone_audit.csv                  # Phase 4B v2 (20aa, 8/8 PASS) full-body audit
│   ├── v3_hub45_audit.csv                     # Phase 4B v3 (45aa, 0/8 FAIL) boundary ablation
│   ├── v2_mpnn_candidates.csv                 # 32 C3-tied SolubleMPNN symmetric candidates
│   ├── phase5_gcn4_af3_audit.csv              # 6-way 5-seed Double-Anchored AF3 audit
│   ├── phase5b_full_length_af3_diagnostic.csv # 15-model full-length AF3 Post-F MSA bias control
│   ├── FINAL_CHAMPION_hMPV_DSCavEs2_I53_50A.fasta
│   └── final_champion_qc.json                 # Final construct developability certificate
├── scripts/                                   # Reproducible Python pipelines (Phases 1-5)
└── structures/
    ├── hMPV_PreF_I53_50_60mer_optimal.cif.gz  # Complete 180-chain 60-mer assembly (ChimeraX-ready)
    ├── PreF_on_I53_50A_optimal.pdb            # Golden-pose asymmetric trimer unit
    ├── c3_full_l20_1_champion_backbone.pdb    # Champion RFdiffusion C3 tripod backbone
    ├── GCN4_V5_1_s5_champion_af3_model0.cif   # AF3 model_0: Intact C3 Tripod (ipTM=0.80, 0 yellow)
    └── GCN4_V3_HelixExt16_ctrl_af3_model0.cif # AF3 model_0: Cell 2019 Ctrl (ipTM=0.71, 2+1 split)
```

---

## ChimeraX 3D Visualization Quickstart

Unzip and open `structures/hMPV_PreF_I53_50_60mer_optimal.cif.gz` in **UCSF ChimeraX** (use an ASCII-only folder path on Windows) and run:

```text
hide #1 atoms; hide #1 cartoons; molmap /F* 6 gridSpacing 1.8; molmap /A* 6 gridSpacing 1.8; molmap /B* 6 gridSpacing 1.8; color #2 #2563EB; color #3 #14B8A6; color #4 #CBD5E1; set bgColor white; lighting soft; graphics silhouettes true width 1.2 depthJump 0.05; view
```

To reproduce the side-by-side **AI Champion (`V5_1_s5`) vs *Cell* 2019 Control (`V3_HelixExt16`)** comparison using exact AlphaFold discrete `pLDDT` thresholds (`<50` orange, `50–70` yellow, `70–90` cyan, `>=90` blue):

```text
open structures/GCN4_V5_1_s5_champion_af3_model0.pdb
open structures/GCN4_V3_HelixExt16_ctrl_af3_model0.pdb
matchmaker #2 to #1; tile; hide atoms; cartoon; color bfactor palette 0,#ff7d45:49.99,#ff7d45:50,#ffdb13:69.99,#ffdb13:70,#65cbf3:89.99,#65cbf3:90,#0053d6:100,#0053d6; set bgColor white; lighting soft; graphics silhouettes true width 1.2 depthJump 0.05; view
```

---

## Author

**Zuut (`Rainbow-Maidang`)** — M.S. Candidate, Computational Vaccine & Protein Design Portfolio.
