# TCM-Trans: A Method for Translating Western Drugs into Chinese Medicine Properties

Reproducible cheminformatic pipeline, curated datasets, molecular docking benchmarks, and figure-generation scripts accompanying the manuscript:

> **TCM-Trans: A Method for Translating Western Drugs into Chinese Medicine Properties**

---

## Repository & Submission Package Structure

```text
TCM_Trans_Submission_Package/
├── README.md                                          # Reproducibility guide & environment setup
├── LICENSE                                            # MIT License
├── manuscript/
│   └── TCM_Trans_Manuscript_v4_4.docx                 # Final submission-ready manuscript (patched ΔΔG & text alignment)
├── supplementary/
│   ├── TCM_Trans_Supplementary_Information_v4_2.docx  # Supplementary Tables S1–S9 & Figures S1–S3
│   └── paper5_supplementary_v4.xlsx                   # Master multi-sheet Excel workbook with dynamic formulas
├── code/
│   ├── 01_curate_and_verify_smiles.py                 # RDKit parent SMILES, InChIKey-14, & physicochemical verification
│   ├── 02_tcm_trans_pipeline.R                        # End-to-end R screening pipeline (HERB 2.0 -> Top-K consensus)
│   ├── 03_ablation_and_baselines.py                   # LOO hyperparameter ablation & 1-NN / class-prior benchmarks
│   ├── 04_generate_figure1_rdkit.py                   # Programmatic RDKit + Matplotlib generator for Figure 1
│   └── 05_generate_supp_figures.py                    # Programmatic generator for Supplementary Figures S2 & S3
├── data/
│   ├── S1_benchmark_validation_mappings.csv           # Warfarin, Metformin, and Berberine Top-10 HERB 2.0 mappings
│   ├── S2_150_western_drugs_tcm_profiles.csv          # 150 HADF & comparator Western drugs with TCM assignments
│   ├── verified_150_drugs_rdkit.csv                   # RDKit-verified canonical parent SMILES, formulas & InChIKeys
│   ├── S3_24_representative_drugs_top10.csv           # Top-10 TCM constituents for 24 representative drugs
│   ├── S4_S6_docking_affinities_vkorc1_nqo1.csv       # PrankWeb 4 (Vina) & ReverseDock ΔG/ΔΔG (VKORC1, Albumin, NQO1)
│   ├── S5_pongamol_631_residue_contacts.csv           # Complete 631 atomic-level contacts for pongamol
│   ├── S9_ablation_and_baseline_benchmarks.csv        # Full hyperparameter ablation & baseline comparison table
│   └── ablation_and_baseline_results.csv              # Re-generated verification output from 03_ablation_and_baselines.py
└── figures/
    ├── Figure1_TCM_Trans_Workflow.png                 # High-resolution (300 DPI) Figure 1 with RDKit structures
    ├── Supp_Figure_S2_Threshold_Sensitivity.png       # Consensus threshold sensitivity curves (20%–60%)
    └── Supp_Figure_S3_Standardized_Residuals.png      # Class × Nature and Class × Flavor standardized residual plots
```

---

## Environment & Software Requirements

- **Python ≥ 3.10**: `rdkit`, `pandas`, `numpy`, `openpyxl`, `matplotlib`, `pillow`
- **R ≥ 4.2** (tested on R 4.5.2): `ChemmineR`, `data.table`, `readxl`
- **External Cheminformatics Binary**: `OpenBabel` (`obabel --gen2D` on system `PATH` or via `OBABEL_PATH`)
- **Reference Database**: `HERB_ingredient_info_v2.txt` from [HERB 2.0](https://herb.ac.cn/) (Gao et al., *Nucleic Acids Research*, 2025)

---

## Quick Reproduction Steps

1. **Verify SMILES & Physicochemical Descriptors (Python/RDKit):**
   ```bash
   python3 code/01_curate_and_verify_smiles.py
   ```
2. **Run Full TCM-Trans Cheminformatic Screening (R):**
   Place `HERB_ingredient_info_v2.txt` and `paper5_supplementary_v4.xlsx` in the working directory, then run:
   ```bash
   Rscript code/02_tcm_trans_pipeline.R
   ```
3. **Run Hyperparameter Ablation & Baseline Benchmarks (Python):**
   ```bash
   python3 code/03_ablation_and_baselines.py
   ```
4. **Regenerate Publication Figures (Python/RDKit):**
   ```bash
   python3 code/04_generate_figure1_rdkit.py
   python3 code/05_generate_supp_figures.py
   ```
