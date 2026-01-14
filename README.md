# Selection signatures in *Venturia inaequalis* — iHS (EHH) + ARG (tsinfer)

Academic project (Master 2) to detect **recent positive selection** in populations of the apple scab fungus *Venturia inaequalis* using:
- **iHS** (a statistic based on **Extended Haplotype Homozygosity / EHH**) computed with **selscan**
- a complementary analysis based on **Ancestral Recombination Graphs (ARG)** approximated as **tree sequences** inferred with **tsinfer/tskit**

> This repository contains **Task 1 and Task 2 only** (iHS + ARG).  
> Raw input datasets are **not included** (course/private VCF).

---

## Context

*Venturia inaequalis* shows host-associated population structure and a genome with heterogeneous architecture. This project focuses on detecting **within-population** selection signals and checking whether candidate regions also show **coalescent patterns** compatible with recent selective sweeps.

---

## What this repo does

### Task 1 — iHS / EHH-based selection scan
Pipeline implemented in Google Colab + command-line tools:

1. **VCF header cleaning** for tool compatibility (fix non-standard lines, declare `INFO/AA`)
2. **Variant filtering**: keep **biallelic SNPs**, **PASS** only, then **sort & index** (bcftools/tabix)
3. **Population split** (heuristic on sample IDs) and extraction of **one VCF per population**
4. **Runtime optimization**: thinning to keep **1 SNP per 500 bp**
5. **iHS computation** with **selscan**
6. **Normalization in Python**: z-score within **allele frequency bins** (20 bins)
7. **Candidate definition**:
   - select **top 1%** of `|iHS_norm|`
   - cluster nearby extreme SNPs into **candidate regions** if distance ≤ **5 kb**
8. **Between-population comparison** (interval overlap) and export of **CSV + BED** outputs

### Task 2 — ARG analysis (tree sequences)
To complement iHS with genealogical information:

1. Select a subset of **contigs of interest** (those containing the strongest iHS candidate regions)
2. For each contig and population:
   - extract contig from VCF
   - apply the same thinning (1 SNP / 500 bp)
3. Convert phased diploid genotypes (`0|1`) into haplotypes and write `tsinfer.SampleData`
4. Infer tree sequences with **tsinfer**
5. Summarize local genealogies along the contig:
   - **tree height** (proxy for coalescence time)
   - **total branch length** (TBL)
6. Compare these metrics **inside** iHS candidate regions vs **outside** (genomic background)
7. Export per-contig summaries and figures

---

## Data requirements

### Input
- A **phased & polarized multi-individual VCF** (diploid, `0|1` phased genotypes)
- `INFO/AA` (ancestral allele) is expected/used for polarization (the notebook also attempts to declare it if missing in header)

### Not included
- The raw VCF(s) used in the course are **not provided** in this repo.

---

## Outputs

Task 1 (per population):
- `*_ihs_thin500bp_python_norm.csv` : iHS table with normalization fields (`ihs_norm`, `abs_ihs`, AF bins, etc.)
- `*_regions_candidates_thin500bp.csv` : candidate regions (start/end, max score, number of extreme SNPs)
- `*.bed` : BED export of candidate regions
- `overlap_regions_*.csv` : overlap between two populations (if computed)

Task 2:
- `*.trees` : inferred tree sequences
- `*.resume_arbres.csv` : per-tree intervals and summary metrics (height, TBL, etc.)
- `ARG_synthese_simple.csv` : compact summary with ratios inside vs outside candidate regions
- `*.png` : plots of ARG-derived metrics along contigs (candidate regions shaded)

---

## Repository structure (recommended)

├── notebooks/
│ └── GENOM.ipynb
├── scripts/ # (optional) if you refactor from notebook later
├── results/ # (optional) lightweight outputs (CSVs/PNGs)
├── environment/
│ ├── requirements.txt
│ └── environment.yml
└── README.md


> If you keep everything in the notebook, `notebooks/GENOM.ipynb` is sufficient.

---

## Installation

### System tools
You need:
- `bcftools`
- `tabix` (htslib)
- `awk`, `wget`, `build-essential` (for typical Linux environments)

### Python packages
Core packages used:
- `pandas`, `numpy`, `matplotlib`
- `cyvcf2`
- `tskit`, `tsinfer`, `tsdate`, `msprime`

### selscan
`selscan` is installed via conda in the notebook.

---

## Reproducibility notes

- This project was run in **Google Colab**, with input files mounted from Google Drive.
- The iHS scan can be heavy on full genomes; **thinning (1 SNP / 500 bp)** is used to make computation tractable.
- Candidate regions are defined by a simple and explicit rule (top 1% + clustering), which is easy to reproduce.

---

## Limitations

- Population assignment was done with a **heuristic on sample IDs** (no popmap provided).
- Running iHS on the full unthinned dataset was too expensive in Colab; thinning reduces resolution.
- ARG inference is performed on a **subset of contigs** (prioritized by iHS signals) to remain computationally feasible.

---

## Author

**Nour Eddine ALOUAY**  
Sorbonne Université — M2 Informatique (Bio-informatique & modélisation)

---
