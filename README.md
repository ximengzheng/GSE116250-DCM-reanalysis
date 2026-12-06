# DCM vs. non-failing left ventricle: re-analysis of GSE116250 and validation in GSE141910

BIOM/CIS/MTR 5350 final project. *Draft README – sections marked TODO are filled in as the project progresses.*

## Question

Which genes are differentially expressed in left ventricular tissue from patients with dilated cardiomyopathy (DCM) compared with non-failing donor hearts (NF), and do these differences replicate in a larger, independent cohort? Gene-level effects (log2 fold changes) estimated in the discovery cohort are compared with those in the validation cohort. NPPA and NPPB (expected up in DCM) and MYH6 (expected down) serve as pre-specified reference genes.

## Data

| Dataset | Role | Samples used |
|---|---|---|
| GSE116250 (Sweet et al., *BMC Genomics* 19:812, 2018) | discovery cohort | 37 DCM, 14 NF (13 ischemic cardiomyopathy not used) |
| GSE141910 (MAGNet consortium) | independent validation cohort | DCM and NF (HCM and PPCM not used); exact numbers confirmed in notebook 01 |

- **Input:** NCBI-generated raw gene counts (GRCh38.p13) for each series, the matching human gene annotation table, and GEO sample metadata.
- The two datasets are analysed **separately** with the same pipeline and are never merged, so that between-study differences are not mistaken for biology (Leek et al., 2010).
- All files are public and are downloaded automatically by `notebooks/01_download_and_verify.ipynb`.

## Repository structure

```
R/setup.R                  shared paths and settings, sourced by every notebook
R/data_checks.R            download and data-check helper functions
notebooks/                 analysis, run in numbered order
  00_setup.ipynb           install R packages
  01_download_and_verify   download both datasets; check samples, groups, age/sex
  02_...                   TODO: quality control
  03_...                   TODO: differential expression
  04_...                   TODO: main figure
data/raw/                  downloaded files (not committed)
data/processed/            intermediate files (not committed)
results/figures/           figures, including the main display item
results/tables/            result tables
docs/implementation_plan.md   pre-specified analysis decisions
docs/ai_chat_history/         AI prompts and chat history
```

## How to run

1. Clone this repository and open it in Jupyter with an R kernel.
2. Run the notebooks in `notebooks/` in numbered order, top to bottom (Kernel → Restart & Run All).
3. The main figure is written to `results/figures/`.

## Software

TODO: R, Bioconductor and package versions (printed by `00_setup.ipynb`).

## AI use

This project was done with a Human + AI approach (Claude). The implementation plan is in `docs/implementation_plan.md` and the AI chat history is in `docs/ai_chat_history/`.

## References

- Sweet ME, et al. *BMC Genomics* 19:812 (2018). https://doi.org/10.1186/s12864-018-5213-9
- Ritchie ME, et al. *Nucleic Acids Res* 43:e47 (2015). https://doi.org/10.1093/nar/gkv007
- Clough E, et al. *Nucleic Acids Res* 52:D138 (2024). https://doi.org/10.1093/nar/gkad965
