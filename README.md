# DCM vs. non-failing left ventricle: re-analysis of GSE116250 and validation in GSE141910

BIOM/CIS/MTR 5350 final project (Ximeng Zheng).

## Question

Which genes are differentially expressed in left ventricular tissue from patients with dilated cardiomyopathy (DCM) compared with non-failing donor hearts (NF), and do these differences replicate in a second, larger cohort? Gene-level effects (log2 fold changes) estimated in the discovery cohort are compared with those in the validation cohort. NPPA and NPPB (expected up in DCM) and MYH6 (expected down) serve as pre-specified reference genes.

## Data

| Dataset | Role | Samples used |
|---|---|---|
| GSE116250 (Sweet et al., *BMC Genomics* 19:812, 2018) | discovery cohort | 37 DCM, 14 NF (13 ischemic cardiomyopathy not used) |
| GSE141910 (MAGNet consortium) | validation cohort | 161 DCM, 161 NF (HCM and PPCM not used) |

- **Input:** NCBI-generated raw gene counts (GRCh38.p13) for each series, the matching human gene annotation table, and GEO sample metadata.
- The two datasets are analysed **separately** with the same pipeline and are never merged, so that between-study differences are not mistaken for biology (Leek et al., 2010).
- **Data location:** on CoCalc the input files are in `~/P00_Final_Project_Data/`, and the code reads them from there automatically (set in `R/setup.R`). Nothing needs to be moved. If that folder does not exist, the files are downloaded into `data/raw/` instead.
- All files are public and are downloaded automatically by `notebooks/01_download_and_verify.ipynb`. If NCBI blocks the automatic download (it sometimes returns a browser-check page to servers), the notebook prints the exact link for each file: open it in a web browser and place the file in `data/raw/`. The notebook accepts the `.tsv.gz` file or its decompressed `.tsv`.

## Repository structure

```
R/setup.R                  shared paths and settings, sourced by every notebook
R/data_checks.R            download and data-check helper functions
R/qc_helpers.R             quality-control helper functions
R/de_helpers.R             differential-expression helper functions
R/replication_helpers.R    cross-cohort summaries and main-figure functions
notebooks/                 analysis, run in numbered order
  00_setup.ipynb           install R packages
  01_download_and_verify   download both datasets; check samples, groups, age/sex
  02_qc                    covariates, library sizes, filtering, TMM, PCA
  03_differential_expression  limma-voom in each cohort; MAGNet race sensitivity
  04_replication_and_figure  cross-cohort summaries and the main figure
data/raw/                  downloaded files (not committed)
data/processed/            intermediate files (not committed)
results/figures/           figures, including the main display item
results/tables/            result tables
docs/implementation_plan.md   pre-specified analysis decisions
docs/ai_chat_history/         AI prompts and chat history
```

## Display item of merit

Figure 1 of the write-up is produced by `notebooks/04_replication_and_figure.ipynb` and saved as **`results/figures/main_figure.png`** (and `main_figure.pdf`). The numbers in it are in `results/tables/replication_summary.tsv`.

## Main result

Of 8,155 genes differentially expressed (FDR < 0.05) in GSE116250, 7,888 were also tested in MAGNet. Of these, 85.1% changed in the same direction in MAGNet, 68.5% changed in the same direction with FDR < 0.05, and the Spearman correlation of log2 fold changes was 0.81. Adding race to the MAGNet model left these numbers almost unchanged (85.3%, 67.6%, 0.81). NPPA, NPPB and MYH6 changed in the expected direction in both cohorts. Figure: `results/figures/main_figure.png`; numbers: `results/tables/replication_summary.tsv`.

## How to run

1. Clone this repository and open it in Jupyter with an R kernel (developed on CoCalc).
   ```
   git clone https://github.com/ximengzheng/GSE116250-DCM-reanalysis.git
   ```
2. Run the notebooks in `notebooks/` in numbered order, each with Kernel → Restart & Run All:

   | Notebook | Does | Writes |
   |---|---|---|
   | `00_setup` | installs R packages (first run only) | – |
   | `01_download_and_verify` | downloads counts, annotation and metadata; assigns groups | `data/raw/`, `data/processed/*_metadata.tsv` |
   | `02_qc` | covariate balance, library sizes, sex-marker check, filtering, TMM, PCA | `data/processed/*_dge.rds`, `results/figures/qc_*.png` |
   | `03_differential_expression` | limma-voom in each cohort, MAGNet race sensitivity | `results/tables/de_*.tsv`, `marker_genes.tsv` |
   | `04_replication_and_figure` | cross-cohort summaries and the main figure | `results/tables/replication_summary.tsv`, `results/figures/main_figure.png/.pdf` |

3. **If the download in notebook 01 fails:** NCBI sometimes answers servers with a browser-check page instead of the file. The notebook then prints a link for each file. Open each link in a web browser and upload the file to `data/raw/` (either the `.tsv.gz` or the decompressed `.tsv` works), then rerun notebook 01. The three files are `GSE116250_raw_counts_GRCh38.p13_NCBI.tsv.gz`, `GSE141910_raw_counts_GRCh38.p13_NCBI.tsv.gz` and `Human.GRCh38.p13.annot.tsv.gz`.
   **Copy on CoCalc:** all input files are already in `~/P00_Final_Project_Data/` in my CoCalc project, so on CoCalc no download is needed.
4. **Memory:** the MAGNet count table is large (hundreds of samples). If the kernel is killed while reading it, close other running notebooks and rerun.

## Software

R 4.5.2, Bioconductor 3.22: limma 3.66.0, edgeR 4.8.2, GEOquery 2.78.0, data.table 1.18.6.1, ggplot2 4.0.3, ggrepel 0.9.8, patchwork 1.3.2. The full `sessionInfo()` is printed at the end of notebook 04.

## AI use

This project was done with a Human + AI approach (Claude). The implementation plan is in `docs/implementation_plan.md` and the AI chat history is in `docs/ai_chat_history/`.

## References

- Sweet ME, et al. *BMC Genomics* 19:812 (2018). https://doi.org/10.1186/s12864-018-5213-9
- Ritchie ME, et al. *Nucleic Acids Res* 43:e47 (2015). https://doi.org/10.1093/nar/gkv007
- Leek JT, et al. *Nat Rev Genet* 11:733 (2010). https://doi.org/10.1038/nrg2825
- Clough E, et al. *Nucleic Acids Res* 52:D138 (2024). https://doi.org/10.1093/nar/gkad965
