# Analysis Plan

*Written on 5 December 2026, after the data checks in notebook 01 and before any differential expression results were produced.*

## Research question

Do left ventricular gene expression differences between dilated cardiomyopathy (DCM) and non-failing donors (NF) show similar directions and effect sizes in two RNA-seq cohorts? I will use GSE116250 for discovery and GSE141910 (MAGNet) for cross-cohort validation. GSE141910 was not among the validation datasets used by Sweet et al. (2018). This plan sets out the analysis before examining differential expression results.

## Data and quality control

I will use NCBI-generated gene counts and GEO sample metadata. Initial checks matched counts to 37 DCM and 14 NF samples in GSE116250 and 161 DCM and 161 NF samples in GSE141910. Five samples per target group in GSE141910 lacked a matching count column. The matrices share 39,376 NCBI GeneIDs before expression filtering. These sample and gene counts are preliminary.

I will match and order samples by accession within each cohort. I will inspect library sizes, PCA, age distributions, and sex counts by group. Samples will be retained unless there is a documented technical or data-integrity problem. A PCA outlier alone will not justify exclusion. I will record final sample counts and any exclusions. I will review the study sources for possible donor overlap and describe what can be verified.

## Differential expression

I will analyze the two cohorts separately in R rather than merging them, because differences between studies in sample collection and sequencing could otherwise be mistaken for biology (Leek et al., 2010). In each cohort, I will filter lowly expressed genes with edgeR's filterByExpr, apply TMM normalization, and fit a limma-voom model (Ritchie et al., 2015). The planned model is expression ~ group + age + sex, with NF as the reference. MAGNet also records race, but GSE116250 does not, so race is left out of the main model to keep the two models identical. During QC, I will check that age and sex are usable and that the model is estimable in both cohorts. Any necessary change to the model will be documented before examining differential expression results.

I will apply the Benjamini–Hochberg correction across all tested genes within each cohort. Discovery genes are those with FDR < 0.05 in GSE116250. No minimum fold change is required.

## Cross-cohort comparison

I will match discovery genes to the MAGNet results by NCBI GeneID. I will report how many discovery genes were evaluable in both cohorts and use this set for the following summaries:

- **Primary summary.** The proportion with the same log2 fold change direction in both cohorts.
- **Secondary summaries.** Spearman correlation of the signed log2 fold changes and the proportion with both a matching direction and MAGNet FDR < 0.05. The MAGNet FDR comes from correction across all genes tested in that cohort.
- **Prespecified examples.** Report log2 fold changes and 95% confidence intervals for NPPA, NPPB, and MYH6 in each cohort when estimable, regardless of statistical significance.

The main figure will have two panels. Panel A is a volcano plot of the GSE116250 results. Panel B plots GSE116250 log2 fold changes against MAGNet log2 fold changes for the matched discovery genes, colored by whether each gene changes in the same direction with FDR < 0.05 in MAGNet, with NPPA, NPPB, and MYH6 labeled. The points in Panel B are the same genes used for the summaries above. The direction and correlation summaries are descriptive; because genes are correlated with each other, I will not attach p-values to them.

## Reproducibility and AI use

The public repository will include the R notebooks or scripts, data sources, run instructions, this plan, and relevant AI prompts and conversation history. I used AI to help plan the analysis and will use it to draft and troubleshoot code. I will review the QC results, verify analysis choices, and interpret the findings.

## Deviations from this plan

Changes below were decided on 5 December 2026 after reviewing the QC output in notebook 02 and before any differential expression results were produced.

1. **Race sensitivity analysis (MAGNet only).** QC showed that African American participants make up 47% of the DCM group (76/161) but 27% of the NF group (43/161). The main model stays `~ group + age + sex` in both cohorts. As a sensitivity analysis, I will refit the MAGNet model as `~ group + age + sex + race` with the same samples and compare the direction-agreement rate for the same discovery genes, and the NPPA, NPPB and MYH6 estimates, with and without race.
2. **Sex-marker check (supplementary QC).** I compared recorded sex with expression of XIST, RPS4Y1 and KDM5D. A sample is flagged as a suspected mismatch only if all three markers disagree with the record. Flagged samples keep their recorded sex and stay in the main analysis; if any are flagged, I will rerun the main comparison without them as a sensitivity analysis.

## Sources

- [Sweet et al. (2018)](https://doi.org/10.1186/s12864-018-5213-9)
- [GSE116250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116250)
- [GSE141910](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141910)
- [Ritchie et al. (2015)](https://doi.org/10.1093/nar/gkv007), limma
- [Leek et al. (2010)](https://doi.org/10.1038/nrg2825), batch effects
