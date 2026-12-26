# Pseudobulk versus cell-level differential expression in multi-donor single-cell RNA-seq

## Aim

Cells from the same donor are not independent biological replicates. Treating them as such (pseudoreplication) makes cell-level differential expression tests anti-conservative when the comparison of interest is between conditions applied to donors. This repository measures that effect on a real multi-donor experiment and compares it with donor-level pseudobulk tests.

Three questions are addressed on the Kang et al. 2018 interferon-beta PBMC dataset:

1. **Null calibration.** When unstimulated cells are split into two groups of donors, how many genes does each method declare differential at BH FDR < 0.05, and are the nominal p-values uniform?
2. **Perturbation recovery.** In the real stimulated versus control comparison, how many genes does each method call, how many canonical interferon-stimulated genes are recovered, and how concordant are the effect sizes? Pseudobulk models are fitted with and without donor pairing.
3. **Pseudoreplication scaling.** How do null false positives change as the number of cells per donor increases?

## Dataset

| Item | Value |
| --- | --- |
| Study | Kang HM, Subramaniam M, Targ S, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology* 36, 89-94 (2018) |
| Accession | GEO [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2 |
| Libraries | GSM2560248 (control) and GSM2560249 (IFN-beta, 6 h) |
| Download | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/ |
| Donors | 8 individuals with lupus, PBMCs, each profiled in both conditions |
| Cells | 29,065 deposited cells; 24,673 singlets with a cell-type label retained |
| Genes | 35,635 |

Batch 2 contains the eight-donor control versus IFN-beta experiment. Raw UMI counts, the gene table and the deposited cell metadata (donor, condition, cell type, singlet/doublet classification) are used as provided. Cells classified as doublets or ambiguous by the demultiplexing in the deposit, and cells without a cell-type label, are removed. 313 barcodes occur in both libraries; the deposit marks the stimulated copies with a "-11" suffix, so cells are matched to metadata by position and the match is checked against barcodes and condition labels. Input files are verified by SHA-256 checksum in scripts/01_download_data.py.

## Methods

**Cell types.** A cell type is analysed if every donor has at least 20 singlets in both conditions. Four cell types meet this criterion: B cells, CD14+ monocytes, CD4 T cells and FCGR3A+ monocytes. CD8 T cells, NK cells, dendritic cells and megakaryocytes fall below it.

**Pseudobulk.** Raw counts are summed for each donor, condition and cell type.

**Gene filter.** A gene is tested if its pseudobulk count is at least 5 in at least half of the pseudobulk samples of that cell type (control samples for the null analysis, all samples for the perturbation analysis). The filter does not use the group labels being tested. The same genes are tested by every method.

**Cell-level tests.** Counts are normalised to 10,000 per cell and transformed with log1p. The Wilcoxon rank-sum test uses the normal approximation with tie and continuity corrections; the Welch t-test is two-sided. Both pool all cells of the donors in each group.

**Pseudobulk tests.** edgeR 4.4.2 quasi-likelihood negative-binomial GLM with TMM normalisation, and the limma 3.62.1 moderated t-test on TMM-normalised log2-CPM with a mean-variance trend prior (R 4.4.3).

**Null partitions.** All 35 distinct balanced partitions of the 8 donors into two groups of 4 are enumerated (a partition and its swap give the same two-sided test). Only control cells are used, so no stimulation effect exists; differences between donor groups reflect donor-to-donor variation.

**Multiple testing.** Benjamini-Hochberg adjustment within each test. Calibration is summarised by the number of genes with FDR < 0.05, the fraction of genes with nominal p < 0.05, and the Kolmogorov-Smirnov statistic against the uniform distribution.

**Interferon-stimulated gene panel.** ISG15, IFIT1, IFIT2, IFIT3, MX1, OAS1, IFI6, RSAD2, CXCL10, STAT1, GBP1 and IRF7. These are canonical type I interferon-stimulated genes (Schoggins JW, Rice CM. Interferon-stimulated genes and their antiviral effector functions. *Curr Opin Virol* 1, 519-525, 2011; Schneider WM, Chevillotte MD, Rice CM. Interferon-stimulated genes: a complex web of host defenses. *Annu Rev Immunol* 32, 513-545, 2014).

**Scaling.** Control CD14+ monocytes are subsampled to 25, 50 or 100 cells per donor, with three draws per size (seed 2018), and compared with all control cells. 200 cells per donor is not possible because one donor has 126 control CD14+ monocytes. The gene set is fixed to that of the full control data.

## Results

### QC and pseudobulk samples

| Cell type | Control cells | Stimulated cells | Minimum cells per donor (control) | Minimum cells per donor (stimulated) | Genes tested (null) | Genes tested (stimulation) | Analysed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| B cells | 1307 | 1266 | 27 | 40 | 3761 | 3519 | yes |
| CD14+ Monocytes | 2785 | 2600 | 126 | 165 | 5931 | 5395 | yes |
| CD4 T cells | 5161 | 5228 | 158 | 186 | 7194 | 6789 | yes |
| CD8 T cells | 1082 | 960 | 20 | 15 | - | - | no |
| Dendritic cells | 203 | 229 | 8 | 14 | - | - | no |
| FCGR3A+ Monocytes | 739 | 860 | 32 | 35 | 3271 | 3237 | yes |
| Megakaryocytes | 122 | 138 | 6 | 4 | - | - | no |
| NK cells | 916 | 1077 | 19 | 24 | - | - | no |

### Null calibration across 35 donor partitions

![Null calibration](figures/fig1_null_calibration.png)

| Cell type | Method | Median genes FDR < 0.05 | Mean genes FDR < 0.05 | Maximum genes FDR < 0.05 | Splits with any gene FDR < 0.05 | Mean fraction p < 0.05 | Median KS statistic |
| --- | --- | --- | --- | --- | --- | --- | --- |
| B cells | Cell Wilcoxon | 16 | 16.66 | 31 | 35 | 0.080 | 0.051 |
| B cells | Cell Welch t | 14 | 14.80 | 26 | 35 | 0.078 | 0.049 |
| B cells | Pseudobulk edgeR QL | 0 | 0.23 | 3 | 4 | 0.040 | 0.024 |
| B cells | Pseudobulk limma | 0 | 0.09 | 3 | 1 | 0.030 | 0.048 |
| CD14+ Monocytes | Cell Wilcoxon | 283 | 325.37 | 729 | 35 | 0.163 | 0.135 |
| CD14+ Monocytes | Cell Welch t | 286 | 296.51 | 544 | 35 | 0.153 | 0.129 |
| CD14+ Monocytes | Pseudobulk edgeR QL | 0 | 0.49 | 16 | 2 | 0.046 | 0.024 |
| CD14+ Monocytes | Pseudobulk limma | 0 | 0.26 | 9 | 1 | 0.043 | 0.024 |
| CD4 T cells | Cell Wilcoxon | 267 | 272.43 | 671 | 35 | 0.135 | 0.108 |
| CD4 T cells | Cell Welch t | 239 | 271.51 | 674 | 35 | 0.135 | 0.109 |
| CD4 T cells | Pseudobulk edgeR QL | 0 | 1.20 | 28 | 8 | 0.046 | 0.031 |
| CD4 T cells | Pseudobulk limma | 0 | 0.06 | 1 | 2 | 0.039 | 0.031 |
| FCGR3A+ Monocytes | Cell Wilcoxon | 78 | 83.71 | 153 | 35 | 0.129 | 0.111 |
| FCGR3A+ Monocytes | Cell Welch t | 74 | 75.14 | 137 | 35 | 0.124 | 0.104 |
| FCGR3A+ Monocytes | Pseudobulk edgeR QL | 0 | 0.49 | 9 | 5 | 0.044 | 0.026 |
| FCGR3A+ Monocytes | Pseudobulk limma | 0 | 0.34 | 7 | 4 | 0.040 | 0.031 |

Both cell-level tests called genes at FDR < 0.05 in every one of the 140 cell type and split combinations, with a median of 121.5 genes for the Wilcoxon test and 126.5 for the Welch t-test across all combinations. Both pseudobulk tests had a median of 0 false-positive genes; edgeR QL called at least one gene in 19 of 140 combinations and limma in 8 of 140. Cell-level nominal p-values were shifted towards small values (mean fraction below 0.05 between 0.078 and 0.163), whereas pseudobulk fractions stayed between 0.030 and 0.046. Pseudobulk limma was slightly conservative, and edgeR QL occasionally produced a split with several calls (maximum 28 genes, CD4 T cells).

### IFN-beta stimulation versus control

![Perturbation recovery](figures/fig2_perturbation_recovery.png)

| Cell type | Method | Design | Genes tested | Genes FDR < 0.05 | Up | Down | ISG panel called | Mean null false positives |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B cells | Cell Wilcoxon | cells pooled | 3519 | 1129 | 531 | 598 | 12/12 | 16.66 |
| B cells | Cell Welch t | cells pooled | 3519 | 1144 | 522 | 622 | 12/12 | 14.80 |
| B cells | edgeR QL unpaired | ~ condition | 3519 | 713 | 408 | 305 | 12/12 | 0.23 |
| B cells | edgeR QL paired | ~ donor + condition | 3519 | 793 | 442 | 351 | 12/12 | 0.23 |
| B cells | limma unpaired | ~ condition | 3519 | 524 | 325 | 199 | 12/12 | 0.09 |
| B cells | limma paired | ~ donor + condition | 3519 | 574 | 352 | 222 | 12/12 | 0.09 |
| CD14+ Monocytes | Cell Wilcoxon | cells pooled | 5395 | 3925 | 1188 | 2737 | 12/12 | 325.37 |
| CD14+ Monocytes | Cell Welch t | cells pooled | 5395 | 4008 | 1124 | 2884 | 12/12 | 296.51 |
| CD14+ Monocytes | edgeR QL unpaired | ~ condition | 5395 | 2958 | 1497 | 1461 | 12/12 | 0.49 |
| CD14+ Monocytes | edgeR QL paired | ~ donor + condition | 5395 | 3126 | 1580 | 1546 | 12/12 | 0.49 |
| CD14+ Monocytes | limma unpaired | ~ condition | 5395 | 2811 | 1436 | 1375 | 12/12 | 0.26 |
| CD14+ Monocytes | limma paired | ~ donor + condition | 5395 | 2976 | 1504 | 1472 | 12/12 | 0.26 |
| CD4 T cells | Cell Wilcoxon | cells pooled | 6789 | 2157 | 916 | 1241 | 12/12 | 272.43 |
| CD4 T cells | Cell Welch t | cells pooled | 6789 | 2236 | 860 | 1376 | 12/12 | 271.51 |
| CD4 T cells | edgeR QL unpaired | ~ condition | 6789 | 1030 | 653 | 377 | 12/12 | 1.20 |
| CD4 T cells | edgeR QL paired | ~ donor + condition | 6789 | 1588 | 874 | 714 | 12/12 | 1.20 |
| CD4 T cells | limma unpaired | ~ condition | 6789 | 791 | 542 | 249 | 12/12 | 0.06 |
| CD4 T cells | limma paired | ~ donor + condition | 6789 | 1107 | 688 | 419 | 12/12 | 0.06 |
| FCGR3A+ Monocytes | Cell Wilcoxon | cells pooled | 3237 | 1850 | 681 | 1169 | 12/12 | 83.71 |
| FCGR3A+ Monocytes | Cell Welch t | cells pooled | 3237 | 1862 | 663 | 1199 | 12/12 | 75.14 |
| FCGR3A+ Monocytes | edgeR QL unpaired | ~ condition | 3237 | 1247 | 721 | 526 | 12/12 | 0.49 |
| FCGR3A+ Monocytes | edgeR QL paired | ~ donor + condition | 3237 | 1348 | 766 | 582 | 12/12 | 0.49 |
| FCGR3A+ Monocytes | limma unpaired | ~ condition | 3237 | 1102 | 661 | 441 | 12/12 | 0.34 |
| FCGR3A+ Monocytes | limma paired | ~ donor + condition | 3237 | 1171 | 705 | 466 | 12/12 | 0.34 |

Every method recovered all 12 panel genes, all upregulated, in all four cell types, so the panel does not separate the methods on recall. The methods differ in how many other genes they call and in their null error: cell-level tests call the most genes, but their mean null false-positive counts are two to three orders of magnitude higher than those of the pseudobulk tests. The paired donor design called more genes than the unpaired design in every cell type, most clearly in CD4 T cells (edgeR QL: 1588 versus 1030; limma: 1107 versus 791).

Spearman correlation of log2 fold changes between cell-level Wilcoxon and paired edgeR QL was 0.904 (B cells), 0.833 (CD14+ monocytes), 0.862 (CD4 T cells) and 0.882 (FCGR3A+ monocytes). Cell-level fold changes are differences in mean log1p-normalised expression divided by log(2), so they are not on exactly the same scale as pseudobulk log2 fold changes; the two cell-level tests share this definition and therefore have identical fold changes.

### Pseudoreplication scaling in control CD14+ monocytes

![Scaling](figures/fig3_pseudoreplication_scaling.png)

| Cells per donor | Method | Tests | Median genes FDR < 0.05 | Mean genes FDR < 0.05 | Mean fraction p < 0.05 |
| --- | --- | --- | --- | --- | --- |
| 25 | Cell Wilcoxon | 105 | 1 | 1.94 | 0.057 |
| 25 | Cell Welch t | 105 | 1 | 1.50 | 0.056 |
| 25 | Pseudobulk edgeR QL | 105 | 3 | 3.10 | 0.051 |
| 25 | Pseudobulk limma | 105 | 0 | 0.00 | 0.051 |
| 50 | Cell Wilcoxon | 105 | 12 | 14.64 | 0.076 |
| 50 | Cell Welch t | 105 | 10 | 12.29 | 0.075 |
| 50 | Pseudobulk edgeR QL | 105 | 1 | 2.03 | 0.054 |
| 50 | Pseudobulk limma | 105 | 0 | 0.68 | 0.047 |
| 100 | Cell Wilcoxon | 105 | 62 | 74.39 | 0.104 |
| 100 | Cell Welch t | 105 | 60 | 70.68 | 0.101 |
| 100 | Pseudobulk edgeR QL | 105 | 0 | 0.60 | 0.052 |
| 100 | Pseudobulk limma | 105 | 0 | 0.37 | 0.047 |
| all | Cell Wilcoxon | 35 | 283 | 325.20 | 0.163 |
| all | Cell Welch t | 35 | 286 | 296.09 | 0.153 |
| all | Pseudobulk edgeR QL | 35 | 0 | 0.49 | 0.046 |
| all | Pseudobulk limma | 35 | 0 | 0.26 | 0.043 |

Cell-level false positives rose steeply with the number of cells per donor, from a median of 1 gene at 25 cells to 283 (Wilcoxon) and 286 (Welch) with all cells. Pseudobulk counts stayed low at every size. At 25 cells per donor, edgeR QL had a higher median (3) than the cell-level tests (1), so with very shallow pseudobulk samples the advantage of aggregation was not present for edgeR QL; limma stayed at a median of 0.

## Limitations

- One dataset, eight donors, and one strong perturbation. The size of the inflation depends on donor heterogeneity and cell numbers.
- The null uses partitions of donors rather than simulated data. Donor groups can differ by chance, so a small number of pseudobulk calls is expected and is not necessarily a calibration failure.
- Only four cell types had at least 20 cells per donor in both conditions.
- Cell-level tests were run on log-normalised counts, as is common in single-cell workflows; other cell-level models (for example negative-binomial GLMs with donor covariates, or mixed models) were not evaluated.
- The ISG panel is saturated in this dataset and measures recovery only for strongly induced genes.
- Doublet and cell-type labels are those deposited by the original authors.

## Reproduction

~~~bash
python -m pip install -r requirements.txt   # Python packages
# R (>= 4.3) with edgeR and limma is required for the pseudobulk tests; set RSCRIPT if Rscript is not on PATH
bash run_all.sh
python -m pytest -q tests
~~~

run_all.sh downloads and checks the data, runs QC and pseudobulk aggregation, the null calibration, the stimulation analysis and the scaling analysis, and redraws the figures. Raw files are stored in data/raw/ and intermediate pseudobulk matrices in data/work/; neither is tracked.

## Repository layout

~~~
scripts/01_download_data.py            download and checksum the GEO files
scripts/02_qc_pseudobulk.py            QC tables and pseudobulk summaries
scripts/03_null_calibration.py         35 donor partitions on control cells
scripts/04_perturbation_recovery.py    IFN-beta versus control, paired and unpaired
scripts/05_pseudoreplication_scaling.py subsampling of control CD14+ monocytes
scripts/pseudobulk_de.R                edgeR QL and limma pseudobulk tests
src/pseudobulk_bench/                  loading, aggregation, splits, tests, figures
results/                               recorded tables (CSV, JSON)
figures/                               PNG (300 dpi) and SVG figures
tests/                                 unit tests and README consistency checks
~~~

## References

- Kang HM, et al. (2018) *Nature Biotechnology* 36:89-94. doi:10.1038/nbt.4042
- Crowell HL, et al. (2020) muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications* 11:6077.
- Squair JW, et al. (2021) Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692.
- Robinson MD, McCarthy DJ, Smyth GK (2010) edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26:139-140.
- Ritchie ME, et al. (2015) limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43:e47.

## License

MIT. See [LICENSE](LICENSE).
