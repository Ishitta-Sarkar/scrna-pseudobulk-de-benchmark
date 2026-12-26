# Data

The input data are not stored in the repository. Run `python scripts/01_download_data.py` to download them from GEO into `data/raw/`.

| File | Content | Source |
| --- | --- | --- |
| GSE96583_RAW.tar | Archive containing the count matrices and barcode lists | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/GSE96583_RAW.tar |
| GSM2560248_2.1.mtx.gz | Batch 2 control, genes x cells UMI counts (Matrix Market) | inside GSE96583_RAW.tar |
| GSM2560248_barcodes.tsv.gz | Barcodes for GSM2560248 | inside GSE96583_RAW.tar |
| GSM2560249_2.2.mtx.gz | Batch 2 IFN-beta stimulated, genes x cells UMI counts | inside GSE96583_RAW.tar |
| GSM2560249_barcodes.tsv.gz | Barcodes for GSM2560249 | inside GSE96583_RAW.tar |
| GSE96583_batch2.genes.tsv.gz | Ensembl gene identifiers and gene symbols | GEO supplementary files |
| GSE96583_batch2.total.tsne.df.tsv.gz | Cell metadata: donor (`ind`), condition (`stim`), cell type (`cell`), singlet classification (`multiplets`) | GEO supplementary files |

Each file is checked against a recorded SHA-256 checksum after download.

`data/work/` holds intermediate pseudobulk matrices exchanged with the edgeR/limma script and is created by the analysis scripts.

Study: Kang HM, et al. Nature Biotechnology 36, 89-94 (2018). GEO accession GSE96583.
