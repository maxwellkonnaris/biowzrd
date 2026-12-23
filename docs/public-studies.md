# From a public study to a replayable report

## Try a real RNA sequencing study

In the workbench, choose **Preview GEO study**, review the proposed files in **Result JSON**, then choose **Prepare download → Download and import** and confirm. This example uses [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778), a study of human airway smooth muscle cells. For another study, use **Get GEO counts**, change the accession and choose the genome build listed by GEO.

**Open report** shows which samples have counts, their library sizes and the submitted annotations. The example files tested here contain 16 samples and 39,376 feature rows. The count table and Series Matrix are joined by GSM accession, regardless of column order. Any metadata-only samples appear in **excluded.tsv**. A count column without metadata stops the import.

Choose **Select a cohort**, pick **trait_treatment**, and check **Untreated** and **Dexamethasone**. There should be four of each. The picker appears when the complete sample sheet fits in the report preview. Otherwise enter the exact column name and one value per line. Review **trait_cell line** to confirm that each of the four cell lines has one sample under each treatment. Choose **Analyze counts** and run the bulk recipe for a descriptive report. The RNA study is an example of data handling, with no clinical interpretation.

## Run the example from a terminal

From the universal bundle, run the commands below. The first previews two expected URLs without making a request. Only the second contacts NCBI. The final two work offline.

~~~sh
python biowzrd.pyz geo GSE52778 -o airway
python biowzrd.pyz geo GSE52778 --execute -o airway
python biowzrd.pyz pipeline --spec docs/airway.json --inputs airway -o comparison
python biowzrd.pyz replay comparison --inputs airway -o repeated
~~~

Open **comparison/report.html**. The [three local steps](airway.json) reimport the downloaded files, retain eight samples and summarize counts by treatment. Expect **replayed** to be **true** when the input bytes, runtime and analytical outputs match. Use **--recipe geo-study** instead of **--spec docs/airway.json** for all samples. Use a new destination each time. The downloaded files, source URLs and SHA-256 digests stay in the import folder. Preserve that folder separately from the analysis.

For an optional paired contrast, activate the [ALDEx3 environment](pipelines.md#differential-abundance-uses-aldex3-exclusively) and review the design, scale assumptions and memory needs first. **Set up ALDEx3** opens the equivalent form after cohort selection. Enter both labels and the pair column. The default analysis uses 2,000 draws and can be memory intensive on large matrices.

~~~sh
python biowzrd.pyz pipeline --recipe bulk-da --inputs comparison/steps/paired --group trait_treatment --case Dexamethasone --control Untreated --pair "trait_cell line" -o paired-analysis
~~~

The default descriptive pipeline runs without R. Only ALDEx3 runs differential abundance. Four pairs provide limited independent information. Check sensitivity to scale and model assumptions before interpreting effects.

## Which studies work?

The downloader expects an [NCBI-generated raw RNA count matrix](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) and one Series Matrix with matching sample identifiers. It does not resolve multi-platform file choices, submitter-specific supplements or access-controlled studies. Each download is limited to 128 MiB compressed and 512 MiB expanded. Matrix import accepts up to five million cells. For compatible local files, use **Import local GEO files**. Do not supply normalized values, even if they happen to be integers. The software cannot establish measurement units from numbers alone.

## Expression data from other sources

Place one file per sample in the indicated folder. Use a tab-delimited **samples.tsv** next to the folder with **Sample** and **File** columns, plus any study design columns. Use distinct filenames with no path components. Keep the original feature identifiers and the same reference annotation across samples. Rows can be in different orders. Inconsistent feature sets stop the import.

~~~text
Sample	File	Group
S01	S01.tsv	A
S02	S02.tsv	B
~~~

This illustrates file matching only. One sample per group is insufficient for a contrast.

| Recipe | Input folder | Content |
| --- | --- | --- |
| gdc, gdc-da | star/ | [GDC STAR counts](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) with gene_id, gene_name, gene_type and unstranded |
| salmon | salmon/ | [quant.sf](https://salmon.readthedocs.io/en/latest/file_formats.html) with Name, NumReads and TPM |
| kallisto | kallisto/ | abundance.tsv with target_id, est_counts and tpm |
| rsem | rsem/ | genes.results with gene_id, expected_count and TPM |

The GDC recipes use the unstranded column. Confirm that choice for the assay. For a specified stranded column, use the **gdc** tool with **--strand stranded_first** or **--strand stranded_second**. STAR summary rows are reported separately. The three estimate recipes preserve fractional counts and TPM in separate matrices and never start a differential analysis.

## Assay quality checks

| Recipe | What to supply | What to review |
| --- | --- | --- |
| fastqc | FastQC ZIP files or uniquely named summary.txt files in qc/ | Module flags and file-level counts. Review the original plots before excluding a sample. |
| peaks | 2–50 BED, narrowPeak or broadPeak files in peaks/ | Shared and union bases, plus their ratio. Use identical genome builds and chromosome labels. Coordinates are zero-based and half-open. Strand and peak scores are ignored. |
| methylation | sites.cov, six-column Bismark coverage | Sorted, unique one-based sites within each chromosome. Pooled methylated calls divided by all calls weights deeper sites more heavily. The standalone command accepts --min-depth. |
| variants | cohort.vcf with GT first in FORMAT | Call rates include all records. Partial calls count as missing. Heterozygosity uses fully called diploid records. FILTER values PASS and . are counted separately. |

Run a recipe with **python biowzrd.pyz pipeline --recipe peaks --inputs project -o overlap**. Substitute the recipe and destination for each assay. Direct commands also accept gzip-compressed BED, coverage and VCF inputs. Reports and TSVs may contain sample metadata. Review them before sharing and treat imported spreadsheet cells as untrusted text.
