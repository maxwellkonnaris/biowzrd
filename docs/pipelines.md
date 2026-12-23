# Running and replaying a public study

Go to **Run a pipeline** in the workbench. Choose **example** for a local demonstration, or select a recipe and browse to a dedicated input folder. Each run needs a new destination. The command-line equivalent from the universal package is

~~~sh
python biowzrd.pyz pipeline -o first-run
python biowzrd.pyz verify first-run
python biowzrd.pyz replay first-run -o second-run
~~~

The first run generates artificial paired reads and a separate artificial count matrix, audits the sample sheet and computes descriptive composition summaries. Expect three stages, 38 analytical files and a report. Replay checks the first directory, repeats the analysis from scratch and requires exact agreement of the analytical files. **replayed** becomes **true** on success. No account or network is needed.

## Choose a recipe

The following names are relative to **--inputs**. Use tab-delimited text with a header unless indicated. **samples.tsv** requires one unique **Sample** per column in **counts.tsv**, where the first column contains feature IDs. Counts must be raw nonnegative integers. Labels, including leading zeros, matter. **Group** is the default condition column for differential abundance. Change **--group**, **--case**, **--control** and optionally **--pair** to match the study.

| Recipe | Files | Main output |
| --- | --- | --- |
| example | Generated automatically | A complete offline check |
| example-da | Generated automatically, requires ALDEx3 | Example contrast, group B relative to A |
| quality | dataset/ containing downloaded files and optional QC reports | Replayable inventory and [quality dashboard](quality.md) under steps/audit/ |
| metadata | samples.tsv | Missingness and ID audit |
| read-quality | samples.tsv, reads/ | Matched FASTQ read metrics and file hashes |
| fastp-summary | qc/ containing fastp JSON reports | Cross-run filtering summaries |
| bulk, bulk-da | samples.tsv, counts.tsv | Matrix summaries, optionally ALDEx3 |
| cohort, cohort-da | samples.tsv, counts.tsv, reads/ | Linked QC and supplied counts, optionally ALDEx3 |
| diversity | samples.tsv, counts.tsv | Diversity and pairwise distances, CLR offset 0.5 |
| featurecounts, featurecounts-da | samples.tsv, featureCounts.txt | Integer featureCounts import and count analysis |
| single-cell, single-cell-da | samples.tsv, barcodes.tsv and matrix/ | 10x QC and summed sample counts, optionally ALDEx3 |
| sensitivity-da | samples.tsv, counts.tsv | Three ALDEx3 fits with matched seeds and a side-by-side table |
| geo-study | raw.tsv.gz and series.txt.gz from the GEO import | Matched sample sheet, counts, library and feature summaries |
| gdc, gdc-da | samples.tsv and star/ | Unstranded GDC STAR gene counts, annotations and optional ALDEx3 |
| salmon, kallisto, rsem | samples.tsv and folder named for the recipe | Fractional estimates and TPM matrices, library totals |
| fastqc | qc/ with *_fastqc.zip or *summary.txt files | Per-file and per-module flags |
| peaks | peaks/ with BED, narrowPeak or broadPeak files | Merged intervals, coverage and pairwise Jaccard |
| methylation | sites.cov | Depth-weighted methylation fractions |
| variants | cohort.vcf | Filter status, call rate and diploid heterozygosity |
| enrichment | selected.txt, tested.txt, sets.gmt | Overrepresentation among the eligible tested IDs |

[Public study file layouts, examples and limitations](public-studies.md) cover the GEO, expression and assay recipes.

For 10x data, place **matrix.mtx**, **features.tsv** and **barcodes.tsv** in **matrix/**. These can also be gzip compressed. The separate **barcodes.tsv** one level up must contain **Barcode** and **Sample**. Prepare the relevant cell population and modality before aggregation. Define each sample as a biological unit under one condition. For a matched design use separate sample IDs and a subject column. Treating every cell as an independent replicate is not supported. For cohort analyses, read basenames must match sample IDs. The quality stage does not infer feature counts from FASTQ.

## Differential abundance uses ALDEx3 exclusively

Use **Check installation** or **biowzrd doctor** to inspect the active R environment. The application invokes **Rscript --vanilla** and expects [ALDEx3](https://github.com/jsilve24/ALDEx3) in that R library. No other method runs if it is unavailable. The validated reference is [ALDEx3 1.0.2 at aa609fa](https://github.com/jsilve24/ALDEx3/tree/aa609fae671f348aaed24832a128c32a2d75e9d4). Activate your R environment before launching biowzrd. Installation of biowzrd leaves ALDEx3 untouched. A descriptive command without a contrast remains independent of R.

~~~sh
biowzrd pipeline --recipe example-da --pair Pair -o paired-example
biowzrd pipeline --recipe bulk-da --inputs cohort --group Group --case B --control A --gamma 0.5 --draws 2000 --seed 42 -o study
biowzrd replay study --inputs cohort -o study-check
biowzrd pipeline --recipe sensitivity-da --inputs cohort --case B --control A --gamma 0.5 -o scale-check
~~~

**Target and estimation.** Each test uses ALDEx3's linear model on sampled log₂ compositions plus the modeled log₂ scale. The condition coefficient estimates case minus control under that scale assumption. Case is coded 1, control 0. With **--pair**, a categorical subject fixed effect is included and every pair must contain exactly one observation from each condition. At least two independent biological samples per group or two complete pairs are required. This structural minimum does not ensure adequate power. The interface does not adjust for additional batches, repeated time points or other confounders.

**Scale.** The adapter passes the retained raw counts to **ALDEx3::aldex** with **clr.sm**, gamma 0.5 by default and 2,000 Monte Carlo draws. Gamma controls scale uncertainty on the log₂ coefficient scale. It is an assumption, not an estimated property of the cohort. The sensitivity recipe fits zero, the chosen positive gamma and twice that gamma. Gamma zero still leaves composition uncertainty. Inspect **sensitivity.tsv** for effect direction and adjusted p-value changes across these settings. Do not select the gamma producing the most significant result. Total abundance is not identified from counts alone. A separate descriptive CLR pseudocount never enters ALDEx3.

**Uncertainty.** In **contrast.tsv**, **mean_log2_effect** and **mean_hc3_se** average the fitted coefficient and HC3 standard error over draws. The latter is not a pooled standard error or a confidence interval. **p** and **p_adj_bh** come directly from ALDEx3 using two-sided t.HC3 testing and BH adjustment. Each scale setting has its own testing family. Blank estimates are unavailable. Interpret results conditional on the design, filtering, scale model and Monte Carlo precision. Check more draws and independent seeds when conclusions are close to a threshold. **aldex3_model.tsv** stores software and model details. Consult the stage report for warnings.

## Reproducibility boundary

- **run.lock.json** records ordered, resolved step arguments, relative inputs and SHA-256 values, biowzrd code or executable digest, Python version, system, architecture, applicable NumPy or R and ALDEx3 identity, and stage file hashes. Keep the original executable or wheel and the original input data. The lock detects differences and cannot reinstall missing software. It is not a full filesystem or container snapshot.
- **stages.tsv** records stage start and finish times. **steps/** holds complete outputs. The top-level preview has a limited selection of tables. Read the individual reports for all method notes, settings and warnings. An interrupted analysis remains **INCOMPLETE**.
- **verify** checks saved outputs against their manifests. **replay** requires the same executable or source identity, matching runtime fields and input digests. It compares all stage TSV, CSV and example FASTQ files byte for byte. Presentation files and timestamps vary across runs. Even numerical rounding differences can stop replay. Preserve results and investigate before changing an environment. A checksum is meaningful only relative to a trusted manifest.
- Inputs can move as a unit. Use the same relative names below **--inputs**. Keep run folders outside scanned input directories. Linked files are refused. Never run an untrusted project or a job whose effects you have not reviewed.
- A successful replay says the tested analysis repeated under the checked conditions. It does not establish independent replication or validate a scientific claim.

## Custom recipes and AI clients

Use **biowzrd pipeline --spec docs/custom-pipeline.json --inputs cohort -o custom-run** to run the included workflow. Use a list of up to 24 ordinary JSON jobs. Each output is a unique lowercase step name or, for a single-table producer, a name ending in **.tsv**. Paths must start with **inputs/** or point to an earlier **steps/** output. Pipeline steps are limited to approved local tools. No shell strings, network transfers, arbitrary R expressions, nested pipelines or upstream workflow execution are allowed. **biowzrd schema** describes the full command catalog. The separate MCP service remains restricted to local summaries.

## Updates and external coverage

**Workflow library** lists runnable recipes separately from 32 external references in the bundled snapshot. Select **Live catalog** for a fresh [nf-core metadata](https://nf-co.re/pipelines.json) check. Use **Check weekly on launch** to opt in for a workspace. The next launch checks if the last completed refresh is at least seven days old. A failed check leaves previous reports intact. Find saved checks under **release-checks/**. Turn off the checkbox to stop checking. No background service runs while the app is closed.

The catalog restricts discovery to reviewed project names, rejects development tags and records the highest numbered published stable release, listed revision, source, release date and Nextflow requirement. New versions, retagging and removals are flagged against the bundled snapshot. Stars indicate interest and do not establish adoption or accuracy. A release check never downloads or executes workflow code, installs a dependency or edits a lock. External entries require evaluation in their own environment. Biowzrd does not claim to execute the whole nf-core collection.

The repository also includes a weekly read-only GitHub Actions refresh. The schedule applies once that workflow is on the default branch. It publishes an inspectable catalog artifact, leaving package upgrades for review and regression testing.
