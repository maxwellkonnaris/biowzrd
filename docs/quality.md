# Study quality

Start in **Start here → Check a folder → Open quality demo → Open report**. Click **LIB-10**. Its raw Q30, retained reads and library size differ from most of the synthetic cohort. The drawer shows the source of each measurement and both mate profiles. Select **Files** to inspect the saved digests. Use **Export view** to save your current filtered preview.

## Explore the data

The [sample explorer](explore.md) uses full sample columns for distributions, scatterplots and heatmaps. The **Splicing & strand** tab appears with supported STAR or RSeQC outputs. Open a sample to inspect its metadata, read distributions and cycle profiles.

## Review a download

Run from the universal bundle or replace **python biowzrd.pyz** with the installed **biowzrd** command. Use a dedicated study folder and a new output location outside it. The scanner reads complete files, so expect substantial disk I/O on large studies. It performs no network requests and never rewrites, quarantines or removes inputs.

~~~sh
python biowzrd.pyz quality --demo -o quality-example
python biowzrd.pyz verify quality-example
~~~

Expect 12 synthetic samples, 24 matched read files, 4,182 reads, no blockers and review flags for LIB-10. The example uses temporary data. The saved report retains measurements and file fingerprints.

| Starting point | Command |
| --- | --- |
| [GEO import](public-studies.md) | `biowzrd quality --directory airway --group trait_treatment --similarity -o airway-review` |
| ENA reads and original runs table | `biowzrd quality --directory reads --manifest runs.tsv -o transfer-review` |
| Completed study and an earlier inventory | `biowzrd quality --directory study --manifest first-review/files.tsv -o second-review` |
| Counts with an annotated sample sheet | `biowzrd quality --directory study --group Condition --batch Batch --similarity -o design-review` |
| Recipe with input and environment lock | `biowzrd pipeline --recipe quality --inputs project -o locked-review` |

For the recipe, store data in **project/dataset/** and open **locked-review/steps/audit/report.html**. Replay with **biowzrd replay locked-review --inputs project -o repeated**. To check changes since an earlier scan, use the previous inventory instead of replay. Replay requires unchanged inputs.

## Read the evidence in order

1. **Files** lists visible files recursively. It shows size, type, local SHA-256, available archive URL, expected and observed digest, and ENA accessions when provided. Missing files remain visible. An ENA runs table checks archive MD5 and expected bytes for exact filenames. A GEO directory can have both a local checksums.json and a sources.tsv receipt. File integrity depends on the trustworthiness of these records.
2. **Findings** separates blockers such as broken files, conflicting measurements and missing mates from review flags such as a high deviation or FastQC warning. A completed scan may have blockers. Check them before interpreting downstream metrics. A file that differs from its digest can still be parsed to aid diagnosis.
3. **Samples** brings together measured values by exact ID. A blank cell means unavailable. Sample labels are derived from filenames or report fields as described below. Check aliases, multiple lanes, biological units and processing stages. A repeated label with two sources for the same numeric metric raises a blocker and the conflicting value is withheld.
4. **Group comparisons** reports the number measured, number missing within measured sample rows, median, median absolute deviation (MAD), minimum and maximum. The optional **Design** table cross-tabulates nonblank group and batch labels on the sample sheet. Complete separation triggers a warning. Partial coverage can also limit valid comparisons. The table alone cannot establish a batch effect.
5. **Evidence**, **Modules**, **Read cycles** and optional **Similarity** provide the source measurements. No automatic sample exclusion or differential testing takes place.

## File recognition

The default manifest search order is **checksums.json**, **SHA256SUMS**, then **sources.tsv** in the study root. Specify **--manifest** to override. SHA256SUMS uses a hex digest, a space, a space or asterisk, then a relative filename. Tabular snapshots require **file** and **sha256**. A previous **files.tsv** with missing records is unsuitable as a baseline. A digest computed during the current scan only records bytes. It cannot establish download completeness. Unknown formats receive file-level checks only. Hidden paths are skipped. Use ordinary unlinked files. Concurrent input changes cause the scan to stop.

| Input | How it is used |
| --- | --- |
| FASTQ, optionally gzip or bzip2 | Conventional single files or pairs such as S1_R1.fastq.gz and S1_R2.fastq.gz. Unwrapped four-line records. Pair count, orientation tags and synchronized identifiers are checked. The lane portion of an ID is retained. |
| FastQC *_fastqc.zip or *summary.txt | Reads the summary without extracting archives. Uses the reported read filename to group mate flags. WARN and FAIL prompt review. |
| fastp.json, *.fastp.json or *_report.json | Before and after read totals, retention and post-filter Q30. Uses filename stem or parent folder for fastp.json. |
| STAR *Log.final.out | Input reads and mapping percentages. Uses the filename prefix or parent directory. |
| featureCounts *.summary | Assigned fraction from status totals per column. Uses the input basename without BAM, SAM or CRAM extension. |
| multiqc_general_stats.txt | Imports finite numeric columns with a Sample column. Keeps original units and prefixes metric names with multiqc. No arbitrary MultiQC HTML is executed. |
| counts.tsv and samples.tsv at study root | Integer feature-by-sample matrix and a sheet keyed by Sample. Override with **--counts**, **--metadata** and **--key**. User-supplied group and batch columns must correspond to the intended study design. |

## What each number means

Read counts include both mates. Q20 and Q30 are whole-library base fractions at or above each Phred+33 score. GC uses only A/C/G/T calls. Ambiguity uses all bases. Per-cycle means and Q30 use the first 10,000 records in each file and up to 300 cycles. This preview may miss late-run shifts. Fastp retention is reads after filtering divided by reads before filtering. Different filtering settings can change it. A count mismatch between FASTQ and fastp may reflect different processing stages.

Library size is the sum of raw counts. Detection means positive counts. Top share is the largest count divided by the library total. Effective features is the exponential of Shannon entropy using natural logs. None of these estimates absolute biological abundance. An empty library is a blocker.

With **--similarity**, Hellinger distance equals the square root of half the sum of squared differences between square-root proportions. It ranges from zero to one. Empty libraries are omitted. Values below 1e-12 prompt review for identical composition. This cannot establish sample identity. Requests above 100 samples or 30 million feature-by-pair comparisons are reported as unsupported. Count matrices have a five-million-cell limit.

For each eligible metric, the robust score is **0.67448975 × (value − median) / MAD**, with MAD computed around the sample median. The default review cutoff is an absolute score above 3.5. **--z-limit** changes it. No score is assigned with fewer than six measured samples or zero MAD. With **--group**, only samples with nonblank, matching group labels enter the reference distribution. Mixing protocols can create misleading deviations. These are descriptive screens without calibrated error probabilities. No flags does not imply sufficient data or fitness for a particular analysis.

## Automation and scale

~~~sh
biowzrd --json quality --directory study --min-q30 0.85 --min-retention 0.70 --fail-on review -o gated
~~~

These rates illustrate configuration. Choose thresholds for the assay and intended use. Neither rate has a default cutoff. Missing requested measurements also prompt review. **--fail-on blocker** stops on blockers. **--fail-on review** also stops on review flags. The completed report is preserved and the command exits with code 1. The default **never** returns success after report generation. An invalid invocation, invalid manifest or unsafe filesystem state can prevent report creation.

The dashboard and report.json preview up to 2,500 rows, 80 columns and roughly 60,000 cells per table. The chart displays up to 150 samples at a time. Detailed TSVs contain all rows. Use these for automated decisions and large studies. The dashboard escapes embedded data and exports a spreadsheet-safe preview. Treat raw TSV fields as untrusted text. Sample identifiers, paths and source URLs can be sensitive. Review before sharing.

## Contamination and sample identity

A matching download digest establishes agreement with a recorded file. It cannot establish the origin of the molecules in that file. The top of the report identifies which evidence was available. **No flags** means no configured rule fired. It gives no assurance about unmeasured contamination, swaps or assay suitability.

Put existing reports alongside the study files. Biowzrd imports results locally. It does not run the upstream programs, upload reads, assign donors or change sample labels.

| File | Evidence and interpretation |
| --- | --- |
| **study.selfSM** | [VerifyBamID or VerifyBamID2](https://github.com/Griffan/VerifyBamID) genotype-free FREEMIX, keyed by #SEQ_ID. Check #SNPS, reference panel and ancestry assumptions. Zero sites invalidate the estimate. |
| **A.contamination.table**, **A.contamination.tsv** or **contamination.table** | [GATK CalculateContamination](https://gatk.broadinstitute.org/hc/en-us/articles/360036480492-CalculateContamination) sample, contamination and reported error. The [model's fallback](https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/contamination/ContaminationModel.java) of zero with error one is uninformative and triggers a blocker. |
| **study.crosscheck_metrics** or **study.crosscheck_metrics.txt** | Picard [CrosscheckFingerprints](https://github.com/broadinstitute/picard/blob/master/src/main/java/picard/fingerprint/CrosscheckMetric.java) group labels, comparison level, result and log odds in fingerprints.tsv. Unexpected matches, unexpected mismatches and inconclusive comparisons prompt review. Check the expected relationships and original thresholds. Counts are comparison rows, including any reciprocal pairs. Maximum 100,000 rows per file. |
| **A.wgs_metrics** or **A.wgs_metrics.txt** | One [Picard WGS metrics](https://github.com/broadinstitute/picard/blob/master/src/main/java/picard/analysis/WgsMetrics.java) row for sample A. Compare mean depth with fractions of the assessed territory covered at least 1× and 20×, plus 10× and 30× if reported. Confirm the reference and interval set before comparing samples. A genome-wide average cannot establish coverage at a particular site. |

The two human DNA mixture estimates have different models. They stay separate. Use **--max-freemix** and **--max-gatk-contamination** only with an assay-specific policy. Values are fractions between zero and one. A value strictly above the chosen limit or a missing requested measurement prompts review. By default the dashboard shows the highest available estimate per method without imposing a cutoff. A missing result stays blank. Check the source file for malformed rows, unsupported formats or duplicate IDs before acting on a blocker.

## Negative controls

With **counts.tsv**, add **QC_role** to **samples.tsv**. Explicitly label every row **negative**, **sample** or **ignore**. Add **QC_batch** to match controls to specimens from the same preparation batch. An explicit **--batch** column takes precedence. Without either, all samples are compared together. Use that default only for a single comparable batch. The application never infers controls from filenames.

| Sample | QC_role | QC_batch |
| --- | --- | --- |
| blank01 | negative | plate1 |
| blank02 | negative | plate1 |
| library01 | sample | plate1 |
| library02 | sample | plate1 |

Choose **Check a folder** or run `biowzrd quality --directory study -o review`. **Negative controls** shows usable denominators by batch. **Blank prevalence** lists features detected in at least one matched negative. A detection means a positive raw count. For each role the proportion is the number of nonempty libraries with a detection divided by all nonempty libraries of that role in that batch. For example, 2/2 negatives versus 1/2 specimens triggers a review. A missing or empty negative cannot establish absence and stays out of the denominator. A batch needs both roles, and fewer than two usable libraries of either role triggers a warning. The report limits this table to 100,000 feature–batch rows and requests a smaller batch on overflow.

Only **sample** rows enter cohort baselines and configured thresholds when roles are supplied. All files and measurable libraries remain visible. A blank with no counts prompts review. An empty specimen library blocks interpretation. **ignore** omits a library from control comparisons and cohort baselines, while file checks still apply.

This descriptive screen uses the direction of the prevalence difference. It has no calibrated false-positive rate. It does not perform decontam's statistical tests, infer the contamination fraction, identify a source or remove features. Sparse observations, unequal sequencing depth, carryover into blanks, low biomass and many comparisons can all produce positive differences. Check controls, processing history and batch replication before deciding whether to repeat an analysis.

## Why these checks

- **FASTQ quality.** For each Phred+33 quality Q, estimated error probability is 10 raised to the power −Q/10. The sum across every base divided by reads gives expected errors per read. Dividing the sum by total bases and multiplying by one million adjusts for length. These are predicted errors conditional on calibration. Systematic errors can escape them. Read N50 is the length where the longest reads first account for half of sequenced bases, including both mates. Compare within similar platforms and protocols. See [Edgar and Flyvbjerg](https://doi.org/10.1093/bioinformatics/btv401) and [direct RNA calibration and systematic errors](https://doi.org/10.1186/s12864-024-10440-w).
- **DNA mixtures and identity.** [Ancestry-aware contamination estimation](https://pmc.ncbi.nlm.nih.gov/articles/PMC7050530/) and [cross-assay fingerprint comparisons](https://doi.org/10.1038/s41467-020-17453-5) address different errors. A fully swapped sample may show very little mixture. Neither test establishes the source of an index-hopping event.
- **Blanks.** [Salter et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4228153/), [Davis et al.](https://doi.org/10.1186/s40168-018-0605-2) and the [low-biomass reporting guidelines](https://doi.org/10.1038/s41564-025-02035-2) motivate keeping control identities, batch and denominators visible. A feature found in a blank can also be genuine in a specimen.
- **Coverage and method bias.** [Genome sequencing validation guidance](https://pmc.ncbi.nlm.nih.gov/articles/PMC7585436/) and [sequence bias measurements](https://doi.org/10.1186/gb-2013-14-5-r51) support reviewing breadth alongside average depth. This report does not assess variant call accuracy or clinical validity.
- **RNA and single-cell data.** [Multi-center RNA benchmarking](https://doi.org/10.1038/s41467-024-50420-y), [RNA degradation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5502589/), [cross-sample RNA contamination](https://doi.org/10.1038/s41467-020-15821-9) and [tissue-specific mitochondrial proportions](https://pmc.ncbi.nlm.nih.gov/articles/PMC8599307/) limit what can be concluded from counts alone. The report avoids inferring ambient RNA, doublets, degradation or cross-sample leakage from a universal cutoff.
