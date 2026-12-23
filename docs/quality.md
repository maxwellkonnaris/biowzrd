# Study quality

Start in **Start here → Check a folder → Open quality demo → Open report**. Click **LIB-10**. Its raw Q30, retained reads and library size differ from most of the synthetic cohort. The drawer shows the source of each measurement and both mate profiles. Select **Files** to inspect the saved digests. Use **Export view** to save your current filtered preview.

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
