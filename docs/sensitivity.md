# Which preprocessing steps move the final counts?

In the workbench, open **Rank processing steps**, check **Demo**, and select **Run tool**. For the same two synthetic communities from the command line, run

~~~sh
biowzrd sensitivity --demo -o review
biowzrd verify review
biowzrd replay review -o repeat
~~~

Open `review/report.html` offline. The first chart ranks final relative abundance. Click a bar to inspect the tested settings, background range and features. Switch to depth, number of features present or feature counts. Compare the intermediate and final views to see whether downstream processing attenuated a change. Inspect empty samples, missing controls and omissions before interpreting ranks. The [matrix benchmark](benchmark.md) still provides paired tests, detection and profile distances for named pipelines.

## Read the automatic method comparison

The report opens with the largest measured step that has multiple methods in every contributing background, when available. Each bar shows total variance and the percentages explained by differences between method averages and by changing settings within methods. These shares apply to that step and the tested settings. Different levels of filtering stringency can drive large differences. A large percentage can accompany very little total variation.

Select a step to see the following panels. The initial background has the most eligible samples for the selected measure. Change **Background** to inspect another matched configuration.

* **Compare methods and settings** groups all tested choices by method. Shaded rows average settings equally. Assigned, lost and unassigned are totals across samples. Features per sample is the arithmetic mean across samples. Totals include empty samples. Missing accounting stays blank in the exported tables. The within-method variance column uses the selected measure and matched sample weights.
* **Which samples changed?** automatically compares two method means, or two settings when only one method is available. Choose any two means or settings to see paired values and the signed difference B minus A. Switch between assigned counts, detected features, lost and unassigned counts. The horizontal axis adjusts to the displayed range. Sorting is by absolute difference. Repeated visits are separate rows, not independent replicates.
* **All settings by sample** compares every choice. The method gap is the maximum minus minimum of the per-sample method means. The last two columns are unweighted components for the selected variance measure. A missing proportion is distinct from an observed zero count.
* The feature panel separates across- and within-method contributions to count or composition variance. Background rows show how the result changes with the rest of the pipeline. Review failed runs and excluded samples before interpreting rankings.

Save the paired differences, method results or sample comparison directly from the offline report. The complete `method_results.tsv` contains one row per setting and one mean per method, background and stage. The complete `sample_sensitivity.tsv` contains each eligible sample's variance components and weight. Sum the weighted components within a background, then average across eligible backgrounds to reproduce the step totals. The JSON report previews up to 200 rows per summary table. Controls and incomplete choice panels are excluded from method averages. These breakdowns describe preprocessing sensitivity. They do not estimate biological variance or establish accuracy.

## Run on amplicon reads

~~~sh
biowzrd sensitivity --inputs reads --backgrounds 2 -o pilot
biowzrd sensitivity --inputs reads --backgrounds 10 --vsearch --dada2 -o extended
biowzrd replay extended --inputs reads -o repeated
~~~

Use a dedicated folder of single-end or matched paired FASTQ files, e.g. `S1_R1.fastq.gz` and `S1_R2.fastq.gz`. Keep all outputs outside it. Each pair is one fragment. The pilot keeps up to 100,000 input fragments in memory. For larger panels use the sparse import below. No external tools are needed for the default demo.

* The default varies tail trimming, quality filtering, read use for paired libraries and minimum exact-sequence count. These are simple baselines. A minimum count filter does not correct sequencing errors.
* `--vsearch` adds [VSEARCH](https://github.com/torognes/vsearch) UNOISE and OTU clustering. `--dada2` requires Rscript and [DADA2](https://benjjneb.github.io/dada2/tutorial.html) and adds pooled and independent inference. These options use local installations. They compare the complete adapter behavior including any internal filtering. For separate native paired processing and taxonomic rank selection, see `biowzrd counts-16s --help`.
* With no reference, features are exact output sequences. Different lengths or mate strategies can make the same source appear as different features. For a common target supply `reference.tsv` with columns `sequence shared` and optional `database`. Use small same-region ACGT references with comparable labels. The default accepts one unambiguous label matching the observed prefix and, for joined mates, suffix. Ambiguous and missing labels go to Unassigned. This is a matching diagnostic, not a trained classifier. For large reference collections import externally assigned features.
* To compare primer removal supply `primers.tsv` with column `primer` and one ACGT string per mate in observed orientation. Multiple named reference sets enable the database comparison. Supply `blocks.tsv` for repeated donors, using dataset name `Reads` for a FASTQ folder.

Try all ten pilot steps with the included primer and reference examples and both optional tools.

~~~sh
biowzrd sensitivity --demo --vsearch --dada2 --backgrounds 2 --steps primers trimming filtering read_use errors denoising chimera database classifier offtarget -o all-steps
~~~

The extra contrasts cover fixed versus anchored primer removal, DADA2 error-learning input order, UCHIME versus no removal, two reference sets, exact versus prefix matching and a minimum-length screen. Length alone cannot establish off-target identity. The pilot randomizes the core background settings with a fixed seed, uses simple frequency filters outside the denoising sweep, and holds optional stages at baseline except when tested. The errors sweep fixes DADA2. Cached upstream results are reused within a background. The recorded configuration is authoritative. Changing the settings or their range changes the target of the comparison.

## Design a larger experiment

~~~sh
biowzrd design --assay bulk -o guide
biowzrd design --assay bulk --choices choices.tsv --dataset StudyA -o plan
biowzrd sensitivity --assay bulk --inputs completed -o comparison
~~~

Choose `amplicon`, `shotgun`, `bulk`, `singlecell` or `post`. Each guide lists candidate steps, tools, settings, checks and compatibility considerations in `steps.tsv`. These are design aids. Only the amplicon pilot above runs FASTQ directly in this command. The workflow catalog includes [ampliseq](https://nf-co.re/ampliseq/3.2.0) and [taxprofiler](https://nf-co.re/taxprofiler/2.0.1). The planner does not launch workflows or infer which external versions and settings work together.

Use one row per choice. Pick step names from the guide. Here is a minimal comma-delimited example, also accepted by the table reader.

~~~csv
id,step,tool,setting,reason
u,trimming,none,off,Untrimmed control
q1,trimming,fastp,Q15,Lower threshold
q2,trimming,fastp,Q20,Higher threshold
~~~

Optionally add `excludes` containing space-separated incompatible IDs. Combine inseparable operations into one step. Each background draws a compatible choice per step, then changes one step at a time. Review `skipped.tsv` when present. Execute the planned rows on the same inputs with your workflow. For controls, rerun the same configuration twice and process complementary random halves split within each sample, keeping mates together. Record failures. Copy the plan's `design.tsv` into a fresh input directory with the following tables.

| File | Columns and meaning |
| --- | --- |
| design.tsv | Required unique `run`, then `dataset background step tool setting`. Optional `role` defaults to choice. Controls use repeat1, repeat2, half1 and half2. Optional `configuration` is a JSON object keyed by step. Only the selected step can change in a sweep. |
| counts.tsv | Required sparse `run sample feature count`. Optional `stage` is immediate or final, default final. Include a zero row for an empty sample. Missing features within a reported sample count as zero. |
| feature_map.tsv | `run feature shared` for original IDs. Multiple IDs may aggregate. If a map is supplied, omitted features become Unassigned. Otherwise IDs must already match. Reserve Lost and Unassigned for accounting. |
| run_status.tsv | `run status reason`. Mark failures as failed. Missing final data also flags failure. Empty status is computed from the supplied counts. |
| step_reads.tsv | `run sample step reads_in reads_out` in consistent units. |
| blocks.tsv | `dataset sample block` for every sample if used. Block is the independent unit, e.g. donor. |
| cells.tsv | `run sample cell kept` with 0 or 1. Supply pseudobulk counts per biological sample separately. |
| truth.tsv | `dataset sample feature count` in the shared feature space. Enables total variation distance from a known profile. |

Specify one `units` value in design.tsv throughout a comparison, choosing counts, fragments, UMIs or estimated_counts. Analyse estimated profiles separately. The MetaPhlAn helper uses one terminal rank and labels abundance times reads processed as estimated counts. Signed transforms, percentages and mixed measurement units are unsuitable as observed counts. The post-processing guide includes tasks outside this count model.

## What the estimates mean

For each dataset, step, background, stage and sample, each tool receives equal weight. Settings within each tool share its weight equally. **Within** is the mean over tools of the mean squared distance of settings from their tool mean. **Across** is the mean squared distance of tool means from their grand mean. Their sum is the exact finite-design variance. Counts and proportions sum these variances over the union of features. Depth and richness are scalar. A single tool cannot estimate across-tool differences. A single setting contributes no within-tool spread.

The report averages samples inside blocks, then blocks equally, then eligible backgrounds equally. It shows the observed range across backgrounds. The 95% percentile interval resamples independent samples or blocks, keeping their matched runs together and holding backgrounds fixed. The default is 500 draws. Intervals require at least two units and the same block set across contributing backgrounds. Few donors give weak uncertainty estimates. An incomplete choice sweep or mismatched sample set is omitted. Zero-depth samples contribute to counts, richness and depth but cannot define proportions. Compare the number of contributing backgrounds and exclusions before comparing steps.

Each noise reference is half the squared distance between paired controls. Half-library depths and counts are doubled before comparison. Richness and composition stay on their observed scales. The higher available reference is the default marker. A deterministic repeat can yield zero. Missing controls stay blank. These references are descriptive, not hypothesis tests or estimates of bias. Low sensitivity can coexist with poor accuracy. Check known profiles separately.

## Audit and replay

`step_impact.tsv` and `effects.tsv` summarize rankings. `backgrounds.tsv`, `tool_sensitivity.tsv` and `feature_sensitivity.tsv` expose the contributions. Inspect `run_status.tsv`, `omitted.tsv`, `sample_metrics.tsv`, `step_reads.tsv`, `counts.tsv`, `feature_map.tsv`, `truth_comparison.tsv` and `cell_retention.tsv` when available. The HTML previews selected rows. The exported tables retain the available results. Large sparse panels still need memory proportional to the stored observations and generated summaries.

Keep the original inputs and run folder. The lock records file hashes, options, seed, thread count, code and runtime identity, optional tool versions and product hashes. Supply `--container-digest sha256:…` with 64 hexadecimal digits and `--database-release` to record external provenance. These are user declarations. Verify checks the saved files. Replay checks the runtime and inputs, reruns the calculation and requires matching analytical tables. For imported matrices, replay repeats the analysis of the supplied outputs. Save the upstream workflow, image and reference independently.
