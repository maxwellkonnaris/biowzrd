# Which preprocessing steps move the final counts?

In the workbench, open **Which step changed my counts?**, check **Demo**, and select **Run tool**. For the same two synthetic communities from the command line, run

~~~sh
biowzrd sensitivity --demo -o review
biowzrd verify review
biowzrd replay review -o repeat
~~~

Open `review/report.html` offline. The first chart ranks final relative abundance. Click a bar to inspect the tested settings, background range and features. Switch to depth, number of features present or feature counts. Compare the intermediate and final views to see whether downstream processing attenuated a change. Inspect empty samples, missing controls and omissions before interpreting ranks. The [matrix benchmark](benchmark.md) still provides paired tests, detection and profile distances for named pipelines.

## Compare complete workflows

Use `sensitivity --workflows` for primer-free, demultiplexed amplicons in a dedicated folder. Install this development version with the analysis extra. Supply the longest expected **primer-free** insert, including biological length variation, for paired reads. Replace 260 below with your assay's upper bound. Omit the length for single-end reads.

~~~sh
biowzrd sensitivity --workflows --inputs reads --amplicon-length 260 --plan-only -o review
biowzrd sensitivity --workflows --inputs reads --amplicon-length 260 -o comparison
biowzrd verify comparison
~~~

Planning reads the input qualities and validates mate pairing without running external tools. Inspect `review/report.html`, `quality_bins.tsv`, `workflows.tsv` and `design.tsv`. Copy the reviewed `workflows.tsv` into the input directory to freeze or edit the levels before running. Each row gives workflow, setting, value, reason, source and tier. Rows for a setting replace its defaults. The first main value sets its baseline. A stress value replaces one setting on that workflow's baseline and never enters the main estimates. Use a new output folder each time. The full run records the planned configurations before execution and uses all reads. No random grid subset or 5,000-read cap applies. All compatible main settings within a workflow are crossed. If the grid exceeds the cap, narrow it explicitly or increase `--max-pipelines`.

### What runs

* **DADA2** uses Rscript and Bioconductor dada2. Filter and trim, learn errors and infer each direction, merge denoised mates, construct the sequence table and remove chimeras. The [DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html) motivates expected-error filtering, independent, pseudo and pooled inference and consensus chimera removal. Enter paired truncation or expected-error values as forward:reverse. For each mate and library, Biowzrd finds the first 10-base bin after base 50 averaging below Q25, or uses the median read length minus ten when there is no such bin. It takes the median suggestion across libraries and checks nearby cuts 10 or 20 bases away, dropping infeasible choices. A library declining at least 20 bases earlier is flagged in sampling.tsv. Review these heuristics against the assay. Maintain at least 20 bases of expected overlap after trimming using the longest expected insert. Quality filtering may still prevent merging. No fixed cut is a separate 16S stress run. Variable-length ITS needs a different plan.
* **VSEARCH UNOISE** merges first for paired input, filters by expected errors, dereplicates globally, uses `cluster_unoise` with default minimum size 8 and a [published 16S alternative of 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8236954/), holding alpha at 2, then `uchime3_denovo`. The final table recruits filtered sequences to surviving centroids with `usearch_global` at an explicit 97% identity threshold. Default `assignment_search=best` searches all candidates and reports a top hit. Ties take one match. The older first-acceptable behavior is available as `first`. Both threshold and search mode are in workflows.tsv. Exhaustive recruitment can be slow on large libraries. Chimera removal remains fixed unless explicitly varied. This is a VSEARCH implementation. It does not reproduce proprietary USEARCH results by definition.
* **VSEARCH OTU** shares the merge and filter stages, compares inclusion and exclusion of singleton sequences in centroid discovery, clusters by abundance at [97% and 99% identity](https://pmc.ncbi.nlm.nih.gov/articles/PMC5012273/), removes chimeras with `uchime_denovo`, then recruits filtered sequences at the clustering threshold. See the [VSEARCH manual](https://manpages.debian.org/testing/vsearch/vsearch.1.en.html) for tool defaults. The alternative overlap and filtering thresholds are sensitivity choices. They are not universal recommendations.

The default requires both tools. Use `--vsearch` alone for both VSEARCH workflows or `--dada2` alone for DADA2. Use `--case Yungay --control Baquedano` with a matching `groups.tsv` and locally installed ALDEx3 to check findings. Keep matched-pair labels and blocks aligned. Enter the dataset name `Reads` for native FASTQ. Legacy `--joint` and `--demo` experiments are separate step-level pilots and do not estimate this workflow comparison.

### Reading the split

The population here is the **declared finite grid**. Workflows are equally weighted, then configurations within each workflow are equally weighted. For each sample, between-workflow variance measures spread of workflow means about their equally weighted center. Within-workflow variance averages each workflow's mean squared distance from its own center. The two add to total variance. For vector outcomes, sum over feature coordinates. Average samples within biological blocks, giving each block equal weight. Each setting's contribution within its own complete grid is the variance of its level means. The remainder contains interactions. Within percentages use that workflow's denominator. Zero total variation has no percentage split. These are descriptive quantities without confidence intervals or a sampling-noise correction. A high share can accompany a tiny difference. Compare `workflow_distances.tsv` for absolute count differences and composition redistributed between mean profiles.

With ALDEx3 the findings panel covers features significant in any main run. It distinguishes significant, nonsignificant and undetected states. A missing test on that panel prevents its split. `conclusions.tsv` separately checks whether direction and adjusted significance persist across all main runs. A failed or empty main pipeline excludes its workflow from the balanced split. Other complete workflows remain visible. With only one complete workflow, interpret its setting shares only. Inspect `run_status.tsv` and keep the failed rows. Review stress results separately in the count tables.

### Diagnostics and comparisons by genus

* Every main configuration uses the same full input and two complementary, seeded splits of each library. A grid of N main configurations runs 3N jobs plus the separate stress tests. Use `--no-workflow-splits` to skip controls. Imported controls use `half1` and `half2` roles with the same workflow and configuration as their main run.
* Split noise partitions the variation in differences between halves. Counts and depth use the difference in half counts. Composition uses half the difference in proportions. These are full-depth approximations under inverse-depth sampling variance, independent fragments and locally stable preprocessing. Richness, zeros, detection and ALDEx3 finding states use half-depth diagnostics. Thresholds, pooled denoising and nonlinear steps can violate scaling assumptions. Missing controls suppress noise for the affected workflow and overall estimate. Complete workflows retain their own noise checks. No noise is subtracted.
* `workflow_omissions.tsv` recomputes shares after removing each setting level in turn. Distinguish losing the winner by design from changes in ranking among settings that still vary. `workflow_shares.tsv` reports the mean size of matched changes. Counts sum absolute differences, so a reassignment can count twice. Composition is half the sum of absolute differences in proportions, as a percentage. Detection and findings count changed states. Other outcomes use absolute differences. These matching diagnostics are separate from variance shares.
* `read_fates.tsv` compares fragment positions in matched settings. A reassignment has a mapped destination. Removal means there was no retained assignment, without claiming a specific cause. Unclassified destinations are separate. Count-only imports cannot identify read destinations and report unknown. The report links them by run ID to the settings. Original FASTQ files remain untouched.
* To compare genus and sequence results together, add **one** of `genus.tsv` (unique native `feature` and `genus` columns), `genus.fa.gz` or `genus.fa` (a DADA2 training FASTA with genus labels) in the input directory. The FASTA option requires local DADA2 and uses minimum bootstrap support 50. Classify native sequences before shared-window projection. Switch datasets in the same report to the genus view. Inspect `genus_map.tsv`, `genus_counts.tsv`, `genus_coverage.tsv` and `genus_status.tsv`. Unclassified reads remain recorded and are excluded from named-genus proportions. A difference between views can reflect aggregation, classifier coverage or changed assignments. It cannot isolate a labeling effect on its own. Without a reference only the primary view is computed.
* [DADA2 can resolve a classification tie randomly](https://github.com/benjjneb/dada2/blob/master/src/taxonomy.cpp). Replay verifies and reuses the original genus map while rerunning preprocessing and checking analytical tables. Use `biowzrd replay comparison --inputs reads -o repeated` with the original input files, including the training reference. To freeze assignments for a new comparison of the same features, supply the saved `genus_map.tsv` as `genus.tsv` in place of the FASTA. Unmapped features remain unassigned.

### Inspecting or importing results

* `native_counts.tsv` retains unprojected final counts and original feature IDs. `counts.tsv` uses the common coordinates. Both are sparse. An omitted feature in a completed sample is zero. The original FASTQ stays at its hashed input path. Intermediate tool scratch files are temporary.
* Native runs use the shared forward window, assuming a common start and orientation. Different variants may collapse, and OTU centroids can differ from ASV labels. This comparison cannot prove biological equivalence. Use an explicit `feature_map.tsv` on import to compare a common taxonomy instead. Inspect `shared_regions.tsv`, `step_reads.tsv`, `sample_metrics.tsv` and `taxon_profiles.tsv`.
* Supply `design.tsv` with run, dataset, workflow, configuration and reason. Use JSON like `{"pool":["DADA2","pseudo"]}` or `{"identity":["OTU","0.97"]}`. Keys must match within each workflow only. Roles are `choice`, `stress`, `half1` and `half2`. Supply `counts.tsv` with run, sample, feature and count. Include all planned rows and a status for each failure. All primary runs must cover the same samples. Reuse the existing feature-map, group and block formats. Only compare like units and features.
* A complete grid can be expensive. Planning scans the full input. Execution repeats native processing and retains full matrices for comparison. Intermediate disk use and memory scale with library size and the number of configurations. Keep original inputs, the run lock, all exported tables and their checksums for replay.

## Compare combinations of steps

Install this branch with `python -m pip install '.[analysis]'` in a virtual environment. In **Which step changed my counts?**, select **Demo** and **Joint** and set **Max pipelines** to 60. The equivalent commands are

~~~sh
biowzrd sensitivity --demo --joint --max-pipelines 60 -o grid
biowzrd verify grid
~~~

Open `grid/report.html` offline. The example has two communities, six samples per community and two deliberately different reference panels. Switch the outcome from counts to **Detected features**, **Number of zeros** or **Which features were detected**. The last view can change even when the number of detections stays constant. The option chart shows average detections, zeros and assigned reads. The tables below it show matched losses, reference errors and whether omitting an option changes the leader.

### Choose a grid

~~~sh
biowzrd sensitivity --inputs reads --joint --dada2 --steps trimming filtering denoising --max-pipelines 60 -o pilot
biowzrd design --choices choices.tsv --joint --max-pipelines 360 -o plan
biowzrd sensitivity --inputs completed-plan --joint -o review-grid
~~~

* Use `--joint` to vary the selected steps together. The existing mode compares one step at a time. The cap counts estimation pipelines per dataset and defaults to 360 (range 2–4096). With 360 combinations, the native experiment evaluates 360 full runs and 720 complementary half runs. Each input sample uses the same fragments and split across configurations. Caching can reuse upstream work. External tools, memory and time may limit practical grid size.
* If the compatible product fits, every combination is included. For larger products, a seeded random draw without replacement selects compatible configurations. Single-setting swaps reduce imbalance in each option’s frequency. The selection does not reward configurations for having neighbors. Constraints may prevent perfect balance. Inspect the pipeline counts by option. A new seed can change the ranking. Use `grid.tsv` for coverage and `pipeline_options.tsv` for the realized settings. The observed product counts combinations of observed levels before exclusions. A sparse draw can miss options or have no matched pairs. Raise the cap or narrow the grid in that case.
* After freezing the estimation sample, Biowzrd adds up to 20 compatible runs per dataset to improve one-step comparisons. Change the cap with `--matched-runs` (0–4096). Set it to 0 to run just the estimation grid and its controls. With `--max-pipelines 60 --matched-runs 20`, one sampled dataset needs at most 60 estimation runs, 120 split controls and 20 comparison runs. Exhaustive grids need no extras.
* In `design.tsv`, `choice` identifies an estimation pipeline and `matched` identifies a comparison-only full run with no halves. A matched run can be compared with any estimation pipeline differing at exactly one step. See `matched_pairs.tsv` for the actual pairs. Extras never enter share estimates, split estimates, resampling, option means, group warnings, interaction estimates or the feature universe. They can change the matched magnitudes alongside shares. The shared sequence window is fixed without them. Imported results must preserve roles and comparable feature coordinates.
* Supply `choices.tsv` in the FASTQ folder to define the levels. A step with one level stays fixed. Use `excludes` for incompatible IDs. When enabled, DADA2 and VSEARCH supply background denoisers and the joint denoising grid unless explicitly overridden. Without them, the native count threshold is labeled minimum count. DADA2 cannot use joined mates. Comparing DADA2 error-learning settings requires DADA2 inference.
* For external pipelines, keep the planner's `design.tsv` and `choices.tsv` with the resulting `counts.tsv`. A plan marked `step=joint` is recognized automatically. Hand-built designs can use `--joint` and a JSON object in each configuration field, e.g. `{"trimming":["truncate",140],"denoising":["DADA2","pooled"]}`. Use identical keys across pipelines, unique configurations per role, and identical sample IDs in all full runs. Each half must match its full configuration. Include an explicit zero row for any sample with no counts. Omit unavailable controls rather than fabricating them. Import final counts with stable feature IDs or a feature map.

### Read the shares

For each biological sample, the target is variance over the observed estimation pipelines, summed over features for multivariate outcomes. Each pipeline has equal weight, so methods with more settings can receive more weight. Repeated samples within a block are averaged first, then independent blocks receive equal weight. The report partitions this observed variance for each outcome in `shares_*.tsv`.

* **Method** compares method averages within a step. **Parameter** measures setting differences within those methods. The largest step is ranked by their sum. Unvaried components are omitted.
* **Combination** is the remainder after fitting all additive effects. On a complete product it captures nonadditivity. On a subset the centered method indicators and within-method setting contrasts are symmetrically orthogonalized using the inverse square root of their Gram matrix on its nonzero eigenspace. This allocates overlap without ordering the steps. The resulting shares depend on coverage, and the remainder cannot isolate specific interactions. Rank-deficient grids receive no attribution. Saturated grids have no independent residual information.
* With positive variation, shares add to 100% before rounding. An invariant outcome has no percentage split. Missing estimates stay blank. `option_influence.tsv` shows the new leader after each omission and `leave_one_out_shares.tsv` gives the recomputed breakdowns. Removing the only alternative to the original leader fixes that step by design. Those rows are identified separately from competitive rank changes.
* **Noise** shows the variance of split differences under the same partition as a percentage of observed total variance. Counts and assigned depths double each half before differencing. The difference is divided by two for these and relative abundance, assuming roughly linear yields and independent half-depth errors at stable composition. For detection, richness, zeros and ALDEx3 outcomes the difference is divided by √2 and describes half-depth sensitivity only. Noise is displayed separately and can exceed 100%. A single split is noisy. Inspect low-depth flags and repeat at the target depth before acting.
* On incomplete grids with residual degrees of freedom, the analysis estimates chance allocation as the unadjusted residual variance divided by its degrees of freedom, multiplied by the rank of each component. Method rank is the number of methods minus one. Parameter rank is the number of options minus the number of methods. Each adjusted component is bounded below by zero. The removed variance returns to the remainder. This is a sensitivity correction under an exchangeable residual approximation. It cannot guarantee unbiased estimates when options are missing or interactions are structured. Full products and saturated grids retain raw shares. Compare `raw_share_pct` with `share_pct` and `chance_removed_pp`.
* **Sensitivity to these pipelines** shows the 2.5th and 97.5th percentiles of resampled shares. Treat these as descriptive ranges. They have no demonstrated coverage guarantee for the full grid. Each draw resamples biological units together across all estimation pipelines. On incomplete grids it also reweights the observed pipelines with Dirichlet(1,…,1) weights and refits the contrasts and adjustment. Untested combinations remain unobserved. To check representativeness, repeat with a new seed or increase the grid size.
* Read `sensitivity_low` and `sensitivity_high` in the share tables. Legacy confidence-limit fields stay blank for partial grids and selected findings. Ranges need six units, at least 20 usable draws and at least 90% usable resamples. The default is 500 draws. If storing unit matrices would exceed 128 MiB on an incomplete grid, the report withholds the range. Neither a high share nor a split comparison establishes a causal effect or greater accuracy.

### Inspect effect sizes and combinations

`interactions.tsv` compares complete two-by-two sets where all other options are identical. For each pair it reports the root mean square of the difference of differences (A1B1 − A1B2 − A2B1 + A2B2), summed in squared units over outcome coordinates before taking the root. The rows share pipelines and can include higher-order effects. They do not partition the remainder. Unmatched pairs are omitted. Treat an estimate from one matched set as exploratory.

The share table includes matched changes by component. Method comparisons cross methods and parameter comparisons stay within method. The columns show average assigned reads per nonempty sample, the percentage of input fragments assigned to two different features, total variation between assigned proportions as a percentage, and the count of features gaining or losing detection. They average matched comparisons, so the quantities can differ from the means across all runs. A blank indicates no evidence for that measure.

### Diagnose missing features and uneven losses

A detection is a positive assigned count. Zeros use the fixed union of features detected in any estimation pipeline within a dataset. Lost and unassigned reads are excluded. With that fixed denominator the variances of richness and zero count must agree. Empty libraries are visible in detection totals and prevent relative abundance partitioning. The matched zero comparison requires nonempty libraries on both sides.

The first view ranks component shares and shows the size of the change for the selected outcome. Counts compare average read retention when input totals are available, otherwise assigned reads. Relative abundance uses the mean percentage redistributed in matched comparisons (half the sum of absolute proportion differences, times 100). Findings compare mean significant taxa per tested estimation pipeline, including zero discoveries. The headline compares the most separated methods or two settings of the same method. These are descriptive option averages. Open **Details** for all options, uncertainty, warnings and diagnostics.

Use **Follow a taxon or feature** to search features significant in any estimation pipeline, features with a whole-group zero warning and up to 50 with the largest range in total counts across estimation pipelines. The offline page includes up to 24,000 feature-by-pipeline rows per dataset, prioritizing frequent significant results and flags. Other priority features remain searchable with summary counts. Read-fate totals for detailed profiles include all matched comparisons, with up to 300 examples per feature and 10,000 per dataset. Search `taxon_profiles.tsv` for every feature and pipeline and `read_fates.tsv` for all routes.

* Native joint comparisons follow sampled fragment positions through preprocessing, VSEARCH centroid maps and DADA2 filtered read identifiers, dereplication and inference maps. Counts are reconciled before reporting. `read_fates.tsv` traces each positive-to-zero comparison between nonempty libraries, including low counts. **Merged** indicates a mapped correction to another denoised sequence when denoising or error learning changed. **Reassigned** means another feature received the read without that evidence. **Removed** means it did not survive. **Unassigned** means it survived without a comparable label. An event with several fate types is mixed. Imported count tables alone have unknown fates. A feature label can reflect a sequence cluster, not a biological taxon. A fragment can occur in multiple comparisons.
* `zero_rates.tsv` uses ordered pipeline pairs differing at one step. Its denominator counts sample–feature comparisons with at least 10 counts under A. Its numerator counts those with zero under B. `processing_zeros.tsv` identifies samples and features. These are repeated comparisons, not independent observations. `feature_losses.tsv` reports mean count decreases, which can include reassignment.
* Provide `step_reads.tsv` for imported runs and `groups.tsv` for group summaries. Compare `sample_losses.tsv`, `group_losses.tsv` and `loss_gaps.tsv`. Loss is conditional on entering the stage. Zero input is excluded. Group gaps compare the highest and lowest mean loss in percentage points. Inspect group sizes, initial depth and pipeline coverage.
* Use `truth.tsv` with dataset, sample, feature and count for a mock community of known composition. `option_metrics.tsv` averages total variation distance (half the sum of absolute proportion differences) by option. `truth_changes.tsv` compares B minus A with all other choices matched. Negative means closer to truth. Incomplete spike-in profiles do not specify community composition. Compare the same known panel on both sides before using this metric.

### Compare taxonomic references

Place two or more versioned, tab-separated reference files in `reads/databases/`, each with columns `sequence` and `shared`. Use unique ACGT sequences within each file and harmonized labels at the same taxonomic rank. The filename stem identifies the database. Alternatively, include a `database` column in `reference.tsv`. The input manifest hashes the files.

~~~sh
biowzrd sensitivity --inputs reads --joint --steps database classifier -o references
~~~

Native comparisons use exact matches or a unique label among forward-prefix matches, with the reverse end checked for joined reads. Ambiguous or missing assignments go to Unassigned. Use compatible primer coordinates. This is a small-panel check. For production classifiers or large curated databases, import counts from externally classified runs and map labels onto the same taxonomy. Biowzrd does not download or train those classifiers. Without taxonomic mapping the reported features are sequence groups, which need not correspond to distinct taxa.

### Which conclusions move?

Add `--case Yungay --control Baquedano` with the appropriate group labels and local ALDEx3. The [soil notebook](atacama.ipynb) includes a four-pipeline example. The default scale uncertainty is 0.5. ALDEx3 runs on full matrices and available halves. `shares_findings.tsv` covers only features with BH-adjusted p below 0.05 in at least one full estimation pipeline. Selection occurs once before resampling. Half runs, refits and extra matches cannot add features to this panel. This is a descriptive analysis conditional on selection. If no feature qualifies, the report explains why it omits the finding share. `shares_detection.tsv` and the feature explorer still cover the full detection union. A feature can be significant (BH-adjusted p below 0.05), not significant or not detected in that pipeline. Each state is encoded as a separate indicator scaled by 1/√2, giving every state change squared distance one. Significant sign reversals remain significant in this outcome. Inspect `finding_changes.tsv` for direction reversals, detection changes and split disagreements. A missing test for a detected feature on the selected panel prevents estimation of its finding share. Missing tests outside the panel do not block the result.

`shares_effects.tsv` covers only features with numerical log₂ effects in every full run. The split comparison requires the same panel in both halves. `finding_coverage.tsv` reports these denominators separately. `group_zeros.tsv` flags features absent from a whole group when that same group totals at least 10 reads for the feature in one other estimation pipeline. Counts can accumulate across samples within the group, never across pipelines. The supporting run and count are recorded. Inspect flagged discoveries in `pipeline_effects.tsv`. A zero group can contribute to a large effect. The flag alone cannot establish why the effect occurred.

For finding sensitivity ranges request `--finding-draws 200`. Each draw refits every eligible estimation pipeline on the same resampled pairs or samples within groups. With 60 pipelines this can add 12,000 ALDEx3 fits. An absent feature can contribute a nondetection to the finding outcome. Numerical effects still require the fixed common panel. Failed tests and zero total variation can prevent a range. Check the status for each measure in `finding_bootstrap.tsv`.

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

Use a dedicated folder of single-end or matched paired FASTQ files, e.g. `S1_R1.fastq.gz` and `S1_R2.fastq.gz`. Keep all outputs outside it. Each pair is one fragment. By default a seeded reservoir selects up to 5,000 fragments per sample without replacement. All input reads are scanned. Mates stay together. Change the cap with --reads-per-sample. The sampling table separates subsampling from later read loss. Memory still grows with retained reads, samples and features. For larger panels use the sparse import below. No external tools are needed for the default demo.

* The default varies tail trimming, quality filtering, read use for paired libraries and minimum exact-sequence count. These are simple baselines. A minimum count filter does not correct sequencing errors.
* `--vsearch` adds [VSEARCH](https://github.com/torognes/vsearch) UNOISE and OTU clustering. `--dada2` requires Rscript and [DADA2](https://benjjneb.github.io/dada2/tutorial.html) and adds pooled and independent inference. These options use local installations. They compare the complete adapter behavior including any internal filtering. For separate native paired processing and taxonomic rank selection, see `biowzrd counts-16s --help`.
* Without a reference, Biowzrd compares a shared window of up to 200 forward bases. It assumes a common amplicon start and orientation. It compensates for known native fixed-front trims and stops before a joined mate. The start is the latest retained start. The end must be covered by at least 95% of counted reads in every nonempty sample, run and stage, including controls. The 200-base cap, 95% coverage and 50-base minimum are practical defaults, not biological thresholds. Short and ambiguous windows are Unassigned. If fewer than 50 shared bases remain, only depth is ranked. Individual matrices then retain their original features.

  The same window defines features for the analysis, ALDEx3 and exports. The SR identifiers refer to exact shared sequences. See `shared_regions.tsv` for one-based inclusive coordinates, `feature_map.tsv` for original identifiers and `sample_metrics.tsv` for retained and unassigned counts. Sequences identical in the window may differ elsewhere. A shared sequence cannot establish species identity. Do not combine loci, orientations or unknown offsets. Use externally aligned counts or a reference if the assumed common start is inappropriate.

* For a common target supply `reference.tsv` with columns `sequence shared` and optional `database`. Use small same-region ACGT references with comparable labels. The default accepts one unambiguous label matching the observed prefix and, for joined mates, suffix. Ambiguous and missing labels go to Unassigned. This is a matching diagnostic, not a trained classifier. For large reference collections import externally assigned features.
* To compare primer removal supply `primers.tsv` with column `primer` and one ACGT string per mate in observed orientation. Multiple named reference sets enable the database comparison. Supply `blocks.tsv` for repeated donors, using dataset name `Reads` for a FASTQ folder.

Try all ten pilot steps with the included primer and reference examples and both optional tools.

~~~sh
biowzrd sensitivity --demo --vsearch --dada2 --backgrounds 2 --steps primers trimming filtering read_use errors denoising chimera database classifier offtarget -o all-steps
~~~

The extra contrasts cover fixed versus anchored primer removal, DADA2 error-learning input order, UCHIME versus no removal, two reference sets, exact versus prefix matching and a minimum-length screen. Length alone cannot establish off-target identity. The pilot randomizes the core background settings with a fixed seed, uses simple frequency filters outside the denoising sweep, and holds optional stages at baseline except when tested. The errors sweep fixes DADA2. Cached upstream results are reused within a background. The recorded configuration is authoritative. Changing the settings or their range changes the target of the comparison.

## Choose the FASTQ settings

Put a tab-separated `choices.tsv` in the FASTQ folder. Biowzrd reads it automatically. The schema matches the planner. This example uses the native runner.

~~~tsv
id	step	tool	setting	reason
t0	trimming	none	0	Untrimmed comparison
t1	trimming	fixed tail	10	Remove a fixed tail
t2	trimming	truncate	120	Compare fixed length
f1	filtering	expected errors	1	Stricter error budget
f2	filtering	expected errors	2	Looser error budget
~~~

A step with one level is fixed. Steps with multiple levels are swept unless you specify `--steps`. Unlisted steps retain their built-in background choices. To freeze those, include a single row for each. Optional `excludes` lists incompatible IDs separated by spaces. The runner validates available methods. Other native options include `fixed front`, `quality tail`, `mean quality`, `read_use` with `forward`, `overlap`, `exact overlap` or `join`, and `minimum_count` with `exact minimum`. Forward and join take setting 0. Overlap settings specify minimum overlap length. The legacy `denoising` step name still works.

The paired overlap baseline tests ungapped suffix and prefix overlaps from longest to shortest. It accepts up to 10% mismatches by default and chooses the higher-quality base at disagreements, with forward ties. Use `--max-mismatch-rate 0` for exact matching. Increased retention alone does not validate merge accuracy. For native paired DADA2 processing use `counts-16s`.

## Does my conclusion survive?

For a two-group contrast add `groups.tsv` with columns `dataset sample group` and optional `pair`. Use dataset `Reads` in FASTQ mode. Provide all biological samples once and at least two independent units per group. Repeated pairs require one case and one control per pair. If you supply blocks, use the same pair IDs. Run in an R environment containing ALDEx3.

~~~sh
biowzrd sensitivity --inputs completed --case treated --control baseline --da-draws 128 --gamma 0.5 -o conclusions
~~~

The optional analysis uses the existing ALDEx3 bridge, log2 case-minus-control effects, the specified scale uncertainty, HC3 tests and BH adjustment within each run. It uses final observed integer counts and excludes accounting rows. Joint runs also test halves separately as controls. Identical inputs reuse a fit. The report and `conclusions.tsv` show tests available out of planned choices, positive and negative directions and adjusted p below 0.05. Inspect `pipeline_effects.tsv` and `conclusion_runs.tsv` for details. Missing features, failed fits and empty samples cannot count as confirmation. The default scale uncertainty is 0.5. Set `--gamma 0` explicitly to omit scale uncertainty. “Direction reverses” requires a positive and a negative effect, each with BH-adjusted p below 0.05 in at least one pipeline. This is a sensitivity flag, not a formal test of the difference between pipelines. Pipeline runs reuse samples and are not independent replication. Interpret a taxon only when identifiers have been mapped to a comparable taxonomic level.

The decision guide reports how many backgrounds exceeded their own noise reference. A background fixes the other settings and changes just the step under review. For example, “6 of 10” means that spread was strictly greater than the reference in six backgrounds. It does not mean a 60% probability of a biological effect. These backgrounds reuse the same samples. The report also lists the samples and features that moved most.

Each background gets one comparison. Its reference is the larger of its split estimate and rerun estimate when both exist. A split estimate is required. Ties do not count as above. The denominator excludes incomplete comparisons, missing split controls and backgrounds with excluded samples. Richness has no full-depth verdict. Check `planned_backgrounds`, `assessed_backgrounds`, `above_backgrounds` and `low_depth_backgrounds` in `decisions.tsv`. The mean chart marker is descriptive and does not determine the count.

A sample with fewer than 50 assigned counts in either half flags its background for review. This is a screening threshold, not a validated minimum. Low-depth comparisons still count if otherwise assessable. Inspect `min_half_depth`, `low_half_depth` and `above_reference` in `backgrounds.tsv`. For example, a single shallow split can dominate an average even when most backgrounds exceed their own reference.

Half or more of all runs or choice runs with empty or failed results triggers a prominent warning.

## Import nf-core/ampliseq 3.2.0 results

The planner writes a Bash launcher and a table of commands for a local Nextflow installation. Provide a [samplesheet](https://nf-co.re/ampliseq/3.2.0/docs/usage) with unique sample names and absolute FASTQ paths. Use one sheet for full libraries, or pass the full sheet followed by two separately prepared complementary half sheets. To make halves automatically, pass one sheet and `--split-reads`. Biowzrd reads the local files twice and writes two complementary, seeded, balanced gzip FASTQ subsets and sheets inside the new plan folder. Mates stay together. Allow disk space for another compressed copy of the reads. Files use normalized FASTQ identifiers. Without halves no split estimate is reported. Use a fresh directory and keep sheets and reads in place.

~~~tsv
id	step	tool	setting	reason
a	filtering	DADA2	max_ee=1	Lower error limit
b	filtering	DADA2	max_ee=2	Higher error limit
~~~

For reads that already have primers removed, run

~~~sh
biowzrd design --choices nf-choices.tsv --ampliseq samplesheet.tsv --already-trimmed --profile docker --backgrounds 1 -o plan
bash plan/run-ampliseq.sh
biowzrd sensitivity --inputs plan -o reviewed
~~~

Otherwise replace `--already-trimmed` with `--primers FORWARD REVERSE` using your own primer sequences. Review commands and disk requirements before executing. The launcher uses separate work directories outside the plan. The generated commands accept DADA2 trimming settings `trunclenf`, `trunclenr`, `truncq`, filtering settings `max_ee`, `max_ee_r`, `min_len` and cutadapt primer settings `cutadapt_min_overlap` and `cutadapt_max_error_rate`. Multiple space-separated assignments can define a single level. The planner adds `--skip_taxonomy`. Additional [ampliseq settings](https://nf-co.re/ampliseq/3.2.0/parameters) include the following.

| Step | Tool | Settings |
| --- | --- | --- |
| denoising | DADA2 | `sample_inference=independent`, `pooled` or `pseudo` |
| read_use | DADA2 | `mergepairs_strategy=merge`, `concatenate` or `consensus` for paired reads |
| clustering | VSEARCH | `vsearch_cluster=false` or `vsearch_cluster=true vsearch_cluster_id=0.97` |

Clustered runs require `vsearch_cluster/ASV_post_clustering_filtered.table.tsv` and the matching `.fna` file. Missing cluster outputs fail that run. Unclustered runs use the DADA2 files. The importer matches identifiers from [dada2/ASV_table.tsv and ASV_seqs.fasta](https://nf-co.re/ampliseq/3.2.0/docs/output) by sequence for each results/R… directory. It does not infer taxa, lost reads or intermediate counts from the final ASV matrix. Generated commands require Nextflow, a working execution profile and the upstream dependencies. Testing covered generated commands and representative output files, not a live Nextflow deployment.

## Read a count matrix in R

Add `--export-run R000001` to the sensitivity command, using any valid run ID. The selected final counts are written to `matrix.biom` (BIOM 1.0 JSON) and `matrix.tsv`. Lost and Unassigned are excluded.

~~~r
x <- as.matrix(read.delim("review/matrix.tsv", row.names = 1, check.names = FALSE))
otu <- phyloseq::otu_table(x, taxa_are_rows = TRUE)
b <- biomformat::read_biom("review/matrix.biom")
~~~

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

The report averages samples inside blocks, then blocks equally, then eligible backgrounds equally. It shows the observed range across backgrounds. The 95% percentile interval resamples independent samples or blocks, keeping their matched runs together and holding backgrounds fixed. The default is 500 draws. Intervals require at least six independent units and the same block set across contributing backgrounds. Few donors give weak uncertainty estimates. An incomplete choice sweep or mismatched sample set is omitted. Zero-depth samples contribute to counts, richness and depth but cannot define proportions. Compare the number of contributing backgrounds and exclusions before comparing steps.

Rerun variance is half the squared difference between two full reruns. Split-sample depth and count vectors are doubled before comparison. Relative abundances remain proportions. For these measures the squared distance between the rescaled halves is divided by four. This approximates full-depth sampling variance under independent sampling with equal halves and inverse-depth variance scaling. Unequal halves, depth-sensitive filtering, shared fitting and correlated reads can break this approximation. Richness uses the unscaled half-depth squared difference divided by two and is descriptive only. The default marker requires a complete split reference and then uses the larger of the rerun and split estimates. A rerun alone cannot estimate sampling noise. A deterministic repeat can yield zero. Missing controls stay blank. These references are descriptive, not hypothesis tests or estimates of bias. Low sensitivity can coexist with poor accuracy. Check known profiles separately.

### When only a subset was analyzed

Each FASTQ verdict describes the analyzed fragments per sample. The report also gives the available depth. For analyzed depth n and available depth N, Biowzrd projects the split variance for proportions by multiplying by n/N and for counts and depth by N/n, before averaging within blocks and backgrounds. The field `projected_split_noise` excludes rerun noise. It stays blank for richness and missing controls. The approximation assumes stable composition, independent sampling and linear yield. Filtering, pooling and minimum counts can violate those assumptions. The projected noise does not predict the full-data spread or change the observed verdict. Repeat with a larger `--reads-per-sample` cap and the same seed to check. Settings are drawn independently of the split and sampling depth.

### Imported DNA sequences

With no `feature_map.tsv`, unequal-length DNA features are matched within each dataset using the same forward window as the FASTQ analysis. This assumes all sequences begin at a comparable coordinate on the same strand, except for recorded native fixed-front trims. Supply a map if origins, orientations or loci differ. Check the coordinates in `shared_regions.tsv` and original identifiers in `feature_map.tsv`. A dataset without a usable 50-base window receives depth results only. A user-supplied map takes precedence. Imported labels such as OTU identifiers need a map if the same label means different things across runs.

## Audit and replay

`step_impact.tsv` and `effects.tsv` summarize rankings. `backgrounds.tsv`, `tool_sensitivity.tsv` and `feature_sensitivity.tsv` expose the contributions. Inspect `run_status.tsv`, `omitted.tsv`, `sample_metrics.tsv`, `step_reads.tsv`, `counts.tsv`, `feature_map.tsv`, `truth_comparison.tsv` and `cell_retention.tsv` when available. The HTML previews selected rows. The exported tables retain the available results. Large sparse panels still need memory proportional to the stored observations and generated summaries.

Keep the original inputs and run folder. The lock records file hashes, options, seed, thread count, code and runtime identity, optional tool versions and product hashes. Supply `--container-digest sha256:…` with 64 hexadecimal digits and `--database-release` to record external provenance. These are user declarations. Verify checks the saved files. Replay checks the runtime and inputs, reruns the calculation and requires matching analytical tables. For imported matrices, replay repeats the analysis of the supplied outputs. Save the upstream workflow, image and reference independently.
