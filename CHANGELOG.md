# Changelog

## Unreleased

* Connect the preprocessing commands to the renamed `probe-sequencing` package.

* Biowzrd opens on public study acquisition, file checks and study comparison. PROBE owns preprocessing design, sensitivity and benchmarking. Install both in one environment to retain the three CLI commands. Historical reports require their original code version for locked replay.

* Plan median-based 16S cuts, separate no-cut stress runs, report complete workflows after failures, compare genus assignments, and restore split checks, setting omissions, change sizes and fragment tracing. Compare UNOISE minima 8 and 4 with explicit best-hit recruitment.

* Compare complete, predeclared amplicon workflows. Separate between-workflow variation from each workflow’s settings. Preserve native counts and label stress runs separately.

* Draw a balanced random estimation grid before adding one-step comparison runs. Report sensitivity ranges without claiming full-grid coverage.
* Limit finding shares to features significant in an estimation pipeline. Require at least 10 reads in the same group in a single alternative estimation pipeline for a group-zero flag.

* Match headline evidence to the selected outcome. Show a four-column summary, a focused taxon search and one expandable Details section. Preserve complete feature profiles in TSV files.
* Follow detected features across full pipelines. Keep nondetections in finding shares, flag group-wide zeros and explain traced read assignments.
* Balance sampled grids, estimate chance allocation and include pipeline reweighting in partial-grid intervals. Show matched magnitudes and named pair interactions.

* Compare full or seeded subsets of joint processing grids, including imported counts and local reference panels.
* Partition final outcomes into method, parameter and combination shares with split controls, biological bootstrap intervals and leave-one-option-out checks.
* Trace detection losses, group gaps, shifts from known truth and ALDEx3 changes to processing choices in an offline report.

* Compare spread with each background’s own noise and display the number assessed, missing comparisons and low-depth flags.
* Match variable-length imported DNA by dataset unless a feature map is supplied. Withhold feature rankings without a usable shared window.
* Open the demo on Synthetic 2, move matching details into the input section and show a neutral status when no runs have problems.
* Add a public Atacama 16S notebook comparing independent and pooled local DADA2 inference with ALDEx3.

## 0.11.0rc2 · 2026-12-23

* Fix the FASTQ report initialization error and cover it in headless Chrome. Regenerate older HTML reports with this version.
* Match forward coordinates before ranking native and ampliseq sequence features. Export short feature identifiers and mapping tables. Withhold feature rankings when a shared region is unavailable.
* Show sampled and available depth, project split noise separately and keep background choices fixed when the read cap changes.
* Default to ALDEx3 gamma 0.5 and require BH significance in both directions to call a reversal.
* Expand the synthetic demo and improve the visibility of More tools.
* Add optional complementary FASTQ halves, pooling, paired-read strategy and VSEARCH clustering to the ampliseq planner. Skip taxonomy and import the appropriate output for each run.

## 0.11.0rc1 · 2026-12-23

This unsigned preview changes the sampling and statistical defaults. Re-run earlier comparisons in a new output folder.

* The first screen asks which step changed the counts. Additional commands are available under More tools.
* The report distinguishes missing split controls from deterministic reruns. It scales half-library count and composition variance to full depth, suppresses intervals below six independent units and flags high rates of empty or failed runs.
* FASTQ input uses seeded per-sample reservoir sampling. The default budget is 5,000 fragments per sample. The overlap method permits mismatches and uses the higher-quality base. Minimum count filtering is labeled separately from denoising.
* Define native settings in choices.tsv. Generate pinned nf-core/ampliseq commands and import completed ASV results. Export a selected run as TSV and BIOM.
* Review the most affected samples and features. Optional ALDEx3 contrasts report direction changes, BH-adjusted significance and missing tests for each pipeline.
* Legacy cluster scripts, shell profiles and study lists moved to archive/. They are excluded from the Python packages.

## 0.10.0rc2

Added matched sample plots and method averages to the sensitivity report.

## 0.10.0rc1

Introduced stepwise sensitivity experiments, split controls and sparse imports.
