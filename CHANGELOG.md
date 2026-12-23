# Changelog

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
