# biowzrd

**Which step changed my counts?** Compare preprocessing methods on the same samples. See where reads disappeared, which features moved and whether a two-group ALDEx3 conclusion survived the choices you tested.

[Download the app](https://github.com/maxwellkonnaris/biowzrd/releases/tag/v0.11.0rc2) · [Single-file Python app](https://github.com/maxwellkonnaris/biowzrd/releases/download/v0.11.0rc2/biowzrd.pyz) · [Example reports](https://github.com/maxwellkonnaris/biowzrd/releases/download/v0.11.0rc2/examples.zip) · [Changes](CHANGELOG.md)

**0.11.0rc2** · Python 3.10+ · GPL-3.0-only

## Compare complete amplicon workflows

On this branch, run DADA2, VSEARCH UNOISE and VSEARCH OTU on the same primer-free libraries. Each workflow has its own order and settings. Open the report to compare workflows, then select a workflow to inspect its settings. A plan can be reviewed without installing the external tools.

~~~sh
biowzrd sensitivity --workflows --inputs reads --plan-only -o review
biowzrd sensitivity --workflows --inputs reads -o comparison
~~~

For paired reads add `--amplicon-length N` to both commands, using the longest expected primer-free insert in bases. Review the [settings, requirements and output tables](docs/sensitivity.md#compare-complete-workflows). This uses all reads plus two split controls per main configuration. Review the run count before execution. Supply a genus mapping or training FASTA to compare at both resolutions. The report distinguishes varied settings from fixed ones. The rc2 downloads predate this feature.

## Which processing step changed my counts?

Open **Which step changed my counts?**, select **Demo**, then **Run tool**. Switch between relative abundance, depth, richness and raw counts. Select a step to see how much changed between tools, how much changed with settings, and how that compares with repeated runs and split samples.

~~~sh
biowzrd sensitivity --demo -o step-review
biowzrd verify step-review
~~~

Open **step-review/report.html**. Start on Synthetic 2 and look under **What should I do?** Each step shows how often the change exceeded the noise for that combination of other settings. Inspect low-depth flags before interpreting the count. Biowzrd automatically compares method averages, individual settings and matched samples. Select a step to inspect paired changes, a sample heatmap and downloadable tables. Use an amplicon FASTQ folder (up to 5,000 seeded fragments per sample by default) or import sparse results from larger studies. The [experiment guide](docs/sensitivity.md) explains the five assay catalogs, optional local tools, controls, limits and replay.

## Which choices explain the total variation?

The development branch adds a joint comparison. From this checkout, install the analysis extra and run the offline example.

~~~sh
python -m pip install '.[analysis]'
biowzrd sensitivity --demo --joint --max-pipelines 60 -o grid
biowzrd verify grid
~~~

Open **grid/report.html**. Compare counts, relative abundance, detected features and zeros. Each outcome shows the shares attributed to methods, settings and combinations, alongside split-read noise and biological uncertainty when estimable. Inspect which option makes a feature disappear and whether the ranking changes when an option is removed. Search significant features, group-zero flags and large count changes. Open **Details** for the full breakdown. Use `taxon_profiles.tsv` for every feature and pipeline. The 60 estimation pipelines are selected before adding up to 20 extra one-step comparison runs per dataset. Disable extras with `--matched-runs 0`. Incomplete grids show raw and chance-adjusted shares with descriptive sensitivity ranges. Finding shares include only features significant in an estimation pipeline. Detection still covers all observed features. Named processing pairs appear when matched comparisons support them. The [joint analysis guide](docs/sensitivity.md#compare-combinations-of-steps) covers user-supplied reference databases, known truth, external pipelines and optional ALDEx3 refits. The rc2 downloads above predate this mode.

## Try a public 16S dataset

The [Atacama soil notebook](docs/atacama.ipynb) starts with the [QIIME 2 soil tutorial data](https://docs.qiime2.org/2024.10/tutorials/atacama-soils/) and compares independent and pooled DADA2 inference. It uses 1,500 forward reads per library, one library per site and six sites per transect. Run the notebook with this branch installed and Rscript, DADA2 and ALDEx3 available.

In the local example, independent inference assigned 15,399 of 18,000 reads and pooled inference assigned 16,659. Pooling increased the mean number of detected features per sample from 71 to 234. Relative-abundance spread was 0.00249 against a split reference of 0.00863. This describes one fixed trimming and filtering configuration. Of 754 features in the ALDEx3 summaries, 453 were tested in both pipelines and none of those reached BH-adjusted p below 0.05. The remaining 301 had incomplete evidence.

This check favors higher-coverage sites, uses the local DADA2 adapter and skips chimera removal. It cannot establish a transect effect or validate an external nf-core/ampliseq installation.

## Benchmark preprocessing

Open **More tools → Benchmark preprocessing → Synthetic example → Run tool**. Try **Count matrices** to compare up to 64 processing methods on the same samples. Choose **FASTQ folder** to measure how trimming and filtering change read properties. Native builds include NumPy. The Python version needs the analysis extra for benchmarking.

~~~sh
biowzrd benchmark --demo -o benchmark-example
biowzrd benchmark --matrices original.tsv filtered.tsv --labels Original Filtered -o benchmark
~~~

Open **benchmark/report.html**. Inspect total yield, detection changes, composition, feature variability and paired tests. Supply a block table for repeated donors. See [benchmarking methods and examples](docs/benchmark.md).

## Compare studies

Choose **Compare studies** and add two or more download folders. Explore distributions, sample scatterplots and a heatmap. Select a region of the scatterplot to export those samples. Turn on **Counts PCA** only for studies with compatible feature definitions and reference builds. See [sample comparisons and RNA evidence](docs/explore.md).

## Download and check a study

1. Paste a public study ID or file link into **Download and check**. Try **GSE52778** for the human airway example.
2. Select **Preview download**. Check the file count, size when available and destination.
3. Choose **Download and check → Open report**. The files stay on your computer.

Already have files? Choose **Check a folder**. To try it offline, choose **Open quality demo** and inspect library **LIB-10**.

The report distinguishes file integrity, read quality, DNA mixture estimates, fingerprint checks and negative controls. Add existing VerifyBamID, GATK or Picard reports to the study folder. For a count matrix with blanks, label the [negative controls](docs/quality.md#negative-controls) in the sample sheet. Missing evidence stays visible. No sample or feature is removed.

[Supported archives and file links](docs/public-studies.md) · [How to interpret quality flags](docs/quality.md)

~~~sh
python biowzrd.pyz get GSE52778 --execute -o airway
~~~

The study files are in **airway/data/**. Open **airway/quality/report.html**. Omit **--execute** to preview only.

Have your own files? Import GDC STAR counts, Salmon, kallisto or RSEM tables. Review FastQC flags, compare peak coverage, or summarize genotype calls and methylation. These tools consume existing study products. They do not perform alignment, peak detection or variant calling.

## Reproducible pipelines

Choose from [27 runnable recipes](docs/pipelines.md) or compose typed local steps. Differential abundance uses **ALDEx3 exclusively** with an active R environment. Descriptive workflows run without R. The workflow library separately tracks stable releases of 32 external nf-core projects. It can check for updates weekly without changing saved analyses.

~~~sh
python biowzrd.pyz pipeline -o first-run
python biowzrd.pyz replay first-run -o replay
~~~

Open **first-run/report.html**. Expect three stages and 38 files compared during replay. [Read the study design, scale sensitivity and verification guide](docs/pipelines.md).

## Run the complete workbench

Download an [unsigned build](https://github.com/maxwellkonnaris/biowzrd/releases/tag/v0.11.0rc2) for your system. Extract the ZIP and open **native/biowzrd** or **native/biowzrd.exe** in a writable folder. Select **Demo → Run tool → Open report**. The app creates **biowzrd-workspace** beside the executable. Choose **More tools** for downloads, QC and other analyses. If no native build is listed for your system, use the Python app below.

The universal **biowzrd** artifact also runs from one Python file with Python 3.10 or newer.

~~~sh
python biowzrd.pyz
~~~

[Start with the walkthrough](docs/workbench.md) for installation, inputs, statistics and limitations. The standalone app includes PCA, tree and tokenizer support. Some tools require additional executables, models, databases or internet access. Use **Check installation** for a local inventory.

## Other ways to start

| I want to… | First step |
| --- | --- |
| Open data without installing software | Download [studio.html](src/biowzrd/studio.html) using **Download raw file** on GitHub. Open the saved file in a modern browser, then choose **Open data**. |
| Process a full study | Run the [local study example](docs/analysis.md) with Python 3.10 or newer. |
| Search public sequencing archives | Find ENA studies by title or search NCBI GEO and SRA. See [discovery examples](docs/analysis.md#discovery). |
| Connect a script or AI client | Use the [JSON catalog, batch examples and optional MCP setup](docs/automation.md). |

The standalone browser app includes an interactive example, metadata audit, a single-file FASTQ check, feature-count summaries, row filtering, charts and export. Browser inputs stay local. It accepts UTF-8 CSV, TSV, FASTQ and biowzrd report JSON up to 25 MiB, including gzip files after expansion. Use the complete workbench or CLI for paired reads, large inputs, study searches and advanced analysis.

## Try the Python app

Download [biowzrd.pyz](https://github.com/maxwellkonnaris/biowzrd/releases/download/v0.11.0rc2/biowzrd.pyz) and open a terminal in the same folder. Core commands require Python 3.10 or newer.

~~~sh
python biowzrd.pyz demo -o example
~~~

On macOS or Linux, use **python3** if needed. On Windows, **py** also works. The demo generates two tiny synthetic FASTQ files and a separate example count matrix. It checks every read and joins the results to a sample sheet. Open **example/merged.tsv** in a spreadsheet. Expect one run, four reads across two files, 16 bases and one matched study. Run without **-o example** to leave no files behind.

## Install the command

Download the wheel from [GitHub Releases](https://github.com/maxwellkonnaris/biowzrd/releases/tag/v0.11.0rc2) and run in an active Python environment

~~~sh
python -m pip install biowzrd-0.11.0rc2-py3-none-any.whl
biowzrd demo
biowzrd doctor
~~~

For the development branch, you can also install directly from GitHub without an account or Git LFS.

~~~sh
python -m pip install "https://github.com/maxwellkonnaris/biowzrd/archive/refs/heads/feature/biowzrd-suite.zip"
~~~

From a source checkout use **python -m pip install .**. The package excludes the large historical data snapshot, cluster launchers and personal shell configuration. Use **python -m biowzrd** if the console command is outside your PATH. To run any example without installing, substitute **python biowzrd.pyz** for **biowzrd**.

## Start with your own reads

Put one set of FASTQ files in a directory called **reads**. Name a single file **RUN01.fastq.gz** or a pair **RUN01_R1.fastq.gz** and **RUN01_R2.fastq.gz**. Create **samples.csv** with a unique **Run** column and any metadata you want to attach.

~~~csv
Run,Study,Group
RUN01,Example,A
~~~

~~~sh
biowzrd inventory reads -o inventory.tsv
biowzrd merge -r inventory.tsv -s samples.csv -o merged.tsv
~~~

Each output row gives the run ID, full paths, read and base totals, read lengths, GC fraction, Q30 fraction and your sample columns. Missing matches and duplicate sample IDs stop the join. Add **--allow-missing** to preserve unmatched reads with blank metadata.

## Find public data before transferring it

~~~sh
biowzrd runs ERR164407 -o runs.tsv
biowzrd download runs.tsv -o public-reads
~~~

The second command prints file count and total bytes without downloading reads. Inspect the table and available disk space. Append **--execute** only when you want the transfer. The downloader checks each file against the ENA size and MD5, reuses verified copies and leaves mismatched files intact.

## Command guide

Use **biowzrd COMMAND --help** for arguments. Commands return JSON on success and diagnostics on standard error. Existing outputs are protected. Choose a new path for a fresh run.

| Task | Commands | Requirements |
| --- | --- | --- |
| Open the offline workbench | studio or the included biowzrd.html | Modern browser |
| Try the suite and inspect dependencies | demo, doctor | Python |
| Discover studies and runs | search, discover | Internet access |
| Inspect local sequence, alignment, variant and interval files | inspect | Python |
| Create and verify study reports | study, audit, fastp-report, verify | Python |
| Combine count files, summarize diversity and compare samples | combine, counts | Python, NumPy for optional PCA |
| Integrate with automation | schema, request, biowzrd-mcp | Python, optional MCP extra |
| Validate reads and compare expected runs | validate, inventory, check | Python |
| Link sample, project and run records | merge, manifest, prepare | Python |
| Look up runs, papers, surveys and identifiers | runs, pubmed, mgnify, mgrast, kegg | Internet access |
| Plan or verify public downloads | download, hmp | ENA or AWS CLI for HMP execution |
| Run local quality control or k-mer counts | qc, kmers | fastp or Jellyfish |
| Generate native profiles or paired and single-end 16S tables | profile, counts-16s | Local tools and reference databases |
| Prune trees or export an R theme | tree, theme | Biopython for trees, ggplot2 to apply theme |
| Train a sequence tokenizer or embed table rows | tokenize, embed | Optional Python extras |

See the [usage and migration guide](docs/guide.md) for file formats, tool setup, examples, limits and the older script names. The core runs locally. Only archive commands use public network services. The suite never submits Slurm jobs or installs databases.

## Development

~~~sh
python -m pip install -e ".[test,analysis,mcp]" build
python -m pytest -q
python -m build
~~~

Native tool tests run when the binaries are on PATH. The historical POSIX tests require file locking and skip on Windows. The workflow builds a wheel from the source distribution and tests the wheel and zipapp on Linux, macOS and Windows.
