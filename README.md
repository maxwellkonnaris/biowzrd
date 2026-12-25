![Biowzrd · Public sequencing data](docs/biowzrd.svg)

# Biowzrd

**Find a public study, check every file and explore the samples.** Start from a study accession, a file link or data already on your computer. Inspect sample metadata, read quality and between-study differences before choosing an analysis.

[Download source](https://github.com/maxwellkonnaris/biowzrd/archive/refs/heads/main.zip) · [Supported archives](docs/public-studies.md) · [Quality reports](docs/quality.md) · [Pipeline recipes](docs/pipelines.md) · [For AI clients](docs/automation.md)

## Start locally

This is the **0.11.0rc3.dev9** development build. Use Python 3.10 or later in a fresh environment. From the extracted source folder, run

~~~sh
python -m pip install .
biowzrd workbench
~~~

The browser opens on **Download and check**. Try **Preview GEO study** to see a file list before transfer. For a fully offline example, choose **Check a folder → Open quality demo**, or run

~~~sh
biowzrd quality --demo -o audit
biowzrd verify audit
~~~

Open **audit/report.html**. Inspect the flagged libraries and the evidence behind each flag. Reports work offline. Use a new output directory for each run.

| Your question | Start here |
| --- | --- |
| Which studies and files are available? | [Search public archives](docs/public-studies.md) |
| Which samples need closer inspection? | [Review quality and coverage](docs/quality.md) |
| Do my study cohorts look comparable? | [Compare studies](docs/explore.md) |
| Can I rerun this analysis? | [Save and replay a pipeline](docs/pipelines.md) |
| Would a different preprocessing choice change my finding? | [Open PROBE](https://github.com/maxwellkonnaris/PROBE) |

## Connect PROBE

[PROBE](https://github.com/maxwellkonnaris/PROBE) owns preprocessing sensitivity, matched benchmarks and experiment design. It also accepts existing run tables and count matrices independently. Biowzrd supports stable `probe-sequencing` versions from 0.1.0 up to, but excluding, 0.2.0. Install the tested release in the same Python environment and restart the workbench to enable the PROBE tools.

~~~sh
python -m pip install https://github.com/maxwellkonnaris/PROBE/archive/refs/tags/v0.1.0.zip
probe demo -o tour
biowzrd benchmark --matrices original.tsv filtered.tsv -o comparison
~~~

Use your own feature-by-sample matrices for the last command. The existing `biowzrd sensitivity`, `biowzrd design` and `biowzrd benchmark` commands use PROBE's implementation and argument definitions. Biowzrd works on its own for study acquisition, QC, comparisons and routine analysis. Keep the original build for replaying pre-split sensitivity reports.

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
biowzrd get GSE52778 --execute -o airway
~~~

The study files are in **airway/data/**. Open **airway/quality/report.html**. Omit **--execute** to preview only.

Have your own files? Import GDC STAR counts, Salmon, kallisto or RSEM tables. Review FastQC flags, compare peak coverage, or summarize genotype calls and methylation. These tools consume existing study products. They do not perform alignment, peak detection or variant calling.

## Reproducible pipelines

Choose from [27 runnable recipes](docs/pipelines.md) or compose typed local steps. Differential abundance uses **ALDEx3 exclusively** with an active R environment. Descriptive workflows run without R. The workflow library separately tracks stable releases of 32 external nf-core projects. It can check for updates weekly without changing saved analyses.

~~~sh
biowzrd pipeline -o first-run
biowzrd replay first-run -o replay
~~~

Open **first-run/report.html**. Expect three stages and 38 files compared during replay. [Read the study design, scale sensitivity and verification guide](docs/pipelines.md).

## Older standalone downloads (0.11.0rc2)

These builds predate the split. Use the source installation above for the redesigned workbench and PROBE integration.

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

For the development build, you can also install directly from GitHub without an account or Git LFS.

~~~sh
python -m pip install "https://github.com/maxwellkonnaris/biowzrd/archive/refs/heads/main.zip"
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
