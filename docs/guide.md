# Using biowzrd

Start with **biowzrd demo -o example** in a writable folder. A successful run creates **COMPLETE**, two synthetic read files, a sample sheet, a validated inventory and a joined table. The example contains two read pairs. The read count includes both mates.

## Check reads and expected accessions

~~~sh
biowzrd validate example/RUN01_R1.fastq.gz --mate example/RUN01_R2.fastq.gz
biowzrd inventory example --names-only -o filenames.tsv
biowzrd check expected.txt example
~~~

Use one accession per line in **expected.txt**. The check reports missing and unexpected IDs. Missing IDs give a nonzero exit code. Inventory examines one directory level. It recognizes **.fastq** and **.fq**, optionally compressed with gzip or bzip2. A final **_1**, **_2**, **_R1** or **_R2** denotes a mate. Dots and hyphens work as separators, and an optional **_001** lane suffix is recognized. Avoid these endings for single files. An orphan or ambiguous group stops the inventory.

Validation checks each four-line record, matching sequence and quality lengths, printable characters and synchronized first header tokens. Mate suffixes **/1** and **/2** are handled. It assumes Phred+33. GC fraction uses only A, C, G and T in the denominator and is blank when none are called. Q30 fraction uses all bases. These are descriptive file summaries. A successful check cannot establish sample identity, sequence accuracy or suitability for an analysis. Use **--md5** or **--sha256** with an expected digest to check the first file's original bytes.

## Go from an archive table to a local manifest

1. Retrieve public run metadata with **biowzrd runs ERR164407 -o runs.tsv**. Supply multiple IDs or **-i ids.txt** for a list. ENA study accessions can differ from BioProject IDs. Use the exact **study_accession** in the returned table.
2. Create **studies.csv** with two fields, **accession,sequencingtype**. Assign each study either **16S** or **shotgun** after reviewing the study design. A generic amplicon label is insufficient. Each run must have one study assignment.
3. Check the transfer plan with **biowzrd download runs.tsv -o reads**. Only add **--execute** after checking size and access rights. This supports conventional ENA FASTQ links with declared sizes and checksums. One failed file stops the transfer. Repeating the command rechecks completed files and starts any remaining file from the beginning.
4. If the reads are already local, skip the transfer. Use these commands to attach the local files to the study assignments.

~~~sh
biowzrd manifest -r runs.tsv -s studies.csv -o manifest.csv
biowzrd prepare manifest.csv reads -o ready.csv
~~~

The manifest contains **Bioproject**, **RunAccession** and **SequencingType**. Shotgun is recorded as **meta**. The prepared table adds absolute file paths, validation status and summary metrics. Each manifest run must occur once and have local files. Use **check** separately to report any extra files.

Tables are UTF-8 CSV or TSV with unique headers. The output suffix selects the delimiter. The join keeps the sample index in memory and streams the read table. For a custom key use **--read-key** and **--sample-key**. Output files require a filesystem that supports hard links. A failed write leaves no published partial table.

## Public lookups

~~~sh
biowzrd pubmed 31452104 -o papers.csv
biowzrd mgnify --limit 10 -o samples.tsv
biowzrd mgrast --limit 10 -o projects.tsv
biowzrd kegg hsa:10458 -o gene-map.tsv
biowzrd hmp hmp1/hhs/microbiome/16s/analysis/trimmed/ -o hmp-data
~~~

Lookups send identifiers and filters to the named services. Results depend on current archive coverage. MGnify and MG-RAST default to 100 records and accept up to 10,000 per request to the CLI. PubMed returns bibliographic fields. HMP displays an S3 prefix until **--execute** is supplied. Execution uses the AWS CLI with unsigned public requests and may transfer an entire directory.

## Optional tools

Run **biowzrd doctor** to inspect PATH and optional modules. A missing optional component does not prevent core use. The checks detect availability only. They do not validate database compatibility or guarantee sufficient disk space.

Install Python extras in the same environment as biowzrd. From a source checkout use **python -m pip install ".[tree,ml]"** for Biopython and the tokenizer trainer. Use **python -m pip install ".[embeddings]"** separately for local sentence-transformers models. You can substitute the downloaded wheel filename for the dot before the brackets. The optional **environment.yml** includes fastp, Jellyfish and the tree and tokenizer extras for platforms with compatible Bioconda builds.

| Command | Inputs and results |
| --- | --- |
| **biowzrd qc sample.fq -o qc** | fastp writes compressed reads and HTML and JSON reports. Use **--mate** for paired data. Review the installed tool's defaults before interpreting the output. |
| **biowzrd kmers sample.fq -k 5 -o kmers** | Jellyfish counts words from an uncompressed FASTA or FASTQ, producing counts.jf and counts.txt. Reverse complements are counted separately. |
| **biowzrd profile sample.fq --method motus -o profile** | mOTUs with its installed reference data. Use **--method metaphlan --database DB** for MetaPhlAn versions supporting **--bowtie2db** and **--offline**. The original tool-specific output is retained. Do not pool relative abundances with read counts. |
| **biowzrd counts-16s -i ready.csv --project P1 --taxonomy reference.fa.gz -o counts** | Rscript with Bioconductor dada2 and a compatible training set. Supports single and paired reads. Omit the taxonomy reference for ASV counts alone. Replace P1 with your project ID. Produces sample-by-variant RDS tables before and after chimera removal, a taxonomy RDS and a filtering summary. |
| **biowzrd tree --tree input.nwk --keep tips.txt -o subset.nwk** | Newick tree with unique named tips. Provide at least two tip names, one per line. |
| **biowzrd theme -o theme.R** | Load ggplot2, source the exported file and add **maxwell_theme()** to a plot. |
| **biowzrd tokenize reads.fa.gz -o tokenizer.json** | Trains a case-normalized byte-pair tokenizer on separate sequence records. The JSON can be reopened by the compatible tokenizers library. |
| **biowzrd embed samples.csv --model local-model -o vectors.tsv** | Serializes column names and values in input order. Output contains one-based row numbers and embedding dimensions. Supply a trusted local model directory. No remote model code is enabled. |

External jobs run in a fresh directory with **commands.jsonl**, **tools.log** and either **COMPLETE** or **INCOMPLETE**. Preserve an incomplete directory for diagnosis and retry in a new one. Tool logs may contain local paths. Review before sharing.

The bundled DADA2 settings retain the repository's filtering assumptions, random seed 100 and consensus chimera removal. Review the driver and quality profiles before use. It stops for missing samples, zero retained reads or mismatched taxonomy. The estimates are processed read counts. They do not estimate absolute abundance. Database choice, read quality and filtering affect the results.

## Migrating existing checkouts

| Original area | Supported route |
| --- | --- |
| downloadingfiles | Use **runs**, **download**, **validate**, **check** and **inventory**. The older recursive validator only reports failures and preserves files. SRA toolkit downloaders remain legacy cluster utilities. |
| metadata and bioinformatics-formatting | Use **merge**, **pubmed** and **kegg**. The original merge command forwards its existing flags. Legacy publication keyword heuristics do not run in the package. |
| HMP, MGRAST and MGnify | Use **hmp**, **mgrast** and **mgnify**. Full archive exports and historical snapshots stay in the checkout. |
| microbiomecounts | Use **manifest**, **prepare**, **counts-16s** and **profile**. The old generate_inputcsv.py flags still work. Local commands use explicit output directories. |
| nonassemblyQC and kmermining | Use **qc** and **kmers** locally. Cluster templates are separate and require site-specific review. |
| phylogenetics, plotting and deeplearning | Use **tree**, **theme**, **tokenize** and **embed**. Interactive ETE display and remote embedding providers are outside the installed suite. |
| filemanagement, systemsetup and papers | Administrative scripts, shell examples and the placeholder bibliography are source-only. Installation never changes Git remotes, shell profiles or data storage. |

The original cluster scripts, shell profiles and study lists are preserved under `archive/`. Legacy cluster and maintenance scripts can submit jobs, alter checkpoints, replace intermediate files and transfer data. Inspect them before use. The packaged CLI is the supported interface. Use a fresh workspace for historical workflows. The branch does not configure DVC, MLflow, cloud storage, a scheduler account or a container runtime.

## What the checks cover

The automated suite uses synthetic reads, mocked public responses and local tool contracts. It checks malformed inputs, mismatched pairs, failed transfers, duplicate joins, frozen inputs, native tool arguments, output preservation and bundled resources. The optional fastp and Jellyfish tests run real binaries when present. Database-backed profiling, DADA2 analysis, full archive transfers, remote services and Slurm execution require separate environment-specific validation.
