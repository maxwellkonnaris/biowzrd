# From a public study to a checked report

## Start with the example

Extract a standalone archive to a writable project folder. Open **biowzrd** or **biowzrd.exe** in the extracted **native** folder. The application starts a local browser session. It creates **biowzrd-workspace** beside the executable. Keep the terminal open and choose **Run example**, then **Open report**. On systems without a file association, run **./biowzrd** in that folder. Use **Ctrl+C** in the terminal to stop the session after jobs finish.

The example pairs eight synthetic sample IDs across a four-feature count matrix, a sample sheet and 16 tiny read files. Expect 783 counts and 16 reads. The counts were supplied independently. You can find them in the results folder alongside the report and reuse them as inputs. The group contrast shows relative shifts in an artificial dataset. It has no scientific interpretation.

Use the universal download if you prefer a Python app or your system blocks unsigned software. With Python 3.10 or newer, run **python biowzrd.pyz**. For a folder you already have, run **python biowzrd.pyz workbench --workspace my-study**. The installed command uses **biowzrd workbench --workspace my-study**. The program binds only to the local computer. If the browser does not open automatically, follow the printed link. Keep that link private.

## Use your own data

1. Put inputs under the workspace. Use a dedicated folder containing only trusted study files. Choose **Search ENA** for title searches or a project accession, or **Search GEO & SRA** for publication-linked metadata. **Run accessions** looks up file links and archive checksums. **Download** previews the required bytes before you check **Execute**. External services receive search terms or IDs you submit.
2. Select **Read quality** to examine a folder of reads, or **Study analysis** to combine checks and count analysis. Choose one or more of **Count matrix**, **Sample sheet** and **Input folder**. The file picker uses workspace-relative paths. A result folder must be new. No browser upload is needed.
3. In a count table, the first column lists distinct features. Each remaining header identifies one sample. Use nonnegative integer counts. **Import featureCounts** removes the six annotation fields from a tab-delimited integer export and preserves sample headers, including any paths. **Combine tables** joins per-sample files. **Single-cell QC** accepts a 10x directory and can produce **pseudobulk.tsv** for Study analysis.
4. Use the same IDs across files. For sample **S01**, use **S01_R1.fastq.gz** and **S01_R2.fastq.gz** or **S01.fastq.gz**, a count column **S01** and one sample-sheet row with **Sample** equal to **S01**. Choose another ID column if necessary. Run **Metadata audit** first to locate blanks or duplicates. Multiple technical runs per sample must be reconciled before this one-to-one join.
5. For descriptive group summaries, enter the group column. For a test, also enter the two labels and a positive pseudocount. Specify a pair ID column only for complete matched pairs. The report records the design and settings. Enable distances or PCA under **Analysis options** when useful.
6. Open the report and explore its tables. Full TSVs and JSON remain on disk. **Runs** retains the last 20 jobs of this session. Select **Save request** to reproduce the form settings with the JSON runner. Specify a fresh destination for a repeat run. Use **Verify results** to check completed reports against their SHA-256 manifest.

The interactive report previews up to 500 rows and 80 columns per table with an additional 12,000-cell preview budget. Use TSVs for complete results. Review filenames, sample metadata and spreadsheet formulas before sharing or opening untrusted tables. Checksums detect changes relative to the saved manifest. They do not authenticate authorship.

## Command-line equivalents

~~~sh
biowzrd analyze --demo -o example
biowzrd verify example
biowzrd analyze --counts example/example-counts.tsv --metadata example/example-samples.tsv --directory example --group Group --case B --control A --pseudocount 0.5 --distances --hash-inputs -o comparison
biowzrd analyze --counts example/example-counts.tsv --metadata example/example-samples.tsv --group Group --case B --control A --pair Pair --pseudocount 0.5 -o paired
biowzrd verify comparison
~~~

Use the paired example only to exercise the matched design. Choose a design based on how the study was sampled. Never select one based on the smaller p-value.

## Interpretation and limits

**Study analysis.** Features meeting minimum observed prevalence are retained. The CLR value for a sample is the natural logarithm of each count plus the chosen offset, centered by the mean of those logarithms across retained features. The estimated contrast is the difference between case and control sample means on this scale. This targets the difference in group means of the transformed observations under representative sampling. The offset and filtering change that target. Check sensitivity to both. Read depth does not identify total biological abundance.

**Uncertainty.** Standard errors use the square root of the sum of the two sample variance-to-size ratios for independent groups, or the sample standard deviation of within-pair differences divided by the square root of the number of pairs. The two-sided feature statistic is the absolute mean difference. The global statistic is the Euclidean distance between group CLR centroids. Equality of means alone does not ensure exchangeability. Exact tests enumerate all label allocations or all within-pair swaps when the assignment count fits the requested budget. Otherwise a seeded random sample with replacement uses the number of equal or larger statistics plus one divided by the number of draws plus one. The default budget is 999. Small samples or few draws limit p-value resolution. BH adjustment includes all retained features, excluding the separate global test. FDR control depends on valid p-values and dependence assumptions. These tests do not control for batch effects, confounding, complex repeated measures or unequal sampling probabilities. Use an appropriate study-specific model in those cases.

**Single-cell QC.** Supply **matrix.mtx**, **features.tsv** and **barcodes.tsv**, each optionally gzip-compressed. The matrix must have general integer coordinate format, sorted by column, with positive entries and no duplicated coordinates. Identifiers are the first field of each annotation line. The optional mapping requires one **Barcode** and one biological **Sample** per row. The sparse reader calculates totals and detected features without materializing a dense cell matrix. It sums by sample if a mapping is supplied. Split modalities and relevant populations before aggregation. This tool does not call cells, normalize batches or identify cell types.

~~~sh
biowzrd featurecounts counts.txt -o matrix.tsv
biowzrd cells filtered_matrix --metadata barcode-map.csv -o cell-qc
biowzrd analyze --counts cell-qc/pseudobulk.tsv -o sample-report
biowzrd enrich selected.txt tested.txt pathways.gmt -o enrichment
~~~

**Enrichment.** Use unique identifiers without a header, one per line, and the same ID system throughout. Each GMT line contains a unique set name, description and member IDs separated by tabs. A one-sided hypergeometric test compares the observed overlap to uniform selection without replacement from the explicit background. Include all eligible tested features. Empty intersections with the universe are counted and excluded. Sets with zero selected hits remain in the BH family. Detection biases and correlated selection can invalidate the test. A small adjusted p-value does not demonstrate pathway activation.

**Resource limits.** Count and pseudobulk matrices are limited to five million retained cells. Pairwise distances are limited to 500 samples and 50 million feature-pair operations. The permutation implementation caps the work estimate at 150 million draws times case samples times features. Predefine filtering and adequate precision for the scientific question. Don't reduce the permutation budget simply to obtain a result. PCA requires NumPy and nonzero variation.

## Installation options

The standalone app bundles a Python interpreter, NumPy, Biopython and tokenizers. All 37 catalog entries are visible. **Check installation** reports what else is present. The optional Python **full** extra installs the Python analysis, tree, tokenizer, MCP and embedding libraries together. In a clean environment with sufficient disk space, use the following command with the wheel from the universal archive.

~~~sh
python -m pip install "biowzrd-0.4.0rc1-py3-none-any.whl[full]"
biowzrd doctor
~~~

The full extra can install large machine-learning dependencies. For a lighter installation use **[analysis,tree,ml,mcp]**. The single-file executable uses its own bundled interpreter. Use the installed Python command for embeddings or the separate MCP server. Pretrained models, reference databases, R, DADA2, fastp, Jellyfish, mOTUs, MetaPhlAn and the AWS CLI are separate. See the [optional tool guide](guide.md). Public services need internet access.

The browser is a local single-user interface. It checks paths, session tokens, host and origin, and runs one job at a time. It is not a sandbox for untrusted software, models or data directories. Avoid linked files, concurrent workspace changes and network exposure. Large files are analyzed on disk. Browser downloads of result files may use memory proportional to file size, so use files in the result directory directly for large outputs.
