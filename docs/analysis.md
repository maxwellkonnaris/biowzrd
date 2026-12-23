# From public studies to checked results

## Discovery

~~~sh
biowzrd search gut microbiome --limit 10 -o studies.tsv
biowzrd search --project PRJEB1787 --layout PAIRED --limit 5 -o runs.tsv
biowzrd download runs.tsv -o reads
biowzrd discover geo human adipose RNA --limit 5 -o series.tsv
biowzrd discover sra human adipose RNA --limit 5 -o experiments.tsv
~~~

The first query asks ENA for titles containing all words. The second is an independent example for a known project. Use a returned accession with **--project** to follow up a title result. Run filters include **--layout**, **--strategy** and **--platform**. ENA search returns up to 10,000 rows. **limit_reached** means the result may be truncated. Use **runs** for a full ENA file report subject to the response limit. Do not assume search results represent an unbiased cohort.

**discover** returns up to 100 NCBI GEO series or SRA experiments. A series, experiment, sample and run are different units. SRA run IDs are semicolon-separated. Use individual run IDs with **runs** to see ENA mirror availability. GEO includes non-sequencing studies. Check platform and design before pooling. All network results depend on archive availability and on the date of retrieval.

## Run a local study

~~~sh
biowzrd demo -o example
biowzrd inspect example/RUN01_R1.fastq.gz
biowzrd audit example/samples.csv --key Run -o metadata
biowzrd study example --samples example/samples.csv --hash-inputs -o quality
biowzrd verify quality
biowzrd counts example/counts.tsv --distances -o composition
~~~

Open **report.html** inside each results folder. Reports include settings, a table preview, version, time and downloadable views. Use the separate TSVs for all rows and columns. HTML and JSON previews contain up to 500 rows and 80 columns per table with a roughly 12,000-cell cap. Reports may contain sample identifiers, filenames and metadata. Review before sharing. When importing untrusted TSVs into spreadsheets, import fields as text.

**verify** checks listed report files against **checksums.json** and the completion marker. A successful check does not validate whether the source data changed or authenticate the author. **--hash-inputs** records SHA-256 digests for read files at the cost of another read pass. The **study** command checks one directory. If provided, the sample sheet must match all runs exactly. For joins that permit missing metadata see [the usage guide](guide.md).

To compare outputs from previous fastp jobs, use **biowzrd fastp-report qc -o filtering**. It scans for **fastp.json**, **\*.fastp.json** and **\*_report.json** below the selected directory. Its overall retention is the ratio of total reads after filtering to total reads before it. Keep only one report per intended run.

## Interpreting file summaries

**inspect** accepts uncompressed, gzip or bzip2 inputs. Use **--format** to override detection. These are structural summaries with selected checks, not full specification validators.

| Format | Result and limitations |
| --- | --- |
| Nucleotide FASTA | Lengths, N fraction, GC, N50 and L50. In descending length order, L50 is the first index reaching half the total bases. N50 is the length at that index. Unique first-token IDs required. |
| FASTQ | Four-line IUPAC nucleotide records, Phred+33 summaries and optional paired validation with **validate**. Wrapped, color-space and protein records are unsupported. |
| SAM | Alignment-record and flag counts. Secondary and supplementary records are counted. This does not count unique molecules. Binary BAM and CRAM are unsupported. |
| VCF | Data rows, declared sample count, PASS and multiallelic records. A dot in FILTER does not count as PASS. No genotype or clinical interpretation. |
| BED, GFF and GTF | Summed widths, using half-open BED and inclusive GFF/GTF coordinates. Overlaps count repeatedly. No interval unions or reference checks. |
| CSV and TSV | Header and row count. Use **audit** for blank cells, numeric fields and duplicate IDs. Blank means empty after trimming whitespace. |

## Count matrices

Use a CSV or TSV with unique feature IDs first, then one nonnegative integer column per sample. Empty fields are errors. For example

~~~csv
feature,S1,S2,S3
A,8,2,5
B,2,8,5
C,0,1,3
~~~

For separate files, make **files.csv** with **Sample,Path** columns. Paths are relative to this manifest. Each count file needs **feature,count** columns or the names specified by **--feature** and **--value**.

~~~sh
biowzrd combine files.csv -o counts.tsv
biowzrd counts counts.tsv --metadata samples.csv --group Group --key Sample --min-samples 2 --distances --pseudocount 0.5 --pca -o analysis
~~~

The two commands above assume your own inputs. By default all feature sets must agree. Only use **--fill-zero** when a missing feature truly means zero. It cannot recover missing measurements. Metadata must match all sample IDs uniquely and have nonempty group labels. **--pca** requires **python -m pip install ".[analysis]"** from a checkout or the wheel with **[analysis]** appended.

- **Feature filtering** retains features with positive counts in at least the requested number of samples, default one. All library sizes and fractions are recomputed after filtering. A zero retained library stops the analysis.
- **Diversity** includes observed richness, Shannon entropy with natural logs, its exponential and Gini–Simpson diversity. Results depend on sequencing depth, detection and feature definitions.
- **Dissimilarity** uses Bray–Curtis on within-sample fractions and Jaccard on presence. The optional centered log ratio subtracts the sample mean log from each log of count plus the user-provided positive pseudocount. Aitchison distance uses Euclidean distance between these transformed vectors. Check sensitivity to the pseudocount.
- **PCA** uses column-centered fractions or centered log ratios, with samples as rows and no variance scaling. Up to five nonzero axes are reported. Tied axes can rotate. Scores describe these samples only.
- **Group means** give samples equal weight. They neither quantify uncertainty nor adjust for confounding, batch effects or repeated measurements. The results do not establish differential abundance, significance or absolute microbial load.

Counts and joins are in memory. The retained matrix is capped at five million cells. Pairwise calculations allow at most 500 samples and 50 million pair-feature operations. PCA may require substantially more memory. For very large files, start with **inspect** or **inventory --names-only**. No command schedules a cluster job.
