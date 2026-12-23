# Explore samples and studies

Open **Check a folder → Open quality demo**. Choose **Splicing & strand** and select **LIB-10**. The synthetic sample has mixed strand evidence, fewer annotated junctions and reduced end quality. Switch the sample's distribution between GC, mean Phred and length. Measured samples and compatible external reports appear together when their IDs match.

## Compare completed studies

Choose **Compare studies**, add two or more completed folders, and choose an unused output directory. On a cluster the same comparison runs offline after the downloads.

~~~sh
biowzrd compare --studies airway-a airway-b -o comparison
biowzrd verify comparison
~~~

Use the top-level download folders, or the folders containing individual quality reports. The command checks report digests, rejects duplicate inputs and keeps the study name with each sample. For downloads the name is the source identifier. For local scans use distinct folder names. Repeated labels across studies do not imply matched donors. Inspect blockers before interpreting results. Missing values stay missing.

- **Distributions** uses a shared binning range. Each histogram is scaled to its own peak. The adjoining box spans quartiles with a median tick and range line. Percentiles interpolate linearly between sorted observations.
- **Scatter** plots two measures. Drag to select a rectangle and export those points as CSV. The tooltip and export include study and sample labels. Filtering changes which points are visible without refitting the projection.
- **Heatmap** orders samples by group and the selected measure. Colors are scaled independently between each row's 5th and 95th percentiles. The chart averages adjacent columns within a group when samples outnumber pixels.
- **Group by** includes study, status and short categorical annotations with 2–40 distinct nonblank labels. Check that different studies use equivalent definitions and units. A shared field name alone is insufficient.

Sample plots use the full input rows for the displayed columns. The dashboard includes up to 64 numerical columns and four million plotted cells. Group fields are bounded to 32 and roughly one million labels. Histograms show up to 60 groups at once. Use the filter to inspect other groups. The comparison accepts up to 100,000 rows. Memory also depends on input width and metadata. Tables in the browser are previews. Use the TSVs for complete data and keep the report folder intact.

## Principal components

Native builds include NumPy. The Python bundle can show distributions and scatterplots without NumPy. For PCA, use the native app or install NumPy in the active Python environment. The default projection uses up to 64 complete numeric QC measurements, standardizes each variable to unit variance and drops constants. At least three samples and two independent dimensions are required. Correlated measurements can give extra weight to one property.

When **both downloads use compatible count definitions, feature IDs, species and reference builds**, select **Counts PCA** or run the following.

~~~sh
biowzrd compare --studies airway-a airway-b --counts-pca -o count-comparison
~~~

This option requires verified, unblocked reports and unchanged **data/counts.tsv** files with positive library sizes. It intersects feature IDs, divides each count by its sample's full library total, multiplies by one million and applies the natural logarithm of one plus that value. It ranks features by pooled variance, retains up to 500 variable features subject to a 12-million-cell calculation limit and centers each feature. The first two principal components summarize variation in that selected matrix. Percentages refer to the selected features. **loadings.tsv** contains feature weights. The explorer also offers up to 12 features with the largest sum of squared weights across both axes.

These plots describe variation in the observed samples. They do not remove study effects or establish differential abundance. Inspect study, protocol and treatment labels together. Separation by study could reflect protocol, batch, composition or biology. Pooled variation can be dominated by the largest study.

## RNA evidence

Put the following files beside existing FASTQs or in a dedicated QC folder. For sample A, use a prefix such as **A.SJ.out.tab** or a sample directory such as **A/SJ.out.tab**. Rerun **Check a folder**. The program parses existing outputs locally. It does not align reads or reconstruct transcripts.

| Evidence | Measurements and interpretation |
| --- | --- |
| **A_R1.fastq.gz**, **A_R2.fastq.gz** | Whole-file Q30 and GC by mate, mean length, first and last ten-base Q30 and the signed R2 minus R1 Q30 difference. First and last windows overlap for short reads. **read_distributions.tsv** counts exact lengths and rounded mean Phred and GC bins. The per-sample chart uses complete preview data only. **cycles.tsv** gives cycle-level A/C/G/T and ambiguity rates for up to 10,000 reads and 300 cycles per file. R1 and R2 denote mate order. |
| **A.Log.final.out** | STAR mapping percentages and available total, annotated and noncanonical splice events. A read can span multiple junctions. |
| **A.SJ.out.tab** | Distinct reported introns, motif classes, annotation status, unique and multimapping support, genomic strand, mean intron length and mean maximum overhang. The annotated fraction counts junction rows marked annotated by STAR, which can depend on the supplied database and alignment passes. |
| **A.infer_experiment.txt**, **.out** or **.log** | RSeQC estimates of reads on the same strand as annotated transcripts, the opposite strand and unresolved orientation. For paired reads, same means R1 agrees and R2 opposes. The conditional same fraction divides same by same plus opposite. With no determined reads the conditional value is missing. |
| **A.ReadsPerGene.out.tab** or GDC augmented STAR counts | Gene assignment totals for the two strand conventions, excluding STAR summary rows. First share is the first total divided by their sum. It depends on overlaps and annotation. Check the original protocol and RSeQC evidence before choosing a counting convention. |

For junctions with a known strand and positive uniquely mapping support, the program counts donor sites with more than one observed acceptor and vice versa. It groups by chromosome and strand and reverses the donor and acceptor boundaries on the minus strand. These counts depend on sequencing depth and alignment filters. They are descriptive splice-site evidence. They cannot establish isoform abundance, percent spliced in or differential splicing. No global strandedness cutoff or automatic filtering is applied.

See the [STAR manual](https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex) and [RSeQC infer_experiment](https://www.lwang.org/RSeQC/) for upstream formats. See [metadata and availability](public-studies.md#metadata-and-availability) for what an archive actually provides.
