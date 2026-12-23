# Benchmark preprocessing on matched samples

In **Benchmark preprocessing**, choose **Synthetic example** and click **Run tool → Open report**. Select any method pair in the heatmap. Choose a sample, switch from raw counts to counts per million (CPM), then select a feature to see its values across all methods. The offline HTML can be copied to a laptop. Keep the complete folder for verification.

~~~sh
biowzrd benchmark --demo -o example
biowzrd verify example
~~~

The example uses 16 synthetic single-end libraries with deliberately variable low-quality ends. The first command makes four matrices, six comparisons and an interactive report. Native apps include NumPy. For Python, install the wheel with the analysis extra or run the single-file app in an environment with NumPy.

## Compare your own count matrices

Use **Count matrices** for any processing workflows that quantify the same features in the same units. Supply one CSV or TSV per method. Gzip and bzip2 are supported. Put a feature ID in the first column and a sample ID over each numeric column. Fractional estimated counts are preserved. Do not mix gene and transcript IDs, reads and fragments, TPM and counts, different references or unmatched donors.

~~~text
feature,S1,S2,S3
A,120,0,80
B,42,31,13
~~~

~~~sh
biowzrd benchmark --matrices a.tsv b.tsv c.tsv d.tsv --labels A B C D --design choices.csv --blocks donors.csv -o benchmark
~~~

Only the matrices and output directory are required. Names default to filenames or the parent folder for counts.tsv and estimated_counts.tsv. Use labels when names repeat. For example, export **estimated_counts.tsv** from compatible quantification runs and compare those files directly. Biowzrd cannot tell from the IDs whether the original reads were identical. Keep the original inputs, software versions, reference hashes and parameters with each run.

The optional **choices.csv** uses a method column and one column for each choice. Keep all other recorded settings fixed to isolate a single change.

~~~text
method,trim,assignment
A,off,first
B,on,first
C,off,second
D,on,second
~~~

A versus B and C versus D each change trimming only. A versus D changes two settings. The report shows all pairs and groups the one-setting comparisons in **effects.tsv**. Orientation follows the first observed comparison for each pair of levels. For each sample, it averages the signed count changes and profile distances across those comparisons, then reports medians across samples. For distances it uses only samples valid in every contributing comparison. Each matching pair receives equal weight, including repeated configurations. These are descriptive contrasts, not causal estimates. Check individual pairs for interactions.

Rows and columns can be reordered. Missing, negative, nonfinite and duplicate entries are rejected. Unmatched IDs stop the analysis by default. With **--shared**, only the intersection across all methods is analyzed. **excluded.tsv** lists IDs present in a method but excluded from the common set. **retention.tsv** compares the full and shared count totals for each retained sample. Check these before interpreting distances. A missing feature is different from an observed zero. A shared-only comparison can hide substantial losses.

## Try several choices directly on FASTQ files

~~~sh
biowzrd benchmark --directory reads --feature gc -o read-check
biowzrd benchmark --directory reads --feature length --design grid.csv -o length-check
~~~

Use a folder of unwrapped four-line Phred+33 FASTQs. Standard paired names such as S1_R1.fastq.gz and S1_R2.fastq.gz are matched and read IDs checked. Each mate contributes a separate observation to the same sample. Files stay unchanged. No aligner or external command runs. For gene, transcript, taxon or other assigned features, supply the resulting matrices instead.

The default experiment compares original reads, trailing quality trimming, mean-quality filtering and both in that order. **--trim** defaults to 20 and **--min-mean** to 25. To use a custom grid, omit those flags and pass a design file like **grid.csv**. The first three columns are required. The final two are optional.

~~~text
method,trim_q,mean_q,min_length,max_n
Original,0,0,0,100000
Trim,20,0,0,100000
Filter,0,25,0,100000
Both,20,25,0,100000
Length,20,25,50,100000
No N,20,25,50,0
~~~

A trailing run of bases below trim_q is removed. Empty reads are dropped. The remaining read must meet the minimum length, arithmetic mean Phred and maximum literal N count. Zero disables a quality threshold. Omit max_n for no N limit. The three feature options count reads by **gc** (nearest integer percent among A/C/G/T, with an Uncalled bin), **length** (bases) or **quality** (nearest integer mean Phred). Bins use ties-to-even rounding. A read can move between bins without being lost. **read_files.tsv** records source hashes. **inputs.tsv** maps methods to matrices and hashes. Reuse the generated matrices with **settings.tsv** to replay the comparison.

## Statistics and interpretation

- **samples.tsv** and **pairs.tsv** report totals, detected features (count above zero), gains, losses and profile distances. Total variation equals half the sum of absolute differences between proportions. It ranges from zero for identical profiles to one for disjoint profiles. Empty libraries still contribute to count and detection summaries. They cannot define proportions. Check denominators for each pair.
- **contrasts.tsv** gives each feature's mean signed change (B minus A), mean absolute change, detection gains and losses, mean CPM change and contribution to mean profile distance. A signed average near zero can conceal large changes in opposite directions.
- **variability.tsv** gives the mean within-sample range and sample standard deviation across methods, plus the fraction of samples switching detection. The between-sample SD uses method-averaged CPM. These are descriptive spreads over the chosen settings and observed samples. Complete-case CPM summaries require positive totals in all methods. No pseudocount or automatic sample filtering is applied.
- **tests.tsv** uses a [two-sided paired sign test](https://itl.nist.gov/div898/software/dataplot/refman1/auxillar/signtest.htm) for total counts and the number of detected features. Under the null each independent non-tied unit is equally likely to increase or decrease. All ties leave p blank. Relative total differences up to 1e-12 are ties for fractional inputs. [Holm adjustment](https://stat.ethz.ch/R-manual/R-devel/RHOME/library/stats/html/p.adjust.html) covers two outcomes times all pairs, including all-tied comparisons in the family size. Use log10 columns if numerical p-values underflow to zero. Median intervals invert binomial tails using all paired differences, including ties. These conservative marginal 95% intervals assume independent units from one population and require at least six units for finite endpoints. Intervals are not simultaneous.
- For repeated samples, supply **--blocks donors.csv** with columns **sample,block** and exactly one row per sample. Assign repeated libraries to the same donor or experimental unit. Tests and intervals operate on mean paired differences within each block with one vote per block. Other panels retain sample-level values. Unmodeled dependence, repeated use of the same data to tune settings and select results, or systematic differences in count units invalidate simple inferential interpretations. A deterministic filter can guarantee the direction of a change. Use effect sizes first.
- Agreement cannot identify the most accurate method without a reference truth. These tests assess processing sensitivity only. Differential abundance remains separate and uses ALDEx3.

## Scale and automation

The current limits are 2–64 matrices, 12 million input cells combined, 250,000 features and 10,000 samples per matrix, four million feature-pair rows and 250,000 sample-pair rows. The feature explorer shows up to 50,000 features within three million count cells, ranked by mean within-sample CPM range (raw range if no complete profiles). The plotted subset never changes the underlying tables. Browser exports follow the displayed selection. Sample and feature previews are bounded. Use the TSVs for complete results. Keep identifiers and sample metadata private where necessary.

Run **biowzrd schema benchmark** for the machine-readable options. For a JSON job use the following input to **biowzrd request**.

~~~json
{"command":"benchmark","arguments":{"matrices":["original.tsv","filtered.tsv"],"output":"sensitivity"}}
~~~
