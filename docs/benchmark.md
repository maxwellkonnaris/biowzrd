# Compare preprocessing methods

[PROBE now maintains the benchmarking guide](https://github.com/maxwellkonnaris/PROBE/blob/v0.1.0/docs/benchmark.md). Install both packages in the same environment to use either command.

~~~sh
probe benchmark --matrices original.tsv filtered.tsv -o comparison
biowzrd benchmark --matrices original.tsv filtered.tsv -o second-comparison
~~~
