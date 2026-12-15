# gafdup

`gafdup` is a small tool to identify duplicated reads in Graph Alignment Format ([GAF](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md#the-graph-alignment-format-gaf)) files. For now, 
it has been developed and tested only on GAF files produced by [`vg giraffe`](https://github.com/vgteam/vg). 

It identifies duplicated reads by looking at the 5' end of mapped reads, following the same
principle as duplicate-marking tools for linear reference alignments (SAM/BAM/CRAM), such as
[Picard MarkDuplicates](https://github.com/broadinstitute/picard) and
[samtools markdup](https://github.com/samtools/samtools). 
For each read, `gafdup` records the first node of the alignment path, the orientation of that node, and the position of the
read's first base on that node (corrected for bases that are clipped at the start of the read).
When duplicates are identified, the read (or read pair) with the highest
alignment score computed by `giraffe` (`AS` tag) is kept.

`gafdup` works with both paired-end and single-end reads. With single-end reads, however, it
will likely slightly overestimate the duplication rate since only one end is available for assessing duplication.

## Installation

`gafdup` is written in Rust so you need to have the language installed on your computer. To download and build the tool, run:

```bash
git clone https://github.com/smichel28/gafdup.git
cd gafdup
cargo build --release
```

The binary is then located at `target/release/gafdup`.

## Usage

```bash
target/release/gafdup -i gaf_with_duplicates.gaf -o gaf_without_duplicates.gaf
```

The input GAF can be plain text or gzip-compressed (`.gaf.gz`). It must contain the `cs` and
`AS` tags, which `vg giraffe` writes by default. Unmapped reads are kept in the output, 
including the unmapped mate of a fragment marked as duplicate.

Duplication statistics are written to the standard error, so they never mix with the GAF
output, even when it is sent to `/dev/stdout`:

```bash
target/release/gafdup -i sample.gaf.gz -o sample.dedup.gaf 2> sample.dup_stats.csv
cat sample.dup_stats.csv
prop_dup_tot,prop_dup_pairs,prop_dup_frags,n_reads,n_pairs,n_frags
0.0722,0.0718,0.1155,90961715,44964389,1032937
```

By default, as in Picard, a fragment (a read whose mate is unmapped) that starts at the same
position as a mate of a mapped pair is marked as a duplicate. Use `--no-fragment-vs-pair`
to disable this behaviour.

## Declaration of AI use

The Large Language Model Claude was used to assist during the development of this tool. 

## License

gafdup software is distributed under GNU GPL 3 license.
