# gafdup

## Introduction
`gafdup` is a small tool to identify duplicated reads in Graph Alignment Format ([GFA](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md#the-graph-alignment-format-gaf)) files. For now, 
it has been developed and tested only on GAF files produced by [`vg giraffe`](https://github.com/vgteam/vg). 

It identifies duplicated reads by looking at the 5' end of mapped reads, following the same
principle as duplicate-marking tools for linear reference alignments (SAM/BAM/CRAM), such as
[Picard MarkDuplicates](https://github.com/broadinstitute/picard),
[samtools markdup](https://github.com/samtools/samtools). 
For each read, `gafdup` records the first node of the alignment path, the orientation of that node, and the position of the
read's first base on that node (corrected for bases that are clipped at the start of the read).
When duplicates are identified, the read (or read pair) with the highest
alignment score computed by `giraffe` (`AS` tag) is kept.

`gafdup` works with both pair-end and single-end reads. With single-end reads, however, it
will likely slightly overestimate the duplication rate since only one end is available for assessing duplication.

## Usage

`gafdup` is written in rust so you need to have the language installed on your computer. To download and build the tool you can run 

```
git clone https://github.com/smichel28/gafdup.git
cd gafdup
cargo build --release
```

The binary can then be found at `target/release/gafdup` and can be run this way:

```
target/release/gafdup -i gaf_with_duplicates.gaf -o gaf_without_duplicates
```