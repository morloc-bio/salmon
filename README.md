# salmon

salmon's index construction and selective alignment of reads to transcripts, in process

## Installation

Install Morloc, build an environment if you do not have one, then enter a
shell in it and install this module and its Rust implementation:

```sh
curl -fsSL https://morloc.io/install.sh | sh
mim new      # build the environment
mim shell    # enter the environment
morloc install morloc-bio/salmon
morloc install morloc-bio/salmon-rust
```

Details on Morloc and its installation are in the
[documentation](https://morloc-project.github.io/docs/).

## Examples

Import salmon with its Rust implementation, build a tool from it, and write two transcripts and four reads:

```sh
cat > tools.loc << 'EOF'
module tools (index, refs, align)

import root
import bio/bio
import bio/convert
import bio/convert-rust
import bio/salmon
import bio/salmon-rust

--' Build a salmon index of transcripts; returns its directory
index ::
  --' Transcripts, as FASTA
  --' @check.path r
  Str ->
  --' Directory of the index
  Str ->
  <IO> Str
index fa dir = buildSalmonIndex {kmer = 31, threads = 1} [fa] "" dir

--' Names of an index's references, in hit order
refs ::
  --' Directory of the index
  Str ->
  <IO> [Str]
refs dir = do
  idx <- loadSalmonIndex dir
  .refNames idx

--' Map single-end reads to the transcripts of an index
--' @with -s/--summary=mappingSummary
--' @with -p/--places=places
align ::
  --' Directory of the index
  Str ->
  --' Reads, as FASTQ
  --' @check.path r
  Str ->
  <IO> [FragHits]
align dir fq = do
  idx <- loadSalmonIndex dir
  reads <- collectSource (readFastq fq)
  mapReads idx reads

--' Reference, position and strand of each read's placements
places :: [FragHits] -> [[(Int, Int, Bool)]]
places fs = map (\f -> map (\h -> (.tx h, .pos h, .fwd h)) (.hits f)) fs
EOF
morloc make -o tools tools.loc

e1=GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTG
e2=CTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG
e3=GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT
# two transcripts that share their first exon
printf '>tA\n%s\n>tB\n%s\n' $e1$e2 $e1$e3 > tx.fa
# reads from the shared exon, from each transcript's own exon, and from neither
for s in ${e1:20:50} ${e2:30:50} ${e3:40:50} ${e2:0:25}${e3:0:25}; do
  printf '@r\n%s\n+\n%s\n' $s ${s//?/I}
done > reads.fq
```

Build an index of the transcripts:

```sh
./tools index tx.fa idx
"idx"
```

List the index's references, in the order hits number them:

```sh
./tools refs idx
["tA","tB"]
```

Map the reads, showing each placement's reference, position and strand:

```sh
./tools align idx reads.fq --places
[[[0,20,true],[1,20,true]],[[0,130,true]],[[1,140,true]],[]]
```

Summarize the mapping:

```sh
./tools align idx reads.fq --summary
{"fragments":4,"mapped":3,"decoy":0,"orphan":0}
```
