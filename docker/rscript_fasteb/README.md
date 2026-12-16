# exorthist_rscript_fasteb: exact parallel edge betweenness

This image is `biocorecrg/exorthist_rscript:2.0.1` plus `fast_eb`, a faster drop-in for the
Girvan–Newman clustering (igraph's `cluster_edge_betweenness`) that exon clustering (D2) runs on
each gene orthogroup's exon graph. It is used by `CLUSTER_EXS_CHUNK` when `--cluster_fast` is on (the
default), through `bin/D2_cluster_EXs_fast.R`. The clusters are the same as with igraph.

| file | what |
|---|---|
| `Dockerfile`, `Apptainer.def` | build the image `FROM biocorecrg/exorthist_rscript:2.0.1` |
| `build_fasteb.sh` | builds `fast_eb` against the igraph C core shipped in R igraph 2.1.1 |
| `fast_eb.c` | the program |

## Why

The algorithm repeatedly scores every edge of the graph by how many shortest paths cross it (edge
betweenness), and removes the edge with the highest score. Its cost grows roughly with the square
of the number of edges times the number of exons, so a few large gene orthogroups dominate D2:
one exon graph with about 475,000 edges was estimated at about 110 hours in R, and took about an
hour with `fast_eb` on 16 threads.

## How it stays identical

`fast_eb` runs igraph's own algorithm, with two speed-ups that don't change the arithmetic:

1. **Parallel.** The scores are a sum of the shortest paths from each exon in turn. `fast_eb`
   computes each exon's part on a separate thread (OpenMP), exactly as igraph does, then adds the
   parts in the same order igraph does, so every score is exactly the same number.
2. **Only the changed part is recomputed.** Removing an edge only changes the scores in the
   connected part of the graph it belonged to. Edges elsewhere keep their scores instead of being
   recomputed.

The choice of the edge to remove (the first with the maximum score), the removal itself, and the
final merges, modularity and membership are igraph's own code.

The build keeps the arithmetic the same:

- **Same igraph.** `fast_eb` is compiled against the igraph C core shipped inside the R igraph
  package that the image's R uses (2.1.1, igraph C 0.10.13-126). The Dockerfile stops if the
  image's R igraph is a different version.
- **Same rounding.** `-march=x86-64 -ffp-contract=off` builds for generic x86-64 and stops the
  compiler from merging a multiplication and an addition into one instruction (FMA), which rounds
  differently. Every score then rounds as in igraph, and ties between edges break the same way. Don't build with `-march=native`.

## How the pipeline uses it

- `bin/D2_split_cluster_input.py` splits D2's input into chunks of whole gene orthogroups.
  Orthogroups expected to take long run alone, and the others are grouped.
- `bin/D2_cluster_EXs_fast.R` runs the unchanged D2 script (`D2_cluster_EXs.R`). Only for graphs
  with at least `--cluster_fast_min_edges` edges (default 20,000) is `cluster_edge_betweenness`
  replaced by `fast_eb`; smaller graphs use igraph as before.
- Chunks with a large graph run on `--cluster_fast_cpus` threads (default 16). 32 threads was
  sometimes much slower in our runs; the cause is unknown.
- The chunk outputs are concatenated back per part, giving the same files as `CLUSTER_EXS`.

## Validation

| comparison | result |
|---|---|
| `fast_eb` vs R's `cluster_edge_betweenness`, 302 exon graphs from a large run, at 1 and 16 threads | removed-edge order and membership identical |
| splitter vs a reference split of a large run's D2 input | 267/267 chunk files identical |
| `D2_cluster_EXs_fast.R` vs plain D2 in R, 28 chunks of a large run (5 of them large and dense) | identical outputs |
| pipeline test data, with `fast_eb` on every graph (`tests/`, `--cluster_fast_min_edges 0`) | same `EX_clusters.tab` |

`fast_eb <edges> <prefix> ref` runs igraph's own function instead, for checks like these.

## Build

```
docker build -t biocorecrg/exorthist_rscript_fasteb:2.0.1 .
```

To build the images that `nextflow.config` uses and that are not yet on Docker Hub (this one
included, until it is published): `docker/build-images.sh`. It is what the tests on GitHub run.

The build downloads the R igraph 2.1.1 source from CRAN and checks its sha256. It needs `bison` and
`flex` for igraph's CMake build; `fast_eb` doesn't use the parsers they generate. The R package
leaves out a few files igraph's CMake expects (the version file and the doc, tests and examples
directories), so `build_fasteb.sh` recreates them; the sources themselves are unchanged.
`fast_eb` is installed in `/usr/local/bin`.

When the base image moves to a newer R igraph, update `IGRAPH_R_VERSION` and its sha256 in the
`Dockerfile` and rerun the comparison with R on a set of exon graphs. `fast_eb.c` follows igraph's
code for this function, so a change there would need the same change in `fast_eb.c`.
