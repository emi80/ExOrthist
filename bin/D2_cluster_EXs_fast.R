#!/usr/bin/env Rscript
# D2_cluster_EXs_fast.R <arguments of the D2 script>
#
# Runs the D2 script named by D2_SCRIPT (default D2_cluster_EXs.R; D2_cluster_EXs-v2.R adds the
# reclustering pass) unchanged, except that exon graphs with at least FAST_EB_MIN_EDGES edges
# (default 20000) are clustered by fast_eb instead of igraph's cluster_edge_betweenness.
# fast_eb is igraph's Girvan-Newman (unweighted, directed = FALSE, as D2 calls it) with the same
# arithmetic, so it gives the identical removed-edge order and membership, but runs its
# shortest-path sources on OMP_NUM_THREADS threads and only recomputes the component that an
# edge removal changed. Smaller graphs use igraph as before.
# Needs the D2 script and fast_eb on the PATH.
suppressMessages(library("igraph", quietly = TRUE, warn.conflicts = FALSE, verbose = FALSE))
.fast_eb <- Sys.which("fast_eb")
.d2_script <- Sys.which(Sys.getenv("D2_SCRIPT", "D2_cluster_EXs.R"))
.min_edges <- as.numeric(Sys.getenv("FAST_EB_MIN_EDGES", "20000"))
if (.fast_eb == "" || .d2_script == "") stop("fast_eb and the D2 script must be on the PATH")

cluster_edge_betweenness <- function(graph, directed = TRUE, ...) {
  if (ecount(graph) < .min_edges) {
    return(igraph::cluster_edge_betweenness(graph, directed = directed, ...))
  }
  # fast_eb covers exactly D2's call: no weights, undirected betweenness, default outputs
  stopifnot(!directed, length(list(...)) == 0, !("weight" %in% edge_attr_names(graph)))
  p <- tempfile("feb_", tmpdir = getwd())
  el <- as_edgelist(graph, names = FALSE) - 1
  writeLines(c(paste(vcount(graph), ecount(graph)), paste(el[, 1], el[, 2])), paste0(p, ".edges"))
  t0 <- proc.time()[["elapsed"]]
  st <- system2(.fast_eb, c(paste0(p, ".edges"), p))
  if (st != 0) stop("fast_eb failed with status ", st)
  message(sprintf("fast_eb: v=%d e=%d %.1f s", vcount(graph), ecount(graph), proc.time()[["elapsed"]] - t0))
  # the fields igraph's R wrapper sets that D2 uses (membership(), sizes()), same types (+1, numeric)
  res <- list()
  res$removed.edges <- as.numeric(readLines(paste0(p, ".removed"))) + 1
  res$membership <- as.numeric(readLines(paste0(p, ".membership"))) + 1
  if (igraph_opt("add.vertex.names") && is_named(graph)) res$names <- V(graph)$name
  res$vcount <- vcount(graph)
  res$algorithm <- "edge betweenness"
  class(res) <- "communities"
  unlink(paste0(p, c(".edges", ".removed", ".membership")))
  res
}

source(.d2_script)
