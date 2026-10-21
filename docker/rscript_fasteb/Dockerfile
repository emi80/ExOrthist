# exorthist_rscript plus fast_eb, an exact multi-threaded igraph cluster_edge_betweenness used by
# CLUSTER_EXS_CHUNK for large exon graphs. Built FROM the published image so that fast_eb matches
# the R igraph (2.1.1) in it. Build from this directory:
#   docker build -t biocorecrg/exorthist_rscript_fasteb:2.0.1 .
FROM biocorecrg/exorthist_rscript:2.0.1

ARG IGRAPH_R_VERSION=2.1.1
ARG IGRAPH_R_SHA256=c4831c306e80c28b5851d8d4bc5b1827f04cea8b9d628e1b747d2783bc65d2d3

COPY fast_eb.c build_fasteb.sh /opt/fasteb-src/

WORKDIR /opt/fasteb-src
# bison and flex: needed by igraph's CMake build (file-format parsers, not used by fast_eb)
RUN apt-get update -y && apt-get install -y bison flex && rm -rf /var/lib/apt/lists/*

RUN Rscript -e "stopifnot(as.character(packageVersion('igraph')) == '${IGRAPH_R_VERSION}')" \
    && Rscript -e "download.file('https://cran.r-project.org/src/contrib/Archive/igraph/igraph_${IGRAPH_R_VERSION}.tar.gz', 'igraph.tar.gz', mode = 'wb')" \
    && echo "${IGRAPH_R_SHA256}  igraph.tar.gz" | sha256sum -c - \
    && bash build_fasteb.sh igraph.tar.gz fast_eb.c /usr/local/bin \
    && rm igraph.tar.gz

WORKDIR /
