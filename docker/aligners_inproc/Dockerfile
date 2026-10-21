# exorthist_aligners plus MAFFT built as in-process libraries for REALIGN_EX_PAIRS_BATCH.
# Same base image, compiler and MAFFT version as exorthist_aligners:2.0.0; the mafft
# executables there are untouched. Build from this directory:
#   docker build -t biocorecrg/exorthist_aligners_inproc:2.0.0 .
FROM biocorecrg/exorthist_aligners:2.0.0

ARG MAFFT_VERSION=7.429
ARG MAFFT_SHA256=a939b153a5ebaa18a786ad0598ce11d177f4ccff698404a9f9686a38fc6ee67b

COPY patches /opt/mafft-inproc-src/patches
COPY mafft_inproc.c build_inproc.sh /opt/mafft-inproc-src/

WORKDIR /opt/mafft-inproc-src
RUN curl -k -L https://mafft.cbrc.jp/alignment/software/mafft-${MAFFT_VERSION}-with-extensions-src.tgz > mafft.tgz \
    && echo "${MAFFT_SHA256}  mafft.tgz" | sha256sum -c - \
    && tar --no-same-owner -zxf mafft.tgz && rm mafft.tgz \
    && bash build_inproc.sh mafft-${MAFFT_VERSION}-with-extensions/core patches mafft_inproc.c /usr/local/lib/mafft-inproc \
    && rm -rf mafft-${MAFFT_VERSION}-with-extensions

ENV MAFFT_INPROC_DIR=/usr/local/lib/mafft-inproc
WORKDIR /
