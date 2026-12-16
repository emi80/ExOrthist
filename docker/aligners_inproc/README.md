# exorthist_aligners_inproc: MAFFT in-process

This image is `biocorecrg/exorthist_aligners:2.0.0` plus MAFFT 7.429 built as shared libraries,
and a small harness that runs them inside a long-lived process. The batched alignment steps use it:
`PARSE_IPA_PROT_ALN_BATCH` (`bin/B1_parse_IPA_prot_aln_batch.py`) and `REALIGN_EX_PAIRS_BATCH`
(`bin/B3_realign_EX_pairs_batch.py`). Their outputs are the same as the original per-part steps
(`B1_parse_IPA_prot_aln.pl` and `B3_realign_EX_pairs.pl`), which run the `mafft` command.

| file | what |
|---|---|
| `Dockerfile`, `Apptainer.def` | build the image `FROM biocorecrg/exorthist_aligners:2.0.0` |
| `build_inproc.sh` | compiles MAFFT's sources into the libraries and the harness |
| `mafft_inproc.c` | the harness (not part of MAFFT) |
| `patches/` | 7 patches to MAFFT 7.429 that free memory and close files |

## Where the speed-up comes from

MAFFT's alignment code is unchanged: the same 7.429 sources, compiled with the same results. The
time saved is everything around it.

- **The original path.** For every protein or exon pair, the pipeline runs the `mafft` shell
  script. The script picks a strategy and starts several MAFFT programs one after another (`tbfast`
  and `dvtditr` for L-INS-i; `disttbfast`, `dndpre` and `dvtditr` for FFT-NS-i). They exchange
  temporary files, with `sed` and other tools in between. For the short sequences typical of
  exons, starting these processes takes much longer than the alignment itself.
- **In-process.** The batch scripts load the libraries once, then align pair after pair by calling
  them directly. Many parts of one species pair go to one task, so the species files are also read
  once per task instead of once per part.

### How MAFFT is compiled (`build_inproc.sh`)

- `tbfast`, `dvtditr`, `disttbfast` and `dndpre` are each built as a shared library
  (`lib<program>.so`) from MAFFT's own sources. The only edits are the patches below.
- `-Dmain=<program>_main` turns each program's `main()` into a function the harness can call.
- `-Dexit=mafftlib_exit` sends MAFFT's `exit()` calls to the harness, so an error ends the
  alignment, not the whole process.
- Each library makes only its `<program>_main` visible, and uses its own copy of MAFFT's shared
  code (version script and `-Bsymbolic`), so the four libraries don't interfere with each other.
- Single-threaded build (no `-Denablemultithread`): MAFFT keeps its caches in ordinary variables,
  which the harness can reset. The results are the same as the
  `mafft --auto --thread 2` the original steps run.

### What the harness does (`mafft_inproc.c`)

- **Initialisation** (`mafft_inproc_init`): loads the four libraries once, and saves a copy of all
  their global and static variables right after loading.
- **Every alignment** (`mafft_inproc_align`):
  - restores that copy, so each alignment starts exactly as a freshly started program would;
  - seeds the random generator as a new process would (`srand(1)`);
  - runs the programs in the order and with the arguments the 7.429 `mafft` script uses for two
    sequences with `--auto`. That means L-INS-i below 3,000 residues and FFT-NS-i below 10,000. The
    arguments were taken from traces of the script;
  - turns MAFFT's `exit()` into an error code, and silences MAFFT's output.
- **Long sequences:** at 10,000 residues or more, `--auto` would choose a strategy the harness
  doesn't reproduce. It returns `MAFFT_INPROC_UNSUPPORTED` (400), and the batch scripts run the
  `mafft` command for that pair instead.
- **Files:** MAFFT's programs still exchange files (`infile`, `pre`, `hat2`, `hat3`, ...), so the
  work directory should be in RAM. The batch scripts' `--tmp` defaults to `/dev/shm`.
- **Limits:** one aligner per process, not thread-safe. The batch scripts run parallel worker
  processes.
- **Memory tuning:**
  - MAFFT allocates large zero-filled buffers for every alignment. The harness sets glibc's
    `M_MMAP_THRESHOLD` so they come from the system already zeroed, instead of being cleared
    each time.
  - The batch scripts set glibc's `M_TRIM_THRESHOLD`, so memory freed after one alignment is
    kept for the next one instead of being handed back to the system and requested again.

### The patches

MAFFT 7.429 leaves some memory and one output file for the operating system to clean up when the
program exits. That's harmless for the `mafft` command, but in a process running thousands of
alignments the memory grows without limit. The patches free that memory and close the file. They
change no result.

| patch | file | what |
|---|---|---|
| 0001 | `dvtditr.c` | drop an unused, never-freed matrix (`aseq`) |
| 0002 | `dvtditr.c` | close the output file (`prep_g`) |
| 0003 | `tditeration.c` | free the work arrays cached on the first call |
| 0004 | `dvtditr.c` | free what `main()` allocated |
| 0005 | `dndpre.c` | free what `main()` allocated, and the constants tables |
| 0006 | `mltaln9.c`, `dvtditr.c` | release `searchAnchors`' static buffer |
| 0007 | `dvtditr.c` | release the aligners' cached work arrays |

## Validation

These outputs were compared with the original steps, all with the same MAFFT 7.429:

| comparison | result |
|---|---|
| in-process raw alignments vs `mafft --auto --thread 2`, 674 full-length protein pairs | all identical |
| in-process FFT-NS-i (exons of 3,000–9,999 residues) vs `mafft --auto`, 65 exon pairs | all identical |
| batched REALIGN vs the original step's outputs, 272 species pairs of a large run | all identical |
| batched PARSE vs `B1_parse_IPA_prot_aln.pl`, 190 parts from 6 species pairs (short, medium and long distance) | all identical (three files have the same lines in another order: B1 takes them from a Perl hash) |
| pipeline test data (`tests/`) | same `EX_clusters.tab` as the original steps |

## Why MAFFT 7.429

- **Same version as the rest of the pipeline.** It is the MAFFT in `exorthist_aligners:2.0.0`.
  The original per-part steps and the long-sequence fallback still run that `mafft` command, so
  the batched and the original paths give the same results.
- **Newer versions give the same alignments, but slower.** On a sample of 1,372 exon pairs and 674
  protein pairs, MAFFT 7.526 gave identical alignments and was about 20% slower.
- **The harness is built for 7.429.** It replays the 7.429 `mafft` script, and was validated on
  7.429.

### The patches in newer MAFFT versions

MAFFT fixed most of these leaks itself in a clean-up dated September 2021 in the source
(<https://gitlab.com/sysimm/mafft>). Comparison by reading the code:

| patch | 7.508 (Dec 2022) | 7.526 (Apr 2024) |
|---|---|---|
| 0001 | not checked | not needed; would break the build (`aseq` is now freed at the end) |
| 0002 | not checked | not needed; would close the file twice (`closeFiles()` now closes it) |
| 0003 | not checked | not needed (the arrays are reallocated on each call and freed at the end) |
| 0004 | fixed upstream | not needed; would free the memory twice |
| 0005 | **still needed** | **still needed** |
| 0006 | not checked | not needed (the buffer is now local and freed on each call) |
| 0007 | not checked | not needed (`freelocalarrays()` now runs at the end of the single-threaded path) |

None of this has been tested by running a newer MAFFT in-process. A newer version may have leaks
that the tests on 7.429 never met.

### Moving to a newer MAFFT

1. Update both images to the same version: `exorthist_aligners`, for the `mafft` command, and this
   one. Otherwise the batched and original paths would align with different MAFFTs.
2. Keep only the patches that still apply to that version (for 7.526, only 0005), after checking
   each against its code.
3. Check the harness against the new `mafft` script, and update it where they differ:
   - the strategy thresholds;
   - each program's arguments;
   - the intermediate file names;
   - the source files each library is built from (lists in `build_inproc.sh`).
4. Check memory: run thousands of alignments in one process and confirm memory stays flat.
5. Compare the in-process alignments with the new `mafft --auto` command on the same kind of pair
   sets as above.
6. Expect slower alignments (about 20% for 7.526 in our comparison), and possibly different results
   from runs made with 7.429.

## Build

```
docker build -t biocorecrg/exorthist_aligners_inproc:2.0.0 .
```

To build the images that `nextflow.config` uses and that are not yet on Docker Hub (this one
included, until it is published): `docker/build-images.sh`. It is what the tests on GitHub run.

The build downloads the MAFFT 7.429 source and checks its sha256. The libraries are installed in
`/usr/local/lib/mafft-inproc` (`MAFFT_INPROC_DIR`). The `mafft` command and the other tools of the
base image are untouched.
