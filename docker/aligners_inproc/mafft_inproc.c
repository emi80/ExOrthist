/*
 * mafft_inproc.c - run MAFFT 7.429 in-process, repeatedly, reproducing
 * `mafft --auto --thread N --quiet` on a 2-sequence input
 *
 * --auto picks its strategy from the longest sequence (nlen, as countlen
 * reports it); for 2 sequences:
 *   nlen <  3000  L-INS-i : tbfast (-L local pairs) ; dvtditr -I 1000-style refinement (-I 16 here, as traced)
 *   nlen < 10000  FFT-NS-i: disttbfast > pre ; mv hat3.seed hat3 ; dndpre ; dvtditr -I 2
 *   otherwise     not reproduced: returns MAFFT_INPROC_UNSUPPORTED, caller must not guess
 * Arguments are copied verbatim from bash -x traces of the 7.429 mafft script.
 *
 * tbfast, dvtditr, disttbfast and dndpre are built as shared libraries with
 * main() renamed (<prog>_main) and exit() routed to mafftlib_exit(). This
 * harness:
 *   - dlopens both libraries once and snapshots their writable segments
 *     (all globals and statics, initialised and zeroed) right after loading;
 *   - before every call restores that snapshot, so each alignment starts from
 *     exactly the state a freshly exec'd program would have;
 *   - seeds libc's RNG as a fresh process would (srand(1));
 *   - turns exit() inside MAFFT into a return code via longjmp;
 *   - feeds stdin from the work-dir files and silences fds 1 and 2.
 * MAFFT still talks to itself through files in the work directory (infile,
 * pre, hat2, hat3, trace, order...); put that directory in RAM (/dev/shm).
 *
 * Not thread-safe: one aligner per process. Parallelise with processes.
 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <link.h>
#include <stdint.h>
#include <setjmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <malloc.h>
#include <dirent.h>

#define EXPORT __attribute__((visibility("default")))
#define MAXSEG 8
#define MAXARG 64

typedef int (*main_fn)(int, char **);

struct seg {
    char *addr;
    size_t filesz;   /* initialised part (.data etc.): saved and copied back */
    size_t memsz;    /* filesz + zero-initialised part (.bss) */
    char *saved;
};

struct lib {
    const char *path;
    void *handle;
    main_fn fn;
    struct seg segs[MAXSEG];
    int nseg;
};

static struct lib tb, dv, dist, dnd;
static jmp_buf exit_jb;
static int in_call;
static int devnull = -1;
static char errmsg[512];

#define LINSI_MAXLEN 3000
#define FFTNSI_MAXLEN 10000
#define MAFFT_INPROC_UNSUPPORTED 400

/* L-INS-i (nlen < 3000): tbfast + dvtditr, traced from `mafft --auto --thread 1 --quiet` */
static const char *tb_args[] = {"tbfast", "_", "-u", "0.0", "-l", "2.7", "-C", "1", "-b", "62",
    "-g", "-0.100", "-f", "-2.00", "-Q", "100.0", "-h", "0.1", "-L", "_", "-+", "16",
    "-W", "0.00001", "-V", "-1.53", "-s", "0.0", "-O", "-C", "1", "-b", "62", "-f", "-1.53",
    "-Q", "100.0", "-h", "0", "-F", "-l", "2.7", "-X", "0.1", NULL};
static const char *dv_args[] = {"dvtditr", "-W", "0.00001", "-E", "0.0", "-s", "0.0", "-C", "1",
    "-t", "0", "-F", "-l", "2.7", "-z", "50", "-b", "62", "-f", "-1.53", "-Q", "100.0",
    "-h", "0", "-I", "16", "-X", "0.1", "-p", "BAATARI2", "-K", "0", NULL};

/* FFT-NS-i (3000 <= nlen < 10000): disttbfast (stdout -> pre), dndpre, dvtditr -I 2 */
static const char *dist_args[] = {"disttbfast", "-q", "0", "-E", "1", "-V", "-1.53", "-s", "0.0",
    "-W", "6", "-O", "-C", "1-1", "-b", "62", "-g", "0", "-f", "-1.53", "-Q", "100.0", "-h", "0",
    "-F", "-X", "0.1", NULL};
static const char *dnd_args[] = {"dndpre", "-b", "62", "-M", "2", "-C", "1", NULL};
static const char *dv2_args[] = {"dvtditr", "-W", "0.00001", "-E", "0.0", "-s", "0.0", "-C", "1",
    "-t", "0", "-F", "-z", "50", "-b", "62", "-f", "-1.53", "-Q", "100.0", "-h", "0", "-I", "2",
    "-X", "0.1", "-p", "BAATARI2", "-K", "0", NULL};

/* MAFFT's exit() lands here (compiled with -Dexit=mafftlib_exit) */
EXPORT __attribute__((noreturn)) void mafftlib_exit(int code)
{
    if (in_call)
        longjmp(exit_jb, 1 + (code & 0xff));
    _exit(code);
}

/*
 * Raw copies of whole segments. Exempt from ASan: a segment contains the
 * redzones ASan places between globals, which its memcpy interceptor rejects.
 * volatile stops the compiler turning the loops back into memcpy/memset.
 */
__attribute__((no_sanitize("address"))) static void raw_copy(char *d, const char *s, size_t n)
{
    volatile char *vd = d;
    for (size_t i = 0; i < n; i++)
        vd[i] = s[i];
}

__attribute__((no_sanitize("address"))) static void raw_zero(char *d, size_t n)
{
    volatile char *vd = d;
    for (size_t i = 0; i < n; i++)
        vd[i] = 0;
}

static int find_segments(struct dl_phdr_info *info, size_t size, void *data)
{
    struct lib *l = data;
    (void)size;
    if (!info->dlpi_name || strcmp(info->dlpi_name, l->path) != 0)
        return 0;
    for (int i = 0; i < info->dlpi_phnum && l->nseg < MAXSEG; i++) {
        const ElfW(Phdr) *ph = &info->dlpi_phdr[i];
        if (ph->p_type == PT_LOAD && (ph->p_flags & PF_W)) {
            struct seg *s = &l->segs[l->nseg++];
            s->addr = (char *)(info->dlpi_addr + ph->p_vaddr);
            s->filesz = ph->p_filesz;
            s->memsz = ph->p_memsz;
        }
    }
    return 1;
}

static int load(struct lib *l, const char *path, const char *sym)
{
    l->path = path;
    l->handle = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    if (!l->handle) {
        snprintf(errmsg, sizeof errmsg, "dlopen %s: %s", path, dlerror());
        return -1;
    }
    l->fn = (main_fn)dlsym(l->handle, sym);
    if (!l->fn) {
        snprintf(errmsg, sizeof errmsg, "dlsym %s: %s", sym, dlerror());
        return -1;
    }
    dl_iterate_phdr(find_segments, l);
    if (l->nseg == 0) {
        snprintf(errmsg, sizeof errmsg, "no writable segments found in %s", path);
        return -1;
    }
    for (int i = 0; i < l->nseg; i++) {
        l->segs[i].saved = malloc(l->segs[i].filesz);
        raw_copy(l->segs[i].saved, l->segs[i].addr, l->segs[i].filesz);
    }
    return 0;
}

/*
 * Back to load-time state. .data is small: copy it back. .bss is ~100 MB in
 * MAFFT (big static arrays): zero the tail of the last file-backed page by
 * hand, then drop the anonymous pages with MADV_DONTNEED so the kernel hands
 * back zero pages only for what the next call actually touches.
 */
static void restore(struct lib *l)
{
    uintptr_t pg = (uintptr_t)sysconf(_SC_PAGESIZE);
    for (int i = 0; i < l->nseg; i++) {
        struct seg *s = &l->segs[i];
        raw_copy(s->addr, s->saved, s->filesz);
        uintptr_t zstart = (uintptr_t)s->addr + s->filesz;
        uintptr_t zend = (uintptr_t)s->addr + s->memsz;
        uintptr_t anon = (zstart + pg - 1) & ~(pg - 1);
        if (anon > zend)
            anon = zend;
        raw_zero((char *)zstart, anon - zstart);
        if (zend > anon)
            madvise((void *)anon, ((zend - anon) + pg - 1) & ~(pg - 1), MADV_DONTNEED);
    }
}

/* run one program: fresh globals, stdin from file, stdout to file or /dev/null, exit() -> return code */
static int run(struct lib *l, const char **args, const char *in, const char *out)
{
    char *argv[MAXARG];
    int argc = 0;
    volatile int rc;
    for (; args[argc]; argc++)
        argv[argc] = strdup(args[argc]);
    argv[argc] = NULL;
    char *owned[MAXARG];
    memcpy(owned, argv, sizeof(char *) * (argc + 1));

    restore(l);
    srand(1);
    if (out) {
        int fd = open(out, O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (fd < 0)
            return 302;
        dup2(fd, 1);
        close(fd);
    }
    if (!freopen(in, "r", stdin)) {
        rc = 300;
    } else {
        in_call = 1;
        int v = setjmp(exit_jb);
        if (v == 0)
            rc = l->fn(argc, argv);
        else
            rc = v - 1;
        in_call = 0;
    }
    if (out) {
        fflush(stdout);
        dup2(devnull, 1);
    }
    for (int i = 0; i < argc; i++)
        free(owned[i]);
    return rc;
}

/* longest sequence in a FASTA file, counted as mafft's countlen does (residue characters per record) */
static int max_seq_len(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f)
        return -1;
    int c, cur = 0, best = 0, bol = 1, header = 0;
    while ((c = fgetc(f)) != EOF) {
        if (bol && c == '>') {
            if (cur > best)
                best = cur;
            cur = 0;
            header = 1;
        } else if (c == '\n') {
            header = 0;
        } else if (!header && c != '\r') {
            cur++;
        }
        bol = (c == '\n');
    }
    if (cur > best)
        best = cur;
    fclose(f);
    return best;
}

EXPORT const char *mafft_inproc_error(void)
{
    return errmsg;
}

/*
 * mafft runs every alignment in a fresh temp dir. Reproduce that: remove
 * everything in the (process-private) work dir except the new infile, so no
 * hat2/hat3/order/trace/pre from the previous pair can leak into this one.
 */
static int clean_workdir(void)
{
    DIR *d = opendir(".");
    if (!d)
        return -1;
    struct dirent *e;
    while ((e = readdir(d))) {
        if (strcmp(e->d_name, ".") && strcmp(e->d_name, "..") && strcmp(e->d_name, "infile"))
            unlink(e->d_name);
    }
    closedir(d);
    return 0;
}

static int touch_empty(const char *name)
{
    int fd = open(name, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0)
        return -1;
    close(fd);
    return 0;
}

static char *libpath(const char *dir, const char *name)
{
    char *p = malloc(strlen(dir) + strlen(name) + 2);
    sprintf(p, "%s/%s", dir, name);
    return p;
}

/* load libtbfast.so, libdvtditr.so, libdisttbfast.so, libdndpre.so from libdir */
EXPORT int mafft_inproc_init(const char *libdir)
{
    /*
     * MAFFT callocs buffers sized for its compile-time maxima (N = 5,000,000)
     * on every run and touches little of them. Fresh mmap pages are zero for
     * free; glibc's *dynamic* mmap threshold would move these into the heap
     * after the first frees, and then every calloc memsets megabytes.
     * Pinning the threshold keeps them on mmap (no effect under jemalloc).
     */
    mallopt(M_MMAP_THRESHOLD, 128 * 1024);
    devnull = open("/dev/null", O_WRONLY);
    if (load(&tb, libpath(libdir, "libtbfast.so"), "tbfast_main")
        || load(&dv, libpath(libdir, "libdvtditr.so"), "dvtditr_main")
        || load(&dist, libpath(libdir, "libdisttbfast.so"), "disttbfast_main")
        || load(&dnd, libpath(libdir, "libdndpre.so"), "dndpre_main"))
        return -1;
    return 0;
}

/*
 * Align the 2-sequence FASTA in <workdir>/infile; result in <workdir>/pre.
 * Returns 0 on success; MAFFT_INPROC_UNSUPPORTED (400) if the longest sequence
 * is outside the strategies reproduced here; otherwise the failing program's
 * exit code (+1000 for the second program, +2000 for the third).
 */
EXPORT int mafft_inproc_align(const char *workdir)
{
    int rc;
    if (chdir(workdir) != 0)
        return 301;
    int nlen = max_seq_len("infile");
    if (nlen < 0)
        return 303;
    if (nlen >= FFTNSI_MAXLEN)
        return MAFFT_INPROC_UNSUPPORTED;
    if (clean_workdir() != 0)
        return 305;
    fflush(stdout);
    fflush(stderr);
    int out = dup(1), err = dup(2);
    dup2(devnull, 1);
    dup2(devnull, 2);
    if (nlen < LINSI_MAXLEN) {
        rc = run(&tb, tb_args, "infile", NULL);
        if (rc == 0 && (rc = run(&dv, dv_args, "pre", NULL)) != 0)
            rc += 1000;
    } else {
        /* mafft: `cat /dev/null > hat3.seed` (no seeds), disttbfast, `mv hat3.seed hat3` */
        rc = touch_empty("hat3.seed") != 0 ? 306 : 0;
        if (rc == 0)
            rc = run(&dist, dist_args, "infile", "pre");
        if (rc == 0 && rename("hat3.seed", "hat3") != 0)
            rc = 304;
        if (rc == 0 && (rc = run(&dnd, dnd_args, "pre", NULL)) != 0)
            rc += 1000;
        if (rc == 0 && (rc = run(&dv, dv2_args, "pre", NULL)) != 0)
            rc += 2000;
    }
    fflush(stdout);
    fflush(stderr);
    dup2(out, 1);
    dup2(err, 2);
    close(out);
    close(err);
    return rc;
}
