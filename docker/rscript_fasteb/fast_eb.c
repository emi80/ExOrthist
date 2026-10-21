/*
 * fast_eb.c - Girvan-Newman edge-betweenness communities, bit-identical to
 * igraph_community_edge_betweenness() (igraph 0.10.13-126, as vendored by R igraph 2.1.1) for
 * the case D2 uses: unweighted, directed = false, on a directed graph.
 *
 * Same algorithm, same arithmetic, two exact speed-ups:
 *  1. Sources run in parallel (OpenMP). Each source's contributions are computed by one thread
 *     exactly as igraph does; they are then added into the edge scores in increasing source order,
 *     which is the order igraph adds them, so every score is the same double.
 *  2. After an edge is removed, only the connected component(s) containing its endpoints change.
 *     Edges elsewhere are reached only by sources in their own component, whose BFS (adjacency
 *     lists included) is unchanged, so their scores are kept rather than recomputed.
 * Edge choice (first index with the maximum), removal (swap-with-last in the incidence lists) and
 * the merges / modularity / membership step (igraph_community_eb_get_merges) are igraph's own.
 *
 * Input file: "n m" then m lines "from to" (0-based vertex ids, edge order = igraph edge ids).
 * Usage: fast_eb <edges.txt> <out_prefix> [ref]
 *   writes <out_prefix>.removed (removed edge ids in order) and <out_prefix>.membership
 *   "ref" runs igraph's own function instead (for validation).
 */
#include <igraph.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define BLOCK 64

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

typedef struct {
    double *distance, *nrgeo, *tmpscore;
    igraph_integer_t *queue, *stack;
} work_t;

/* One source, exactly as igraph's unweighted loop; contributions written to row[edge] */
static void one_source(const igraph_t *graph, igraph_inclist_t *el, igraph_integer_t n,
                       igraph_integer_t source, work_t *w, double *row) {
    igraph_integer_t qh = 0, qt = 0, sp = 0;
    memset(w->distance, 0, (size_t) n * sizeof(double));
    memset(w->nrgeo, 0, (size_t) n * sizeof(double));
    memset(w->tmpscore, 0, (size_t) n * sizeof(double));
    w->queue[qt++] = source;
    w->nrgeo[source] = 1;
    w->distance[source] = 0;
    while (qh < qt) {
        igraph_integer_t actnode = w->queue[qh++];
        igraph_vector_int_t *neip = igraph_inclist_get(el, actnode);
        igraph_integer_t neino = igraph_vector_int_size(neip);
        for (igraph_integer_t i = 0; i < neino; i++) {
            igraph_integer_t edge = VECTOR(*neip)[i];
            igraph_integer_t neighbor = IGRAPH_OTHER(graph, edge, actnode);
            if (w->nrgeo[neighbor] != 0) {
                if (w->distance[neighbor] == w->distance[actnode] + 1) {
                    w->nrgeo[neighbor] += w->nrgeo[actnode];
                }
            } else {
                w->nrgeo[neighbor] += w->nrgeo[actnode];
                w->distance[neighbor] = w->distance[actnode] + 1;
                w->queue[qt++] = neighbor;
                w->stack[sp++] = neighbor;
            }
        }
    }
    while (sp > 0) {
        igraph_integer_t actnode = w->stack[--sp];
        if (w->distance[actnode] < 1) {
            continue;
        }
        igraph_vector_int_t *neip = igraph_inclist_get(el, actnode);
        igraph_integer_t neino = igraph_vector_int_size(neip);
        for (igraph_integer_t i = 0; i < neino; i++) {
            igraph_integer_t edge = VECTOR(*neip)[i];
            igraph_integer_t neighbor = IGRAPH_OTHER(graph, edge, actnode);
            if (w->distance[neighbor] == w->distance[actnode] - 1 && w->nrgeo[neighbor] != 0) {
                w->tmpscore[neighbor] +=
                    (w->tmpscore[actnode] + 1) * w->nrgeo[neighbor] / w->nrgeo[actnode];
                row[edge] +=
                    (w->tmpscore[actnode] + 1) * w->nrgeo[neighbor] / w->nrgeo[actnode];
            }
        }
    }
}

/* Component of v in the current graph: marks comp[] with tag, appends vertices to out */
static igraph_integer_t component(const igraph_t *graph, igraph_inclist_t *el, igraph_integer_t v,
                                  igraph_integer_t *comp, igraph_integer_t tag,
                                  igraph_integer_t *out, igraph_integer_t nout) {
    igraph_integer_t head = nout;
    comp[v] = tag;
    out[nout++] = v;
    while (head < nout) {
        igraph_integer_t a = out[head++];
        igraph_vector_int_t *neip = igraph_inclist_get(el, a);
        igraph_integer_t k = igraph_vector_int_size(neip);
        for (igraph_integer_t i = 0; i < k; i++) {
            igraph_integer_t b = IGRAPH_OTHER(graph, VECTOR(*neip)[i], a);
            if (comp[b] != tag) {
                comp[b] = tag;
                out[nout++] = b;
            }
        }
    }
    return nout;
}

static int cmp_int(const void *a, const void *b) {
    igraph_integer_t x = *(const igraph_integer_t *) a, y = *(const igraph_integer_t *) b;
    return (x > y) - (x < y);
}

static void fast_removed(const igraph_t *graph, igraph_vector_int_t *removed) {
    const igraph_integer_t n = igraph_vcount(graph), m = igraph_ecount(graph);
    igraph_inclist_t el;
    igraph_inclist_init(graph, &el, IGRAPH_ALL, IGRAPH_LOOPS_TWICE);
    double *eb = calloc((size_t) m, sizeof(double));
    bool *passive = calloc((size_t) m, sizeof(bool));
    igraph_integer_t *comp = malloc((size_t) n * sizeof(igraph_integer_t));
    igraph_integer_t *dirty = malloc((size_t) n * sizeof(igraph_integer_t));
    igraph_integer_t *dedges = malloc((size_t) m * sizeof(igraph_integer_t));
    igraph_integer_t *emark = malloc((size_t) m * sizeof(igraph_integer_t));
    for (igraph_integer_t i = 0; i < m; i++) emark[i] = -1;
    double *buf = malloc((size_t) BLOCK * m * sizeof(double));
    int nth = omp_get_max_threads();
    work_t *w = calloc((size_t) nth, sizeof(work_t));
    for (int t = 0; t < nth; t++) {
        w[t].distance = malloc((size_t) n * sizeof(double));
        w[t].nrgeo = malloc((size_t) n * sizeof(double));
        w[t].tmpscore = malloc((size_t) n * sizeof(double));
        w[t].queue = malloc((size_t) n * sizeof(igraph_integer_t));
        w[t].stack = malloc((size_t) n * sizeof(igraph_integer_t));
    }
    for (igraph_integer_t v = 0; v < n; v++) comp[v] = -1;
    igraph_vector_int_resize(removed, m);

    /* first step: every vertex is dirty */
    igraph_integer_t ndirty = n;
    for (igraph_integer_t v = 0; v < n; v++) dirty[v] = v;
    igraph_integer_t tag = 0;
    double t0 = now(), last = t0;
    long long sources_done = 0;

    for (igraph_integer_t e = 0; e < m; e++) {
        /* edges of the dirty vertices, each once (marked with the step tag) */
        igraph_integer_t nde = 0;
        tag++;
        for (igraph_integer_t i = 0; i < ndirty; i++) {
            igraph_vector_int_t *neip = igraph_inclist_get(&el, dirty[i]);
            igraph_integer_t k = igraph_vector_int_size(neip);
            for (igraph_integer_t j = 0; j < k; j++) {
                igraph_integer_t ed = VECTOR(*neip)[j];
                if (emark[ed] != tag) {
                    emark[ed] = tag;
                    dedges[nde++] = ed;
                }
            }
        }
        for (igraph_integer_t i = 0; i < nde; i++) eb[dedges[i]] = 0.0;

        /* sources in increasing id order, in blocks; reduce each block in source order */
        for (igraph_integer_t b0 = 0; b0 < ndirty; b0 += BLOCK) {
            igraph_integer_t bn = ndirty - b0 < BLOCK ? ndirty - b0 : BLOCK;
            #pragma omp parallel for schedule(dynamic, 1)
            for (igraph_integer_t s = 0; s < bn; s++) {
                double *row = buf + (size_t) s * m;
                for (igraph_integer_t i = 0; i < nde; i++) row[dedges[i]] = 0.0;
                one_source(graph, &el, n, dirty[b0 + s], &w[omp_get_thread_num()], row);
            }
            #pragma omp parallel for schedule(static)
            for (igraph_integer_t i = 0; i < nde; i++) {
                igraph_integer_t ed = dedges[i];
                double acc = eb[ed];
                for (igraph_integer_t s = 0; s < bn; s++) acc += buf[(size_t) s * m + ed];
                eb[ed] = acc;
            }
            sources_done += bn;
        }

        /* igraph_i_vector_which_max_not_null */
        igraph_integer_t i = 0, which;
        while (passive[i]) i++;
        which = i;
        double max = eb[which];
        for (i++; i < m; i++) {
            if (!passive[i] && eb[i] > max) {
                max = eb[i];
                which = i;
            }
        }
        VECTOR(*removed)[e] = which;
        passive[which] = true;
        igraph_integer_t from = IGRAPH_FROM(graph, which), to = IGRAPH_TO(graph, which), pos;
        igraph_vector_int_t *neip = igraph_inclist_get(&el, to);
        igraph_integer_t neino = igraph_vector_int_size(neip);
        igraph_vector_int_search(neip, 0, which, &pos);
        VECTOR(*neip)[pos] = VECTOR(*neip)[neino - 1];
        igraph_vector_int_pop_back(neip);
        neip = igraph_inclist_get(&el, from);
        neino = igraph_vector_int_size(neip);
        igraph_vector_int_search(neip, 0, which, &pos);
        VECTOR(*neip)[pos] = VECTOR(*neip)[neino - 1];
        igraph_vector_int_pop_back(neip);

        /* next dirty set: component(s) of the removed edge's endpoints, sorted by id */
        tag++;
        ndirty = component(graph, &el, from, comp, tag, dirty, 0);
        if (comp[to] != tag) ndirty = component(graph, &el, to, comp, tag, dirty, ndirty);
        qsort(dirty, (size_t) ndirty, sizeof(igraph_integer_t), cmp_int);

        double t = now();
        if (t - last > 60) {
            fprintf(stderr, "[%.0f s] removed %ld / %ld edges, next dirty %ld vertices, %lld sources done\n",
                    t - t0, (long) e + 1, (long) m, (long) ndirty, sources_done);
            last = t;
        }
    }
    fprintf(stderr, "fast: %ld edges removed in %.1f s on %d threads, %lld sources (igraph would do %lld)\n",
            (long) m, now() - t0, nth, sources_done, (long long) m * n);
    for (int t = 0; t < nth; t++) {
        free(w[t].distance); free(w[t].nrgeo); free(w[t].tmpscore); free(w[t].queue); free(w[t].stack);
    }
    free(w); free(buf); free(emark); free(dedges); free(dirty); free(comp); free(passive); free(eb);
    igraph_inclist_destroy(&el);
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: fast_eb edges.txt out_prefix [ref]\n");
        return 2;
    }
    FILE *f = fopen(argv[1], "r");
    long n, m;
    if (!f || fscanf(f, "%ld %ld", &n, &m) != 2) { fprintf(stderr, "bad input\n"); return 2; }
    igraph_vector_int_t edges;
    igraph_vector_int_init(&edges, 2 * m);
    for (long i = 0; i < 2 * m; i++) {
        long x;
        if (fscanf(f, "%ld", &x) != 1) { fprintf(stderr, "short input\n"); return 2; }
        VECTOR(edges)[i] = x;
    }
    fclose(f);
    igraph_t g;
    igraph_create(&g, &edges, n, IGRAPH_DIRECTED);

    igraph_vector_int_t removed, bridges, membership;
    igraph_matrix_int_t merges;
    igraph_vector_t modularity;
    igraph_vector_int_init(&removed, 0);
    igraph_vector_int_init(&bridges, 0);
    igraph_vector_int_init(&membership, 0);
    igraph_matrix_int_init(&merges, 0, 0);
    igraph_vector_init(&modularity, 0);
    double t0 = now();
    if (argc > 3 && strcmp(argv[3], "ref") == 0) {
        igraph_vector_t ebv;
        igraph_vector_init(&ebv, 0);
        igraph_community_edge_betweenness(&g, &removed, &ebv, &merges, &bridges, &modularity,
                                          &membership, false, NULL);
        igraph_vector_destroy(&ebv);
        fprintf(stderr, "ref: %.1f s\n", now() - t0);
    } else {
        fast_removed(&g, &removed);
        igraph_community_eb_get_merges(&g, false, &removed, NULL, &merges, &bridges, &modularity,
                                       &membership);
    }
    char path[4096];
    snprintf(path, sizeof path, "%s.removed", argv[2]);
    FILE *o = fopen(path, "w");
    for (igraph_integer_t i = 0; i < igraph_vector_int_size(&removed); i++)
        fprintf(o, "%ld\n", (long) VECTOR(removed)[i]);
    fclose(o);
    snprintf(path, sizeof path, "%s.membership", argv[2]);
    o = fopen(path, "w");
    for (igraph_integer_t i = 0; i < igraph_vector_int_size(&membership); i++)
        fprintf(o, "%ld\n", (long) VECTOR(membership)[i]);
    fclose(o);
    igraph_vector_int_destroy(&removed); igraph_vector_int_destroy(&bridges);
    igraph_vector_int_destroy(&membership); igraph_matrix_int_destroy(&merges);
    igraph_vector_destroy(&modularity); igraph_vector_int_destroy(&edges); igraph_destroy(&g);
    return 0;
}
