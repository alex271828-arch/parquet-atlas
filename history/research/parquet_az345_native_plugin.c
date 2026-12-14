/* plantri 5.5 plugin. Stream the rotation system directly to the C++ consumer.
   No plantri edge fields, working marks or canonical numberings are modified. */
#include <stdint.h>

extern void az345_host(int n, int face_count, const unsigned char *sizes, const unsigned char *cycles,
                       int group_size, const unsigned char *permutations, int stride);
extern void az345_summary(int n, int residue, int modulus);
static int az345_visit(int nbtot, int nbop, int doflip);

#define FILTER az345_visit
#define SUMMARY az345_done
#define PLUGIN_INIT Gswitch = TRUE

static void az345_done(void) { az345_summary(maxnv, res, mod); }

static int az345_visit(int nbtot, int nbop, int doflip) {
    /* With -p -c3 -m3 these are exactly the undecorated spherical maps. */
    if (!pswitch || !uswitch || oswitch || dswitch || bswitch || nv > 60 || nv < 4) {
        fprintf(stderr, "Run the AZ345 generator with -pf5u, 4..60 vertices.\n");
        exit(2);
    }
    (void)nbop;
    (void)doflip;
    for (int v = 0; v < nv; ++v)
        if (degree[v] < 3 || degree[v] > 5)
            return FALSE;
    uint64_t used[MAXN] = {0};
    unsigned char sizes[MAXF], cycles[MAXE];
    int nf = 0, slots = 0;
    for (int v = 0; v < nv; ++v) {
        EDGE *e = firstedge[v];
        do {
            if (!(used[v] & (UINT64_C(1) << e->end))) {
                unsigned int len = 0;
                EDGE *s = e;
                do {
                    if (++len > 5)
                        return FALSE;
                    cycles[slots++] = (unsigned char)s->start;
                    used[s->start] |= UINT64_C(1) << s->end;
                    s = s->invers->next;
                } while (s != e);
                sizes[nf++] = (unsigned char)len;
            }
            e = e->next;
        } while (e != firstedge[v]);
    }
    /* plantri provides a complete dart numbering only for nontrivial groups. */
    unsigned char perms[nbtot][MAXN];
    for (int g = 1; g < nbtot; ++g)
        for (int d = 0; d < ne; ++d)
            perms[g][numbering[0][d]->start] = (unsigned char)numbering[g][d]->start;
    az345_host(nv, nf, sizes, cycles, nbtot, &perms[0][0], MAXN);
    return TRUE;
}
