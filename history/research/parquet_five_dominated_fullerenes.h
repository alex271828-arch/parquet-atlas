/* Buckygen 1.1 output filter. A hexagon must meet an isolated pentagon. */
#define FILTER dominated_by_centers
static int dominated_by_centers(int nbtot, int nbop, int doflip)
{
    char covered[MAXN] = {0};
    for (int vertex = 0; vertex < nv; ++vertex) {
        if (degree[vertex] != 5) continue;
        EDGE *start = firstedge[vertex];
        EDGE *edge = start;
        int isolated = 1;
        do {
            if (degree[edge->end] != 6) isolated = 0;
            edge = edge->next;
        } while (edge != start);
        if (isolated) {
            do {
                covered[edge->end] = 1;
                edge = edge->next;
            } while (edge != start);
        }
    }
    for (int vertex = 0; vertex < nv; ++vertex) {
        if (degree[vertex] == 6 && !covered[vertex]) return 0;
    }
    return 1;
}
