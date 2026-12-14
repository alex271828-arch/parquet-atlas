// A face path has one outgoing dart per known corner. When a quadrangle
// has only three known corners, the ray before its first corner already
// supplies the remaining side. Equate lengths only when the word is forced.
bool side_lengths(const State &s, const Work &a) {
    int parent[max_darts];
    for (int i = 0; i < s.dart_count; ++i)
        parent[i] = s.twin[i] < 0 ? i : min(i, int(s.twin[i]));
    auto find = [&](int x) {
        while (x != parent[x])
            x = parent[x] = parent[parent[x]];
        return x;
    };
    auto join = [&](int x, int y) { parent[find(x)] = find(y); };
    int strict[max_darts][2], count = 0;
    for (int i = 0; i < a.faces; ++i) {
        int first = a.head[i], d = first, n = 0, e[5], w[5];
        do {
            e[n] = d;
            w[n++] = sector[word[d]];
            if (s.twin[d] < 0) break;
            d = next_d[s.twin[d]];
        } while (d != first);
        if (w[0] == 108 || n < 3) continue;  // Leave pentagons to the exact length test.
        if (n == 3 && s.twin[e[2]] < 0) {
            if (w[0] == 60 && w[1] == 60 && w[2] == 60) continue;
            e[3] = prev_d[first];
            w[3] = 360 - w[0] - w[1] - w[2];
            n = 4;
        }
        if (n == 3) {
            join(e[0], e[1]);
            join(e[1], e[2]);
        } else if (n == 4 && w[0] == w[2]) {
            join(e[0], e[2]);
            join(e[1], e[3]);
        } else if (n == 4) {
            for (int j = 0; j < 4; ++j) {
                if (w[j] != 60 || w[(j+1)%4] != 60) continue;
                join(e[(j+1)%4], e[(j+3)%4]);  // Legs of a trapezoid
                for (int b = 1; b <= 2; ++b) {
                    strict[count][0] = e[j];  // Long base exceeds leg and short base.
                    strict[count++][1] = e[(j+b)%4];
                }
            }
        }
    }
    for (int i = 0; i < count; ++i)
        if (find(strict[i][0]) == find(strict[i][1])) return false;
    return true;
}
