// Independent positive controls. Input patches retain the parent map's vertex
// numbers, so an open submap may use a sparse subset of 0,...,n-1.
#define PARQUET_CAP_LIBRARY
#include "parquet_small_z_3355_cap_census.cpp"
#include "parquet_az345_native_filter.hpp"
#include "parquet_az345_direction_gram.hpp"
#include "parquet_az345_partial_gram.hpp"

int main() {
    int n, nf;
    while (std::cin >> n >> nf) {
        if (n < 4 || n > 60 || nf < 1) return 2;
        Graph graph;
        words.clear();
        az345_metric::FaceList vertices(nf), angles(nf);
        for (int f = 0; f < nf; ++f) {
            Word word{};
            if (!(std::cin >> word.n) || word.n < 3 || word.n > 5) return 2;
            uint64_t mask = 0;
            for (int j = 0; j < word.n; ++j) {
                int v, a;
                if (!(std::cin >> v >> a) || v < 0 || v >= n || a < 3 || a > 6) return 2;
                mask |= uint64_t(1) << v;
                vertices[f].push_back(v);
                angles[f].push_back(a);
                word.rot[j] = word.a[j] = a;
            }
            words.push_back(word);
            graph.push(vertices[f], f, mask);
        }
        const bool directions = graph.directions_possible();
        const bool stars = az345_partial_gram::possible(graph, UINT64_MAX);
        const bool incremental_stars = az345_partial_gram::possible(graph, graph.faces.back().mask);
        auto metric = az345_metric::partial_lengths_gram(vertices, angles, n);
        auto direction_gram = az345_metric::partial_direction_gram(vertices, angles, n);
        std::cout << directions << ' ' << stars << ' ' << incremental_stars << ' '
                  << az345_metric::name(metric) << ' ' << az345_metric::name(direction_gram) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
