// QA-only input adapter. Each map starts with its facet count, followed by a
// corner count and vertex/angle pairs for each facet. Emit one metric verdict.
#include "parquet_az345_native_filter.hpp"

int main() {
    using namespace az345_metric;
    int face_count;
    while (std::cin >> face_count) {
        FaceList vertices(face_count), angles(face_count);
        for (int f = 0; f < face_count; ++f) {
            int corners;
            if (!(std::cin >> corners) || corners < 3 || corners > 5) return 2;
            vertices[f].resize(corners);
            angles[f].resize(corners);
            for (int j = 0; j < corners; ++j) {
                if (!(std::cin >> vertices[f][j] >> angles[f][j])) return 2;
            }
        }
        std::cout << name(evaluate(vertices, angles)) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
