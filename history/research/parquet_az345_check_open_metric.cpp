// Regression for applying a closed-map Gram test to the wrong metric of an open disk.
// Archived V8 type 66d3546985cf129064a3c2c29c16a44c1ded6eea9d734a38979799c80aafbb09.
// Build with c++ -std=c++17 -O2 parquet_az345_check_open_metric.cpp -o /tmp/check-open-metric
#include "parquet_az345_direction_gram.hpp"

using namespace az345_metric;
using Point = std::array<int, 3>;

static void require(bool holds, const char *message) {
    if (!holds)
        throw std::logic_error(message);
}

static Point sub(Point a, Point b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

// Coordinates (x/6, y/(6 sqrt(3)), z sqrt(2/27)). The following form
// is 108 times their ordinary Euclidean dot product.
static int dot(Point a, Point b) {
    return 3 * a[0] * b[0] + a[1] * b[1] + 8 * a[2] * b[2];
}

static int determinant(Point a, Point b, Point c) {
    return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
           a[2] * (b[0] * c[1] - b[1] * c[0]);
}

int main() {
    // The first four facets form the disk. The last two close the convex host.
    FaceList faces{{2, 0, 3, 6}, {3, 0, 1, 4}, {4, 1, 5, 7}, {6, 3, 4, 7},
                   {1, 0, 2, 5}, {5, 2, 6, 7}};
    FaceList words{{3, 3, 6, 6}, {4, 4, 4, 4}, {6, 3, 3, 6}, {6, 3, 3, 6},
                   {3, 3, 6, 6}, {6, 6, 3, 3}};
    const std::array<Point, 8> p{{{6, 0, 0}, {0, 0, 0}, {4, 6, 0}, {6, 2, -1},
                                  {0, 2, -1}, {2, 6, 0}, {5, 5, -1}, {1, 5, -1}}};
    for (size_t f = 0; f < faces.size(); ++f) {
        const auto &r = faces[f];
        for (size_t j = 0; j < 4; ++j) {
            Point a = sub(p[r[(j + 3) % 4]], p[r[j]]);
            Point b = sub(p[r[(j + 1) % 4]], p[r[j]]);
            const int w = words[f][j], s = dot(a, b);
            require(dot(a, a) > 0 && dot(b, b) > 0, "zero edge of witness");
            require(w == 4 ? s == 0 : (s > 0) == (w == 3) && 4 * s * s == dot(a, a) * dot(b, b),
                    "witness violates a face angle");
            // Every oriented corner, including the final corner, supports the
            // whole polyhedron. This also verifies strict convexity of the face.
            for (int v = 0; v < 8; ++v) {
                int side = determinant(a, b, sub(p[v], p[r[j]]));
                bool on_face = std::find(r.begin(), r.end(), v) != r.end();
                require(on_face ? side == 0 : side > 0, "invalid witness supporting plane");
            }
        }
    }
    Point gap = sub(p[2], p[5]);
    require(dot(gap, gap) == 12, "convex host should have |25|^2=1/9");

    faces.resize(4);
    words.resize(4);
    Vec lengths, squared(64);
    std::vector<bool> known(64);
    require(solve_lengths(faces, words, 8, lengths), "open disk lost its length witness");
    require(affine_distances(faces, words, 8, lengths, squared, known),
            "chosen metric should have consistent affine equations");
    const int pair = pair_id(2, 5, 8);
    require(known[pair] && squared[pair].zero(), "chosen patch metric should force |25|^2=0");
    require(!support_gram(faces, 8, squared, known), "chosen patch metric should fail strict support");
    require(partial_lengths_gram(faces, words, 8) == Verdict::advance, "forced-ratio test lost the disk");
    require(partial_direction_gram(faces, words, 8) == Verdict::advance, "direction test lost the disk");
    std::cout << "Convex host verified, arbitrary patch metric rejected, both partial tests retain.\n";
}
