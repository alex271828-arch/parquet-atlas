// Count distinct masks obtainable as nonempty unions.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>

int main() {
    int n, m;
    while (std::cin >> n >> m) {
        assert(0 <= n && n <= 30 && m > 0);
        std::vector<int> gen(m);
        for (int &g : gen) std::cin >> g;
        // The empty mask needs a zero generator. All other masks need
        // only equal the union of the generators they contain.
        int count = std::count(gen.begin(), gen.end(), 0) ? 0 : -1;
        int width = 1 << std::min(n, 12);
        std::vector<int> cover(width);
        for (int high = 0; high < (1 << n); high += width) {
            std::fill(cover.begin(), cover.end(), 0);
            for (int g : gen)
                if ((g & ~(high | (width - 1))) == 0)
                    cover[g & (width - 1)] |= g;
            // Subset transform on the low bits, with high bits fixed.
            for (int b = 1; b < width; b *= 2)
                for (int i = 0; i < width; i += 2*b)
                    for (int j = i; j < i+b; ++j)
                        cover[j+b] |= cover[j];
            for (int j = 0; j < width; ++j)
                count += cover[j] == (high | j);
        }
        std::cout << count << '\n';
    }
}
