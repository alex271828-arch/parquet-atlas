// Emit, for each high-bit prefix, the number of canonical edge masks by low-bit weight.
// Input is supplied by parquet_dodecahedral_explorer_index.py. The identity is omitted.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = uint32_t;
struct Action {
    std::vector<Mask> low, high;
};

std::vector<Mask> subset_images(const std::vector<int>& perm, int start, int length) {
    std::vector<Mask> images(1u << length);
    for (Mask i = 1; i < images.size(); ++i) {
        int bit = __builtin_ctz(i);
        images[i] = images[i & (i - 1)] | (1u << perm[start + bit]);
    }
    return images;
}

int main() {
    int n, order, low_bits;
    while (std::cin >> n >> order >> low_bits) {
        std::vector<Action> actions;
        for (int id = 0; id < order; ++id) {
            std::vector<int> perm(n);
            for (int& image : perm) std::cin >> image;
            actions.push_back({subset_images(perm, 0, low_bits), subset_images(perm, low_bits, n-low_bits)});
        }
        Mask low_limit = 1u << low_bits, high_limit = 1u << (n-low_bits);
        std::vector<int> weights(low_limit);
        for (Mask i = 1; i < low_limit; ++i) weights[i] = weights[i >> 1] + (i & 1);
        for (Mask high = 0; high < high_limit; ++high) {
            Mask lower = high << low_bits, upper = lower + low_limit - 1;
            // If an entire image interval is below the bucket, none of its masks is least.
            // If the image interval is above the bucket, that action cannot rule out masks.
            bool possible = true;
            std::vector<std::pair<const Mask*, Mask>> comparisons;
            for (const auto& a : actions) {
                Mask base = a.high[high];
                if ((base | a.low.back()) < lower) { possible = false; break; }
                if (base < upper) comparisons.push_back({a.low.data(), base});
            }
            if (!possible) continue;
            std::vector<int> counts(low_bits + 1);
            for (Mask low = 0; low < low_limit; ++low) {
                Mask candidate = lower + low;
                bool least = std::all_of(comparisons.begin(), comparisons.end(), [&](const auto& cmp) {
                    return (cmp.first[low] | cmp.second) >= candidate;
                });
                if (least) ++counts[weights[low]];
            }
            if (std::any_of(counts.begin(), counts.end(), [](int c) { return c != 0; })) {
                std::cout << high;
                for (int count : counts) std::cout << ' ' << count;
                std::cout << '\n';
            }
        }
        std::cout << "end\n";
    }
}
