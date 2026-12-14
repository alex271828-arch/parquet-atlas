// Angular compatibility of the four corner fans, in (6,6,3,3) order.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <stdexcept>

namespace az345_rings {
using Packed = std::array<uint16_t, 4>;
using Degrees = std::array<int, 4>;
inline uint16_t reverse_fan(uint16_t fan) {
    unsigned reversed = 0;
    while (fan) {
        reversed = 16 * reversed + (fan & 15);
        fan >>= 4;
    }
    return static_cast<uint16_t>(reversed);
}
inline std::set<Packed> oriented() {
    static constexpr Packed table[] = {
#include "parquet_az345_zrings.inc"
    };
    std::set<Packed> result;
    for (const auto &r : table) {
        result.insert(r);
        result.insert({reverse_fan(r[1]), reverse_fan(r[0]), reverse_fan(r[3]), reverse_fan(r[2])});
    }
    return result;
}
inline int degree_key(const Degrees &degrees) {
    int key = 0;
    for (int d : degrees)
        key = 3 * key + (d - 3);
    return key;
}
constexpr size_t max_blocks = 6; // largest group has 379 oriented rings
using Mask = std::array<uint64_t, max_blocks>;
struct Domain {
    int count = 0;
    Mask all{};
    // Label support by canonical corner, offset in its fan, and label minus 3.
    std::array<std::array<std::array<Mask, 4>, 4>, 4> support{};
};
inline const std::array<Domain, 81> &domains() {
    static const auto index = []() {
        std::array<Domain, 81> table{};
        for (const auto &r : oriented()) {
            Degrees degrees{};
            for (int j = 0; j < 4; ++j)
                degrees[j] = r[j] >= 0x1000 ? 5 : r[j] >= 0x100 ? 4 : 3;
            auto &domain = table[degree_key(degrees)];
            const int i = domain.count++;
            if (size_t(i) >= max_blocks * 64)
                throw std::logic_error("Z belt support table overflow");
            const uint64_t bit = uint64_t(1) << (i % 64);
            domain.all[i / 64] |= bit;
            for (int j = 0; j < 4; ++j) {
                unsigned fan = r[j];
                for (int k = degrees[j] - 2; k >= 0; --k) {
                    domain.support[j][k][(fan & 15) - 3][i / 64] |= bit;
                    fan >>= 4;
                }
            }
        }
        return table;
    }();
    return index;
}
} // namespace az345_rings
