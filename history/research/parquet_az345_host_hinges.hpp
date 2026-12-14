// Exact common-edge dihedral test when both endpoints have degree three.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace az345_host_hinges {
constexpr int wildcard = 2;
using Mask = uint64_t;
using AnchorTable = std::array<std::array<std::array<Mask,7>,7>,7>;

// At an endpoint with flanking face angles a,b and third angle c, the
// spherical cosine law fixes 16*sin(a)*sin(b)*cos(dihedral). Each AZ345
// face has the same sine at both ends of an edge, even a leg of Z.
// The signature 16*cos(c)-(4*cos(a))*(4*cos(b)) lies in Z[sqrt(5)].
inline const AnchorTable &anchors() {
    static const auto table = [] {
        AnchorTable masks{};
        using Pair = std::pair<int,int>;
        constexpr std::array<Pair,7> cos4 = {{{}, {}, {}, {2,0}, {0,0}, {1,-1}, {-2,0}}};
        constexpr std::array<int,7> deg = {0,0,0,60,90,108,120};
        std::map<Pair,int> bits;
        for (int a=3; a<=6; ++a) for (int b=3; b<=6; ++b) for (int c=3; c<=6; ++c) {
            const int sum = deg[a]+deg[b]+deg[c];
            if (sum >= 360 || 2*std::max({deg[a],deg[b],deg[c]}) >= sum) continue;
            auto [p,q] = cos4[a];
            auto [r,s] = cos4[b];
            Pair value{4*cos4[c].first-p*r-5*q*s, 4*cos4[c].second-p*s-q*r};
            const int bit = bits.emplace(value, int(bits.size())).first->second;
            // At most 40 signatures: ten unordered flank pairs and four possible third angles.
            for (int flags=0; flags<8; ++flags) {
                if (((flags&1) && a==5) || ((flags&2) && b==5) || ((flags&4) && c==5)) continue;
                masks[(flags&1)?wildcard:a][(flags&2)?wildcard:b][(flags&4)?wildcard:c] |= Mask(1)<<bit;
            }
        }
        return masks;
    }();
    return table;
}

class Tests {
    struct Corner { int prev, next, ref; };
    using End = std::array<int,3>;
    std::vector<std::array<End,2>> tests;
    std::vector<std::vector<int>> by_slot;

    static End endpoint(const std::vector<Corner>& corners, int neighbor) {
        End result{};
        int flank = 0;
        for (const auto &c : corners) {
            if (c.prev == neighbor || c.next == neighbor) result.at(flank++) = c.ref;
            else result[2] = c.ref;
        }
        if (flank != 2) throw std::logic_error("invalid trivalent endpoint");
        return result;
    }
public:
    void build(const std::vector<std::vector<int>>& faces, int n,
               const std::vector<int>& face_slots, int slot_count) {
        std::vector<std::vector<Corner>> around(n);
        by_slot.resize(slot_count+1);  // 0 tests the undecorated host, slot+1 follows an assignment
        for (size_t f=0; f<faces.size(); ++f) {
            const auto &v = faces[f];
            const int m = v.size();
            for (int j=0; j<m; ++j) {
                const int ref = face_slots[f]<0 ? -m : 4*face_slots[f]+j;
                around[v[j]].push_back({v[(j+m-1)%m],v[(j+1)%m],ref});
            }
        }
        for (int v=0; v<n; ++v) {
            if (around[v].size()!=3) continue;
            for (const auto &corner : around[v]) {
                const int w = corner.next;
                if (w<=v || around[w].size()!=3) continue;
                const int i = tests.size();
                tests.push_back({endpoint(around[v],w),endpoint(around[w],v)});
                by_slot[0].push_back(i);
                Mask slots = 0;
                for (const auto &end : tests.back()) for (int ref : end)
                    if (ref>=0) slots |= Mask(1)<<(ref/4);
                while (slots) {
                    by_slot[1+__builtin_ctzll(slots)].push_back(i);
                    slots &= slots-1;
                }
            }
        }
    }
    template<class Words>
    bool admits(int assigned, const std::vector<int>& colors, const Words& words) const {
        const auto &table = anchors();
        auto label = [&](int ref) {
            if (ref<0) return -ref;
            return ref/4<assigned ? words[colors[ref/4]][ref%4] : wildcard;
        };
        for (int i : by_slot[assigned]) {
            const auto &a=tests[i][0], &b=tests[i][1];
            if (!(table[label(a[0])][label(a[1])][label(a[2])] &
                  table[label(b[0])][label(b[1])][label(b[2])])) return false;
        }
        return true;
    }
};
} // namespace az345_host_hinges
