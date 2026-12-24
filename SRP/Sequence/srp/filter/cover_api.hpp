// In-process interface for one closed pair of half-angle charts, or one
// unsigned edge-bin cover. One shared object per kernel per worker process.
// The caller holds a lock until the successful partition has been copied.
#include <cfenv>
#include <cstddef>
#include <sstream>
#include <unordered_set>

static_assert(sizeof(int) == 4 && sizeof(Leaf) == 16, "unexpected partition format");
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53,
              "hinge arithmetic needs IEEE binary64");

static bool interval(istream &src, I &value) {
  return (src >> value.l >> value.h) && isfinite(value.l) && isfinite(value.h)
         && value.l <= value.h;
}

static bool parse_plan(const char *input, bool pins) {
  istringstream src(input);
#ifdef SRP_MIRROR
  if (pins || !(src >> first_cap >> second_cap >> triangle_tip >> outer_tip))
    return false;
  matched_branch = false;
#else
  if (pins && (!interval(src, offset) || !interval(src, scale) || scale.l <= 0))
    return false;
#endif
  int chords;
  if (!(src >> chords) || chords < 1 || chords >= 128) return false;
  for (int i = 1; i <= chords; ++i)
    if (!interval(src, R[i])) return false;
  int h, a, b, count;
  if (!(src >> h >> a >> b >> count) || h || a || b || count <= 0 || count > 4096)
    return false;
  program.clear();
  int last = 0;
  unordered_set<int> known;
  for (int i = 0; i < count; i++) {
    Op o{};
    if (!(src >> o.type >> o.v) || o.type < 0 || o.type > 3 || o.v < 0 ||
        o.v >= 4096 || known.count(o.v)) return false;
    if (o.type >= 2) {
      if (!(src >> o.A >> o.B >> o.C) || !known.count(o.A) ||
          !known.count(o.B) || !known.count(o.C)) return false;
    }
    if (o.type <= 2) {
      if (!interval(src,o.x) || !interval(src,o.y)) return false;
    } else {
      if (!(src >> o.d1 >> o.d2 >> o.d3 >> o.ab >> o.ac >> o.bc)) return false;
      for (int r : {o.d1,o.d2,o.d3}) if (r < 1 || r > chords) return false;
      for (int r : {o.ab,o.ac,o.bc}) if (r < 0 || r > chords) return false;
    }
#ifdef SRP_MIRROR
    if (o.v == first_cap && o.type != 3) return false;
    if (o.v == second_cap && (o.type != 3 || !known.count(first_cap))) return false;
    if (o.v == outer_tip && (o.type != 3 || !known.count(second_cap)
                             || !known.count(triangle_tip))) return false;
#endif
    int k;
    if (!(src >> k) || k < 0) return false;
    for (int j = 0; j < k; ++j) {
      int w,r;
      if (!(src >> w >> r) || !known.count(w) || r < 1 || r > chords)
        return false;
      o.checks.emplace_back(w,r);
    }
    last = max(last, o.v);
    known.insert(o.v);
    program.push_back(std::move(o));
  }
#ifdef SRP_MIRROR
  if (!known.count(first_cap) || !known.count(second_cap) || !known.count(outer_tip))
    return false;
#endif
  points.assign(last+1, P{});
  src >> ws;
  return src.eof();
}

// Return 1 only for a complete exclusion. Return 0 if unresolved, 2 on
// rejected input, and -1 on an implementation failure. Pin mode returns 0
// with an outer mask and never independently excludes a whole map.
extern "C" int srp_cover(const char *input, int depth, int cell_limit, int visit_limit,
                         char *pin_bits, long long *cell_count,
                         const Leaf **rows, size_t *size) noexcept {
  try {
    volatile double tiny = numeric_limits<double>::denorm_min();
    if (fegetround() != FE_TONEAREST || !(tiny + tiny > tiny) ||
        depth < 1 || depth > 28 ||
        cell_limit < 1 || visit_limit < 1 || !parse_plan(input, pin_bits != nullptr))
      return 2;
    vmax = depth;
    maxsteps = cell_limit;
    limit = visit_limit;
    cells = tries = 0;
    exhausted.clear();
#ifndef SRP_MIRROR
    if (pin_bits) {
      for (int j = 0; j < 128; ++j)
        pin_bits[j] = range_possible(I(-1. + j/64., -1. + (j+1)/64.), depth) ? '1' : '0';
      return 0;
    }
#endif
    if (chart(-1,0,0) || chart(1,0,0)) return 0;
    *cell_count = cells;
    *size = exhausted.size();
    *rows = exhausted.data();
    return 1;
  } catch (...) {
    return -1;
  }
}
