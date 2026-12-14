// Rank and unrank the canonical bevel masks of one fixed panel placement.
(() => {
  'use strict';
  const {lowBits, groups} = globalThis.atlasIndexData;
  const {edges, symmetries} = globalThis.host;
  const edgeId = new Map(edges.map(([a, b], i) => [a * 12 + b, i]));
  const metadata = new WeakMap();
  const choose = Array.from({length: 31}, () => new Uint32Array(31));
  for (let n = 0; n <= 30; n++) {
    choose[n][0] = choose[n][n] = 1;
    for (let k = 1; k < n; k++) choose[n][k] = choose[n-1][k-1] + choose[n-1][k];
  }

  function popcount(value) {
    let n = 0;
    for (; value; value &= value - 1) n++;
    return n;
  }

  function lowerBound(values, target) {
    let left = 0, right = values.length;
    while (left < right) {
      const mid = (left + right) >>> 1;
      if (values[mid] < target) left = mid + 1;
      else right = mid;
    }
    return left;
  }

  function readBuckets(encoded, n) {
    if (!encoded) return null;
    const bytes = atob(encoded);
    let offset = 0;
    function integer() {
      let value = 0, shift = 0, byte;
      do {
        byte = bytes.charCodeAt(offset++);
        value |= (byte & 127) << shift;
        shift += 7;
      } while (byte >= 128);
      return value;
    }
    return Array.from({length: n + 1}, () => {
      const size = integer();
      const prefixes = new Uint32Array(size), ends = new Uint32Array(size);
      let high = 0, end = 0;
      for (let i = 0; i < size; i++) {
        high += integer();
        end += integer();
        prefixes[i] = high;
        ends[i] = end;
      }
      return {prefixes, ends};
    });
  }

  function prepare(group) {
    if (metadata.has(group)) return metadata.get(group);
    const positions = new Map(group.free.map((e, i) => [e, i]));
    const tables = group.actions.map(action => {
      const g = symmetries[action];
      const bitImages = group.free.map(e => {
        const a = g[edges[e][0]], b = g[edges[e][1]];
        const imageId = edgeId.get(Math.min(a, b) * 12 + Math.max(a, b));
        return 1 << positions.get(imageId);
      });
      const table = new Uint32Array(4 * 256);
      for (let offset = 0; offset < bitImages.length; offset += 8) {
        const start = (offset / 8) * 256;
        for (let x = 1; x < 256; x++) {
          const bit = 31 - Math.clz32(x & -x);
          table[start + x] = table[start + (x & (x - 1))] | bitImages[offset + bit];
        }
      }
      return table;
    });
    const state = {positions, tables, buckets: readBuckets(group.buckets, group.free.length), last: null};
    metadata.set(group, state);
    return state;
  }

  function image(mask, table) {
    return table[mask & 255] | table[256 + ((mask >>> 8) & 255)] |
      table[512 + ((mask >>> 16) & 255)] | table[768 + (mask >>> 24)];
  }

  // Increasing integer order on masks of fixed weight is the combinatorial number system.
  function unrestrictedMask(n, k, rank) {
    let mask = 0;
    for (let pos = n - 1; k > 0; pos--) {
      const skip = choose[pos][k];
      if (rank >= skip) {
        rank -= skip;
        mask |= 1 << pos;
        k--;
      }
    }
    return mask;
  }

  function unrestrictedRank(mask) {
    let rank = 0, k = 0;
    while (mask) {
      const bit = 31 - Math.clz32(mask & -mask);
      rank += choose[bit][++k];
      mask &= mask - 1;
    }
    return rank;
  }

  function bucketMembers(state, n, high, weight) {
    const last = state.last;
    if (last && last.high === high && last.weight === weight) return last.members;
    const width = Math.min(n, lowBits);
    const limit = 1 << width, base = high << width, upper = base | (limit - 1);
    const comparisons = [];
    for (const table of state.tables) {
      const moved = image(base, table);
      if (moved < upper) comparisons.push([table, moved]);
    }
    const members = [];
    // Gosper's successor visits exactly the masks with the prescribed low-bit weight.
    for (let low = (1 << weight) - 1; low < limit;) {
      let least = true;
      for (const [table, moved] of comparisons) {
        if ((moved | table[low & 255] | table[256 + (low >>> 8)]) < (base | low)) {
          least = false;
          break;
        }
      }
      if (least) members.push(low);
      if (!low) break;
      const unit = low & -low, next = low + unit;
      low = next | (((next ^ low) >>> 2) / unit);
    }
    state.last = {high, weight, members};
    return members;
  }

  function bevels(group, k, index) {
    if (!Number.isInteger(k) || k < 0 || k >= group.counts.length ||
        !Number.isInteger(index) || index < 0 || index >= group.counts[k]) {
      throw new RangeError('The bevel count or pattern index is outside this placement.');
    }
    const state = prepare(group), n = group.free.length;
    let mask;
    if (!state.tables.length) {
      mask = unrestrictedMask(n, k, index);
    } else {
      let high = 0, start = 0;
      if (state.buckets) {
        const {ends, prefixes} = state.buckets[k];
        const i = lowerBound(ends, index + 1);
        high = prefixes[i];
        start = i ? ends[i-1] : 0;
      }
      const members = bucketMembers(state, n, high, k - popcount(high));
      mask = (high << lowBits) | members[index - start];
    }
    return group.forced.concat(group.free.filter((_, i) => mask & (1 << i))).sort((a, b) => a - b);
  }

  function locate(group, selected) {
    const state = prepare(group), chosen = new Set(selected);
    if (group.forced.some(e => !chosen.has(e))) throw new RangeError('A required bevel is missing.');
    let mask = 0;
    for (const edge of chosen) {
      if (state.positions.has(edge)) mask |= 1 << state.positions.get(edge);
      else if (!group.forced.includes(edge)) throw new RangeError('This edge cannot be beveled.');
    }
    if (!state.tables.length) return unrestrictedRank(mask);
    let canonical = mask;
    for (const table of state.tables) canonical = Math.min(canonical, image(mask, table));
    const high = canonical >>> lowBits, k = popcount(canonical);
    let start = 0;
    if (state.buckets) {
      const {prefixes, ends} = state.buckets[k];
      const bucket = lowerBound(prefixes, high);
      start = bucket ? ends[bucket-1] : 0;
    }
    const members = bucketMembers(state, group.free.length, high, k - popcount(high));
    return start + lowerBound(members, canonical - (high << lowBits));
  }

  Object.assign(globalThis, {atlas: groups, bevels, locate});
})();
