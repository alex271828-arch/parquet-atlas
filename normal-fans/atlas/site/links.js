// Translate assembly addresses to the independent numbering of the Parquet Atlas.
// Generated data are loaded with a classic script so file:// works offline too.
(() => {
  'use strict';
  const root = 'https://alex271828-arch.github.io/parquet-polyhedra/';
  const pages = ['', '', 'rotundas', 'icosahedron', 'beveled', 'beveled-cuts', 'wheels',
    'diamonds', 'one-diamond', 'no-contacts', 'paths', 'triangles', 'prisms', 'cycles'];
  const families = ['', 'Dodecahedra', 'Paired rotundas', 'Icosahedral cuts', 'Beveled rotundas',
    'Beveled cuts', 'Pentagonal wheels', 'Two disjoint diamonds', 'One diamond and its extensions',
    'No pentagon contacts', 'Paths and disjoint paths', 'Triangles and their extensions',
    'Prisms and slabs', 'Cycles, prisms and antiprisms'];
  const cache = new WeakMap();
  const directories = new WeakMap();

  function decode(text) {
    const list = [];
    let value = 0, shift = 0;
    for (const c of atob(text)) {
      const b = c.charCodeAt(0);
      value |= (b & 127) << shift;
      if (b < 128) {
        list.push(value);
        value = shift = 0;
      } else shift += 7;
    }
    return list;
  }

  function weight(m) {
    let w = 0;
    for (; m; m &= m-1) w++;
    return w;
  }

  function move(m, perm) {
    let x = 0;
    for (; m; m &= m-1) x |= 1 << perm[31-Math.clz32(m & -m)];
    return x;
  }

  function prepare(block, row) {
    if (cache.has(row)) return cache.get(row);
    const order = Array.from(row[2], c => parseInt(c, 32));
    const group = [];
    for (const perm of block.group) {
      if (perm.every((p,i) => p === i)) continue;
      const g = [];
      perm.forEach((p,i) => g[order[i]] = order[p]);
      group.push(g);
    }
    const generators = block.gen.map(g => move(g, order));
    const free = generators.includes(0) && order.every(i => generators.includes(1 << i));
    const offsets = new Map();
    if (row[4]) {
      const sizes = decode(row[4]);
      let key = 0, start = 0;
      for (let i = 0; i < sizes.length; i += 2) {
        key += sizes[i];
        offsets.set(key, start);
        start += sizes[i+1];
      }
    } else {
      let i = 0, start = 0;
      for (const size of decode(row[3])) {
        offsets.set(i++ * 16384, start);
        start += size;
      }
      offsets.set(i * 16384, start);
    }
    const entry = {order, group, generators, free, offsets};
    cache.set(row, entry);
    return entry;
  }

  function isRepresentative(m,group,generators,free) {
    for (const g of group) if (move(m,g)<m) return false;
    if (free) return true;
    if (!m) return generators.includes(0);
    let covered=0;
    for (const gen of generators) {
      if ((gen & m) === gen) covered |= gen;
      if (covered === m) return true;
    }
    return false;
  }

  function successor(low) {
    if (!low) return 65536;
    const unit = low & -low, next = low + unit;
    return next | (((next ^ low) >>> 2) / unit);
  }

  // Large Atlas families order their representatives first by the number of
  // selected sites, then by the least numeric mask in the viewer's own order.
  function rank(block, mask, row) {
    const {order, group, generators, free, offsets} = prepare(block, row);
    const raw = move(mask, order);
    let target = raw;
    for (const g of group) target = Math.min(target, move(raw, g));
    const high = target & ~65535, end = target & 65535;
    let position = offsets.get(weight(target)*16384 + (target >>> 16));
    if (position === undefined) throw new Error('Missing Atlas rank interval');
    // Enumerate only earlier suffixes of equal weight, using Gosper's successor.
    const active = group.filter(g => move(high, g) < target);
    for (let low = (1 << weight(end))-1; low < end; low=successor(low)) {
      if (isRepresentative(high|low,active,generators,free)) position++;
    }
    return position;
  }

  // Invert a rank within one block. The sparse counts narrow the search to
  // a single prefix and weight, leaving at most C(16,8) candidates to test.
  function unrank(block, position, row) {
    const {order, group, generators, free, offsets} = prepare(block, row);
    let key;
    for (const [candidate,start] of offsets) {
      if (start>position) break;
      key=candidate;
    }
    const high=(key & 16383)<<16, k=(key>>>14)-weight(high);
    const limit=1<<Math.min(16,order.length);
    let skip=position-offsets.get(key);
    const active=group.filter(g=>move(high,g)<high+limit);
    for (let low=(1<<k)-1; low<limit; low=successor(low)) {
      const m=high|low;
      if (!isRepresentative(m,active,generators,free) || skip-- > 0) continue;
      return order.reduce((mask,j,i)=>mask | (((m>>>j)&1)<<i),0);
    }
    throw new Error('Missing Atlas representative');
  }

  // Only the eight small, irregular families need a per-type inverse. Build
  // one at a time on first use. The largest such array is 135 KiB.
  function directory(db,family) {
    if (!directories.has(db)) directories.set(db,[]);
    const known=directories.get(db);
    if (known[family]) return known[family];
    const rows=window.PPLinks.rows;
    const blocks=db.legacy.filter(b=>b && rows[b.id][0]===family);
    const size=blocks.reduce((n,b)=>n+b.types,0);
    if (family<=5) return known[family]={size,blocks};
    const ids=new Uint32Array(size+1);
    for (const b of blocks) {
      const base=rows[b.id][1];
      if (typeof base==='number') ids[base]=b.start;
      else decode(base).forEach((n,i)=>ids[n]=b.start+i);
    }
    return known[family]={size,ids};
  }

  window.atlasFamilies=families;
  window.atlasLookup=async (db,family,ordinal)=>{
    if (!Number.isInteger(family) || !families[family]) throw new Error('Choose an Atlas family from 1 to 13.');
    const {size,blocks,ids}=directory(db,family);
    if (!Number.isInteger(ordinal) || ordinal<1 || ordinal>size)
      throw new Error('For '+families[family]+', enter a type from 1 to '+size.toLocaleString('en-US')+'.');
    if (ids) return ids[ordinal];
    for (const b of blocks) {
      const row=window.PPLinks.rows[b.id], position=ordinal-row[1];
      if (position<0 || position>=b.types) continue;
      if (b.types===1) return b.start;
      return window.Assembly.rankAddress(b,unrank(b,position,row));
    }
    throw new Error('Missing Atlas block');
  };

  window.atlasParseURL=text=>{
    const url=new URL(text,root);
    const page=url.pathname.split('/').pop().replace(/\.html$/i,'');
    const family=!page||page==='index'?1:pages.indexOf(page);
    const hash=url.hash.slice(1);
    if (page==='infinite') throw new Error('Parquet Fans covers the finite families only.');
    // Some viewers append the orientation or the current labelling. These
    // determine how the Atlas draws the type, not its catalogue number.
    const type=hash.match(/^type-(\d+)(?:-[\da-f-]+)?$/i);
    if (family>2 && type) return {family,ordinal:Number(type[1])};
    if (family===1 || family===2) {
      for (const [key,first,size] of window.PPLinks.cells[family-1]) {
        if (key==='bare' && hash===key) return {family,ordinal:first};
        if (key==='bare' || !hash.startsWith(key+'-')) continue;
        const m=hash.slice(key.length+1).match(/^(\d+)(?:-[\da-f]+)?$/i);
        if (m && +m[1]>=1 && +m[1]<=size) return {family,ordinal:first+Number(m[1])-1};
      }
    }
    throw new Error('Paste the link from “Copy link to this type” in Parquet Atlas.');
  };

  window.atlasLink = (core, selection, assemblyID) => {
    const {block,mask:siteMask}=window.Assembly.address(core,selection);
    const data = window.PPLinks, row = data.rows[block.id];
    const [family, base] = row;
    let n = base;
    if (typeof base === 'string') n = decode(base)[assemblyID - block.start];
    else if (row.length > 2) n += rank(block, siteMask, row);
    if (!(n > 0)) throw new Error('Missing Atlas type');
    let hash = 'type-' + n;
    // Families 1 and 2 put a cell-local number in the URL. Their printed
    // catalogue references use the family-wide ordinal like every other family.
    if (family <= 2) {
      const [cell, first] = data.cells[family-1].find(([,start,size]) => n >= start && n < start+size);
      hash = cell === 'bare' ? 'bare' : cell + '-' + (n-first+1);
    }
    const url = root + (pages[family] ? pages[family]+'.html' : '') + '#' + hash;
    return {url, label: 'Atlas ' + family + '.' + n, exact: true};
  };
})();
