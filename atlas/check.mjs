// Check the distributed site against the supplied tables. No network or npm packages.
import assert from 'node:assert/strict';
import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';

const site = new URL('./site/', import.meta.url);
const tables = new URL('../results/tables/', import.meta.url);
const read = (base, file) => readFileSync(new URL(file, base), 'utf8');

// Both tables have one record per line. Family names can contain quoted commas.
function csv(file) {
  return read(tables, file).trimEnd().split(/\r?\n/).map(line =>
    Array.from((',' + line).matchAll(/,("(?:[^"]|"")*"|[^,]*)/g), match =>
      match[1].replace(/^"|"$/g, '').replace(/""/g, '"')));
}

if (!existsSync(new URL('face-index.js', site))) {
  console.error('Atlas unavailable. From the repository root run git submodule update --init -- atlas/site');
  process.exit(1);
}
const declaration = read(site, 'face-index.js').trim();
assert(declaration.startsWith('const FaceIndex=') && declaration.endsWith(';'));
const index = JSON.parse(declaration.slice('const FaceIndex='.length, -1));
const [header, ...matrix] = csv('pass-matrix.csv');
const [, ...passes] = csv('pass-words.csv');
assert.equal(passes.length, 28);
assert.equal(index.families.length, 14);
assert.equal(matrix.length, index.families.length);
assert.deepEqual(header.slice(2, -1), index.labels);
assert.deepEqual(passes.map(row => row[1]), index.labels);
assert.deepEqual(passes.map(row => row[2].split(' ').map(Number)), index.words);

const firstFaceTotals = passes.map(() => 0);
const presenceTotals = passes.map(() => 0);
const sum = row => row.reduce((a, b) => a + b, 0);
for (const [i, family] of index.families.entries()) {
  if (!i) continue;
  const { masks, counts, size } = family;
  const sequence = gunzipSync(readFileSync(new URL('face-index-' + i + '.bin', site)));
  assert.equal(sequence.length, size);
  assert.equal(new Set(masks).size, masks.length);
  const histogram = masks.map(() => 0);
  for (const id of sequence) {
    if (id >= masks.length) throw Error('Invalid mask index in family ' + i);
    histogram[id]++;
  }
  assert.deepEqual(histogram, counts, 'Mask histogram for family ' + i);
  const cells = passes.map(() => 0);
  for (const [j, mask] of masks.entries()) {
    assert(Number.isInteger(mask) && mask > 0 && mask < 2 ** passes.length);
    // The least significant set bit is the earliest eligible face in pass order.
    const first = 31 - Math.clz32(mask & -mask);
    cells[first] += histogram[j];
    firstFaceTotals[first] += histogram[j];
    for (let k = 0; k < passes.length; k++) {
      if (mask & (1 << k)) presenceTotals[k] += histogram[j];
    }
  }
  const row = matrix[i - 1];
  assert.equal(+row[0], i);
  assert.deepEqual(row.slice(2).map(Number), [...cells, size], 'Pass counts for family ' + i);
}
assert.deepEqual(presenceTotals, index.totals);
assert.deepEqual(firstFaceTotals, passes.map(row => +row[3]));
assert.deepEqual(matrix.at(-1).slice(2).map(Number), [...firstFaceTotals, sum(firstFaceTotals)]);

let links = 0;
for (const file of readdirSync(site)) {
  const pattern = file.endsWith('.html') ? /\b(?:href|src)\s*=\s*["']([^"']*)["']/gi :
    file.endsWith('.css') ? /url\(\s*["']?([^"')]+)["']?\s*\)/gi : null;
  if (!pattern) continue;
  for (const [, ref] of read(site, file).matchAll(pattern)) {
    const asset = new URL(ref, new URL(file, site));
    if (asset.protocol !== 'file:') continue;
    if (asset.pathname.endsWith('/')) asset.pathname += 'index.html';
    assert(asset.href.startsWith(site.href) && statSync(asset).isFile(), file + ' -> ' + ref);
    links++;
  }
}
console.log('Verified', sum(firstFaceTotals), 'filter entries,', passes.length * (index.families.length - 1),
            'family/pass cells and', links, 'static link targets.');
