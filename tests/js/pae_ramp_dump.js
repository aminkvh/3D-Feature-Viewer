// Prints the ramp RGB of the P04637 PAE fixture (cell colours + sha256 of the rasterised RGB at several sizes)
// so tests/py/test_pae.py can compare it with ufv_core.heatmap_png / ramp_rgb.
const crypto = require('crypto');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadHeatmap } = require('./load');
const DP = loadDataProcessor();
const HM = loadHeatmap();
const fx = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'P04637_pae_50.json'), 'utf8'));
const opts = { rows: fx.n, cols: fx.n, value: (i, j) => DP.paeUnit(fx.data[i * fx.n + j]), ramp: DP.PAE_RAMP, nanColor: '#ffffff' };
const cells = [];
for (let i = 0; i < fx.n; i++) for (let j = 0; j < fx.n; j++) cells.push(HM.rampRgb(DP.PAE_RAMP, opts.value(i, j)));
const hashes = {};
for (const size of [50, 150, 600]) {
    const rgba = HM.rasterize(opts, size, size);
    const rgb = Buffer.alloc(size * size * 3);
    for (let k = 0; k < size * size; k++) { rgb[3 * k] = rgba[4 * k]; rgb[3 * k + 1] = rgba[4 * k + 1]; rgb[3 * k + 2] = rgba[4 * k + 2]; }
    hashes[size] = crypto.createHash('sha256').update(rgb).digest('hex');
}
// a rectangular matrix with NaN cells (generic-component check)
const nanOpts = { rows: 3, cols: 5, value: (i, j) => ((i + j) % 4 === 3 ? null : (i * 5 + j) / 14), ramp: DP.PAE_RAMP, nanColor: '#e0e0e0' };
const nrgba = HM.rasterize(nanOpts, 40, 24);
const nrgb = Buffer.alloc(40 * 24 * 3);
for (let k = 0; k < 40 * 24; k++) { nrgb[3 * k] = nrgba[4 * k]; nrgb[3 * k + 1] = nrgba[4 * k + 1]; nrgb[3 * k + 2] = nrgba[4 * k + 2]; }
console.log(JSON.stringify({ cells, hashes, nanHash: crypto.createHash('sha256').update(nrgb).digest('hex') }));
