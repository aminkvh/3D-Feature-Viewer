// Prints, for the P04637 fixture (sequence + AlphaMissense slice + a few variants incl. R273H), the matrix checksum,
// the overlay list and the sha256 of the rasterised AlphaMissense map, so tests/py/test_am_heatmap.py can compare
// them with ufv_core.am_matrix_checksum / am_overlay / am_heatmap_png.
const crypto = require('crypto');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadHeatmap } = require('./load');
const DP = loadDataProcessor();
const HM = loadHeatmap();
const fxDir = path.join(__dirname, '..', 'fixtures');
const seq = JSON.parse(fs.readFileSync(path.join(fxDir, 'P04637_variation_slice.json'), 'utf8')).sequence;
const amMap = new Map();
fs.readFileSync(path.join(fxDir, 'P04637_am_slice.csv'), 'utf8').split(/\r?\n/).slice(1).forEach(l => {
    const [k, s] = l.split(','); if (k) amMap.set(k, parseFloat(s));
});
const variants = [
    { position: 273, wildType: 'R', mutant: 'H', consequenceColor: DP.CONSEQUENCE_CATEGORIES['Likely pathogenic or pathogenic'].color },
    { position: 5, wildType: 'Q', mutant: 'R', consequenceColor: DP.CONSEQUENCE_CATEGORIES['Uncertain significance'].color },
    { position: 2, wildType: 'E', mutant: 'K', consequenceColor: DP.CONSEQUENCE_CATEGORIES['Likely benign or benign'].color },
    { position: 393, wildType: 'D', mutant: 'E', consequenceColor: '#e6a817' },
];
const m = DP.amMatrix(amMap, seq);
const L = seq.length;
const f32 = Buffer.alloc(m.matrix.length * 4);
m.matrix.forEach((v, k) => { if (Number.isNaN(v)) f32.writeUInt32LE(0x7fc00000, 4 * k); else f32.writeFloatLE(v, 4 * k); });
const overlay = DP.amOverlay(variants, seq);
const W = L * DP.AM_CELL_W, H = 20 * DP.AM_CELL_H;
const rgba = HM.rasterize({ rows: 20, cols: L, value: (i, j) => DP.amUnit(m.matrix[i * L + j]), ramp: DP.AM_RAMP, nanColor: DP.AM_NAN_COLOR, overlay }, W, H);
const rgb = Buffer.alloc(W * H * 3);
for (let k = 0; k < W * H; k++) { rgb[3 * k] = rgba[4 * k]; rgb[3 * k + 1] = rgba[4 * k + 1]; rgb[3 * k + 2] = rgba[4 * k + 2]; }
console.log(JSON.stringify({ L, matrixSha: crypto.createHash('sha256').update(f32).digest('hex'), overlay, W, H,
    pixelSha: crypto.createHash('sha256').update(rgb).digest('hex'), variants }));
