// AlphaMissense heatmap: amMatrix / amUnit / amOverlay / amCell (data.js) + overlay rasterisation (heatmap.js).
// Core side + JS-vs-core pixel identity: tests/py/test_am_heatmap.py (runs am_heatmap_dump.js).
const assert = require('assert');
const { loadDataProcessor, loadHeatmap } = require('./load');
const DP = loadDataProcessor();
const HM = loadHeatmap();

const seq = 'MKRAS';                       // 5 residues; R3 is the wild type of the R3H fixture score
const am = new Map([['R3H', 0.91], ['R3A', 0.5], ['M1A', 0.2], ['K2R', 0.1], ['A4A', 0.7], ['S5W', NaN], ['Q9X', 0.4]]);
const m = DP.amMatrix(am, seq);
assert.strictEqual(m.rows, 'ACDEFGHIKLMNPQRSTVWY');
assert.ok(m.matrix instanceof Float32Array);
assert.strictEqual(m.matrix.length, 20 * 5);
const row = aa => m.rows.indexOf(aa);
assert.strictEqual(m.matrix[row('H') * 5 + 2], Math.fround(0.91));        // matrix[row('H'), col 2] = R3H
assert.strictEqual(m.matrix[row('A') * 5 + 2], Math.fround(0.5));
assert.strictEqual(m.matrix[row('A') * 5 + 0], Math.fround(0.2));
assert.ok(Number.isNaN(m.matrix[row('A') * 5 + 3]));                      // wild-type cell A4A is NaN although present
assert.ok(Number.isNaN(m.matrix[row('R') * 5 + 2]));                      // wild-type cell R3R
assert.ok(Number.isNaN(m.matrix[row('W') * 5 + 4]));                      // non-finite score -> NaN
assert.ok(Number.isNaN(m.matrix[row('C') * 5 + 0]));                      // missing -> NaN
assert.strictEqual(m.matrix.filter(Number.isFinite).length, 4);           // R3H R3A M1A K2R only
assert.strictEqual(DP.amMatrix(null, seq).matrix.filter(Number.isFinite).length, 0);

// ramp: one definition, thresholds 0.34 / 0.564 map to fixed ramp positions
assert.strictEqual(DP.AM_BENIGN_MAX, 0.34);
assert.strictEqual(DP.AM_PATH_MIN, 0.564);
assert.strictEqual(DP.amUnit(0), 0);
assert.strictEqual(DP.amUnit(0.34), 0.25);
assert.strictEqual(DP.amUnit(0.564), 0.75);
assert.strictEqual(DP.amUnit(1), 1);
assert.strictEqual(DP.amUnit(2), 1);
assert.strictEqual(DP.amUnit(NaN), null);
// class rule (AlphaMissense: benign <= 0.34, pathogenic > 0.564; 0 disagreements with the AFDB am_class column of P04637)
assert.deepStrictEqual([0.3399, 0.34, 0.3401, 0.564, 0.5641, 1].map(x => DP.amClassKey(x)), ['benign', 'benign', 'ambiguous', 'ambiguous', 'pathogenic', 'pathogenic']);
assert.deepStrictEqual([0.34, 0.5641].map(x => DP.amClass(x)), ['likely benign', 'likely pathogenic']);
assert.strictEqual(DP.amClass(NaN), '');
assert.strictEqual(DP.AM_HIGH_MIN, 0.78);
assert.deepStrictEqual([0.2, 0.34, 0.5, 0.564, 0.5641, 0.779, 0.78, 0.9].map(x => DP.amBandColor(x)),
    ['#3d85c8', '#3d85c8', '#b9c2cf', '#b9c2cf', '#e06666', '#e06666', '#b71c1c', '#b71c1c']);
assert.strictEqual(DP.amBandColor(null), '');
assert.strictEqual(DP.amUnit(null), null);
assert.deepStrictEqual(HM.rampRgb(DP.AM_RAMP, DP.amUnit(0.1)), [0x3d, 0x85, 0xc8]);   // likely benign blue
assert.deepStrictEqual(HM.rampRgb(DP.AM_RAMP, DP.amUnit(0.564)), [0xe0, 0x66, 0x66]); // likely pathogenic
assert.deepStrictEqual(HM.rampRgb(DP.AM_RAMP, DP.amUnit(1)), [0xb7, 0x1c, 0x1c]);

// PNG geometry constants (core mirror AM_CELL_W / AM_CELL_H / AM_MAX_COLS)
assert.deepStrictEqual([DP.AM_CELL_W, DP.AM_CELL_H, DP.AM_MAX_COLS], [4, 10, 2500]);

// overlay of observed variants: {i: row of the mutant, j: position - 1, color: consequence colour}
const variants = [
    { position: 3, wildType: 'R', mutant: 'H', consequenceColor: '#d55e00' },
    { position: 3, wildType: 'R', mutant: 'H', consequenceColor: '#0072b2' },   // duplicate cell: first wins
    { position: 2, wildType: 'K', mutant: '*', consequenceColor: '#9e9e9e' },   // not a substitution to an amino acid
    { position: 9, wildType: 'Q', mutant: 'A', consequenceColor: '#9e9e9e' },   // outside the sequence
    { position: 4, wildType: 'A', mutant: 'A', consequenceColor: '#9e9e9e' },   // synonymous
    { position: 1, wildType: 'M', mutant: 'L', consequenceColor: '#e6a817' },
    { position: 1, wildType: 'M', mutant: 'DE', consequenceColor: '#123456' },   // multi-letter alternative: substring of the row string, must be skipped
    { position: 2, wildType: 'K', mutant: 'ST', consequenceColor: '#123456' },
];
assert.deepStrictEqual(DP.amOverlay(variants, seq), [{ i: row('H'), j: 2, color: '#d55e00' }, { i: row('L'), j: 0, color: '#e6a817' }]);

// cell -> residue mapping (the click handler's entry)
assert.deepStrictEqual(DP.amCell(row('H'), 2, seq), { pos: 3, aa: 'R', mut: 'H', wt: false });
assert.deepStrictEqual(DP.amCell(row('R'), 2, seq), { pos: 3, aa: 'R', mut: 'R', wt: true });
assert.strictEqual(DP.amCell(0, 5, seq), null);
assert.strictEqual(DP.amCell(20, 0, seq), null);

// overlay array in the generic rasteriser: 1 px outline inside the cell's pixel box, drawn over the matrix
// 2x2 cells at 8x8 px: cell (0,1) = x 4..7, y 0..3
const opts = { rows: 2, cols: 2, value: () => 0, ramp: ['#000000', '#ffffff'], overlay: [{ i: 0, j: 1, color: '#ff0000' }] };
const px = HM.rasterize(opts, 8, 8);
const rgb = (x, y) => Array.from(px.slice((y * 8 + x) * 4, (y * 8 + x) * 4 + 3));
assert.deepStrictEqual(rgb(4, 0), [255, 0, 0]);
assert.deepStrictEqual(rgb(7, 3), [255, 0, 0]);
assert.deepStrictEqual(rgb(5, 1), [0, 0, 0]);          // interior untouched
assert.deepStrictEqual(rgb(3, 0), [0, 0, 0]);          // neighbour untouched
assert.deepStrictEqual(rgb(5, 4), [0, 0, 0]);
// cells too small for an interior are filled; a cell with no pixels is skipped
const tiny = HM.rasterize({ rows: 1, cols: 4, value: () => 0, ramp: ['#000000', '#ffffff'], overlay: [{ i: 0, j: 1, color: '#00ff00' }] }, 8, 2);
assert.deepStrictEqual(Array.from(tiny.slice((0 * 8 + 2) * 4, (0 * 8 + 2) * 4 + 3)), [0, 255, 0]);
console.log('am_heatmap.test.js OK');
