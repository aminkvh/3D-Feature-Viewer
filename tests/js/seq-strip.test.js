// Sequence strip coloured from the 3D view: data.js seqTrackModel / bfactorColour / uniColours.
const assert = require('assert');
const { loadDataProcessor, loadHeatmap } = require('./load');
const DP = loadDataProcessor();
const HM = loadHeatmap();

const marks = DP.seqMarks(4, [1, 2, 3], [2], [], [], [], 3, [2]);
const m = DP.seqTrackModel('ACDE', { 1: '#0053d6', 2: 'rgb(247,247,247)', 3: '#ffdb13' }, marks);
assert.strictEqual(m.length, 4);
assert.deepStrictEqual([m[0].aa, m[0].pos, m[0].bg, m[0].fg], ['A', 1, '#0053d6', '#ffffff']);
assert.strictEqual(m[1].fg, '#111827');
assert.ok(m[1].classes.includes('ptm') && m[1].classes.includes('faded'));
assert.ok(m[2].classes.includes('selected'));
assert.ok(m[3].classes.includes('missing'));
assert.ok(m[3].bg === '#eceff1' && m[3].fg === '#b0bec5', 'missing: pale grey');
assert.ok(!m[0].classes.includes('missing') && !m[0].classes.includes('faded'));
// a Map of colours works too; a covered residue without a colour gets no inline bg
const m2 = DP.seqTrackModel('AC', new Map([[1, '#0053d6']]), DP.seqMarks(2, null, [], [], [], [], null, []));
assert.strictEqual(m2[0].bg, '#0053d6'); assert.strictEqual(m2[1].bg, null);
m.forEach(d => assert.ok(!('boxShadow' in d)));

// B-factor colour == rampRgb(BFACTOR_RAMP, b/100) as an rgb() string; clamped
[0, 50, 100, 37.5, -5, 140].forEach(b => {
    const t = Math.max(0, Math.min(100, b)) / DP.BFACTOR_MAX;
    assert.strictEqual(DP.bfactorColour(b, HM.rampRgb), 'rgb(' + HM.rampRgb(DP.BFACTOR_RAMP, t).join(',') + ')');
});
assert.strictEqual(DP.bfactorColour(0, HM.rampRgb), 'rgb(49,54,149)');
assert.strictEqual(DP.bfactorColour(50, HM.rampRgb), 'rgb(247,247,247)');
assert.strictEqual(DP.bfactorColour(100, HM.rampRgb), 'rgb(215,48,39)');
// old formula equivalence over the range
for (let v = 0; v <= 100; v++) {
    let old;
    if (v <= 50) { const t = v / 50; old = [Math.round(49 + 198 * t), Math.round(54 + 193 * t), Math.round(149 + 98 * t)]; }
    else { const t = (v - 50) / 50; old = [Math.round(247 - 32 * t), Math.round(247 - 199 * t), Math.round(247 - 208 * t)]; }
    assert.strictEqual(DP.bfactorColour(v, HM.rampRgb), 'rgb(' + old.join(',') + ')', 'b=' + v);
}

// PDB -> UniProt conversion of the resolved colours (offset range: uniprot 94 = pdb 1)
const reverse = new Map(); for (let p = 1; p <= 5; p++) reverse.set(p, 93 + p);
const resolved = new Map([['A|2', '#ff0000'], ['|3', '#00ff00']]);
const cc = DP.uniColours(resolved, '#d0d0d0', reverse, 'A');
assert.strictEqual(cc.get(94), '#d0d0d0'); assert.strictEqual(cc.get(95), '#ff0000');
assert.strictEqual(cc.get(96), '#00ff00'); assert.strictEqual(cc.size, 5);
assert.strictEqual(DP.uniColours(resolved, '#d0d0d0', reverse, null).get(96), '#00ff00');
assert.strictEqual(DP.uniColours(resolved, null, reverse, 'A').get(94), '#d0d0d0');
// GUI check 2026-11-20: an AlphaFold model has no chainIds/chainId (chain null), but colorfunc modes (pLDDT,
// B-factor) store per-atom colours keyed by the atom's chain ('A|resi') -> the strip stayed grey.
const afReverse = new Map([[1, 1], [2, 2]]);
const afResolved = new Map([['A|1', '#0053d6'], ['A|2', '#ff7d45']]);
const af = DP.uniColours(afResolved, '#d0d0d0', afReverse, null);
assert.strictEqual(af.get(1), '#0053d6', 'chain-keyed colour found for a single-chain model');
assert.strictEqual(af.get(2), '#ff7d45');
// an explicit chain still never borrows another chain's colour
assert.strictEqual(DP.uniColours(new Map([['B|1', '#ff0000']]), '#d0d0d0', afReverse, 'A').get(1), '#d0d0d0');
console.log('seq-strip.test.js OK');

// fix round 1
const fs = require('fs'), path = require('path');
const mm = DP.seqTrackModel('AC', { 1: '#0053d6', 2: '#0053d6' }, DP.seqMarks(2, [1], [], [], [], [], null, []));
assert.strictEqual(mm[1].bg, '#eceff1'); assert.strictEqual(mm[1].fg, '#b0bec5');
assert.deepStrictEqual([mm[0].bg, mm[0].fg], ['#0053d6', '#ffffff']);
const vm = fs.readFileSync(path.join(__dirname, '..', '..', 'viewer-molstar.js'), 'utf8');
assert.ok(/\(liveRef \|\| api\)\.onCartoonChange/.test(vm) || /const live = \(liveRef \|\| api\)/.test(vm), 'onCartoonChange must be read from the live object (liveRef || api)');
assert.ok(!/api\.onCartoonChange/.test(vm.replace(/\(liveRef \|\| api\)\.onCartoonChange/g, '')), 'no direct api.onCartoonChange');
console.log('seq-strip fix round OK');
