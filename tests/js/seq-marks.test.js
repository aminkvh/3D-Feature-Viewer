// Sequence-strip shared rules (data.js seqMarks / seqTextColour; mirrored by core seq_marks / seq_text_colour).
const assert = require('assert');
const { loadDataProcessor } = require('./load');
const DP = loadDataProcessor();

const on = d => Object.keys(d).filter(k => d[k]).sort();
const m = DP.seqMarks(5, [1, 2, 3], [2], [3], [1], [5], 3, [2]);
assert.strictEqual(m.length, 5);
m.forEach(d => assert.deepStrictEqual(Object.keys(d).sort(), ['faded', 'missing', 'nearby', 'ptm', 'selected', 'shown', 'variant']));
assert.deepStrictEqual(m.map(on), [['shown'], ['faded', 'ptm'], ['selected', 'variant'], ['missing'], ['missing', 'nearby']]);
assert.ok(!DP.seqMarks(3, null, [], [], [], [], null, []).some(d => d.missing));
assert.ok(!DP.seqMarks(3, [1], [], [], [], [], null, [], true).some(d => d.missing));
assert.deepStrictEqual(DP.seqMarks(2, new Set([1]), new Set([0, 9]), [-1], [3], [99], 7, [5]).map(on), [[], ['missing']], 'Sets ok; out of range ignored');
assert.deepStrictEqual(DP.seqMarks(0, [1], [1], [1], [1], [1], 1, [1]), []);

assert.strictEqual(DP.seqTextColour('#0053d6'), '#ffffff');
assert.strictEqual(DP.seqTextColour('#ffdb13'), '#111827');
assert.strictEqual(DP.seqTextColour('rgb(49,54,149)'), '#ffffff');
assert.strictEqual(DP.seqTextColour('rgb(247,247,247)'), '#111827');
assert.strictEqual(DP.seqTextColour('#FFDB13'), '#111827');
assert.strictEqual(DP.seqTextColour('rgb( 49 , 54 , 149 )'), '#ffffff');

assert.deepStrictEqual(DP.BFACTOR_RAMP, ['#313695', '#f7f7f7', '#d73027']);
assert.strictEqual(DP.BFACTOR_MAX, 100);
assert.deepStrictEqual(DP.SEQ_MARK_COLOURS, { variant: '#ef5350', ptm: '#ffab40', nearby: '#7b1fa2', missing_bg: '#eceff1', missing_fg: '#b0bec5' });
console.log('seq-marks.test.js OK');
