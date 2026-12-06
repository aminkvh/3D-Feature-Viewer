// 2.3.1 variant classification: conflicting submissions -> uncertain, the clinical flag (underlined labels), and the
// hotspot case set (clinical pathogenic only by default; + predicted deleterious with the switch).
// Python twin: tests/py/test_variant_class.py; tests/parity compares the classifier outputs.
const assert = require('assert');
const { loadDataProcessor, loadAnalysis, loadShare } = require('./load');

const DP = loadDataProcessor();
const A = loadAnalysis();
const S = loadShare();
const sig = (...ts) => ({ clinicalSignificances: ts.map(type => ({ type })) });

// conflicting submissions
assert.strictEqual(DP._classifyConsequence(sig('Pathogenic', 'Benign')), 'Uncertain significance');
assert.strictEqual(DP._classifyConsequence(sig('Likely pathogenic', 'Likely benign')), 'Uncertain significance');
assert.strictEqual(DP._classifyConsequence(sig('Conflicting interpretations of pathogenicity')), 'Uncertain significance');
assert.strictEqual(DP._classifyConsequence(sig('Pathogenic', 'Variant of uncertain significance')), 'Likely pathogenic or pathogenic');
assert.strictEqual(DP._classifyConsequence(sig('Likely benign', 'Variant of uncertain significance')), 'Likely benign or benign');
assert.strictEqual(DP._classifyConsequence({ predictions: [{ predictionValType: 'deleterious' }] }), 'Predicted deleterious');

// clinical flag: a clinical classification, not only a prediction
assert.strictEqual(DP._hasClinicalCall(sig('Pathogenic')), true);
assert.strictEqual(DP._hasClinicalCall(sig('Variant of uncertain significance')), true);
assert.strictEqual(DP._hasClinicalCall(sig('Risk factor')), false);
assert.strictEqual(DP._hasClinicalCall({ predictions: [{ predictionValType: 'deleterious' }] }), false);
const fx = require('../fixtures/P04637_variation_slice.json');
const vs = DP.extractVariants(fx, null);
assert.ok(vs.every(v => typeof v.clinical === 'boolean'));
assert.ok(vs.filter(v => v.consequence === 'Predicted deleterious').every(v => !v.clinical));
assert.ok(vs.filter(v => /pathogenic|benign/i.test(v.consequence)).every(v => v.clinical));

// hotspot case set
assert.ok(A.hotspotCaseRe(false).test('Likely pathogenic or pathogenic'));
assert.ok(!A.hotspotCaseRe(false).test('Predicted deleterious'));
assert.ok(A.hotspotCaseRe(true).test('Predicted deleterious'));
assert.ok(A.hotspotCaseRe(true).test('Likely pathogenic or pathogenic'));
assert.ok(!A.hotspotCaseRe(true).test('Likely benign or benign'));

// share state: hotspotPred optional, written only when true
const base = { v: 1, acc: 'P04637' };
assert.ok(!('hotspotPred' in S.decode(S.encode(base))));
assert.strictEqual(S.decode(S.encode({ ...base, hotspotPred: true })).hotspotPred, true);
assert.strictEqual(S.encode({ ...base, hotspotPred: false }), S.encode(base));
assert.throws(() => S.encode({ ...base, hotspotPred: 'yes' }), /hotspotPred/);

console.log('variant-class.test.js OK');
