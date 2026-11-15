const assert = require('assert');
const { loadDataProcessor } = require('./load');
const DP = loadDataProcessor();

assert.strictEqual(DP.PLDDT_FADE_DEFAULT, 70);
assert.strictEqual(DP.isLowConfidence(55, 'AlphaFold'), true);
assert.strictEqual(DP.isLowConfidence(85, 'AlphaFold'), false);
assert.strictEqual(DP.isLowConfidence(70, 'AlphaFold'), false);
assert.strictEqual(DP.isLowConfidence(69.9, 'alphafold'), true);
assert.strictEqual(DP.isLowConfidence(60, 'predicted'), true);
assert.strictEqual(DP.isLowConfidence(60, 'AlphaFold', 50), false);
assert.strictEqual(DP.isLowConfidence(20, 'PDB'), false);
assert.strictEqual(DP.isLowConfidence(20, 'custom'), false);
assert.strictEqual(DP.isLowConfidence(null, 'AlphaFold'), false);
// facet
assert.deepStrictEqual(DP.parsePlddtFacet('plddt:<70'), { op: '<', n: 70 });
assert.deepStrictEqual(DP.parsePlddtFacet('plddt:>=70'), { op: '>=', n: 70 });
assert.strictEqual(DP.parsePlddtFacet('plddt:foo'), null);
assert.strictEqual(DP.plddtFacetMatch({ op: '<', n: 70 }, 54), true);
assert.strictEqual(DP.plddtFacetMatch({ op: '<', n: 70 }, 70), false);
assert.strictEqual(DP.plddtFacetMatch({ op: '>=', n: 70 }, 70), true);
assert.strictEqual(DP.plddtFacetMatch({ op: '<', n: 70 }, null), false);
assert.strictEqual(DP.plddtFacetMatch({ op: '>=', n: 70 }, null), false);
assert.strictEqual(DP.confidenceTag(54.2), 'low confidence (pLDDT 54)');
assert.strictEqual(DP.fadeColor('#000000'), '#7d7d7d');     // 60% of the way to #d0d0d0
assert.strictEqual(DP.fadeColor('#d0d0d0'), '#d0d0d0');
assert.strictEqual(DP.FADE_RADIUS_SCALE, 0.7);
assert.strictEqual(DP.parsePlddtFacet('<=50').op, '<=');
console.log('confidence.test.js OK');
