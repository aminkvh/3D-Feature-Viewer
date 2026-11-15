const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor } = require('./load');

const DP = loadDataProcessor();
const fx = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'P04637_variation_slice.json'), 'utf8'));

assert.strictEqual(DP._clinvarStars(['reviewed by expert panel']), 3);
assert.strictEqual(DP._clinvarStars(['practice guideline']), 4);
assert.strictEqual(DP._clinvarStars(['criteria provided, conflicting classifications']), 1);
assert.strictEqual(DP._clinvarStars(['criteria provided, conflicting interpretations']), 1);
assert.strictEqual(DP._clinvarStars(['criteria provided, single submitter']), 1);
assert.strictEqual(DP._clinvarStars(['criteria provided, multiple submitters, no conflicts']), 2);
assert.strictEqual(DP._clinvarStars(['no assertion criteria provided']), 0);
assert.strictEqual(DP._clinvarStars(['no classification provided']), 0);
assert.strictEqual(DP._clinvarStars([]), null);
assert.strictEqual(DP._clinvarStars(['criteria provided, single submitter', 'reviewed by expert panel']), 3); // max over assertions
assert.deepStrictEqual(Object.keys(DP.CLINVAR_CATEGORIES).length, 6);

const variants = DP.extractVariants ? DP.extractVariants(fx, null) : [];
assert.strictEqual(variants.length, 30);
const ge2 = variants.filter(v => v.clinvarStars >= 2).length;
assert.strictEqual(ge2, fx.expected.clinvarStars_ge2);
assert.ok(variants.every(v => DP.CLINVAR_CATEGORIES[v.cvBin]));
console.log('clinvar.test.js OK (>=2 stars: ' + ge2 + ')');
