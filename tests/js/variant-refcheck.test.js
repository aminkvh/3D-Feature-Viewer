// 2.3.4 reference check: variant records whose wild type disagrees with the canonical sequence are dropped
// (P14867 has NCI-TCGA records such as "G139T" at a methionine, i.e. a nucleotide change in the amino-acid fields).
// Python twin: tests/py/test_variant_refcheck.py.
const assert = require('assert');
const { loadDataProcessor } = require('./load');

const DP = loadDataProcessor();
const v = (begin, wt, alt, end) => ({ type: 'VARIANT', begin: String(begin), end: String(end || begin), wildType: wt, alternativeSequence: alt });
const data = {
    sequence: 'MKTAYIAKQR',
    features: [
        v(1, 'M', 'V'),          // matches: kept
        v(3, 'G', 'T'),          // T at 3, record says G: dropped
        v(4, 'AY', 'P', 5),      // two-residue wild type that matches: kept
        v(4, 'AK', 'P', 5),      // two-residue wild type that does not: dropped
        v(11, '*', 'Q'),         // stop-loss past the end: left to the existing handling (kept)
        v(12, 'G', 'C'),         // outside the sequence: not checked (kept)
        { type: 'VARIANT', begin: '6', end: '6', alternativeSequence: 'L' },   // no wild type: kept
    ],
};
const got = DP.extractVariants(data, null).map(x => `${x.wildType}${x.position}${x.mutant}`);
assert.deepStrictEqual(got, ['M1V', 'AY4P', '*11Q', 'G12C', '?6L']);

// without a sequence nothing is dropped (older cached responses, fixtures)
const noSeq = DP.extractVariants({ features: data.features }, null);
assert.strictEqual(noSeq.length, data.features.length);

console.log('variant-refcheck ok');
