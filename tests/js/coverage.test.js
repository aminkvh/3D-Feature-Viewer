// Structure-selector coverage: RCSB's modeled_residue_count is per chain, so a chimeric chain (our protein fused to
// another) counts the partner's residues too. Regression: 6T58-A,B on P04637 (393 aa) showed "133.3%".
// The percentage is capped by the residues SIFTS maps to this protein and by the sequence length.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor } = require('./load');
const DP = loadDataProcessor();

const R = (a, b) => ({ uniprotStart: a, uniprotEnd: b });
assert.strictEqual(DP.structureCoveragePct(524, [R(94, 312)], 393), 55.7, 'chimera: capped at the 219 mapped residues');
assert.strictEqual(DP.structureCoveragePct(200, [R(94, 312)], 393), 50.9, 'gaps in the model: the modelled count wins');
assert.strictEqual(DP.structureCoveragePct(524, [R(1, 200), R(150, 393)], 393), 100, 'overlapping ranges count each residue once');
assert.strictEqual(DP.structureCoveragePct(524, [], 393), 100, 'no mapping: still never above 100%');
assert.strictEqual(DP.structureCoveragePct(0, [R(1, 10)], 393), 0);
assert.strictEqual(DP.structureCoveragePct(10, [R(1, 10)], 0), 0, 'unknown length');

const api = fs.readFileSync(path.join(__dirname, '..', '..', 'api.js'), 'utf8');
assert.ok(/s\.coverage = DataProcessor\.structureCoveragePct\(modelled, s\.mappedRanges, sequenceLength\)/.test(api), 'api.js uses the capped figure');
console.log('coverage.test.js OK');
