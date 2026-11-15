// Prints the data.js tables and classifier outputs that plugins/ufv_core.py must mirror.
const { loadDataProcessor } = require('../js/load');

const DP = loadDataProcessor();
const AF_INPUTS = [null, 0, 5e-5, 1e-4, 5e-3, 0.01, 0.2];
const CV_INPUTS = [['reviewed by expert panel'], ['practice guideline'], ['criteria provided, conflicting classifications'],
    ['criteria provided, conflicting interpretations'], ['criteria provided, single submitter'],
    ['criteria provided, multiple submitters, no conflicts'], ['no assertion criteria provided'],
    ['no classification provided'], ['no assertion provided'], ['something unexpected'], [],
    ['criteria provided, single submitter', 'reviewed by expert panel']];
const colors = cats => Object.fromEntries(Object.entries(cats).map(([k, v]) => [k, v.color]));

console.log(JSON.stringify({
    AF_CATEGORIES: colors(DP.AF_CATEGORIES),
    SUBST_CATEGORIES: colors(DP.SUBST_CATEGORIES),
    CLINVAR_CATEGORIES: colors(DP.CLINVAR_CATEGORIES),
    classifiers: { classifyAf: AF_INPUTS.map(x => [x, DP._classifyAf(x)]),
        clinvarStars: CV_INPUTS.map(x => [x, DP._clinvarStars(x)]) },
}));
