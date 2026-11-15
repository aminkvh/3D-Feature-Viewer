// Prints the data.js tables and classifier outputs that plugins/ufv_core.py must mirror.
const { loadDataProcessor } = require('../js/load');

const DP = loadDataProcessor();
const AF_INPUTS = [null, 0, 5e-5, 1e-4, 5e-3, 0.01, 0.2];
const CV_INPUTS = [['reviewed by expert panel'], ['practice guideline'], ['criteria provided, conflicting classifications'],
    ['criteria provided, conflicting interpretations'], ['criteria provided, single submitter'],
    ['criteria provided, multiple submitters, no conflicts'], ['no assertion criteria provided'],
    ['no classification provided'], ['no assertion provided'], ['something unexpected'], [],
    ['criteria provided, single submitter', 'reviewed by expert panel']];
const HGVSP_INPUTS = ['p.Arg273His', 'p.Arg213Ter', 'p.Arg273=', 'p.His283GlnfsTer54', 'p.Glu326del', 'p.Arg282_Arg283insGly',
    'p.Ter394CysextTer9', 'p.Pro390Pro', 'p.Met1?', 'p.Xyz5Ala', null];
const GNOMAD_TEXT_INPUTS = [
    { ac: 3, an: 1461874, af: 3 / 1461874, hom: 0, exomeAc: 3, genomeAc: 0 }, { ac: 0, an: 0, af: null, hom: 0, exomeAc: 0, genomeAc: 0 },
    { ac: 0, an: 152000, af: 0, hom: 0, exomeAc: 0, genomeAc: 0 }, { ac: 18, an: 1613942, af: 18 / 1613942, hom: 1, exomeAc: 15, genomeAc: 3 },
    { ac: 500000, an: 1000000, af: 0.5, hom: 120000, exomeAc: 400000, genomeAc: 100000 }];
const CONF_INPUTS = [];
for (const plddt of [null, 54, 69.9, 70, 85]) for (const src of ['AlphaFold', 'alphafold', 'predicted', 'PDB', 'custom']) CONF_INPUTS.push([plddt, src]);
const colors = cats => Object.fromEntries(Object.entries(cats).map(([k, v]) => [k, v.color]));

console.log(JSON.stringify({
    AF_CATEGORIES: colors(DP.AF_CATEGORIES),
    SUBST_CATEGORIES: colors(DP.SUBST_CATEGORIES),
    CLINVAR_CATEGORIES: colors(DP.CLINVAR_CATEGORIES),
    classifiers: { classifyAf: AF_INPUTS.map(x => [x, DP._classifyAf(x)]),
        clinvarStars: CV_INPUTS.map(x => [x, DP._clinvarStars(x)]),
        gnomadHgvsp: HGVSP_INPUTS.map(x => [x, DP._parseHgvsp(x)]),
        gnomadText: GNOMAD_TEXT_INPUTS.map(x => [x, DP.gnomadText({ gnomad: x })]),
        isLowConfidence: CONF_INPUTS.map(x => [x, DP.isLowConfidence(x[0], x[1])]) },
    PLDDT_FADE_DEFAULT: DP.PLDDT_FADE_DEFAULT, GNOMAD_MIN_AGREEMENT: DP.GNOMAD_MIN_AGREEMENT, GNOMAD_STATUS_TEXT: DP.GNOMAD_STATUS_TEXT,
}));
