// Prints the data.js tables and classifier outputs that plugins/ufv_core.py must mirror.
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadHeatmap } = require('../js/load');

const DP = loadDataProcessor();
const HM = loadHeatmap();
const PAE_FX = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'P04637_pae_50.json'), 'utf8'));
const PAE_BETWEEN_INPUTS = [[PAE_FX, 3, 40], [PAE_FX, 40, 3], [PAE_FX, 1, 1], [PAE_FX, 15, 20], [PAE_FX, 0, 5], [PAE_FX, 5, 51], [PAE_FX, 50, 50], [null, 1, 2], [PAE_FX, 1.5, 2]];
const PAE_UNIT_INPUTS = [0, 7.5, 15, 22, 30, 31.75, 45, -1, null, NaN];
const RAMP_INPUTS = [0, 0.05, 0.25, 0.5, 0.731, 0.999, 1, 1.5, -0.2].map(t => [DP.PAE_RAMP, t]).concat([[['#000000', '#ffffff'], 0.5], [['#102030'], 0.7]]);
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
// MaveDB: fixed inputs from the 200-row fixture slices (TP53 00000068-b-1 / BRCA1 exon 2 00000097-a-1)
const fxRead = f => fs.readFileSync(path.join(__dirname, '..', 'fixtures', f), 'utf8');
const maveRows = f => fxRead(f).split('\n').slice(1).filter(Boolean).map(l => l.split(',')).filter(c => c[3] !== 'NA')
    .map(c => ({ hgvsPro: c[3], score: Number.isFinite(parseFloat(c[4])) ? parseFloat(c[4]) : null }));
const R68 = maveRows('mavedb_00000068-b-1_scores_200.csv'), R97 = maveRows('mavedb_00000097-a-1_scores_200.csv');
const SEQ_TP53 = JSON.parse(fxRead('P04637_variation_slice.json')).sequence, SEQ_BRCA1 = fxRead('P38398_sequence.txt').trim();
const CAL68 = JSON.parse(fxRead('mavedb_00000068-b-1_info.json')).scoreCalibrations;
const CAL_REVERSED = [{ title: 'synthetic', primary: true, functionalClassifications: [
    { functionalClassification: 'normal', range: [0.5, null] }, { functionalClassification: 'abnormal', range: [null, -0.2] }] }];
const NOISY = [{ hgvsPro: 'p.Arg273His', score: 2 }, { hgvsPro: 'p.Arg273Trp', score: null }, { hgvsPro: 'p.[Arg273His;Ala276Val]', score: 9 },
    { hgvsPro: 'p.Arg273=', score: 7 }, { hgvsPro: 'p.Arg273Ter', score: 8 }, { hgvsPro: 'p.Arg273Ala', score: 4 }, { hgvsPro: 'p.Lys10Glu', score: 4 }];
const MAVE_OFFSET_INPUTS = [[R68, SEQ_TP53], [R97, SEQ_BRCA1], [R68, SEQ_BRCA1], [[], SEQ_TP53], [NOISY, SEQ_TP53]];
const DMS_SUMMARY_INPUTS = [[R68, 0, CAL68], [R68, 0, null], [R97, 0, []], [R97, 3, null], [R68, 0, CAL_REVERSED], [NOISY, 0, null]];
// provenance header: [uid, entries] (scrambled order, null versions, a later date on a null-version source, empty)
const PE = (source, version, retrieved) => ({ source, version, retrieved, url: '' });
const PROV_INPUTS = [
    ['P04637', [PE('gnomAD', 'gnomad_r4', '2026-11-13'), PE('PDBe/SIFTS', null, '2026-11-14'), PE('UniProt', '2026_04', '2026-11-12'),
        PE('AlphaFold DB', 'v6', '2026-11-14'), PE('RCSB', null, '2026-11-14'), PE('EBI variation', null, '2026-11-10')]],
    ['P38398', [PE('MaveDB', 'urn:mavedb:00000097-a-1', '2026-01-02'), PE('UniProt', '2026_04', '2026-01-01'), PE('ClinVar (NCBI)', null, '2025-12-31'),
        PE('ProtVar', null, '2026-01-02'), PE('AlphaFill', null, '2026-01-03')]],
    ['P04637', [PE('gnomAD', 'gnomad_r4', '2026-11-13'), PE('UniProt', '2026_04', '2026-11-12'), PE('AlphaFold DB', 'v6', '2026-11-14'),
        PE('MaveDB', 'urn:mavedb:00000068-b-1', '2026-11-14')], ['UniProt', 'AlphaFold DB']],
    ['P04637', [PE('gnomAD', 'gnomad_r4', '2026-11-13'), PE('UniProt', '2026_04', '2026-11-12')], ['UniProt']],
    ['P04637', [PE('gnomAD', 'gnomad_r4', '2026-11-13'), PE('UniProt', '2026_04', '2026-11-12')], []],
    ['P04637', [PE('UniProt', '2026_04', '2026-11-12')], ['AlphaFold DB']],
    ['P04637', [PE('UniProt', '2026_04', '2026-11-12')], null],
    ['P04637', [PE('RCSB', null, '2026-05-05')]], ['P04637', []], ['Q9Y6K9-2', [PE('UniProt', '2026_04', '2026-11-14'), PE('AlphaMissense', null, '2026-11-14')]]];
const USED_INPUTS = [0, 1].flatMap(a => [0, 1].flatMap(g => [0, 1].flatMap(d => [0, 1].map(f => [!!a, !!g, !!d, !!f]))));
const colors = cats => Object.fromEntries(Object.entries(cats).map(([k, v]) => [k, v.color]));

console.log(JSON.stringify({
    AF_CATEGORIES: colors(DP.AF_CATEGORIES),
    SUBST_CATEGORIES: colors(DP.SUBST_CATEGORIES),
    CLINVAR_CATEGORIES: colors(DP.CLINVAR_CATEGORIES),
    classifiers: { classifyAf: AF_INPUTS.map(x => [x, DP._classifyAf(x)]),
        clinvarStars: CV_INPUTS.map(x => [x, DP._clinvarStars(x)]),
        gnomadHgvsp: HGVSP_INPUTS.map(x => [x, DP._parseHgvsp(x)]),
        gnomadText: GNOMAD_TEXT_INPUTS.map(x => [x, DP.gnomadText({ gnomad: x })]),
        isLowConfidence: CONF_INPUTS.map(x => [x, DP.isLowConfidence(x[0], x[1])]),
        paeBetween: PAE_BETWEEN_INPUTS.map(x => [x, DP.paeBetween(...x)]),
        paeUnit: PAE_UNIT_INPUTS.map(x => [x, DP.paeUnit(x)]),
        rampRgb: RAMP_INPUTS.map(x => [x, HM.rampRgb(...x)]),
        maveOffset: MAVE_OFFSET_INPUTS.map(x => [x, DP.maveOffset(...x)]),
        dmsSummary: DMS_SUMMARY_INPUTS.map(x => [x, DP.dmsSummary(...x, HM.rampRgb)]),
        provenanceHeader: PROV_INPUTS.map(x => [x, DP.provenanceHeader(...x)]),
        provenanceUsed: USED_INPUTS.map(x => [x, DP.provenanceUsed(...x)]) },
    PLDDT_FADE_DEFAULT: DP.PLDDT_FADE_DEFAULT, PAE_UNCERTAIN_DEFAULT: DP.PAE_UNCERTAIN_DEFAULT, PAE_RAMP: DP.PAE_RAMP, PAE_RAMP_MAX: DP.PAE_RAMP_MAX, GNOMAD_MIN_AGREEMENT: DP.GNOMAD_MIN_AGREEMENT, GNOMAD_STATUS_TEXT: DP.GNOMAD_STATUS_TEXT,
    DMS_RAMP: DP.DMS_RAMP, DMS_MIN_AGREEMENT: DP.DMS_MIN_AGREEMENT, DMS_UNCALIBRATED_LABEL: DP.DMS_UNCALIBRATED_LABEL, DMS_CALIBRATED_LABEL: DP.DMS_CALIBRATED_LABEL,
    TOOL_VERSION: DP.TOOL_VERSION, PROVENANCE_SOURCES: DP.PROVENANCE_SOURCES,
}));
