// Prints the data.js tables and classifier outputs that plugins/ufv_core.py must mirror.
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadHeatmap, loadShare, loadApi } = require('../js/load');

const DP = loadDataProcessor();
const HM = loadHeatmap();
const SH = loadShare();
const API = loadApi();
const PAE_FX = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'P04637_pae_50.json'), 'utf8'));
const PAE_BETWEEN_INPUTS = [[PAE_FX, 3, 40], [PAE_FX, 40, 3], [PAE_FX, 1, 1], [PAE_FX, 15, 20], [PAE_FX, 0, 5], [PAE_FX, 5, 51], [PAE_FX, 50, 50], [null, 1, 2], [PAE_FX, 1.5, 2]];
const AM_UNIT_INPUTS = [0, 0.1, 0.3399, 0.34, 0.3401, 0.779, 0.78, 0.45, 0.564, 0.5641, 0.8, 1, 1.5, -1, null, NaN];
const AM_SEQ = 'MKRASQ';
const AM_MAP_OBJ = { M1A: 0.2, K2R: 0.1, R3H: 0.91, R3A: 0.5, A4A: 0.7, S5W: 0.9999, Q6L: 0.333, K2A: 0.3401 };
const AM_SHA_INPUTS = [[AM_MAP_OBJ, AM_SEQ], [{}, AM_SEQ], [AM_MAP_OBJ, '']];
const amSha = (o, seq) => {
    const m = DP.amMatrix(new Map(Object.entries(o)), seq).matrix, b = Buffer.alloc(m.length * 4);
    m.forEach((v, k) => { if (Number.isNaN(v)) b.writeUInt32LE(0x7fc00000, 4 * k); else b.writeFloatLE(v, 4 * k); });
    return require('crypto').createHash('sha256').update(b).digest('hex');
};
const AM_OV_VARS = [{ position: 3, mutant: 'H', consequenceColor: '#d55e00' }, { position: 3, mutant: 'H', consequenceColor: '#111111' }, { position: 1, mutant: 'M', consequenceColor: '#222222' },
    { position: 9, mutant: 'A', consequenceColor: '#333333' }, { position: 2, mutant: 'R', consequenceColor: '' }, { position: 5, mutant: '*' },
    { position: 1, mutant: 'DE', consequenceColor: '#444444' }, { position: 4, mutant: 'AC', consequenceColor: '#555555' }, { position: 6, mutant: 'VW', consequenceColor: '#666666' }];
const AM_CELL_INPUTS = [[6, 2, AM_SEQ], [14, 2, AM_SEQ], [0, 6, AM_SEQ], [20, 0, AM_SEQ], [-1, 0, AM_SEQ], [1.5, 0, AM_SEQ]];
const PAE_UNIT_INPUTS = [0, 7.5, 15, 22, 30, 31.75, 45, -1, null, NaN];
// PAE domains: [pae, cutoff, minSize] (null = default) on the 60 x 60 fixture, the tie-heavy matrix and the 50-residue P04637 slice
const PD_FIX = (() => { const n = 60, blk = i => (i < 25 ? 1 : i < 50 ? 2 : 3), data = [];
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) data.push(blk(i) === 3 || blk(j) === 3 ? 20 : blk(i) === blk(j) ? 2 : 25);
    return { n, data }; })();
const PD_TIES = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'pae_domains_ties_72.json'), 'utf8'));
const PAE_DOMAIN_INPUTS = [[PD_FIX, null, null], [PD_FIX, 26, null], [PD_FIX, null, 30], [PD_TIES, null, null], [PD_TIES, 3, 1], [PD_TIES, 4.5, 5],
    [PD_TIES, 8, 10], [PAE_FX, null, null], [PAE_FX, 15, 5], [PAE_FX, 2, 1], [{ n: 0, data: [] }, null, null], [null, null, null]];
const PD_LABELS = [[0, 0, 1, 1, 1, 0, 2, 2, 1, 1, 0], [], [0, 0, 0], [1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13]];
const PD_FEATS = [{ position: 1, endPosition: 4, type: 'Domain', description: 'Alpha (domain)' }, { position: 7, endPosition: 7, type: 'Domain', description: 'Beta' },
    { position: 20, endPosition: 30, type: 'Domain', description: 'Far (domain)' }, { position: 3, endPosition: 9, type: 'Region', description: 'Disordered' },
    { position: 5, endPosition: 5, type: 'Domain', description: 'Domain' }, { position: 9, endPosition: 12, type: 'Domain', description: 'Alpha (domain)' }];
const RAMP_INPUTS = [0, 0.05, 0.25, 0.5, 0.731, 0.999, 1, 1.5, -0.2].map(t => [DP.PAE_RAMP, t]).concat([[['#000000', '#ffffff'], 0.5], [['#102030'], 0.7]]);
// dms: facet: [text, [[pos, median]] | null (no layer), bands, pos, end] - parse + match (data.js parseDmsFacet / dmsFacetMatch)
const DMSF_BY = [[10, -2.0], [11, -0.5], [12, 0.2], [13, 5.0]];
const DMSF_LOW = { normal: [-0.3, null], abnormal: [null, -1.2] };        // abnormal below normal
const DMSF_HIGH = { normal: [null, 1.0], abnormal: [2.0, null] };         // abnormal above normal
const DMSF_NONE = { normal: null, abnormal: null };
const DMS_FACET_INPUTS = [].concat(...['dms:abnormal', 'dms:normal', 'dms:intermediate', 'DMS:Abnormal', 'abnormal', 'dms:<0', 'dms:<=-0.5', 'dms:>0.2', 'dms:>=0.2', '>=-1', 'dms:foo', 'dms:', '<x']
    .map(t => [[t, DMSF_BY, DMSF_LOW, 10, 13], [t, DMSF_BY, DMSF_HIGH, 12, 12], [t, DMSF_BY, DMSF_NONE, 11, 11], [t, null, DMSF_LOW, 10, 10], [t, DMSF_BY, DMSF_LOW, 20, 30], [t, DMSF_BY, DMSF_HIGH, 13, 13]]));
const dmsFacetProbe = (t, by, bands, pos, end) => {
    const f = DP.parseDmsFacet(t);
    const agg = by ? { byPos: new Map(by.map(([p, m]) => [p, { median: m }])), bands } : null;
    return [f ? (f.band ? ['band', f.band] : [f.op, f.n]) : null, DP.dmsFacetMatch(f, agg, pos, end)];
};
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
for (const plddt of [null, 54, 69.9, 70, 85]) for (const src of ['AlphaFold', 'alphafold', 'predicted', 'ProtVar-complex', 'PDB', 'custom']) CONF_INPUTS.push([plddt, src]);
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
// shareable state: the URL (or the refusal message) for dicts a link / file / front end could hold
const ST_BASE = { v: 1, acc: 'P04637' };
const ST_FX = { v: 1, acc: 'P04637', isoform: null, structure: { source: 'AlphaFold', id: 'AF-P04637' }, color: 'dms', layers: ['var'],
    query: 'cv:2+', focus: 273, nearby: 5, pocketQ: 0.1, confidenceFade: 70, mavedb: 'urn:mavedb:00000068-b-1' };
const STATE_INPUTS = [ST_FX, ST_BASE, { acc: 'P04637', v: 1, focus: 273, color: 'dms', layers: ['var'], query: 'cv:2+', mavedb: 'urn:mavedb:00000068-b-1' },
    { v: 1, acc: 'P38398', isoform: 'P38398-2', structure: { source: 'PDB', id: '1TUP_A', chains: ['A', 'B'] }, color: 'clinvar',
        layers: ['site', 'ptm', 'var', 'dom'], query: 'af:rare|ultrarare sub:stop plddt:<70', focus: 1, nearby: 3.5, pocketQ: 0.4, confidenceFade: false },
    { v: 1, acc: 'Q9Y6K9', structure: { source: 'ProtVar-complex', id: 'PVC-1' }, color: 'alphaMissense', layers: ['kb', 'prt', 'lig', 'mutag'], confidenceFade: 0, nearby: 15, pocketQ: 0.01 },
    { v: 1, acc: 'A0A024R161', layers: ['var', 'bogus', 'ptm', 'var'], color: 'rainbow', unknownKey: { a: 1 }, nearby: 7.123456, pocketQ: 0.123456, confidenceFade: 55.5 },
    { v: 1, acc: 'P04637', pocketQ: 0.03125 }, { v: 1, acc: 'P04637', nearby: 3.03125 }, { v: 1, acc: 'P04637', confidenceFade: 1.005 },
    { v: 1, acc: 'P04637', confidenceFade: 2.675 }, { v: 1, acc: 'P04637', confidenceFade: 0.5 }, { v: 1, acc: 'P04637', confidenceFade: 1.5 },
    { v: 1, acc: 'P04637', confidenceFade: 2.5 }, { v: 1, acc: 'P04637', confidenceFade: 0.00005 }, { v: 1, acc: 'P04637', confidenceFade: 0.00015 },
    { v: 1, acc: 'P04637', confidenceFade: 0.00025 }, { v: 1, acc: 'P04637', pocketQ: 0.01 + 0.00005 }, { v: 2.5, acc: 'P04637' }, { v: 'x', acc: 'P04637' },
    { v: -3, acc: 'P04637' }, { v: 1, acc: 'P04637', mavedb: 'urn:mavedb:٠٠٠٠٠٠٠١-a-1' },
    { v: 1, acc: 'P04637', query: '  dis:"Li-Fraumeni syndrome" cv:3+  ' },
    { v: 1, acc: 'P04637', color: 'hotspots', hotspotPred: true }, { v: 1, acc: 'P04637', hotspotPred: false },
    { v: 1, acc: 'P04637', hotspotPred: 'yes' }, { v: 1, acc: 'P04637', hotspotPred: 1 }, { v: 1, acc: 'P04637', hotspotPred: null },
    { v: 1, acc: 'P04637', color: 'prism', pocketBasis: 'raw' }, { v: 1, acc: 'P04637', pocketBasis: 'burial' }, { v: 1, acc: 'P04637', pocketBasis: null },
    { v: 1, acc: 'P04637', pocketBasis: 'RAW' }, { v: 1, acc: 'P04637', pocketBasis: 'loess' }, { v: 1, acc: 'P04637', pocketBasis: 1 },
    { v: 2, acc: 'P04637' }, { acc: 'P04637' }, { v: 1 }, { v: 1, acc: 'p04637' }, { v: 1, acc: 'not-an-acc' },
    { v: 1, acc: 'P04637', focus: 0 }, { v: 1, acc: 'P04637', focus: 1.5 }, { v: 1, acc: 'P04637', focus: 100001 },
    { v: 1, acc: 'P04637', nearby: 2 }, { v: 1, acc: 'P04637', pocketQ: 0.5 }, { v: 1, acc: 'P04637', confidenceFade: true },
    { v: 1, acc: 'P04637', confidenceFade: 100.5 }, { v: 1, acc: 'P04637', mavedb: 'urn:mavedb:bad' },
    { v: 1, acc: 'P04637', query: 'caf\u00e9' }, { v: 1, acc: 'P04637', query: 'x'.repeat(201) },
    { v: 1, acc: 'P04637', layers: 'var' }, { v: 1, acc: 'P04637', layers: [1] }, { v: 1, acc: 'P04637', color: 5 },
    { v: 1, acc: 'P04637', structure: { source: 'Mystery', id: 'x' } }, { v: 1, acc: 'P04637', structure: { source: 'PDB', id: 'a b' } },
    { v: 1, acc: 'P04637', structure: { source: 'PDB', id: '1TUP', chains: ['ABCDE'] } }, { v: 1, acc: 'P04637', structure: 'AF' },
    { v: 1, acc: 'P04637', isoform: 'P38398-2' }, { v: 1, acc: 'P04637', isoform: 'P04637-1234' }, [1, 2], 'text', null];
const stateUrl = x => { try { return SH.url(x, () => {}); } catch (e) { return 'ERR:' + e.message; } };
// ClinVar link-outs: the recorded live esummary (R175H), an older-shape record, a germline-over-older record, an empty record, bad input
const CV_SUM = JSON.parse(fxRead('clinvar_esummary_12374.json'));
const CV_OLD = { result: { uids: ['7'], 7: { uid: '7', accession: 'VCV000000007', accession_version: 'VCV000000007.2', clinical_significance: { last_evaluated: '2017/02/09 00:00',
    review_status: 'criteria provided, single submitter', trait_set: [{ trait_name: 'A' }, { trait_name: 'B' }, { trait_name: 'A' }] } } } };
const CV_BOTH = JSON.parse(JSON.stringify(CV_OLD)); CV_BOTH.result[7].germline_classification = { last_evaluated: '2025-01-02', review_status: 'practice guideline', trait_set: [{ trait_name: 'G' }] };
const CV_NONE = { result: { uids: ['9'], 9: { uid: '9', accession: 'VCV000000009' } } };
const CV_SUMMARY_INPUTS = [[CV_SUM, 'RCV000013173', null], [CV_SUM, 'RCV000131301', '12374'], [CV_OLD, 'RCV000000007', null], [CV_BOTH, 'RCV000000007', '7'], [CV_NONE, 'RCV000000009', null],
    [{ result: { uids: [] } }, 'RCV000000001', null], [null, 'RCV000000001', null], [CV_OLD, 'RCV000000007', '99']];
const CV_IDS_INPUTS = [{}, { xrefs: [] }, { xrefs: [{ name: 'ClinVar', id: 'RCV000000001' }, { name: 'ClinVar', id: 'RCV000000001' }, { name: 'clinvar', id: 'RCV000000002' },
    { name: 'ClinVar', id: 'VCV000000009' }, { name: 'ClinVar', id: 'junk' }, { name: 'ClinGen', id: 'RCV000000003' }] }, { xrefs: [{ name: 'ClinVar' }] }];
const CV_TEXT_INPUTS = [[DP.clinvarSummary(CV_SUM, 'RCV000013173'), 3], [DP.clinvarSummary(CV_SUM, 'RCV000013173'), null], [DP.clinvarSummary(CV_SUM, 'RCV000013173'), 2],
    [DP.clinvarSummary(CV_SUM, 'RCV000013173'), 0], [DP.clinvarSummary(CV_OLD, 'RCV000000007'), 1], [DP.clinvarSummary(CV_OLD, 'RCV000000007'), 4], [DP.clinvarSummary(CV_NONE, 'RCV000000009'), 1],
    [DP.clinvarSummary(CV_NONE, 'RCV000000009'), null]];
const USED_INPUTS = [0, 1].flatMap(a => [0, 1].flatMap(g => [0, 1].flatMap(d => [0, 1].map(f => [!!a, !!g, !!d, !!f]))));
// ProtVar predicted complexes: the recorded live rows (trimmed), a synthetic set (low-confidence subgroup, duplicates, junk), empty / bad input
const PV_ROWS = JSON.parse(fxRead('protvar_interaction_P04637_175_trim.json'));
const PV_GENES = DP.protvarParseGenes(fxRead('protvar_genes_P04637_partners.tsv'));
const PV_SYNTH = PV_ROWS.concat([{ a: 'P04637', b: 'Q00001', pdockq: 0.2299 }, { a: 'Q00002', b: 'P04637', pdockq: 0.23 }, { a: 'P04637', b: 'Q00003', pdockq: 0.1 },
    { a: 'P04637', b: 'P61964', pdockq: 0.9 }, { a: 'P61964', b: 'P04637', pdockq: 0.2 }, { a: 'P04637', b: 'Q00004', pdockq: 'x' }, { a: 'P04637', b: 'bad acc', pdockq: 0.5 },
    { a: 'Q1', b: 'Q2', pdockq: 0.5 }, null, {}, { a: 'P04637', b: 'P04637', pdockq: 0.125 }, { a: 'p04637', b: 'q00005', pdockq: 0.675 }]);
const PV_COMPLEX_INPUTS = [['P04637', PV_ROWS, PV_GENES], ['P04637', PV_SYNTH, PV_GENES], ['P04637', PV_SYNTH, {}], ['P04637', [], PV_GENES], ['P04637', null, PV_GENES], ['P04637', PV_ROWS, null], ['Q92843', PV_ROWS, PV_GENES]];
const pvRows = (uid, rows, genes) => DP.protvarComplexes(uid, rows, genes).map(c => [c.key, c.label, c.pdockq, c.lowConfidence, c.partner.acc, c.partner.gene, c.chains.A, c.chains.B, c.ourChain, c.partnerChain, c.url]);
const PV_VARS = n => Array.from({ length: n }, (_, i) => ({ position: i + 1, consequence: 'Pathogenic' }));
const PV_POS_INPUTS = [[], [{ position: 30, consequence: 'Pathogenic' }, { position: 6, consequence: 'Likely pathogenic' }, { position: 6, consequence: 'Pathogenic' }, { position: 9, consequence: 'Benign' }],
    PV_VARS(100), PV_VARS(5), PV_VARS(6), PV_VARS(7), PV_VARS(37), [{ position: 5, consequence: 'Benign' }, { position: 2, consequence: 'Uncertain significance' }, { position: 0, consequence: 'Pathogenic' }],
    [{ position: 1, consequence: 'Predicted deleterious' }, { position: 1.5, consequence: 'Pathogenic' }, null], null];
const PV_POS_MAX = [[[{ position: 6, consequence: 'Pathogenic' }, { position: 1022, consequence: 'Pathogenic' }, { position: 393, consequence: 'Pathogenic' }], null, 393],
    [[{ position: 6, consequence: 'Pathogenic' }, { position: 1022, consequence: 'Pathogenic' }], null, 0], [[{ position: 500, consequence: 'Pathogenic' }], null, 393], [PV_VARS(100), 3, 50]];
const PV_RES_ENTRY = DP.protvarComplexes('P04637', PV_ROWS, PV_GENES)[0];
const PV_RES_INPUTS = [[PV_RES_ENTRY, 'B', 10], [PV_RES_ENTRY, 'A', 175], [PV_RES_ENTRY, 'C', 10], [PV_RES_ENTRY, 'B', 0], [PV_RES_ENTRY, 'B', 1.5], [PV_RES_ENTRY, 'B', null], [null, 'A', 1]];
const PV_GENE_INPUTS = [fxRead('protvar_genes_P04637_partners.tsv'), '', null, 'Entry\tGene Names (primary)\nQ1\tA B\nQ2\t\nQ3\nq4\tGENE4;GENE5\r\n'];
// sequence strip: [seqLen, covered, ptm, var, shown, nearby, selected, faded, whole]
const SEQ_MARK_INPUTS = [[5, [1, 2, 3], [2], [3], [1], [5], 3, [2], false], [3, null, [], [], [], [], null, [], false], [3, [1], [], [], [], [], null, [], true],
    [0, [1], [1], [1], [1], [1], 1, [1], false], [2, [1], [0, 9], [-1], [3], [99], 7, [5], false], [4, [], [1, 2], [2, 3], [2], [4], 4, [1, 4], false],
    [3, [1, 2, 3], [1, 1], [], [3], [], 1, [], false], [4, [2, 3], [], [], [], [], 0, [], false]];
// UniProt variation features -> consequence label / clinical flag (2.3.1: pathogenic + benign submissions = uncertain)
const sig = (...ts) => ts.map(type => ({ type }));
const CONS_INPUTS = [
    { clinicalSignificances: sig('Pathogenic') }, { clinicalSignificances: sig('Likely pathogenic') },
    { clinicalSignificances: sig('Benign') }, { clinicalSignificances: sig('Likely benign', 'Benign') },
    { clinicalSignificances: sig('Pathogenic', 'Benign') }, { clinicalSignificances: sig('Likely pathogenic', 'Likely benign') },
    { clinicalSignificances: sig('Pathogenic', 'Uncertain significance') }, { clinicalSignificances: sig('Conflicting interpretations of pathogenicity') },
    { clinicalSignificances: sig('Pathogenic/Likely pathogenic') }, { clinicalSignificances: sig('Benign/Likely benign', 'Uncertain significance') },
    { clinicalSignificances: sig('Uncertain significance') }, { clinicalSignificances: sig('Variant of uncertain significance') },
    { clinicalSignificances: [] }, {},
    { predictions: [{ predictionValType: 'deleterious', predAlgorithmNameType: 'SIFT' }] },
    { predictions: [{ predictionValType: 'probably damaging' }] }, { predictions: [{ predictionValType: 'tolerated' }] },
    { clinicalSignificances: sig('Benign'), predictions: [{ predictionValType: 'deleterious' }] },
    { clinicalSignificances: sig('risk factor') }, { clinicalSignificances: sig('drug response'), predictions: [{ predictionValType: 'damaging' }] },
];
// 2.3.1 failure log: source names of request URLs and the one-line failure text
const SOURCE_URL_INPUTS = ['https://rest.uniprot.org/uniprotkb/P04637.json', 'https://www.ebi.ac.uk/proteins/api/variation/P04637',
    'https://www.ebi.ac.uk/proteins/api/features/P04637', 'https://www.ebi.ac.uk/proteins/api/proteomics-ptm/P04637',
    'https://alphafold.ebi.ac.uk/api/prediction/P04637', 'https://alphafold.ebi.ac.uk/files/AF-P04637-F1-aa-substitutions.csv',
    'https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/P04637.json', 'https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligand_sites/P04637',
    'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P04637', 'https://www.ebi.ac.uk/ProtVar/api/score/P04637/273',
    'https://api.platform.opentargets.org/api/v4/graphql', 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/X/cids/JSON',
    'https://files.rcsb.org/download/1TUP.cif', 'https://gnomad.broadinstitute.org/api', 'https://example.org/x'];
const FAIL_TEXT_INPUTS = [[], [{ source: 'A', kind: 'timeout' }], [{ source: 'EBI variation', kind: 'timeout' }, { source: 'B', kind: 'network' }, { source: 'C', kind: 'http 503' }]];
const SEQ_COLOUR_INPUTS = ['#0053d6', '#ffdb13', 'rgb(49,54,149)', 'rgb(247,247,247)', '#000000', '#ffffff', '#FFDB13', 'rgb( 215 , 48 , 39 )', '#7b1fa2', '#eceff1'];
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
        paeDomains: PAE_DOMAIN_INPUTS.map(x => [x, Array.from(DP.paeDomains(x[0], { cutoff: x[1] ?? undefined, minSize: x[2] ?? undefined }))]),
        paeDomainLegend: PD_LABELS.map(l => [[l, PD_FEATS], DP.paeDomainLegend(l, PD_FEATS)]),
        paeDomainColour: [1, 2, 12, 13, 25].map(x => [x, DP.paeDomainColour(x)]),
        dmsFacet: DMS_FACET_INPUTS.map(x => [x, dmsFacetProbe(...x)]),
        amUnit: AM_UNIT_INPUTS.map(x => [x, DP.amUnit(x)]),
        amClass: AM_UNIT_INPUTS.map(x => [x, DP.amClass(x)]),
        amClassKey: AM_UNIT_INPUTS.map(x => [x, DP.amClassKey(x)]),
        amBandColor: AM_UNIT_INPUTS.map(x => [x, DP.amBandColor(x)]),
        amMatrixSha: AM_SHA_INPUTS.map(x => [x, amSha(...x)]),
        amOverlay: [[AM_OV_VARS, AM_SEQ]].map(x => [x, DP.amOverlay(...x)]),
        amCell: AM_CELL_INPUTS.map(x => [x, DP.amCell(...x)]),
        rampRgb: RAMP_INPUTS.map(x => [x, HM.rampRgb(...x)]),
        maveOffset: MAVE_OFFSET_INPUTS.map(x => [x, DP.maveOffset(...x)]),
        dmsSummary: DMS_SUMMARY_INPUTS.map(x => [x, DP.dmsSummary(...x, HM.rampRgb)]),
        provenanceHeader: PROV_INPUTS.map(x => [x, DP.provenanceHeader(...x)]),
        provenanceUsed: USED_INPUTS.map(x => [x, DP.provenanceUsed(...x)]),
        clinvarIds: CV_IDS_INPUTS.map(x => [x, DP.clinvarIds(x)]),
        clinvarSummary: CV_SUMMARY_INPUTS.map(x => [x, DP.clinvarSummary(...x)]),
        clinvarDetailText: CV_TEXT_INPUTS.map(x => [x, DP.clinvarDetailText(...x)]),
        protvarComplexes: PV_COMPLEX_INPUTS.map(x => [x, pvRows(...x)]),
        protvarPositions: PV_POS_INPUTS.map(x => [[x, null, null], DP.protvarQueryPositions(x)]).concat(PV_POS_MAX.map(x => [x, DP.protvarQueryPositions(...x)])),
        protvarGenes: PV_GENE_INPUTS.map(x => [x, DP.protvarParseGenes(x)]),
        protvarResidue: PV_RES_INPUTS.map(x => [x, (r => (r ? [r.acc, r.pos] : null))(DP.protvarResidueAccession(...x))]),
        stateUrl: STATE_INPUTS.map(x => [x, stateUrl(x)]),
        seqMarks: SEQ_MARK_INPUTS.map(x => [x, DP.seqMarks(...x)]),
        seqTextColour: SEQ_COLOUR_INPUTS.map(x => [x, DP.seqTextColour(x)]),
        classifyConsequence: CONS_INPUTS.map(x => [x, DP._classifyConsequence(x)]),
        hasClinicalCall: CONS_INPUTS.map(x => [x, DP._hasClinicalCall(x)]),
        sourceOf: SOURCE_URL_INPUTS.map(x => [x, API.sourceOf(x)]),
        failureText: FAIL_TEXT_INPUTS.map(x => [x, API.failureText(x)]) },
    STATE_LAYERS: SH.LAYERS, STATE_SOURCES: SH.SOURCES, STATE_COLOURS: SH.COLOURS, STATE_MAX_PAYLOAD: SH.MAX_PAYLOAD,
    STATE_NEARBY_RANGE: SH.NEARBY_RANGE, STATE_POCKETQ_RANGE: SH.POCKETQ_RANGE, STATE_POCKET_BASES: SH.POCKET_BASES, ANN_AF_TOKENS: SH.AF_TOKENS, ANN_SUB_TOKENS: SH.SUB_TOKENS, ANN_CV_TOKENS: SH.CV_TOKENS, ANN_CONS_TOKENS: SH.CONS_TOKENS, ANN_SRC_TOKENS: SH.SRC_TOKENS, DMS_FACET_BANDS: DP.DMS_FACET_BANDS,
    PLDDT_FADE_DEFAULT: DP.PLDDT_FADE_DEFAULT, PAE_UNCERTAIN_DEFAULT: DP.PAE_UNCERTAIN_DEFAULT, PAE_RAMP: DP.PAE_RAMP, PAE_RAMP_MAX: DP.PAE_RAMP_MAX,
    PAE_DOMAIN_CUTOFF: DP.PAE_DOMAIN_CUTOFF, PAE_DOMAIN_MIN_SIZE: DP.PAE_DOMAIN_MIN_SIZE, PAE_DOMAIN_WINDOW_THRESHOLD: DP.PAE_DOMAIN_WINDOW_THRESHOLD,
    PAE_DOMAIN_WINDOW: DP.PAE_DOMAIN_WINDOW, PAE_DOMAIN_NOTE: DP.PAE_DOMAIN_NOTE, PAE_DOMAIN_PALETTE: DP.PAE_DOMAIN_PALETTE,
    PAE_DOMAIN_UNASSIGNED: DP.PAE_DOMAIN_UNASSIGNED, PAE_DOMAIN_LEGEND_TYPES: DP.PAE_DOMAIN_LEGEND_TYPES,
    AM_BENIGN_MAX: DP.AM_BENIGN_MAX, AM_PATH_MIN: DP.AM_PATH_MIN, AM_HIGH_MIN: DP.AM_HIGH_MIN, AM_BAND_COLORS: DP.AM_BAND_COLORS, AM_ROWS: DP.AM_ROWS, AM_RAMP: DP.AM_RAMP, AM_NAN_COLOR: DP.AM_NAN_COLOR,
    AM_CELL_W: DP.AM_CELL_W, AM_CELL_H: DP.AM_CELL_H, AM_MAX_COLS: DP.AM_MAX_COLS, GNOMAD_MIN_AGREEMENT: DP.GNOMAD_MIN_AGREEMENT, GNOMAD_STATUS_TEXT: DP.GNOMAD_STATUS_TEXT,
    BFACTOR_RAMP: DP.BFACTOR_RAMP, BFACTOR_MAX: DP.BFACTOR_MAX, SEQ_MARK_COLOURS: DP.SEQ_MARK_COLOURS,
    DMS_RAMP: DP.DMS_RAMP, DMS_MIN_AGREEMENT: DP.DMS_MIN_AGREEMENT, DMS_UNCALIBRATED_LABEL: DP.DMS_UNCALIBRATED_LABEL, DMS_CALIBRATED_LABEL: DP.DMS_CALIBRATED_LABEL,
    PROTVAR_PDOCKQ_MIN: DP.PROTVAR_PDOCKQ_MIN, PROTVAR_QUERY_POSITIONS: DP.PROTVAR_QUERY_POSITIONS, PROTVAR_MIN_GAP_MS: DP.PROTVAR_MIN_GAP_MS, PROTVAR_FAIL_TTL_MS: DP.PROTVAR_FAIL_TTL_MS,
    PROTVAR_TIMEOUT_MS: DP.PROTVAR_TIMEOUT_MS, PROTVAR_GROUP: DP.PROTVAR_GROUP, PROTVAR_LOW_GROUP: DP.PROTVAR_LOW_GROUP, PROTVAR_BADGE: DP.PROTVAR_BADGE, PROTVAR_PARTNER_END: DP.PROTVAR_PARTNER_END,
    CLINVAR_MIN_GAP_MS: DP.CLINVAR_MIN_GAP_MS, CLINVAR_RETRY_MS: DP.CLINVAR_RETRY_MS, CLINVAR_FAIL_TTL_MS: DP.CLINVAR_FAIL_TTL_MS, CLINVAR_TIMEOUT_MS: DP.CLINVAR_TIMEOUT_MS, CLINVAR_URL: DP.CLINVAR_URL, TOOL_VERSION: DP.TOOL_VERSION, PROVENANCE_SOURCES: DP.PROVENANCE_SOURCES,
}));
