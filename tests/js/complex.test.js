// Task 12: ProtVar predicted complexes (data.js protvarComplexes / protvarResidueAccession / protvarQueryPositions / protvarParseGenes,
// api.js getProtvarInteractions / getProtvarComplexes / getProtvarComplexModel). Fixtures are LIVE ProtVar responses (trimmed):
// GET https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/175 and the head of .../P04637/P12273/model.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadApi } = require('./load');

const DP = loadDataProcessor();
const Api = loadApi();
const fx = path.join(__dirname, '..', 'fixtures');
const rows = JSON.parse(fs.readFileSync(path.join(fx, 'protvar_interaction_P04637_175_trim.json'), 'utf8'));
const genesTsv = fs.readFileSync(path.join(fx, 'protvar_genes_P04637_partners.tsv'), 'utf8');
const modelHead = fs.readFileSync(path.join(fx, 'protvar_P04637_P12273_model_head.pdb'), 'utf8');

// ---- constants ----
assert.strictEqual(DP.PROTVAR_PDOCKQ_MIN, 0.23, 'the published pDockQ threshold');
assert.strictEqual(DP.PROTVAR_GROUP, 'Predicted complexes (ProtVar)');
assert.strictEqual(DP.PROTVAR_LOW_GROUP, 'low confidence');

// ---- gene lookup (UniProt TSV) ----
const genes = DP.protvarParseGenes(genesTsv);
assert.strictEqual(genes.P12273, 'PIP');
assert.strictEqual(genes.O75832, 'PSMD10');
assert.strictEqual(genes.P04637, 'TP53');
assert.deepStrictEqual(DP.protvarParseGenes(''), {});
assert.deepStrictEqual(DP.protvarParseGenes(null), {});

// ---- the recorded response parses to >= 1 entry with a numeric pDockQ, sorted by pDockQ descending ----
const cx = DP.protvarComplexes('P04637', rows, genes, 393);
assert.ok(cx.length >= 1);
assert.strictEqual(cx.length, rows.length);
cx.forEach(c => { assert.strictEqual(typeof c.pdockq, 'number'); assert.strictEqual(c.source, 'ProtVar-complex'); });
for (let i = 1; i < cx.length; i++) assert.ok(cx[i - 1].pdockq >= cx[i].pdockq, 'sorted by pDockQ descending');
assert.strictEqual(cx[0].partner.acc, 'P61964');
assert.strictEqual(cx[0].partner.gene, 'WDR5');
assert.strictEqual(cx[0].key, 'protvar:P04637-P61964');
assert.strictEqual(cx[0].id, cx[0].key);
assert.strictEqual(cx[0].label, 'WDR5 (P61964) · pDockQ 0.67 · predicted');
assert.deepStrictEqual(cx[0].chains, { A: 'P04637', B: 'P61964' });
assert.strictEqual(cx[0].url, 'https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/P04637/P61964/model');
// the API lists the pair in either order: our protein is chain A or chain B
const swapped = cx.find(c => c.key === 'protvar:O75832-P04637');
assert.deepStrictEqual(swapped.chains, { A: 'O75832', B: 'P04637' });
assert.strictEqual(swapped.ourChain, 'B');
assert.strictEqual(swapped.partnerChain, 'A');
assert.strictEqual(swapped.partner.acc, 'O75832');
assert.strictEqual(cx[0].ourChain, 'A');
assert.ok(cx.every(c => !c.lowConfidence), 'the live rows are all >= 0.23');

// ---- low confidence (pDockQ < 0.23): a "low confidence" subgroup, listed (not hidden), after the confident ones ----
const synth = rows.concat([
    { a: 'P04637', aresidues: [1], b: 'Q00001', bresidues: [1], pdockq: 0.2299, pdbModel: '' },
    { a: 'Q00002', aresidues: [1], b: 'P04637', bresidues: [1], pdockq: 0.23, pdbModel: '' },
    { a: 'P04637', aresidues: [1], b: 'Q00003', bresidues: [1], pdockq: 0.1, pdbModel: '' },
    { a: 'P04637', aresidues: [1], b: 'P61964', bresidues: [1], pdockq: 0.9, pdbModel: '' },      // duplicate pair: the better model is kept
    { a: 'P61964', aresidues: [1], b: 'P04637', bresidues: [1], pdockq: 0.2, pdbModel: '' },      // same pair, other order, worse: dropped
    { a: 'P04637', b: 'Q00004', pdockq: 'x' }, { a: 'P04637', b: 'bad acc', pdockq: 0.5 }, { a: 'Q1', b: 'Q2', pdockq: 0.5 }, null, {},
]);
const sc = DP.protvarComplexes('P04637', synth, genes, 393);
assert.strictEqual(sc.length, rows.length + 3, 'two bad rows and the duplicates are dropped, the low ones kept');
assert.strictEqual(sc[0].key, 'protvar:P04637-P61964');
assert.strictEqual(sc[0].pdockq, 0.9);
const lowKeys = sc.filter(c => c.lowConfidence).map(c => c.key);
assert.deepStrictEqual(lowKeys, ['protvar:P04637-Q00001', 'protvar:P04637-Q00003']);
const firstLow = sc.findIndex(c => c.lowConfidence);
assert.ok(sc.slice(firstLow).every(c => c.lowConfidence), 'the low-confidence group comes last');
assert.ok(sc.slice(0, firstLow).every(c => !c.lowConfidence));
assert.strictEqual(sc.find(c => c.key === 'protvar:Q00002-P04637').lowConfidence, false, 'pDockQ exactly 0.23 is not low');
assert.deepStrictEqual(sc.slice(firstLow).map(c => c.pdockq), [0.2299, 0.1], 'sorted by pDockQ descending within the low group');
assert.strictEqual(sc.find(c => c.key === 'protvar:P04637-Q00001').label, 'Q00001 · pDockQ 0.23 · predicted · low confidence');
assert.deepStrictEqual(DP.protvarComplexes('P04637', [], genes), []);
assert.deepStrictEqual(DP.protvarComplexes('P04637', null, genes), []);
assert.deepStrictEqual(DP.protvarComplexes('P04637', { not: 'an array' }, genes), []);

// ---- load: identity numbering on both chains; chain B residue 10 is the partner's UniProt position 10 ----
const top = cx[0];
assert.deepStrictEqual(DP.protvarResidueAccession(top, 'B', 10), { acc: 'P61964', pos: 10 });
assert.deepStrictEqual(DP.protvarResidueAccession(top, 'A', 175), { acc: 'P04637', pos: 175 });
assert.deepStrictEqual(DP.protvarResidueAccession(swapped, 'A', 10), { acc: 'O75832', pos: 10 });
assert.deepStrictEqual(DP.protvarResidueAccession(swapped, 'B', 175), { acc: 'P04637', pos: 175 });
assert.strictEqual(DP.protvarResidueAccession(top, 'C', 10), null);
assert.strictEqual(DP.protvarResidueAccession(top, 'B', 0), null);
// the partner-chain machinery of the viewer (loadPartnerAnnotations / loadPartnerClassified) reads structure.partners
assert.strictEqual(top.partners.length, 1);
const pm = top.partners[0];
assert.deepStrictEqual([pm.accession, pm.chainId, pm.uniprotStart, pm.startAuthor], ['P61964', 'B', 1, 1]);
assert.strictEqual(pm.startAuthor + (10 - pm.uniprotStart), 10, 'identity: UniProt position 10 -> chain B residue 10');
assert.deepStrictEqual([top.chainId, top.chainIds, top.pdbId], ['A', ['A'], null]);
assert.deepStrictEqual(top.mappedRanges, [{ uniprotStart: 1, uniprotEnd: 393, pdbStart: 1, pdbEnd: 393, chainId: 'A' }]);
assert.deepStrictEqual([swapped.chainId, swapped.partners[0].chainId, swapped.partners[0].accession], ['B', 'A', 'O75832']);
assert.strictEqual(top.format, 'pdb');

// ---- the recorded model: chain A then chain B (the API order of the pair), B-factors are pLDDT (0-100) ----
const atoms = modelHead.split('\n').filter(l => l.startsWith('ATOM'));
assert.deepStrictEqual([...new Set(atoms.map(l => l[21]))], ['A', 'B']);
atoms.forEach(l => { const b = parseFloat(l.slice(60, 66)); assert.ok(b >= 0 && b <= 100); });

// ---- pLDDT fade applies (B-factor = pLDDT); experimental sources never fade ----
assert.strictEqual(DP.isLowConfidence(55, 'ProtVar-complex'), true);
assert.strictEqual(DP.isLowConfidence(85, 'ProtVar-complex'), false);
assert.strictEqual(DP.isLowConfidence(70, 'protvar-complex'), false);
assert.strictEqual(DP.isLowConfidence(55, 'PDB'), false);

// ---- query positions: the first pathogenic variant, evenly sampled up to PROTVAR_QUERY_POSITIONS, no pathogenic -> any variant ----
const V = (position, consequence) => ({ position, consequence });
assert.strictEqual(DP.PROTVAR_QUERY_POSITIONS, 5);
assert.deepStrictEqual(DP.protvarQueryPositions([V(30, 'Pathogenic'), V(6, 'Likely pathogenic'), V(6, 'Pathogenic'), V(9, 'Benign')]), [6, 30]);
assert.deepStrictEqual(DP.protvarQueryPositions(Array.from({ length: 100 }, (_, i) => V(i + 1, 'Pathogenic'))), [1, 26, 51, 75, 100]);
assert.deepStrictEqual(DP.protvarQueryPositions([V(5, 'Benign'), V(2, 'Uncertain significance')]), [2, 5]);
assert.deepStrictEqual(DP.protvarQueryPositions([]), []);
assert.deepStrictEqual(DP.protvarQueryPositions(null), []);
assert.deepStrictEqual(DP.protvarQueryPositions([V(1, 'Pathogenic'), V(2, 'Pathogenic'), V(3, 'Pathogenic')], 1), [1]);
// positions beyond the sequence length (variants of other isoforms in the feed) are not asked
assert.deepStrictEqual(DP.protvarQueryPositions([V(6, 'Pathogenic'), V(1022, 'Pathogenic'), V(393, 'Pathogenic')], null, 393), [6, 393]);
assert.deepStrictEqual(DP.protvarQueryPositions([V(6, 'Pathogenic'), V(1022, 'Pathogenic')], null, 0), [6, 1022]);
assert.deepStrictEqual(DP.protvarQueryPositions([V(500, 'Pathogenic')], null, 393), []);

// ---- api: request shape, throttle, session cache, errors as results, provenance after success ----
let calls = [], clock = 7000000, sleeps = [], reply;
global.fetch = async (url, opts) => { calls.push({ url: String(url), t: clock }); return reply(String(url)); };
const ok = body => ({ ok: true, status: 200, json: async () => body, text: async () => (typeof body === 'string' ? body : JSON.stringify(body)), headers: { get: () => null } });
Api._protvarHooks.now = () => clock;
Api._protvarHooks.sleep = async ms => { sleeps.push(ms); clock += ms; };
const BASE = 'https://www.ebi.ac.uk/ProtVar/api/prediction/interaction';
const live = url => {
    if (/\/interaction\/P04637\/175$/.test(url)) return ok(rows);
    if (/\/interaction\/P04637\/\d+$/.test(url)) return { ok: false, status: 404 };
    if (/\/model$/.test(url)) return ok(modelHead);
    if (/rest\.uniprot\.org\/uniprotkb\/accessions/.test(url)) return ok(genesTsv);
    throw new Error('unexpected request ' + url);
};

(async () => {
    assert.strictEqual(DP.PROTVAR_MIN_GAP_MS, 300);
    Api.provenance.reset(); Api._protvarHooks.reset();
    reply = live;
    const r = await Api.getProtvarInteractions('P04637', 175);
    assert.strictEqual(calls.length, 1);
    assert.strictEqual(calls[0].url, `${BASE}/P04637/175`);
    assert.strictEqual(r.rows.length, rows.length);
    assert.deepStrictEqual(r.positions, [175]);
    // a position without an interface (HTTP 404) is an empty answer, not an error
    const none = await Api.getProtvarInteractions('P04637', 6);
    assert.deepStrictEqual([none.rows.length, none.error], [0, undefined]);
    assert.ok(calls[1].t - calls[0].t >= 300, 'throttled');
    // cached for the session
    await Api.getProtvarInteractions('P04637', 175);
    assert.strictEqual(calls.length, 2);
    // bad input: no request
    assert.strictEqual((await Api.getProtvarInteractions('nope', 1)).error, 'accession');
    assert.strictEqual((await Api.getProtvarInteractions('P04637', 0)).error, 'position');
    assert.strictEqual((await Api.getProtvarInteractions('P04637', 1.5)).error, 'position');
    assert.strictEqual(calls.length, 2);

    // getProtvarComplexes: positions from the variants, de-duplicated partners, genes in ONE UniProt request, provenance after success
    Api.provenance.reset(); Api._protvarHooks.reset(); calls = [];
    const vars = [V(6, 'Pathogenic'), V(175, 'Pathogenic'), V(300, 'Benign')];
    const res = await Api.getProtvarComplexes('P04637', { variants: vars, sequenceLength: 393 });
    assert.ok(!res.error);
    assert.deepStrictEqual(calls.filter(c => /interaction/.test(c.url) && !/model/.test(c.url)).map(c => c.url), [`${BASE}/P04637/6`, `${BASE}/P04637/175`]);
    assert.strictEqual(calls.filter(c => /rest\.uniprot\.org/.test(c.url)).length, 1);
    assert.strictEqual(res.complexes.length, rows.length);
    assert.strictEqual(res.complexes[0].partner.gene, 'WDR5');
    assert.strictEqual(res.complexes[0].mappedRanges[0].uniprotEnd, 393);
    const prov = Api.provenance.list('P04637').find(p => p.source === 'ProtVar');
    assert.ok(prov && /prediction\/interaction\/P04637\//.test(prov.url), 'recorded after a successful fetch');
    assert.ok(!Api.provenance.list('P61964').length && !Api.provenance.list('ACCESSIONS').length, 'only the viewed protein is recorded');
    const n = calls.length;
    await Api.getProtvarComplexes('P04637', { variants: vars, sequenceLength: 393 });
    assert.strictEqual(calls.length, n, 'cached per session');

    // no variants -> nothing to ask, no request
    Api._protvarHooks.reset(); calls = [];
    const empty = await Api.getProtvarComplexes('P04637', { variants: [] });
    assert.deepStrictEqual([empty.complexes, calls.length], [[], 0]);

    // nothing recorded when nothing was found
    Api.provenance.reset(); Api._protvarHooks.reset(); calls = [];
    const miss = await Api.getProtvarComplexes('P04637', { variants: [V(6, 'Pathogenic')] });
    assert.deepStrictEqual(miss.complexes, []);
    assert.strictEqual(Api.provenance.list('P04637').filter(p => p.source === 'ProtVar').length, 0);

    // a failed gene lookup still lists the complexes (accession as label)
    Api.provenance.reset(); Api._protvarHooks.reset(); calls = [];
    reply = url => (/rest\.uniprot\.org/.test(url) ? { ok: false, status: 500 } : live(url));
    const ng = await Api.getProtvarComplexes('P04637', { variants: [V(175, 'Pathogenic')] });
    assert.strictEqual(ng.complexes.length, rows.length);
    assert.strictEqual(ng.complexes[0].partner.gene, null);
    assert.strictEqual(ng.complexes[0].label, 'P61964 · pDockQ 0.67 · predicted');

    // errors are results, never thrown; a network failure is not asked again for PROTVAR_FAIL_TTL_MS; success afterwards works
    Api._protvarHooks.reset(); calls = [];
    reply = () => { throw new TypeError('offline'); };
    assert.strictEqual((await Api.getProtvarInteractions('P04637', 175)).error, 'network');
    const nFail = calls.length;
    assert.strictEqual((await Api.getProtvarInteractions('P04637', 176)).error, 'network');
    assert.strictEqual((await Api.getProtvarComplexes('P04637', { variants: [V(175, 'Pathogenic')] })).error, 'network');
    assert.strictEqual(calls.length, nFail, 'no request during the negative-cache window');
    clock += DP.PROTVAR_FAIL_TTL_MS + 1;
    reply = live;
    assert.ok(!(await Api.getProtvarInteractions('P04637', 175)).error, 'retried after the window');
    Api._protvarHooks.reset(); calls = [];
    reply = () => ok({ not: 'an array' });
    assert.strictEqual((await Api.getProtvarInteractions('P04637', 175)).error, 'format');

    // a PARTIAL listing (one position answered, a later one failed) is returned but never cached as the complete listing
    Api.provenance.reset(); Api._protvarHooks.reset(); calls = [];
    reply = url => (/\/interaction\/P04637\/300$/.test(url) ? (() => { throw new TypeError('offline'); })() : live(url));
    const pv = [V(175, 'Pathogenic'), V(300, 'Pathogenic')];
    const part = await Api.getProtvarComplexes('P04637', { variants: pv, sequenceLength: 393 });
    assert.strictEqual(part.partial, true);
    assert.strictEqual(part.complexes.length, rows.length, 'the rows that did arrive are listed');
    clock += DP.PROTVAR_FAIL_TTL_MS + 1;
    reply = live;
    const nPart = calls.length;
    const full = await Api.getProtvarComplexes('P04637', { variants: pv, sequenceLength: 393 });
    assert.ok(!full.partial && !full.error);
    assert.ok(calls.length > nPart, 'the partial answer was not cached: ProtVar was asked again');
    const nFull = calls.length;
    await Api.getProtvarComplexes('P04637', { variants: pv, sequenceLength: 393 });
    assert.strictEqual(calls.length, nFull, 'the complete listing is cached');

    // the model: one request to the documented path (NOT the pdbModel field, which omits /prediction), chain check
    Api._protvarHooks.reset(); calls = [];
    reply = live;
    const m = await Api.getProtvarComplexModel('P04637', 'P12273');
    assert.strictEqual(calls.length, 1);
    assert.strictEqual(calls[0].url, `${BASE}/P04637/P12273/model`);
    assert.strictEqual(m.url, calls[0].url);
    assert.strictEqual(m.text, modelHead);
    assert.deepStrictEqual(m.chains, ['A', 'B']);
    assert.strictEqual((await Api.getProtvarComplexModel('P04637', 'x y')).error, 'accession');
    reply = () => ({ ok: false, status: 404 });
    Api._protvarHooks.reset();
    assert.strictEqual((await Api.getProtvarComplexModel('P04637', 'P12273')).error, 'not_found');
    reply = () => ok('<html>not a pdb</html>');
    Api._protvarHooks.reset();
    assert.strictEqual((await Api.getProtvarComplexModel('P04637', 'P12273')).error, 'format');
    console.log('complex.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
