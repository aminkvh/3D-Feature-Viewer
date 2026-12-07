// Data provenance: registry (one entry per source, latest retrieved), header line, fetch-site recording, export helper.
// Core side: tests/py/test_provenance.py (same header strings; shared fixture in tests/parity/dump_js.js).
const assert = require('assert');
const { loadDataProcessor, loadApi, loadExport } = require('./load');
const DP = loadDataProcessor();
const Api = loadApi();
const Ex = loadExport();
const P = Api.provenance;

const E = (source, version, retrieved, url = '') => ({ source, version, retrieved, url });
const HAND = [E('gnomAD', 'gnomad_r4', '2026-11-13'), E('PDBe/SIFTS', null, '2026-11-14'), E('UniProt', '2026_04', '2026-11-12'),
    E('AlphaFold DB', 'v6', '2026-11-14'), E('RCSB', null, '2026-11-14'), E('EBI variation', null, '2026-11-10')];
const EXPECTED = '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | EBI variation (no version; retrieved 2026-11-10) | AlphaFold DB v6 | gnomAD gnomad_r4 | PDBe/SIFTS (no version; retrieved 2026-11-14) | RCSB (no version; retrieved 2026-11-14) | retrieved 2026-11-14';

(async () => {
    // header: exact string, canonical order; a source without a version is listed with its retrieved date (2.3.1); latest date last
    assert.strictEqual(DP.TOOL_VERSION, '2.3.4');
    assert.strictEqual(DP.provenanceHeader('P04637', HAND), EXPECTED);
    assert.deepStrictEqual(DP.PROVENANCE_SOURCES, ['UniProt', 'EBI variation', 'AlphaFold DB', 'AlphaMissense', 'ProtVar', 'gnomAD', 'MaveDB',
        'ClinVar (NCBI)', 'PDBe/SIFTS', 'RCSB', 'AlphaFill', '3D-Beacons', 'PDBe-KB', 'Open Targets', 'PubChem']);
    assert.strictEqual(DP.provenanceHeader('P04637', [E('MaveDB', 'urn:mavedb:00000068-b-1', '2026-01-02'), E('UniProt', '2026_04', '2026-01-01')]),
        '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | MaveDB urn:mavedb:00000068-b-1 | retrieved 2026-01-02');
    assert.strictEqual(DP.provenanceHeader('P04637', [E('RCSB', null, '2026-05-05')]), '# 3D Feature Viewer 2.3.4 | P04637 | RCSB (no version; retrieved 2026-05-05) | retrieved 2026-05-05');
    assert.strictEqual(DP.provenanceHeader('P04637', []), '# 3D Feature Viewer 2.3.4 | P04637');
    // always exactly one line: CR/LF/tab in a network-supplied version collapse to one space (core: test_header_is_one_line)
    assert.strictEqual(DP.provenanceHeader('P04637', [E('UniProt', '2026_04\r\nposition,x', '2026-01-01'), E('MaveDB', 'a\tb', '2026-01-01')]),
        '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 position,x | MaveDB a b | retrieved 2026-01-01');

    // `used`: only the sources whose data is in the export, whatever else was fetched
    assert.strictEqual(DP.provenanceHeader('P04637', HAND, ['UniProt', 'AlphaFold DB']), '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | AlphaFold DB v6 | retrieved 2026-11-14');
    assert.strictEqual(DP.provenanceHeader('P04637', HAND, ['UniProt']), '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | retrieved 2026-11-12');
    assert.strictEqual(DP.provenanceHeader('P04637', HAND, []), '# 3D Feature Viewer 2.3.4 | P04637');
    assert.deepStrictEqual(DP.provenanceUsed(false, false, false, false), ['UniProt', 'EBI variation']);
    assert.deepStrictEqual(DP.provenanceUsed(true, true, true, true).sort(), ['AlphaFold DB', 'AlphaMissense', 'EBI variation', 'MaveDB', 'UniProt', 'gnomAD']);

    // registry: a source fetched twice keeps ONE entry with the latest retrieved date (and keeps a known version)
    P.reset();
    let day = '2026-11-13';
    P._hooks.today = () => day;
    P.record('P04637', 'UniProt', '2026_04', 'https://rest.uniprot.org/uniprotkb/P04637.json');
    day = '2026-11-14';
    P.record('P04637', 'UniProt', null, 'https://rest.uniprot.org/uniprotkb/P04637.json');
    const rows = P.list('P04637');
    assert.strictEqual(rows.length, 1);
    assert.deepStrictEqual(rows[0], { source: 'UniProt', version: '2026_04', retrieved: '2026-11-14', url: 'https://rest.uniprot.org/uniprotkb/P04637.json' });
    day = '2026-11-01';                                                           // an older date never replaces a later one
    P.record('P04637', 'UniProt', null, 'u');
    assert.strictEqual(P.list('P04637')[0].retrieved, '2026-11-14');
    day = '2026-11-14';
    P.record('P04637', 'UniProt', '2026_05', 'u');
    assert.strictEqual(P.list('P04637')[0].version, '2026_05');                 // a newer known version replaces it
    P.record('P04637', 'nonsense', '1', 'u');                                    // unknown source: ignored
    assert.strictEqual(P.list('P04637').length, 1);
    assert.deepStrictEqual(P.list('Q00000'), []);
    // list() is in canonical order, regardless of recording order
    P.record('P04637', 'gnomAD', 'gnomad_r4', 'g'); P.record('P04637', 'RCSB', null, 'r'); P.record('P04637', 'AlphaFold DB', 'v6', 'a');
    assert.deepStrictEqual(P.list('P04637').map(r => r.source), ['UniProt', 'AlphaFold DB', 'gnomAD', 'RCSB']);
    assert.strictEqual(Api.provenanceHeader('p04637'), '# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_05 | AlphaFold DB v6 | gnomAD gnomad_r4 | RCSB (no version; retrieved 2026-11-14) | retrieved 2026-11-14');

    // fetch sites (fake network; X-UniProt-Release is read from the response header)
    P.reset(); P._hooks.today = () => '2026-11-14';
    const hdr = h => ({ get: k => h[String(k).toLowerCase()] ?? null });
    const json = (body, h = {}) => ({ ok: true, status: 200, headers: hdr(h), json: async () => body, text: async () => JSON.stringify(body) });
    const none = { ok: false, status: 404, headers: hdr({}), json: async () => null, text: async () => '' };
    let withRelease = true;
    global.fetch = async url => {
        if (/rest\.uniprot\.org\/uniprotkb\/P04637\.json/.test(url)) return json({ sequence: { value: 'MEEPQ' }, genes: [{ geneName: { value: 'TP53' } }] }, withRelease ? { 'x-uniprot-release': '2026_04' } : {});
        if (/proteins\/api\/variation/.test(url)) return json({ sequence: 'MEEPQ', features: [] });
        if (/proteins\/api\/features/.test(url)) return json({ sequence: 'MEEPQ', features: [] });
        if (/aa-substitutions\.csv/.test(url)) return { ok: true, status: 200, headers: hdr({}), text: async () => 'protein_variant,am_pathogenicity,am_class\nM1A,0.5,ambiguous\n' };
        if (/api\/prediction\/P04637/.test(url)) return json([{ pdbUrl: 'https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb', latestVersion: 6 }]);
        if (/predicted_aligned_error_v6/.test(url)) return json([{ predicted_aligned_error: [[0, 1], [1, 0]] }]);
        if (/gnomad\.broadinstitute\.org/.test(url)) return json({ data: { gene: { canonical_transcript_id: 'T', variants: [] } } });
        if (/api\.mavedb\.org.*scores/.test(url)) return { ok: true, status: 200, headers: hdr({}), text: async () => 'accession,hgvs_pro,score\nx,p.Arg273His,1.5\n' };
        return none;
    };
    await Api.loadFeatureData('P04637');
    const by = Object.fromEntries(P.list('P04637').map(r => [r.source, r]));
    assert.strictEqual(by['UniProt'].version, '2026_04');
    assert.strictEqual(by['UniProt'].retrieved, '2026-11-14');
    assert.ok(/rest\.uniprot\.org\/uniprotkb\/P04637/.test(by['UniProt'].url));
    assert.strictEqual(by['EBI variation'].version, null);
    assert.strictEqual(by['AlphaMissense'].version, null);
    P.reset(); withRelease = false;                                              // header hidden (CORS): version stays null, nothing invented
    await Api.loadFeatureData('P04637');
    assert.strictEqual(P.list('P04637').find(r => r.source === 'UniProt').version, null);
    P.reset();
    await Api.getPrimaryStructure('P04637', 393);
    assert.strictEqual(P.list('P04637').find(r => r.source === 'AlphaFold DB').version, 'v6');
    await Api.getPaeMatrix('P04637', 6);
    assert.strictEqual(P.list('P04637').find(r => r.source === 'AlphaFold DB').version, 'v6');   // PAE does not blank the model version
    // gnomAD / MaveDB: fetching records nothing; only a successful merge / an applied layer does
    Api._gnomadHooks.reset(); Api._gnomadHooks.sleep = async () => {};
    const gres = await Api.getGnomadCounts('TP53');
    Api._maveHooks.reset();
    await Api.getMaveScores('urn:mavedb:00000068-b-1');
    assert.ok(!P.list('P04637').some(r => r.source === 'gnomAD' || r.source === 'MaveDB'), 'fetch alone records nothing');
    P.noteGnomadMerge('P04637', 'transcript_mismatch', gres.version);
    assert.ok(!P.list('P04637').some(r => r.source === 'gnomAD'), 'mismatch: no gnomAD entry');
    P.noteGnomadMerge('P04637', 'ok', gres.version);
    assert.strictEqual(P.list('P04637').find(r => r.source === 'gnomAD').version, 'gnomad_r4');
    P.noteDmsApplied('P04637', 'urn:mavedb:00000068-b-1');
    assert.strictEqual(P.list('P04637').find(r => r.source === 'MaveDB').version, 'urn:mavedb:00000068-b-1');
    const used = DP.provenanceUsed(true, true, true, true);
    assert.strictEqual(Api.provenanceHeader('P04637', used), '# 3D Feature Viewer 2.3.4 | P04637 | AlphaFold DB v6 | gnomAD gnomad_r4 | MaveDB urn:mavedb:00000068-b-1 | retrieved 2026-11-14');
    // ensureAlphaFoldVersion: resolves the version from the prediction lookup when the model was never loaded in this session
    P.reset();
    assert.strictEqual(await Api.ensureAlphaFoldVersion('P04637'), 'v6');
    assert.strictEqual(Api.provenanceHeader('P04637', ['UniProt', 'AlphaFold DB']), '# 3D Feature Viewer 2.3.4 | P04637 | AlphaFold DB v6 | retrieved 2026-11-14');

    // export helper: the header is line 1, the table follows unchanged
    assert.strictEqual(Ex.withHeader('# h', 'a,b\n1,2'), '# h\na,b\n1,2');
    console.log('provenance.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
