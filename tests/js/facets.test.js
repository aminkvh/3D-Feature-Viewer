// Share-link filters (cons: src: dis: dms: ...), the facetsToQuery <-> queryToFacets round trip incl. EMPTY sets, the dms: facet,
// and the CSV provenance header after a gnomAD merge (regression: modal.js looked for v.gnomadCounts, mergeGnomad writes v.gnomad).
// Core side: tests/py/test_facets.py (the same QUERY_CASES table, evaluated by core.ann_search).
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadShare } = require('./load');

const DP = loadDataProcessor();
const S = loadShare();
const keys = o => Object.keys(o);
const ALL = { af: new Set(keys(DP.AF_CATEGORIES)), sub: new Set(keys(DP.SUBST_CATEGORIES)), cv: new Set(keys(DP.CLINVAR_CATEGORIES)),
    cons: new Set(keys(DP.CONSEQUENCE_CATEGORIES)), src: new Set(keys(DP.PROVENANCE_CATEGORIES)) };

// [facet sets, canonical query]. A full set / null = no term; an EMPTY set = nothing shown (cv: 'nil', since cv:none = Not in ClinVar).
const QUERY_CASES = [
    [{ cv: new Set() }, 'cv:nil'],
    [{ cons: new Set() }, 'cons:none'],
    [{ src: new Set() }, 'src:none'],
    [{ af: new Set() }, 'af:none'],
    [{ sub: new Set() }, 'sub:none'],
    [{ dis: new Set() }, 'dis:none'],
    [{ cv: new Set(['Not in ClinVar']) }, 'cv:none'],
    [{ cv: new Set(['4★ practice guideline', '3★ expert panel', '2★ multiple submitters']) }, 'cv:2+'],
    [{ cons: new Set(['Likely pathogenic or pathogenic']) }, 'cons:pathogenic'],
    [{ cons: new Set(['Likely pathogenic or pathogenic', 'Predicted deleterious']) }, 'cons:pathogenic|deleterious'],
    [{ src: new Set(['ClinVar / ClinGen', 'Population (gnomAD/ExAC/TOPMed)']) }, 'src:clinvar|population'],
    [{ dis: new Set(['Colorectal cancer', 'Li-Fraumeni syndrome']) }, 'dis:"Colorectal cancer"|"Li-Fraumeni syndrome"'],
    [{ dms: { band: 'abnormal' } }, 'dms:abnormal'],
    [{ dms: { op: '>=', n: -1.5 } }, 'dms:>=-1.5'],
    [{ cons: new Set(['Likely benign or benign']), src: new Set(['UniProt reviewed']), plddt: { op: '<', n: 70 }, dms: { op: '<', n: 0.5 } },
        'cons:benign src:uniprot plddt:<70 dms:<0.5'],
    [{ af: ALL.af, sub: ALL.sub, cv: ALL.cv, cons: ALL.cons, src: ALL.src, dis: null, plddt: null, dms: null }, ''],
];
// the table the Python test reads too: one line per case (query only), kept in sync by the assertion below
const TABLE = path.join(__dirname, '..', 'fixtures', 'facet_queries.json');
const queries = QUERY_CASES.map(c => c[1]);
if (process.env.UFV_WRITE_FIXTURES) fs.writeFileSync(TABLE, JSON.stringify(queries, null, 1) + '\n');
assert.deepStrictEqual(JSON.parse(fs.readFileSync(TABLE, 'utf8')), queries, 'tests/fixtures/facet_queries.json must list the JS cases (UFV_WRITE_FIXTURES=1 rewrites it)');

QUERY_CASES.forEach(([sets, query]) => {
    assert.strictEqual(S.facetsToQuery(sets, DP), query, 'facetsToQuery ' + query);
    // and back: the query parses to the same sets (dis: lower-cased, as core matches it case-insensitively)
    const f = S.queryToFacets(query, DP);
    assert.deepStrictEqual(f.ignored, [], query);
    const again = { af: f.af, sub: f.sub, cv: f.cv, cons: f.cons, src: f.src, dis: f.dis, plddt: f.plddt, dms: f.dms };
    assert.strictEqual(S.facetsToQuery(again, DP).toLowerCase(), query.toLowerCase(), 'round trip ' + query);
});
// the Minor #1 case: all ClinVar star rows unticked is NOT "Not in ClinVar"
assert.notStrictEqual(S.facetsToQuery({ cv: new Set() }, DP), 'cv:none');
assert.strictEqual(S.queryToFacets('cv:nil', DP).cv.size, 0);
assert.deepStrictEqual([...S.queryToFacets('cv:none', DP).cv], ['Not in ClinVar']);
// aliases / prefixes the core accepts
assert.deepStrictEqual([...S.queryToFacets('cons:path src:reviewed', DP).cons], ['Likely pathogenic or pathogenic']);
assert.deepStrictEqual([...S.queryToFacets('cons:vus', DP).cons], ['Uncertain significance']);
assert.deepStrictEqual([...S.queryToFacets('src:large', DP).src].sort(), ['Cancer somatic (COSMIC/TCGA)', 'Other large-scale studies', 'Population (gnomAD/ExAC/TOPMed)']);
assert.deepStrictEqual(S.queryToFacets('dis:"Li-Fraumeni syndrome"|OMIM:151623', DP).dis, ['li-fraumeni syndrome', 'omim:151623']);
// terms with no browser filter are reported, never dropped silently; a second dis: / dms: term cannot be one set
assert.deepStrictEqual(S.queryToFacets('pos:100-200 dis:a dis:b dms:abnormal dms:<1 plddt:foo', DP).ignored, ['pos:100-200', 'dis:b', 'dms:<1', 'plddt:foo']);
assert.deepStrictEqual(Array.from(S.CONS_TOKENS), ['pathogenic', 'deleterious', 'benign', 'uncertain']);
assert.deepStrictEqual(keys(DP.CONSEQUENCE_CATEGORIES).length, S.CONS_TOKENS.length);
assert.deepStrictEqual(keys(DP.PROVENANCE_CATEGORIES).length, S.SRC_TOKENS.length);
// a whole state with filters survives encode / decode
const st = { v: 1, acc: 'P04637', layers: ['var'], query: 'cons:pathogenic src:clinvar dis:"Li-Fraumeni syndrome" dms:abnormal' };
assert.strictEqual(S.decode(S.encode(st)).query, st.query);

// ---- dms: facet (data.js parseDmsFacet / dmsFacetMatch / dmsFacetNote) ----------------------------------------------------
assert.deepStrictEqual(DP.DMS_FACET_BANDS, ['abnormal', 'normal', 'intermediate']);
assert.deepStrictEqual(DP.parseDmsFacet('dms:abnormal'), { band: 'abnormal' });
assert.deepStrictEqual(DP.parseDmsFacet('DMS:Normal'), { band: 'normal' });
assert.deepStrictEqual(DP.parseDmsFacet('dms:>=-1.5'), { op: '>=', n: -1.5 });
assert.deepStrictEqual(DP.parseDmsFacet('<0'), { op: '<', n: 0 });
['dms:foo', 'dms:', '', 'dms:<x', 'dms:~1'].forEach(t => assert.strictEqual(DP.parseDmsFacet(t), null, t));
const agg = (bands) => ({ byPos: new Map([[10, { median: -2.0 }], [11, { median: -0.5 }], [12, { median: 0.2 }], [13, { median: 5.0 }]]), bands });
const LOW = { normal: [-0.3, null], abnormal: [null, -1.2] }, HIGH = { normal: [null, 1.0], abnormal: [2.0, null] }, NONE = { normal: null, abnormal: null };
const m = (t, a, p, e) => DP.dmsFacetMatch(DP.parseDmsFacet(t), a, p, e === undefined ? p : e);
assert.deepStrictEqual([10, 11, 12, 13].map(p => m('dms:abnormal', agg(LOW), p)), [true, false, false, false]);
assert.deepStrictEqual([10, 11, 12, 13].map(p => m('dms:normal', agg(LOW), p)), [false, false, true, true]);
assert.deepStrictEqual([10, 11, 12, 13].map(p => m('dms:intermediate', agg(LOW), p)), [false, true, false, false]);
assert.deepStrictEqual([10, 11, 12, 13].map(p => m('dms:abnormal', agg(HIGH), p)), [false, false, false, true]);
assert.deepStrictEqual([10, 11, 12, 13].map(p => m('dms:<0', agg(NONE), p)), [true, true, false, false]);   // numeric works without calibration
assert.strictEqual(m('dms:abnormal', agg(NONE), 10), false);                                                // bands need a calibrated set
assert.strictEqual(m('dms:<0', null, 10), false);                                                           // no layer: nothing matches
assert.strictEqual(m('dms:normal', agg(LOW), 10, 13), true, 'a row matches when any residue in it does');
assert.strictEqual(m('dms:<0', agg(LOW), 20, 30), false, 'unscored residues never match');
assert.strictEqual(DP.dmsFacetNote(DP.parseDmsFacet('dms:abnormal'), null), 'dms: needs an applied MaveDB score set');
assert.ok(/calibrated/.test(DP.dmsFacetNote(DP.parseDmsFacet('dms:abnormal'), agg(NONE))));
assert.strictEqual(DP.dmsFacetNote(DP.parseDmsFacet('dms:<0'), agg(NONE)), '');
const fx = p => fs.readFileSync(path.join(__dirname, '..', 'fixtures', p), 'utf8');

// ---- CSV provenance header after a gnomAD merge (regression for Important #1) ------------------------------------------------
const variation = JSON.parse(fx('P04637_variation_slice.json'));
const envelope = JSON.parse(fx('TP53_gnomad_r4_slice.json'));
const variants = DP.extractVariants(variation, null).concat([{ position: 273, wildType: 'R', mutant: 'H' }, { position: 175, wildType: 'R', mutant: 'H' }]);
assert.strictEqual(DP.hasGnomadCounts(variants), false);
const gn = { version: 'gnomad_r4', variants: envelope.data.gene.variants.filter(v => v.transcript_id === envelope.data.gene.canonical_transcript_id) };
const out = DP.mergeGnomad(variants, gn, variation.sequence);
assert.strictEqual(out.status, 'ok');
assert.strictEqual(DP.hasGnomadCounts(variants), true, 'merged counts are v.gnomad (not v.gnomadCounts)');
assert.strictEqual(variants.some(v => v.gnomadCounts), false, 'the old check could never see a JS merge');
const E = (source, version, retrieved) => ({ source, version, retrieved, url: '' });
const entries = [E('UniProt', '2026_04', '2026-11-12'), E('gnomAD', 'gnomad_r4', '2026-11-13'), E('MaveDB', 'urn:mavedb:00000068-b-1', '2026-11-13')];
assert.strictEqual(DP.provenanceHeader('P04637', entries, DP.provenanceUsed(false, DP.hasGnomadCounts(variants), false, false)),
    '# 3D Feature Viewer 2.3.3 | P04637 | UniProt 2026_04 | gnomAD gnomad_r4 | retrieved 2026-11-13');
assert.strictEqual(DP.provenanceHeader('P04637', entries, DP.provenanceUsed(false, DP.hasGnomadCounts(DP.extractVariants(variation, null)), false, false)),
    '# 3D Feature Viewer 2.3.3 | P04637 | UniProt 2026_04 | retrieved 2026-11-12');

// Sidebar row counts count only the variants the window can show: with a disease list, a variant without one of
// those diseases is never drawn, so it must not inflate e.g. "3* expert panel (48)" when ticking it shows 14.
const vs = [{ diseases: ['LFS'], cvBin: '3★ expert panel' }, { diseases: ['__other__'], cvBin: '3★ expert panel' }, { diseases: [], cvBin: '3★ expert panel' }, { diseases: ['ADCC', 'LFS'], cvBin: 'Not in ClinVar' }];
assert.deepStrictEqual(DP.variantsInDiseases(vs, ['LFS', 'ADCC']), [vs[0], vs[3]]);
assert.strictEqual(DP.variantsInDiseases(vs, null), vs, 'no disease list: every variant counts');
assert.strictEqual(DP.variantsInDiseases(vs, []), vs);
assert.strictEqual(DP.getCategorySummary(DP.variantsInDiseases(vs, ['LFS']), 'cvBin', DP.CLINVAR_CATEGORIES)['3★ expert panel'].count, 1);
const modalSrc = fs.readFileSync(path.join(__dirname, '..', '..', 'modal.js'), 'utf8');
assert.ok(/fillFilterList\(ax\.list, DataProcessor\.getCategorySummary\(countable, dim, ax\.cats\)/.test(modalSrc), 'sidebar counts use the countable variants');
console.log('facets.test.js OK');
