// MaveDB DMS layer: search filter, scores parser, sequence-offset mapping, aggregation, colours.
// Core side: tests/py/test_mavedb.py. Fixtures: 200-row slices of urn:mavedb:00000068-b-1 (TP53) and 00000097-a-1 (BRCA1 exon 2).
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadApi, loadHeatmap, loadExport } = require('./load');
const DP = loadDataProcessor();
const Api = loadApi();
const HM = loadHeatmap();
const fx = path.join(__dirname, '..', 'fixtures');
const read = f => fs.readFileSync(path.join(fx, f), 'utf8');
const TP53_SEQ = JSON.parse(read('P04637_variation_slice.json')).sequence;
const BRCA1_SEQ = read('P38398_sequence.txt').trim();
const search = JSON.parse(read('mavedb_TP53_search.json'));
const info68 = JSON.parse(read('mavedb_00000068-b-1_info.json'));
const csv68 = read('mavedb_00000068-b-1_scores_200.csv');
const csv97 = read('mavedb_00000097-a-1_scores_200.csv');
const URN68 = 'urn:mavedb:00000068-b-1', URN97 = 'urn:mavedb:00000097-a-1';

let calls = [], reply;
global.fetch = async (url, opts) => { calls.push({ url, opts: opts || {} }); return reply(url, opts || {}); };
const okJson = body => ({ ok: true, status: 200, json: async () => body, text: async () => JSON.stringify(body) });
const okText = body => ({ ok: true, status: 200, text: async () => body });
const median = a => { const s = a.slice().sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };

(async () => {
    // ---- search: POST body, host, keep rule (mappedHgncName == gene OR uniprotIdFromMappedMetadata == accession)
    Api._maveHooks.reset();
    reply = () => okJson(search);
    let sets = await Api.searchMaveScoreSets('TP53', 'P04637');
    assert.strictEqual(calls[0].url, 'https://api.mavedb.org/api/v1/score-sets/search');
    assert.strictEqual(calls[0].opts.method, 'POST');
    assert.deepStrictEqual(JSON.parse(calls[0].opts.body), { targets: ['TP53'] });
    const sentGene = search.scoreSets.filter(s => s.targetGenes.some(t => t.mappedHgncName === 'TP53')).map(s => s.urn);
    assert.ok(sentGene.length >= 2 && sentGene.length < search.scoreSets.length, 'fixture has sets to filter out');
    assert.deepStrictEqual(sets.map(s => s.urn).sort(), sentGene.slice().sort());
    sets.forEach(s => { assert.ok(s.title && s.numVariants > 0 && s.license && 'calibrations' in s); });
    assert.strictEqual(sets.find(s => s.urn === 'urn:mavedb:00000068-0-1').license, 'CC0 (Public domain)');
    await Api.searchMaveScoreSets('TP53', 'P04637');
    const nCalls = calls.length;
    await Api.searchMaveScoreSets('TP53', 'P04637');
    assert.strictEqual(calls.length, nCalls, 'second search is a session-cache hit');
    // targets call + paged free-text call: merged, de-duplicated by URN, same keep-filter; a failing text call only loses extras
    {
        const mk = (urn, gene) => ({ urn, title: 't ' + urn, numVariants: 5, license: { longName: 'CC0 (Public domain)', link: 'x' }, targetGenes: [{ mappedHgncName: gene, uniprotIdFromMappedMetadata: null }] });
        const byTargets = [mk('urn:mavedb:00000001-a-1', 'TP53'), mk('urn:mavedb:00000002-a-1', 'TP53')];
        const textPages = [[mk('urn:mavedb:00000002-a-1', 'TP53'), mk('urn:mavedb:00000068-b-1', 'TP53')], [mk('urn:mavedb:00000099-a-1', 'MDM2'), mk('urn:mavedb:00000003-a-1', 'TP53')]];
        const sent = [];
        Api._maveHooks.reset();
        reply = (u, o) => { const b = JSON.parse(o.body); sent.push(b);
            if (b.targets) return okJson({ scoreSets: byTargets, numScoreSets: 2 });
            const pg = textPages[b.offset ? 1 : 0] || []; return okJson({ scoreSets: pg, numScoreSets: 4 }); };
        const got = (await Api.searchMaveScoreSets('TP53', 'P04637')).map(s => s.urn).sort();
        assert.deepStrictEqual(got, ['urn:mavedb:00000001-a-1', 'urn:mavedb:00000002-a-1', 'urn:mavedb:00000003-a-1', 'urn:mavedb:00000068-b-1']);
        assert.deepStrictEqual(sent, [{ targets: ['TP53'] }, { text: 'TP53' }, { text: 'TP53', offset: 2 }]);
        Api._maveHooks.reset();
        reply = (u, o) => JSON.parse(o.body).targets ? okJson({ scoreSets: byTargets, numScoreSets: 2 }) : { ok: false, status: 500, json: async () => ({}) };
        assert.strictEqual((await Api.searchMaveScoreSets('TP53', 'P04637')).length, 2);
    }
    // accession rule: a set whose gene name is not mapped but whose UniProt id matches is kept (only when the accession is given)
    const tweaked = JSON.parse(JSON.stringify(search));
    tweaked.scoreSets.find(s => s.urn === 'urn:mavedb:00001213-a-1').targetGenes[0].uniprotIdFromMappedMetadata = 'P04637';
    Api._maveHooks.reset(); reply = () => okJson(tweaked);
    assert.ok((await Api.searchMaveScoreSets('TP53', 'P04637')).some(s => s.urn === 'urn:mavedb:00001213-a-1'));
    Api._maveHooks.reset();
    assert.ok(!(await Api.searchMaveScoreSets('TP53', '')).some(s => s.urn === 'urn:mavedb:00001213-a-1'));
    // errors come back as {error}, never thrown, and are not cached
    Api._maveHooks.reset(); reply = () => ({ ok: false, status: 500, json: async () => ({}) });
    assert.deepStrictEqual(await Api.searchMaveScoreSets('TP53', 'P04637'), { error: 'network' });
    Api._maveHooks.reset(); reply = () => { throw new Error('offline'); };
    assert.deepStrictEqual(await Api.searchMaveScoreSets('TP53', 'P04637'), { error: 'network' });

    // ---- scores: CSV -> [{hgvsPro, score}]
    Api._maveHooks.reset(); calls = [];
    reply = () => okText(csv68);
    const rows68 = await Api.getMaveScores(URN68);
    assert.strictEqual(calls[0].url, `https://api.mavedb.org/api/v1/score-sets/${URN68}/scores`);
    assert.strictEqual(rows68.length, 200);
    assert.deepStrictEqual(Object.keys(rows68[0]).sort(), ['hgvsPro', 'score']);
    assert.ok(rows68.some(r => r.hgvsPro === 'p.Arg273His' && Math.abs(r.score - 1.0778441621853183) < 1e-12));
    reply = () => okText(csv97);
    const rows97 = await Api.getMaveScores(URN97);
    assert.ok(rows97.length > 150 && rows97.length < 200, 'rows without hgvs_pro are dropped');
    assert.ok(rows97.some(r => r.hgvsPro === 'NP_009225.1:p.Cys27Phe'));
    reply = () => okText('accession,hgvs_pro\nx#1,p.Arg1His\n');       // no score column
    Api._maveHooks.reset();
    assert.deepStrictEqual(await Api.getMaveScores('urn:mavedb:00000000-x-1'), { error: 'format' });
    // set info (calibrations come from the score-set record, not the search)
    Api._maveHooks.reset();
    reply = () => okJson(info68);
    const info = await Api.getMaveScoreSet(URN68);
    assert.strictEqual(info.urn, URN68);
    assert.strictEqual(info.license, 'CC0 (Public domain)');
    assert.ok(Array.isArray(info.calibrations) && info.calibrations.length > 0);
    assert.ok(info.genes.includes('TP53') && info.uniprotIds.includes('P04637'));

    // ---- hgvs parser
    assert.deepStrictEqual(DP.parseMaveHgvs('p.Arg273His'), { wt: 'R', pos: 273, mt: 'H' });
    assert.deepStrictEqual(DP.parseMaveHgvs('NP_009225.1:p.Cys27Phe'), { wt: 'C', pos: 27, mt: 'F' });
    assert.deepStrictEqual(DP.parseMaveHgvs('p.Arg273='), { wt: 'R', pos: 273, mt: '=' });
    assert.deepStrictEqual(DP.parseMaveHgvs('p.Arg273Ter'), { wt: 'R', pos: 273, mt: '*' });
    ['p.[Arg273His;Ala276Val]', 'p.Arg273_Ala276del', 'p.Met1?', 'NA', '', null, 'p.Ter394Cys'].forEach(h => assert.strictEqual(DP.parseMaveHgvs(h), null, String(h)));

    // ---- offset
    const o68 = DP.maveOffset(rows68, TP53_SEQ);
    assert.strictEqual(o68.offset, 0);
    assert.ok(o68.agreement >= 0.95, 'TP53 agreement ' + o68.agreement);
    assert.strictEqual(o68.n, 200);
    // partial construct (BRCA1 exon 2 set; rows without protein change ignored)
    const o97 = DP.maveOffset(rows97, BRCA1_SEQ);
    assert.strictEqual(o97.offset, 0);
    assert.ok(o97.agreement >= 0.95, 'BRCA1 agreement ' + o97.agreement);
    assert.strictEqual(o97.n, rows97.length);
    // a construct numbered from its own residue 1: positions shifted by +100 are mapped back by offset -100
    const shift = (rows, d) => rows.map(r => { const p = DP.parseMaveHgvs(r.hgvsPro); return { hgvsPro: `p.${DP._AA1_TO_3[p.wt]}${p.pos + d}${p.mt === '=' ? '=' : p.mt === '*' ? 'Ter' : DP._AA1_TO_3[p.mt]}`, score: r.score }; });
    const sh = DP.maveOffset(shift(rows97, 100), BRCA1_SEQ);
    assert.strictEqual(sh.offset, -100);
    assert.ok(sh.agreement >= 0.95);
    assert.deepStrictEqual(DP.maveOffset([], TP53_SEQ), { offset: 0, agreement: 0, n: 0 });

    // ---- wrong protein: refused, message names the URN and the agreement, nothing coloured
    const wrong = DP.maveOffset(rows68, BRCA1_SEQ);
    assert.ok(wrong.agreement < 0.95, 'TP53 rows vs BRCA1: ' + wrong.agreement);
    const refused = DP.dmsLayer(URN68, rows68, BRCA1_SEQ, info68.scoreCalibrations);
    assert.strictEqual(refused.ok, false);
    assert.strictEqual(refused.error, 'low_agreement');
    assert.ok(refused.message.includes(URN68) && refused.message.includes((wrong.agreement * 100).toFixed(1) + '%'), refused.message);
    assert.ok(!('agg' in refused));
    assert.strictEqual(DP.DMS_MIN_AGREEMENT, 0.95);

    // ---- aggregation: position 273 = median of the missense rows (no '=' and no 'Ter')
    const agg = DP.aggregateDms(rows68, 0, info68.scoreCalibrations);
    const hand = csv68.split('\n').filter(l => /p\.Arg273[A-Z][a-z]{2}$/.test(l.split(',')[3] || '') && !/Ter$/.test(l.split(',')[3])).map(l => parseFloat(l.split(',')[4]));
    assert.strictEqual(hand.length, 19);                              // 21 rows: minus '=' and 'Ter'
    const p273 = agg.byPos.get(273);
    assert.strictEqual(p273.median, median(hand));
    assert.strictEqual(p273.min, Math.min(...hand));
    assert.strictEqual(p273.max, Math.max(...hand));
    assert.strictEqual(p273.n, 19);
    assert.strictEqual(agg.bySub.get('273:H'), 1.0778441621853183);
    assert.ok(![...agg.bySub.keys()].some(k => /:[*=]$/.test(k)));
    // multi-mutants, NaN / null scores and non-parsable rows are skipped
    const noisy = [{ hgvsPro: 'p.Arg273His', score: 2 }, { hgvsPro: 'p.Arg273Trp', score: NaN }, { hgvsPro: 'p.Arg273Gly', score: null },
        { hgvsPro: 'p.[Arg273His;Ala276Val]', score: 9 }, { hgvsPro: 'p.Arg273=', score: 7 }, { hgvsPro: 'p.Arg273Ter', score: 8 }, { hgvsPro: 'p.Arg273Ala', score: 4 }];
    const na = DP.aggregateDms(noisy, 0, null).byPos.get(273);
    assert.deepStrictEqual([na.median, na.min, na.max, na.n], [3, 2, 4, 2]);
    // offset applied: rows numbered +100 land back on the UniProt position
    assert.strictEqual(DP.aggregateDms(shift(rows68, 100), -100, null).byPos.get(273).median, p273.median);

    // ---- bands: the ExCALIBR calibration of the set (non-superseded one with classifications)
    assert.deepStrictEqual(agg.bands, { normal: [null, 0.10230735910464617], abnormal: [0.5039427641373324, null] });
    assert.deepStrictEqual(DP.aggregateDms(rows68, 0, null).bands, { normal: null, abnormal: null });
    assert.deepStrictEqual(DP.aggregateDms(rows68, 0, []).bands, { normal: null, abnormal: null });
    assert.strictEqual(DP.dmsMode(agg.bands), 'calibrated');
    assert.strictEqual(DP.dmsMode({ normal: null, abnormal: null }), 'uncalibrated');
    assert.strictEqual(DP.DMS_UNCALIBRATED_LABEL, 'uncalibrated: higher = ? (see assay)');

    // ---- colours: DMS_RAMP, calibrated (normal = blue, abnormal = red) and uncalibrated (quantile)
    const hex = c => '#' + c.map(x => x.toString(16).padStart(2, '0')).join('');
    const cols = DP.dmsColours(agg, HM.rampRgb);
    assert.strictEqual(cols.get(273), hex(HM.rampRgb(DP.DMS_RAMP, DP.dmsUnits(agg).get(273))));
    assert.ok(DP.dmsUnits(agg).get(273) > 0.75, 'R273 median is abnormal');
    const u0 = DP.dmsUnits(DP.aggregateDms(rows68, 0, null));
    const vals = [...u0.values()];
    assert.ok(Math.min(...vals) < 0.05 && Math.max(...vals) > 0.95, 'quantile units span the ramp');
    // quantile mid-rank: 3 positions -> 1/6, 1/2, 5/6
    const q = DP.dmsUnits(DP.aggregateDms([{ hgvsPro: 'p.Arg1His', score: 1 }, { hgvsPro: 'p.Lys2Glu', score: 5 }, { hgvsPro: 'p.Pro3Ser', score: 9 }], 0, null));
    assert.deepStrictEqual([q.get(1), q.get(2), q.get(3)], [0.5 / 3, 0.5, 2.5 / 3]);
    // layer = accepted: offset, agreement, summary
    const layer = DP.dmsLayer(URN68, rows68, TP53_SEQ, info68.scoreCalibrations);
    assert.strictEqual(layer.ok, true);
    assert.strictEqual(layer.offset, 0);
    assert.strictEqual(layer.mode, 'calibrated');
    assert.ok(layer.agg.byPos.size > 100);
    // per-substitution lookup used by the residue prediction table
    assert.strictEqual(DP.dmsSubScore(layer.agg, 273, 'H'), 1.0778441621853183);
    assert.strictEqual(DP.dmsSubScore(layer.agg, 273, 'R'), null);
    assert.strictEqual(DP.dmsCsvColumn(URN68), 'dms_urn_mavedb_00000068_b_1');
    // CSV: dms_<urn> column = per-position median, 4 decimals; empty where the set has no missense row
    const Ex = loadExport();
    const csv = Ex.buildResidueMatrix(TP53_SEQ, [], {}, [], null, { dms: { urn: URN68, agg: layer.agg } }).split('\n');
    const hdr = csv[0].split(',');
    assert.strictEqual(hdr[hdr.length - 1], 'dms_urn_mavedb_00000068_b_1');
    assert.strictEqual(csv[273].split(',').pop(), layer.agg.byPos.get(273).median.toFixed(4));
    assert.ok(csv.slice(1).some(l => l.endsWith(',')), 'positions without a score are empty');
    assert.ok(!Ex.buildResidueMatrix(TP53_SEQ, [], {}, [], null, {}).split('\n')[0].includes('dms_'));
    console.log('mavedb.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
