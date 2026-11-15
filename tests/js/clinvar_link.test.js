// Task 11: ClinVar link-outs and on-demand last-evaluated date (data.js clinvarIds / clinvarSummary, api.js getClinvarSummary).
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadApi } = require('./load');

const DP = loadDataProcessor();
const Api = loadApi();
const fx = path.join(__dirname, '..', 'fixtures');
const rd = f => JSON.parse(fs.readFileSync(path.join(fx, f), 'utf8'));
const variation = rd('P04637_variation_slice.json');
const esearch = rd('clinvar_esearch_RCV000013173.json');
const esummary = rd('clinvar_esummary_12374.json');

// ---- clinvarIds: the RCVs of a variant's xrefs (two for S9N and V10F in the slice) ----
const vs = DP.extractVariants(variation, null);
const s9n = vs.find(v => v.position === 9 && v.mutant === 'N');
const v10f = vs.find(v => v.position === 10 && v.mutant === 'F');
assert.deepStrictEqual(DP.clinvarIds(s9n), ['RCV000534258', 'RCV004787847']);
assert.deepStrictEqual(DP.clinvarIds(v10f), ['RCV001243833', 'RCV003294139']);
assert.deepStrictEqual(DP.clinvarIds(vs[0]), []);
assert.deepStrictEqual(DP.clinvarIds({}), []);
assert.deepStrictEqual(DP.clinvarIds({ xrefs: [{ name: 'ClinVar', id: 'RCV000000001' }, { name: 'ClinVar', id: 'RCV000000001' },
    { name: 'clinvar', id: 'RCV000000002' }, { name: 'ClinVar', id: 'VCV000000009' }, { name: 'ClinVar', id: 'junk' }, { name: 'ClinGen', id: 'RCV000000003' }] }),
    ['RCV000000001', 'RCV000000002']);

// ---- clinvarSummary: parsed from the recorded live esummary ----
const sum = DP.clinvarSummary(esummary, 'RCV000013173');
assert.strictEqual(sum.rcv, 'RCV000013173');
assert.strictEqual(sum.vcv, 'VCV000012374');
assert.strictEqual(sum.reviewStatus, 'reviewed by expert panel');
assert.strictEqual(sum.lastEvaluated, '2024-09-06');
assert.strictEqual(sum.condition, 'Li-Fraumeni syndrome');
assert.strictEqual(sum.url, 'https://www.ncbi.nlm.nih.gov/clinvar/RCV000013173/');
assert.strictEqual(sum.stars, 3);
assert.strictEqual(sum.stars, DP._clinvarStars([sum.reviewStatus]));
assert.ok(sum.rcvs.includes('RCV000131301'));
// older records: clinical_significance instead of germline_classification; germline wins when both exist
const old = { result: { uids: ['7'], 7: { uid: '7', accession: 'VCV000000007', clinical_significance: { description: 'Pathogenic', last_evaluated: '2017/02/09 00:00',
    review_status: 'criteria provided, single submitter', trait_set: [{ trait_name: 'A' }, { trait_name: 'B' }, { trait_name: 'A' }] } } } };
const o = DP.clinvarSummary(old, 'RCV000000007');
assert.deepStrictEqual([o.reviewStatus, o.lastEvaluated, o.condition, o.stars], ['criteria provided, single submitter', '2017-02-09', 'A; B', 1]);
const both = JSON.parse(JSON.stringify(old)); both.result[7].germline_classification = { last_evaluated: '2025/01/02 00:00', review_status: 'practice guideline', trait_set: [{ trait_name: 'G' }] };
assert.deepStrictEqual(DP.clinvarSummary(both, 'RCV000000007').lastEvaluated, '2025-01-02');
assert.strictEqual(DP.clinvarSummary(both, 'RCV000000007').stars, 4);
assert.strictEqual(DP.clinvarSummary({ result: { uids: [] } }, 'RCV000000007').error, 'not_found');
assert.strictEqual(DP.clinvarSummary(null, 'RCV000000007').error, 'not_found');
const none = DP.clinvarSummary({ result: { uids: ['9'], 9: { uid: '9', accession: 'VCV000000009' } } }, 'RCV000000009');
assert.deepStrictEqual([none.reviewStatus, none.lastEvaluated, none.condition, none.stars], ['', '', '', null]);

// ---- detail text: both star counts when they differ ----
assert.strictEqual(DP.clinvarDetailText(sum, 3), 'ClinVar now: \u2605\u2605\u2605\u2606 (reviewed by expert panel), last evaluated 2024-09-06, Li-Fraumeni syndrome');
assert.strictEqual(DP.clinvarDetailText(sum, null), DP.clinvarDetailText(sum, 3));
assert.strictEqual(DP.clinvarDetailText(sum, 2), DP.clinvarDetailText(sum, 3) + '; UniProt/EBI: \u2605\u2605\u2606\u2606');
assert.ok(/^ClinVar now: no review status/.test(DP.clinvarDetailText(none, 1)));
assert.strictEqual(sum.variationUrl, 'https://www.ncbi.nlm.nih.gov/clinvar/variation/12374/');
assert.strictEqual(none.variationUrl, 'https://www.ncbi.nlm.nih.gov/clinvar/variation/9/');

// ---- getClinvarSummary: request shape, throttle, cache, shared RCVs, errors, provenance ----
let calls = [], clock = 5000000, sleeps = [], reply;
global.fetch = async url => { calls.push({ url, t: clock }); return reply(url); };
const ok = body => ({ ok: true, status: 200, json: async () => body });
Api._clinvarHooks.now = () => clock;
Api._clinvarHooks.sleep = async ms => { sleeps.push(ms); clock += ms; };
const B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils';
reply = url => ok(/esearch/.test(url) ? esearch : esummary);

(async () => {
    assert.strictEqual(DP.CLINVAR_MIN_GAP_MS, 334);
    assert.strictEqual(DP.CLINVAR_TIMEOUT_MS, 15000);
    Api.provenance.reset();
    const r = await Api.getClinvarSummary('RCV000013173', 'P04637');
    assert.strictEqual(calls.length, 2);
    assert.strictEqual(calls[0].url, `${B}/esearch.fcgi?db=clinvar&term=RCV000013173%5Brcvacc%5D&retmode=json&tool=3DFeatureViewer`);
    assert.strictEqual(calls[1].url, `${B}/esummary.fcgi?db=clinvar&id=12374&retmode=json&tool=3DFeatureViewer`);
    calls.forEach(c => assert.ok(!/email|api_key/i.test(c.url), 'no email / key'));
    assert.deepStrictEqual([r.rcv, r.vcv, r.reviewStatus, r.lastEvaluated, r.condition], ['RCV000013173', 'VCV000012374', 'reviewed by expert panel', '2024-09-06', 'Li-Fraumeni syndrome']);
    assert.ok(calls[1].t - calls[0].t >= 334, 'throttled: at most 3 requests per second');
    const prov = Api.provenance.list('P04637').find(p => p.source === 'ClinVar (NCBI)');
    assert.ok(prov && /^VCV000012374/.test(prov.version) && prov.url === r.url, 'recorded after success');

    // cache: same RCV again, and a sibling RCV of the same variant, cost no request
    await Api.getClinvarSummary('RCV000013173', 'P04637');
    const sib = await Api.getClinvarSummary('RCV000131301', 'P04637');
    assert.strictEqual(calls.length, 2);
    assert.deepStrictEqual([sib.rcv, sib.lastEvaluated, sib.url], ['RCV000131301', '2024-09-06', 'https://www.ncbi.nlm.nih.gov/clinvar/RCV000131301/']);

    // no accession passed -> nothing recorded; bad accession -> no request
    Api.provenance.reset(); Api._clinvarHooks.reset(); calls = [];
    await Api.getClinvarSummary('RCV000013173');
    assert.strictEqual(Api.provenance.list('P04637').length, 0);
    const bad = await Api.getClinvarSummary('not-an-rcv');
    assert.strictEqual(bad.error, 'accession');
    assert.strictEqual(calls.length, 2);

    // the spacing holds across concurrent calls: <= 3 requests in any 1 s window
    Api._clinvarHooks.reset(); calls = [];
    reply = url => ok(/esearch/.test(url) ? { esearchresult: { idlist: [String(100 + calls.length)] } } : { result: { uids: ['x'], x: { uid: 'x', accession: 'VCV1', germline_classification: { review_status: 'practice guideline', last_evaluated: '2020/01/01 00:00' } } } });
    await Promise.all(['RCV000000011', 'RCV000000012', 'RCV000000013'].map(a => Api.getClinvarSummary(a)));
    const ts = calls.map(c => c.t);
    assert.strictEqual(ts.length, 6);
    for (let i = 3; i < ts.length; i++) assert.ok(ts[i] - ts[i - 3] >= 1000, 'window ' + i);

    // errors are results, never thrown, and failures are not cached
    Api._clinvarHooks.reset(); calls = [];
    reply = () => ({ ok: false, status: 429 });
    assert.strictEqual((await Api.getClinvarSummary('RCV000000021')).error, 'rate_limited');
    assert.strictEqual(calls.length, 2, 'a 429 is retried once');
    assert.ok(calls[1].t - calls[0].t >= DP.CLINVAR_RETRY_MS);
    Api._clinvarHooks.reset(); calls = [];
    let n429 = 0;
    reply = url => (n429++ === 0 ? { ok: false, status: 429 } : ok(/esearch/.test(url) ? esearch : esummary));
    assert.ok(!(await Api.getClinvarSummary('RCV000013173')).error, 'one 429 then success');
    Api._clinvarHooks.reset(); calls = [];
    reply = () => { throw new TypeError('offline'); };
    assert.strictEqual((await Api.getClinvarSummary('RCV000000021')).error, 'network');
    // host-level negative cache: a different RCV is not asked while NCBI is known to be unreachable
    const nFail = calls.length;
    assert.strictEqual((await Api.getClinvarSummary('RCV000000022')).error, 'network');
    assert.strictEqual((await Api.getClinvarSummary('RCV000000023')).error, 'network');
    assert.strictEqual(calls.length, nFail, 'no request during the negative-cache window');
    clock += DP.CLINVAR_FAIL_TTL_MS + 1;
    reply = () => ok({ esearchresult: { idlist: [] } });
    assert.strictEqual((await Api.getClinvarSummary('RCV000000021')).error, 'not_found');
    reply = url => ok(/esearch/.test(url) ? esearch : esummary);
    assert.ok(!(await Api.getClinvarSummary('RCV000013173')).error, 'a retry after failures works');
    console.log('clinvar_link.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
