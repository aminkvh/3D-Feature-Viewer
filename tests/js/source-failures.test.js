// 2.3.1 graceful failure: every request has a timeout; timeouts, connection errors, HTTP 5xx / 429 are logged under the
// source's name (HTTP 404 = "no such entry" is not); loadFeatureData / getStructures report the failed sources so the
// modal can say which source failed instead of "No 3D structures found". Python twin: tests/py/test_source_failures.py.
const assert = require('assert');
const { loadApi, loadDataProcessor } = require('./load');
const DP = loadDataProcessor();

function timeoutErr() { const e = new Error('The operation was aborted due to timeout'); e.name = 'TimeoutError'; return e; }
const resp = (status, body) => ({ ok: status >= 200 && status < 300, status, headers: { get: () => null },
    json: async () => body, text: async () => (typeof body === 'string' ? body : JSON.stringify(body)) });

(async () => {
    assert.strictEqual(DP.FETCH_TIMEOUT_MS, 30000);
    assert.strictEqual(DP.STRUCTURE_TIMEOUT_MS, 120000);

    // every request is given a signal (the timeout) unless the caller passes its own
    const seen = [];
    global.fetch = async (url, opts) => {
        seen.push({ url, signal: !!(opts && opts.signal) });
        if (/\/variation\//.test(url)) throw timeoutErr();                 // EBI variation: timed out
        if (/proteomics/.test(url)) return resp(503, null);                 // EBI proteomics PTMs: server error
        if (/aa-substitutions/.test(url)) return resp(404, null);           // no AlphaMissense file: an answer, not a failure
        if (/rest\.uniprot\.org/.test(url)) return resp(200, { sequence: { value: 'MEEPQ' } });
        return resp(200, { features: [], sequence: 'MEEPQ' });
    };
    const Api = loadApi();
    const d = await Api.loadFeatureData('P04637');
    assert.ok(seen.length >= 5 && seen.every(x => x.signal), 'every request carries a timeout signal');
    assert.deepStrictEqual(d.failedSources.map(f => f.source).sort(), ['EBI proteomics-ptm', 'EBI variation']);
    assert.strictEqual(d.failedSources.find(f => f.source === 'EBI variation').kind, 'timeout');
    assert.strictEqual(d.failedSources.find(f => f.source === 'EBI proteomics-ptm').kind, 'http 503');
    assert.strictEqual(d.variants.length, 0);                            // missing - and the caller knows it
    assert.strictEqual(Api.failureText(d.failedSources), d.failedSources.map(f => f.kind === 'timeout'
        ? `${f.source} (timed out)` : `${f.source} (HTTP 503)`).join(', '));

    // structures: every structure source down -> the list says so (not "no structures")
    global.fetch = async () => { throw new TypeError('Failed to fetch'); };
    const list = await Api.getStructures('P04637', 393);
    assert.strictEqual(list.length, 0);
    assert.ok(list.failed.length >= 2, 'failed sources reported: ' + JSON.stringify(list.failed));
    assert.ok(list.failed.every(f => f.kind === 'network'));
    assert.ok(list.failed.some(f => f.source === 'AlphaFold DB'));
    assert.ok(list.failed.some(f => f.source === '3D-Beacons'));

    // a protein that simply has no structures: empty list, nothing failed
    global.fetch = async url => resp(404, null);
    const none = await Api.getStructures('P04637', 393);
    assert.strictEqual(none.length, 0);
    assert.deepStrictEqual(none.failed, []);

    // marks are relative: an old failure is not reported again
    const m = Api.failMark();
    assert.deepStrictEqual(Api.failuresSince(m), []);

    // source names (parity with core source_of)
    assert.strictEqual(Api.sourceOf('https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/P04637.json'), '3D-Beacons');
    assert.strictEqual(Api.sourceOf('https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligand_sites/P04637'), 'PDBe-KB');
    assert.strictEqual(Api.sourceOf('https://www.ebi.ac.uk/ProtVar/api/score/P04637/273'), 'ProtVar');
    assert.strictEqual(Api.sourceOf('https://api.mavedb.org/api/v1/score-sets/x'), 'MaveDB');
    assert.strictEqual(Api.sourceOf('https://example.org/x'), 'example.org');
    console.log('source-failures.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
