const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadApi } = require('./load');

const DP = loadDataProcessor();
const Api = loadApi();
const fx = path.join(__dirname, '..', 'fixtures');
const variation = JSON.parse(fs.readFileSync(path.join(fx, 'P04637_variation_slice.json'), 'utf8'));
const envelope = JSON.parse(fs.readFileSync(path.join(fx, 'TP53_gnomad_r4_slice.json'), 'utf8'));
const seq = variation.sequence;

// ---- fake network + clock (no real sleeping) -------------------------------------------------
let calls = [], sleeps = [], clock = 1000000, reply;
global.fetch = async (url, opts) => { calls.push({ url, body: JSON.parse(opts.body) }); return reply(); };
const ok = body => ({ ok: true, status: 200, json: async () => body });
Api._gnomadHooks.now = () => clock;
Api._gnomadHooks.sleep = async ms => { sleeps.push(ms); clock += ms; };

(async () => {
    // hgvsp parser
    assert.deepStrictEqual(DP._parseHgvsp('p.Arg273His'), ['R', 273, 'H']);
    assert.deepStrictEqual(DP._parseHgvsp('p.Arg213Ter'), ['R', 213, '*']);
    ['p.Arg273=', 'p.His283GlnfsTer54', 'p.Glu326del', 'p.Arg282_Arg283insGly', 'p.Ter394CysextTer9', 'p.Pro390Pro', 'p.Met1?', null]
        .forEach(h => assert.strictEqual(DP._parseHgvsp(h), null, String(h)));

    // fetch: query shape, canonical-transcript filter, session cache
    reply = () => ok(envelope);
    const res = await Api.getGnomadCounts('TP53');
    assert.strictEqual(res.version, 'gnomad_r4');
    assert.strictEqual(calls.length, 1);
    assert.strictEqual(calls[0].url, 'https://gnomad.broadinstitute.org/api');
    assert.deepStrictEqual(calls[0].body.variables, { g: 'TP53' });
    assert.ok(/reference_genome: GRCh38/.test(calls[0].body.query) && /dataset: gnomad_r4/.test(calls[0].body.query));
    const canonical = envelope.data.gene.canonical_transcript_id;
    const nCan = envelope.data.gene.variants.filter(v => v.transcript_id === canonical).length;
    assert.ok(nCan < envelope.data.gene.variants.length, 'fixture has non-canonical rows');
    assert.strictEqual(res.variants.length, nCan);
    await Api.getGnomadCounts('TP53');
    assert.strictEqual(calls.length, 1, 'second call is a cache hit');

    // merge on the real fixtures
    // (the variation slice only spans residues 1-14, so the hotspot variants are added as plain records)
    const hot = () => [{ position: 175, wildType: 'R', mutant: 'H' }, { position: 273, wildType: 'R', mutant: 'H' }];
    const variants = DP.extractVariants(variation, null).concat(hot());
    const out = DP.mergeGnomad(variants, res, seq);
    assert.strictEqual(out.status, 'ok');
    assert.ok(out.agreement >= 0.98, 'agreement ' + out.agreement);
    assert.ok(out.merged > 0);
    const raw = envelope.data.gene.variants.find(v => v.hgvsp === 'p.Arg273His');
    const want = raw.exome.ac + raw.genome.ac;
    const r273 = variants.filter(v => v.position === 273 && v.wildType === 'R' && v.mutant === 'H');
    assert.ok(r273.length >= 1);
    r273.forEach(v => {
        assert.strictEqual(v.gnomad.ac, want);
        assert.strictEqual(v.gnomad.an, raw.exome.an + raw.genome.an);
        assert.strictEqual(v.gnomad.af, v.gnomad.ac / v.gnomad.an);
        assert.strictEqual(v.gnomad.exomeAc, raw.exome.ac);
        assert.strictEqual(v.gnomad.genomeAc, raw.genome.ac);
        assert.strictEqual(v.gnomad.version, 'gnomad_r4');
        assert.strictEqual(v.gnomadAf, v.gnomad.af);
    });

    // several nucleotide changes -> one protein change: counts summed, AN not double counted
    const dup = { version: 'gnomad_r4', variants: [
        { variant_id: 'a', hgvsp: 'p.Arg273His', exome: { ac: 2, an: 100, homozygote_count: 1 }, genome: { ac: 1, an: 50, homozygote_count: 0 } },
        { variant_id: 'b', hgvsp: 'p.Arg273His', exome: { ac: 4, an: 90, homozygote_count: 0 }, genome: null }] };
    const one = [{ position: 273, wildType: 'R', mutant: 'H' }];
    DP.mergeGnomad(one, dup, seq);
    assert.strictEqual(one[0].gnomad.ac, 7);
    assert.strictEqual(one[0].gnomad.hom, 1);
    assert.strictEqual(one[0].gnomad.an, 150);
    // an = 0 -> af null
    const zero = [{ position: 273, wildType: 'R', mutant: 'H' }];
    DP.mergeGnomad(zero, { version: 'gnomad_r4', variants: [{ variant_id: 'z', hgvsp: 'p.Arg273His', exome: { ac: 0, an: 0, homozygote_count: 0 }, genome: null }] }, seq);
    assert.strictEqual(zero[0].gnomad.af, null);

    // transcript mismatch: 5% of residues mutated -> merge nothing
    const bad = seq.split('').map((c, i) => i % 20 === 0 ? (c === 'A' ? 'G' : 'A') : c).join('');
    const v2 = DP.extractVariants(variation, null).concat(hot());
    const mm = DP.mergeGnomad(v2, res, bad);
    assert.strictEqual(mm.status, 'transcript_mismatch');
    assert.strictEqual(mm.merged, 0);
    assert.ok(v2.every(v => !v.gnomad));
    // out-of-range positions count as disagreement
    const mm2 = DP.mergeGnomad(DP.extractVariants(variation, null), res, seq.slice(0, 150));
    assert.strictEqual(mm2.status, 'transcript_mismatch');

    // errors never throw
    Api._gnomadHooks.reset();
    reply = () => ok({ errors: [{ message: 'Gene not found' }], data: { gene: null } });
    assert.deepStrictEqual(await Api.getGnomadCounts('NOPE'), { error: 'not_found' });
    assert.strictEqual(DP.mergeGnomad([], { error: 'not_found' }, seq).status, 'not_found');
    reply = () => ({ ok: false, status: 429, json: async () => ({}) });
    assert.deepStrictEqual(await Api.getGnomadCounts('RL'), { error: 'rate_limited' });
    reply = () => { throw new Error('offline'); };
    assert.deepStrictEqual(await Api.getGnomadCounts('NET'), { error: 'network' });
    reply = () => ({ ok: false, status: 500, json: async () => ({}) });
    assert.deepStrictEqual(await Api.getGnomadCounts('E500'), { error: 'network' });

    // throttle: consecutive requests are spaced >= 6 s apart (injected clock)
    Api._gnomadHooks.reset(); sleeps = []; calls = [];
    reply = () => ok(envelope);
    await Api.getGnomadCounts('AAA'); await Api.getGnomadCounts('BBB');
    assert.strictEqual(calls.length, 2);
    assert.ok(sleeps.length >= 1 && sleeps.reduce((a, b) => a + b, 0) >= 5000, 'second request waited: ' + sleeps);
    console.log('gnomad.test.js OK (merged ' + out.merged + ', agreement ' + out.agreement.toFixed(3) + ')');
})().catch(e => { console.error(e); process.exit(1); });

// AF-bin filter reconcile after a merge (modal.js calls this before re-applying the filters)
(() => {
    const vs = [{ position: 273, wildType: 'R', mutant: 'H', afBin: 'No gnomAD frequency' }, { position: 5, wildType: 'A', mutant: 'G', afBin: 'Common (≥1%)' }];
    const old = new Map(vs.map(v => [v, v.afBin]));
    const active = new Set(['No gnomAD frequency']);   // 'Ultra-rare' bin not ticked yet
    DP.mergeGnomad(vs, { version: 'gnomad_r4', variants: [{ variant_id: 'x', hgvsp: 'p.Arg273His', exome: { ac: 1, an: 1000000, homozygote_count: 0 }, genome: null }] },
        'AAAAAAAAA'.repeat(1) + 'A'.repeat(264) + 'R');
    DP.reconcileAfBins(vs, old, active);
    assert.ok(vs.filter(v => v.gnomad).length === 0 || active.has(vs[0].afBin), 'new bin ticked when old was');
    const vs2 = [{ position: 273, wildType: 'R', mutant: 'H', afBin: 'No gnomAD frequency' }];
    const o2 = new Map(vs2.map(v => [v, v.afBin])); vs2[0].afBin = DP._classifyAf(1e-6);
    const a2 = DP.reconcileAfBins(vs2, o2, new Set(['No gnomAD frequency']));
    assert.ok(a2.has('Ultra-rare (<0.01%)'), 'moved variant stays visible');
    const a3 = DP.reconcileAfBins(vs2, o2, new Set(['Common (≥1%)']));
    assert.ok(!a3.has('Ultra-rare (<0.01%)'), 'unticked old bin stays hidden');
    console.log('reconcileAfBins OK');
})();
