const assert = require('assert');
const { loadShare, loadDataProcessor } = require('./load');
const S = loadShare();

const FX = { v: 1, acc: 'P04637', isoform: null, structure: { source: 'AlphaFold', id: 'AF-P04637' }, color: 'dms', layers: ['var'],
    query: 'cv:2+', focus: 273, nearby: 5, pocketQ: 0.1, confidenceFade: 70, mavedb: 'urn:mavedb:00000068-b-1' };
const b64u = o => Buffer.from(JSON.stringify(o), 'utf8').toString('base64url');
const throwsKey = (fn, key) => assert.throws(fn, e => e instanceof Error && e.message.includes(key), 'expected an error naming ' + key);

// round trip + canonical form
const enc = S.encode(FX);
assert.ok(enc.startsWith('ufv='));
assert.deepStrictEqual(S.decode(enc), FX);
assert.deepStrictEqual(S.decode(enc.slice(4)), FX);
assert.deepStrictEqual(S.decode('#' + enc), FX);
assert.ok(!/[=+/]/.test(enc.slice(4)), 'base64url without padding');
assert.strictEqual(Buffer.from(enc.slice(4), 'base64url').toString('utf8'),
    '{"acc":"P04637","color":"dms","confidenceFade":70,"focus":273,"isoform":null,"layers":["var"],"mavedb":"urn:mavedb:00000068-b-1","nearby":5,"pocketQ":0.1,"query":"cv:2+","structure":{"id":"AF-P04637","source":"AlphaFold"},"v":1}');
assert.strictEqual(S.url(FX), 'https://www.uniprot.org/uniprotkb/P04637/entry#' + enc);
// key order / sparse input does not change the bytes (defaults are filled in)
assert.strictEqual(S.encode({ acc: 'P04637', v: 1, focus: 273, color: 'dms', layers: ['var'], query: 'cv:2+', mavedb: 'urn:mavedb:00000068-b-1' }), enc);

// version
assert.throws(() => S.decode(b64u({ v: 2, acc: 'P04637' })), e => e.name === 'UnsupportedStateVersion' && e instanceof S.UnsupportedStateVersion);
assert.throws(() => S.decode(b64u({ acc: 'P04637' })), e => e.name === 'UnsupportedStateVersion');

// page check
assert.deepStrictEqual(S.checkPage(FX, 'P04637'), { ok: true, message: '' });
assert.deepStrictEqual(S.checkPage(FX, 'P04637-2'), { ok: true, message: '' });
assert.deepStrictEqual(S.checkPage(FX, 'p04637'), { ok: true, message: '' });
assert.deepStrictEqual(S.checkPage(FX, 'P38398'), { ok: false, message: 'this link is for P04637' });
assert.strictEqual(S.checkPage(FX, null).ok, false);

// hash extraction
assert.strictEqual(S.fromHash('#ufv=' + enc.slice(4)), enc.slice(4));
assert.strictEqual(S.fromHash('#foo=1&ufv=' + enc.slice(4)), enc.slice(4));
assert.strictEqual(S.fromHash('#other'), null);
assert.strictEqual(S.fromHash(''), null);

// untrusted input: strict validation
const bad = (o, key) => throwsKey(() => S.decode(b64u(o)), key);
bad({ v: 1, acc: 'not-an-acc' }, 'acc');
bad({ v: 1 }, 'acc');
bad({ v: 1, acc: 'P04637', focus: 0 }, 'focus');
bad({ v: 1, acc: 'P04637', focus: 1.5 }, 'focus');
bad({ v: 1, acc: 'P04637', focus: 1e9 }, 'focus');
bad({ v: 1, acc: 'P04637', focus: true }, 'focus');
bad({ v: 1, acc: 'P04637', nearby: 99 }, 'nearby');
bad({ v: 1, acc: 'P04637', pocketQ: 0.9 }, 'pocketQ');
bad({ v: 1, acc: 'P04637', confidenceFade: 101 }, 'confidenceFade');
bad({ v: 1, acc: 'P04637', confidenceFade: true }, 'confidenceFade');
bad({ v: 1, acc: 'P04637', mavedb: 'urn:mavedb:evil' }, 'mavedb');
bad({ v: 1, acc: 'P04637', query: 'x'.repeat(201) }, 'query');
bad({ v: 1, acc: 'P04637', query: 'a\u0000b' }, 'query');
bad({ v: 1, acc: 'P04637', query: 5 }, 'query');
bad({ v: 1, acc: 'P04637', layers: 'var' }, 'layers');
bad({ v: 1, acc: 'P04637', layers: new Array(40).fill('var') }, 'layers');
bad({ v: 1, acc: 'P04637', structure: { source: 'Mystery', id: 'x' } }, 'structure.source');
bad({ v: 1, acc: 'P04637', structure: { source: 'PDB', id: '<img src=x>' } }, 'structure.id');
bad({ v: 1, acc: 'P04637', structure: { source: 'PDB', id: '1TUP', chains: ['A', '<b>'] } }, 'structure.chains');
bad({ v: 1, acc: 'P04637', isoform: 'P38398-2' }, 'isoform');
throwsKey(() => S.decode(b64u([1, 2])), 'state');
throwsKey(() => S.decode('!!!notbase64'), 'payload');
throwsKey(() => S.decode(Buffer.from('{not json', 'utf8').toString('base64url')), 'payload');
throwsKey(() => S.decode(Buffer.from('x'.repeat(9000)).toString('base64url')), 'payload');          // > 8 KB
assert.strictEqual(S.MAX_PAYLOAD, 8192);
// valid edge values
assert.strictEqual(S.decode(b64u({ v: 1, acc: 'P04637', structure: { source: 'ProtVar-complex', id: 'PVC-1' } })).structure.source, 'ProtVar-complex');
assert.strictEqual(S.decode(b64u({ v: 1, acc: 'P04637', isoform: 'P04637-2' })).isoform, 'P04637-2');
assert.strictEqual(S.decode(b64u({ v: 1, acc: 'P04637', confidenceFade: false })).confidenceFade, false);
assert.strictEqual(S.decode(b64u({ v: 1, acc: 'Q9Y6K9' })).acc, 'Q9Y6K9');
assert.strictEqual(S.decode(b64u({ v: 1, acc: 'A0A024R161' })).acc, 'A0A024R161');

// unknown keys ignored; unknown layer / colour names dropped with a note, never a crash
const notes = [];
const odd = S.validate({ v: 1, acc: 'P04637', layers: ['var', 'bogus', 'ptm', 'var'], color: 'rainbow', extra: { a: 1 } }, n => notes.push(n));
assert.deepStrictEqual(odd.layers, ['ptm', 'var']);                      // canonical order, deduplicated
assert.strictEqual(odd.color, 'default');
assert.ok(!('extra' in odd));
assert.ok(notes.some(n => n.includes('bogus')) && notes.some(n => n.includes('rainbow')), notes.join('|'));
const proto = S.decode(Buffer.from('{"v":1,"acc":"P04637","__proto__":{"polluted":1},"constructor":{"x":1}}').toString('base64url'));
assert.strictEqual(({}).polluted, undefined);
assert.ok(!('polluted' in proto));

// number rounding = toFixed (exact binary value, ties up); the Python twin uses Decimal ROUND_HALF_UP
assert.strictEqual(S.validate({ v: 1, acc: 'P04637', pocketQ: 0.03125 }).pocketQ, 0.0313);
assert.strictEqual(S.validate({ v: 1, acc: 'P04637', nearby: 3.03125 }).nearby, 3.0313);
assert.strictEqual(S.validate({ v: 1, acc: 'P04637', confidenceFade: 1.005 }).confidenceFade, 1.005);
assert.strictEqual(S.validate({ v: 1, acc: 'P04637', confidenceFade: 2.5 }).confidenceFade, 2.5);
// hostile input: deep nesting, huge v, non-ASCII digits in the URN
throwsKey(() => S.decode(Buffer.from('['.repeat(6000)).toString('base64url')), 'payload');
assert.throws(() => S.decode(b64u({ acc: 'P04637' }).replace(/^/, '') && Buffer.from('{"v":' + '9'.repeat(400) + ',"acc":"P04637"}').toString('base64url')),
    e => e.name === 'UnsupportedStateVersion' && e.message === 'unsupported state version (invalid) (this build reads version 1)');
assert.throws(() => S.validate({ v: 2.5, acc: 'P04637' }, () => {}), e => e.message === 'unsupported state version (invalid) (this build reads version 1)');
assert.throws(() => S.validate({ v: 'x', acc: 'P04637' }, () => {}), e => e.message === 'unsupported state version (missing) (this build reads version 1)');
bad({ v: 1, acc: 'P04637', mavedb: 'urn:mavedb:٠٠٠٠٠٠٠١-a-1' }, 'mavedb');

// allowed name lists (parity tables)
assert.deepStrictEqual(Array.from(S.LAYERS), ['ptm', 'var', 'site', 'mutag', 'dom', 'lig', 'prt', 'kb']);
assert.ok(S.COLOURS.includes('clinvar') && S.COLOURS.includes('frequency') && S.COLOURS.includes('dms'));
assert.deepStrictEqual(Array.from(S.SOURCES), ['AlphaFold', 'PDB', 'ProtVar-complex']);

// query <-> facet sets of the extension's checkbox filters
const DP = loadDataProcessor();
const f = S.queryToFacets('cv:2+ af:rare|ultrarare sub:stop plddt:<70 cons:pathogenic', DP);
assert.deepStrictEqual(Array.from(f.cv).sort(), [4, 3, 2].map(t => Object.keys(DP.CLINVAR_CATEGORIES)[4 - t]).sort());
assert.deepStrictEqual(f.plddt, { op: '<', n: 70 });
assert.strictEqual(f.af.size, 2);
assert.deepStrictEqual(f.ignored, []);                       // cons: / src: / dis: / dms: are facets of the browser too (Important #2 / #3)
assert.deepStrictEqual(Array.from(f.cons), ['Likely pathogenic or pathogenic']);
assert.deepStrictEqual(S.queryToFacets('foo cat:ptm', DP).ignored, ['foo', 'cat:ptm']);
assert.strictEqual(S.facetsToQuery({ cv: new Set(f.cv), af: new Set(f.af), sub: new Set(f.sub), plddt: f.plddt }, DP), 'af:ultrarare|rare sub:stop cv:2+ plddt:<70');
assert.strictEqual(S.facetsToQuery({ cv: new Set(Object.keys(DP.CLINVAR_CATEGORIES)), af: null, sub: null, plddt: null }, DP), '');
console.log('share.test.js OK');

// A link opened at page load must not build the Variant window before injector.js has read the page's disease
// headings (UFVState.state.scrapedDiseases): the window would list every EBI disease (794 variants instead of 472).
{
    const src = require('fs').readFileSync(require('path').join(__dirname, '..', '..', 'modal.js'), 'utf8');
    const fn = src.match(/async function _waitForDiseaseScrape\(timeoutMs\) \{[\s\S]*?\n    \}/);
    assert.ok(fn, 'modal.js defines _waitForDiseaseScrape');
    assert.ok(/if \(mode === 'variant'\) await _waitForDiseaseScrape\(\d+\);\s*await open\(mode\);/.test(src), 'openShared waits before opening the Variant window');
    // fake clock + state; `fill` runs on each poll (the injector reading the page while we wait)
    const mk = (state, fill) => { let now = 0; return new Function('UFVState', 'Date', 'setTimeout', `${fn[0]}\nreturn _waitForDiseaseScrape;`)(
        { state }, { now: () => now }, (cb, ms) => { now += ms; fill(); cb(); }); };
    (async () => {
        let polls = 0;
        const st = { scrapedDiseases: [] };   // the Variant button may already exist with an empty first read
        assert.strictEqual(await mk(st, () => { if (++polls === 3) st.scrapedDiseases = [{ id: 'DI-1', label: 'LFS' }]; })(8000), true, 'resolves once diseases were read');
        assert.strictEqual(polls, 3);
        assert.strictEqual(await mk({ scrapedDiseases: [] }, () => {})(1000), false, 'gives up after the timeout (entry without disease headings)');
        assert.strictEqual(await mk({ scrapedDiseases: [{ id: 'x', label: 'y' }] }, () => { throw new Error('no poll needed'); })(1000), true);
        console.log('share.test.js wait OK');
    })().catch(e => { console.error(e); process.exit(1); });
}
