// Prints the labels of data.js paeDomains for fixed inputs (the 60 x 60 fixture, a tie-heavy non-symmetric matrix, the
// frozen P04637 AlphaFold PAE, a 1,600-residue windowed matrix) plus the legend, so tests/py/test_pae_domains.py can
// compare them with ufv_core.pae_domains. With `--time` it also prints the wall time of L=393 and a synthetic L=1500.
const fs = require('fs');
const path = require('path');
const { loadDataProcessor } = require('./load');
const DP = loadDataProcessor();
const fxRead = f => JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', f), 'utf8'));

function fixture60() {
    const n = 60, data = new Array(n * n);
    const blk = i => (i < 25 ? 1 : i < 50 ? 2 : 3);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) data[i * n + j] = blk(i) === 3 || blk(j) === 3 ? 20 : blk(i) === blk(j) ? 2 : 25;
    return { n, data };
}
// synthetic L residues: domains of ~L/6 residues (PAE 1.5..4.5 inside, 12..30 between) from a deterministic generator
function synthetic(L) {
    let s = 987654321;
    const rnd = () => { s = (Math.imul(s, 1103515245) + 12345) & 0x7fffffff; return s / 0x7fffffff; };
    const size = Math.ceil(L / 6), data = new Array(L * L);
    for (let i = 0; i < L; i++) for (let j = 0; j < L; j++)
        data[i * L + j] = Math.round((Math.floor(i / size) === Math.floor(j / size) ? 1.5 + 3 * rnd() : 12 + 18 * rnd()) * 100) / 100;
    return { n: L, data };
}
const FX = fixture60(), TIES = fxRead('pae_domains_ties_72.json'), P53 = fxRead('P04637_pae_393.json');
const SYN1600 = synthetic(1600);
const sha = a => require('crypto').createHash('sha256').update(Buffer.from(Int32Array.from(a).buffer)).digest('hex');
const runs = [['fixture', FX, {}], ['ties-5-10', TIES, {}], ['ties-3-1', TIES, { cutoff: 3, minSize: 1 }], ['ties-4.5-5', TIES, { cutoff: 4.5, minSize: 5 }],
    ['ties-6-10', TIES, { cutoff: 6, minSize: 10 }], ['p53', P53, {}], ['p53-8', P53, { cutoff: 8 }], ['p53-3-5', P53, { cutoff: 3, minSize: 5 }], ['syn1600', SYN1600, {}]];
const out = { labels: {}, sha: {} };
for (const [k, pae, opt] of runs) { const l = Array.from(DP.paeDomains(pae, opt)); out.labels[k] = l; out.sha[k] = sha(l); }
const FEATS = [{ position: 94, endPosition: 292, type: 'Domain', description: 'Test DNA-binding (domain)' }, { position: 1, endPosition: 60, type: 'Region', description: 'Disordered' },
    { position: 325, endPosition: 356, type: 'Domain', description: 'Tetramerisation' }];
out.legend = DP.paeDomainLegend(Int32Array.from(out.labels.p53), FEATS);
if (process.argv.includes('--time')) {
    const t = (pae) => { const t0 = process.hrtime.bigint(); DP.paeDomains(pae); return Number(process.hrtime.bigint() - t0) / 1e6; };
    out.timeMs = { L393: t(P53), L1500: t(synthetic(1500)), L1600_windowed: t(SYN1600) };
}
console.log(JSON.stringify(out));
