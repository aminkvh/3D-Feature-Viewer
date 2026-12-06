/* ============================================================================
   S4 (SI): constraint pockets (PRISM) vs M-CSA catalytic residues, on AlphaFold models.
   Metric (as in the SI): a flagged residue is catalytic-site proximal when its CA lies within 5 A of the CA of an
   annotated catalytic residue. Per enzyme: precision = proximal flags / flags; expected precision of a random
   same-sized residue set = proximal residues / all residues (exact); enrichment = precision / expected;
   one-sided hypergeometric p.
   Control: the tool's raw-AlphaMissense basis (computePockets options.basis = 'raw': the same statistic, PAE weights,
   permutations and BH, with the protein mean in place of the burial curve), flagging the SAME NUMBER
   of residues as PRISM in that enzyme (top-k by p, then Gi*), so a difference is not a flag-count artifact.
   Also printed for reference: the control at its own q <= 0.10 flag count, the older fraction-pathogenic (>0.564)
   control, and the recall metric used up to 2.3.0.
   PAE: as in the app, the AlphaFold PAE matrix weights each residue pair (e^(-PAE/10); not used above 2,500
   residues, as in the app); --no-pae reproduces the runs before 2026-12-06, which used distance weights only.
   Run:  node validation/validate-mcsa2.js [N] [--no-pae]   (N = target, default 40; frozen data: see snapshot.js)
   ============================================================================ */
const fs = require('fs');
const path = require('path');
const code = fs.readFileSync(path.join(__dirname, '..', 'algorithms.js'), 'utf8');
let UFVPocket; eval(code.replace('const UFVPocket', 'UFVPocket'));
const { hyperUpper, fmtP, runHeader, logChoose } = require('./stats.js');

const TARGET = parseInt(process.argv.slice(2).find(a => /^\d+$/.test(a))) || 40;
const USE_PAE = !process.argv.includes('--no-pae');
// Same parsing and size cap as api.js parsePae (current AFDB format): { n, data } indexed by model order.
function parsePae(json) {
    const obj = Array.isArray(json) ? json[0] : json;
    const m = obj && obj.predicted_aligned_error;
    if (!Array.isArray(m) || !Array.isArray(m[0]) || m.length === 0 || m.length > 2500) return null;
    const n = m.length, data = new Float32Array(n * n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) data[i * n + j] = +m[i][j] || 0;
    return { n, data };
}
const Q = 0.10;

async function txt(u) { const r = await fetch(u); if (!r.ok) throw new Error(r.status); return r.text(); }
async function jsn(u) { const r = await fetch(u, { headers: { Accept: 'application/json' } }); if (!r.ok) throw new Error(r.status); return r.json(); }
async function head(u) { try { return (await fetch(u, { method: 'HEAD' })).ok; } catch (_) { return false; } }
const dist = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

function parseAmCsv(t) { const m = new Map(); for (const l of t.split('\n').slice(1)) { const s = l.trim(); if (!s) continue; const c = s.indexOf(','); if (c < 0) continue; const v = s.slice(0, c), sc = Number(s.slice(c + 1).split(',')[0]); if (v && Number.isFinite(sc)) m.set(v, sc); } return m; }
function seqFromAm(am) { const wt = new Map(); for (const k of am.keys()) { const m = k.match(/^([A-Z])(\d+)[A-Z]$/); if (m) wt.set(+m[2], m[1]); } const L = Math.max(...wt.keys()); let s = ''; for (let i = 1; i <= L; i++) s += wt.get(i) || 'X'; return s; }
function pdbCA(p) { const o = [], seen = new Set(); for (const l of p.split('\n')) { if (!l.startsWith('ATOM') || l.slice(12, 16).trim() !== 'CA') continue; const resi = parseInt(l.slice(22, 26)); if (seen.has(resi)) continue; seen.add(resi); o.push({ resi, ca: { x: +l.slice(30, 38), y: +l.slice(38, 46), z: +l.slice(46, 54) } }); } return o; }

// ---- Raw-AM baseline: Gi* on raw pathogenic fraction, no burial regression ----
// This is the control condition — the same spatial clustering applied to raw AM scores
// rather than LOESS residuals. Measures whether the burial normalization adds any value.
function computeRawAM(geometry, amMap, sequence, signal = 'mean') {
    const AAs = 'ACDEFGHIKLMNPQRSTVWY';
    const AM_PATH = 0.564;
    const WEIGHT_CUTOFF = 13, SIGMA = 5, twoSigma2 = 2 * SIGMA * SIGMA;
    const cut2 = WEIGHT_CUTOFF * WEIGHT_CUTOFF;
    const SEED = 0x9e3779b9;
    function mulberry32(seed) { let a = seed >>> 0; return () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
    function shuffle(arr, rand) { for (let i = arr.length - 1; i > 0; i--) { const r = Math.floor(rand() * (i + 1)); [arr[i], arr[r]] = [arr[r], arr[i]]; } }

    // compute raw PF per residue
    const recs = [];
    for (const g of geometry) {
        const wt = sequence[g.uniPos - 1];
        if (!wt) continue;
        let cnt = 0, path = 0, sum = 0;
        for (const m of AAs) { if (m === wt) continue; const sc = amMap.get(`${wt}${g.uniPos}${m}`); if (Number.isFinite(sc)) { cnt++; sum += sc; if (sc > AM_PATH) path++; } }
        if (cnt === 0) continue;
        recs.push({ uniPos: g.uniPos, pf: signal === 'frac' ? path / cnt : sum / cnt, ca: g.ca });
    }
    if (recs.length < 12) return { byPos: new Map(), reason: 'too few' };
    const n = recs.length;
    const xs = recs.map(r => r.ca.x), ys = recs.map(r => r.ca.y), zs = recs.map(r => r.ca.z);

    // spatial weights (Gaussian)
    const neigh = Array.from({ length: n }, () => []);
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const dx = xs[i]-xs[j], dy = ys[i]-ys[j], dz = zs[i]-zs[j], d2 = dx*dx+dy*dy+dz*dz;
        if (d2 <= cut2) { const w = Math.exp(-d2 / twoSigma2); if (w > 1e-6) { neigh[i].push({j,w}); neigh[j].push({j:i,w}); } }
    }

    const pf = recs.map(r => r.pf);
    const giObs = new Float64Array(n);
    for (let i = 0; i < n; i++) { let acc = pf[i]; for (const {j,w} of neigh[i]) acc += w * pf[j]; giObs[i] = acc; }

    const PERM = n <= 600 ? 999 : n <= 1200 ? 599 : 399;
    const ge = new Int32Array(n);
    const pfP = pf.slice();
    const rand = mulberry32(SEED);
    for (let p = 0; p < PERM; p++) {
        shuffle(pfP, rand);
        for (let i = 0; i < n; i++) { let acc = pfP[i]; for (const {j,w} of neigh[i]) acc += w * pfP[j]; if (acc >= giObs[i]) ge[i]++; }
    }

    // BH-FDR same as PRISM
    const cands = recs.map((r,i) => ({ i, p: (ge[i]+1)/(PERM+1), uniPos: r.uniPos })).sort((a,b) => a.p-b.p);
    cands.forEach((c,k) => { c.q = Math.min(c.p * cands.length / (k+1), 1); });
    for (let k = cands.length-2; k >= 0; k--) cands[k].q = Math.min(cands[k].q, cands[k+1].q);
    const byPos = new Map();
    cands.forEach(c => byPos.set(c.uniPos, { p: c.p, q: c.q, gi: giObs[c.i] }));
    return { byPos, reason: null };
}

async function gatherEnzymes(target) {
    const out = [];
    let url = 'https://www.ebi.ac.uk/thornton-srv/m-csa/api/entries/?format=json&page_size=100';
    let scanned = 0;
    while (url && out.length < target && scanned < 600) {
        const page = await jsn(url);
        for (const e of page.results) {
            scanned++;
            const id = e.reference_uniprot_id; if (!id) continue;
            const cat = new Set();
            (e.residues||[]).forEach(r => (r.residue_sequences||[]).forEach(rs => { if (rs.uniprot_id===id && Number.isFinite(rs.resid)) cat.add(rs.resid); }));
            if (cat.size < 2) continue;
            if (out.some(o => o.id === id)) continue;
            if (!await head(`https://alphafold.ebi.ac.uk/files/AF-${id}-F1-aa-substitutions.csv`)) continue;
            out.push({ id, name: e.enzyme_name, cat, ec: e.all_ecs?.[0] || '' });
            if (out.length >= target) break;
            process.stdout.write(`\r  gathering… ${out.length}/${target} (scanned ${scanned})`);
        }
        url = page.next;
    }
    process.stdout.write('\n');
    return out;
}

const recallOf = (flags, gt, caByPos, r=5) => { if (!gt.size) return null; let h=0; for (const t of gt) { const tc=caByPos.get(t); if(!tc) continue; for (const f of flags) { const fc=caByPos.get(f); if(fc && dist(tc,fc)<=r){h++;break;} } } return h/gt.size; };
let rs = 42; const rng = () => { rs|=0; rs=(rs+0x6D2B79F5)|0; let t=Math.imul(rs^(rs>>>15),1|rs); t=(t+Math.imul(t^(t>>>7),61|t))^t; return((t^(t>>>14))>>>0)/4294967296; };
const expRecall = (k,gt,caByPos,allPos) => { if(!gt.size||!k) return 0; let s=0; for(let d=0;d<100;d++){const pool=allPos.slice();for(let i=0;i<k;i++){const j=i+Math.floor(rng()*(pool.length-i));[pool[i],pool[j]]=[pool[j],pool[i]];}s+=recallOf(pool.slice(0,k),gt,caByPos);} return s/100; };
const flagsAt = (res, q) => [...res.byPos.entries()].filter(([,v]) => v.q <= q).map(([k]) => k);
// The k most significant residues (p ascending, then Gi* descending): the flag-count-matched control.
const topK = (res, k) => [...res.byPos.entries()].sort((a, b) => a[1].p - b[1].p || (b[1].gi ?? b[1].score) - (a[1].gi ?? a[1].score)).slice(0, k).map(([pos]) => pos);
// SI metric: precision of flags against the catalytic-proximal set, enrichment over the exact random expectation.
function precisionStats(flags, proxSet, N) {
    const k = flags.length, K = proxSet.size;
    if (!k || !N) return null;
    const hits = flags.filter(f => proxSet.has(f)).length;
    const expected = K / N;
    return { k, hits, precision: hits / k, expected, enr: expected ? (hits / k) / expected : null, p: hyperUpper(hits, N, K, k) };
}
// Exact two-sided sign test (ties dropped).
function signTest(wins, losses) {
    const n = wins + losses; if (!n) return 1;
    const m = Math.min(wins, losses); let s = 0;
    for (let i = 0; i <= m; i++) s += Math.exp(logChoose(n, i) - n * Math.LN2);
    return Math.min(1, 2 * s);
}

const pct = (n, d, dec=1) => d ? (n/d*100).toFixed(dec)+'%' : 'n/a';
// Linear-interpolation percentile (type 7, as R / numpy default); pctile(a, 0.5) is the usual median.
const pctile = (arr, p) => { const s = arr.slice().sort((a,b)=>a-b); if (!s.length) return NaN; const h = p*(s.length-1), lo = Math.floor(h); return s[lo] + (h - lo) * ((s[Math.min(lo+1, s.length-1)]) - s[lo]); };

(async () => {
    runHeader('S4 (SI): constraint pockets vs M-CSA catalytic residues',
        [`Structures: AlphaFold DB models; AlphaMissense: AlphaFold DB; catalytic residues: M-CSA API. q <= ${Q}; target ${TARGET} enzymes`,
         USE_PAE ? 'Pair weights: distance x AlphaFold PAE (as in the app)' : 'Pair weights: distance only (--no-pae; runs before 2026-12-06)']);
    const enzymes = await gatherEnzymes(TARGET);
    console.log(`\nRunning ${enzymes.length} enzymes...\n`);

    const rows = [];
    let paeUsed = 0;
    for (const e of enzymes) {
        let pdbUrl = '';
        try {
            const [amT, pdb] = await Promise.all([
                txt(`https://alphafold.ebi.ac.uk/files/AF-${e.id}-F1-aa-substitutions.csv`),
                txt(`https://alphafold.ebi.ac.uk/files/AF-${e.id}-F1-model_v6.pdb`).then(s => { pdbUrl = 'model_v6'; return s; })
                    .catch(() => txt(`https://alphafold.ebi.ac.uk/files/AF-${e.id}-F1-model_v4.pdb`).then(s => { pdbUrl = 'model_v4'; return s; })),
            ]);
            const am = parseAmCsv(amT), seq = seqFromAm(am), cas = pdbCA(pdb);
            if (cas.length > 1400) continue;
            const caByPos = new Map(cas.map(c => [c.resi, c.ca]));
            const geometry = cas.map(c => ({ uniPos: c.resi, chain: 'A', resi: c.resi, ca: c.ca }));
            const gt = new Set([...e.cat].filter(p => caByPos.has(p)));
            if (gt.size < 2) continue;
            const allPos = geometry.map(g => g.uniPos);
            const n = geometry.length;

            let pae = null;
            if (USE_PAE) {
                const ver = /model_v4/.test(pdbUrl) ? 4 : 6;
                pae = parsePae(JSON.parse(await txt(`https://alphafold.ebi.ac.uk/files/AF-${e.id}-F1-predicted_aligned_error_v${ver}.json`)));
                if (pae && pae.n !== n) pae = null;      // model and PAE must describe the same residues
            }
            if (pae) paeUsed++;
            const P = UFVPocket.computePockets(geometry, am, seq, pae);
            if (P.reason) continue;
            // Raw control = the tool's own raw-AlphaMissense basis (2.3.3): same statistic, PAE weights,
            // permutations and BH as the burial-adjusted method; only the burial regression is removed.
            const R = UFVPocket.computePockets(geometry, am, seq, pae, { basis: 'raw' });
            const RF = computeRawAM(geometry, am, seq, 'frac');

            // Catalytic-proximal residues: CA within 5 A of any catalytic CA (the catalytic residues included).
            const gtCa = [...gt].map(g => caByPos.get(g));
            const prox = new Set(allPos.filter(pos => gtCa.some(c => dist(caByPos.get(pos), c) <= 5)));

            const pf = flagsAt(P, Q);
            const prism = precisionStats(pf, prox, n);
            const rawK = precisionStats(topK(R, pf.length), prox, n);          // matched flag count (primary control)
            const rawQ = precisionStats(flagsAt(R, Q), prox, n);               // control at its own q <= Q
            const fracK = precisionStats(topK(RF, pf.length), prox, n);        // older control signal, matched count
            // Burial-matched view (what the burial adjustment is for): coordination number = other CAs within 13 A
            // (the PRISM burial measure); 'core' = top quartile of the protein. Compare the two methods' flags by
            // how many fall in the core, and by catalytic-site proximity among NON-core residues only.
            const cn = new Map(allPos.map(a => [a, allPos.filter(b => b !== a && dist(caByPos.get(a), caByPos.get(b)) <= 13).length]));
            const cnCut = pctile([...cn.values()], 0.75);
            const isCore = pos => cn.get(pos) >= cnCut;
            const rk = topK(R, pf.length);
            const nonCore = allPos.filter(pos => !isCore(pos));
            const proxNC = new Set(nonCore.filter(pos => prox.has(pos)));
            const burial = fl => ({ k: fl.length, core: fl.filter(isCore).length,
                                    nc: precisionStats(fl.filter(pos => !isCore(pos)), proxNC, nonCore.length) });
            const bP = burial(pf), bR = burial(rk);
            const rRecall = recallOf(pf, gt, caByPos);
            const rExp = expRecall(pf.length, gt, caByPos, allPos);

            rows.push({ id: e.id, name: e.name, ec: e.ec, n, nCat: gt.size, nProx: prox.size,
                        flagRate: pf.length / n, prism, rawK, rawQ, fracK, bP, bR, coreShare: [...cn.values()].filter(v => v >= cnCut).length / n,
                        recallEnr: Number.isFinite(rRecall) && pf.length ? rRecall / (rExp || 1) : null });
            process.stdout.write(`\r  ran ${rows.length} enzymes...`);
        } catch (_) { continue; }
    }
    process.stdout.write('\n\n');

    const fx = v => (v == null || !Number.isFinite(v)) ? 'NA' : v.toFixed(2);
    const med = a => a.length ? pctile(a, 0.5) : NaN;
    const valid = rows.filter(r => r.prism && r.prism.enr != null);
    const enr = valid.map(r => r.prism.enr);

    // ---- per-enzyme table ----
    console.log('Per-enzyme (enrichment = precision / random expectation; p = one-sided hypergeometric)');
    console.log(['uniprot', 'enzyme', 'len', 'catalytic', 'proximal', 'flags', 'flag_rate', 'prism_hits', 'prism_precision',
                 'expected', 'prism_enr', 'prism_p', 'rawAM_matched_hits', 'rawAM_matched_enr', 'rawAM_q10_flags', 'rawAM_q10_enr'].join('\t'));
    rows.forEach(r => console.log([r.id, (r.name || '').slice(0, 40), r.n, r.nCat, r.nProx, r.prism ? r.prism.k : 0,
        (r.flagRate * 100).toFixed(1) + '%', r.prism ? r.prism.hits : 0, fx(r.prism?.precision), fx(r.prism?.expected || r.nProx / r.n),
        fx(r.prism?.enr), r.prism ? fmtP(r.prism.p) : 'NA', r.rawK ? r.rawK.hits : 'NA', fx(r.rawK?.enr),
        r.rawQ ? r.rawQ.k : 0, fx(r.rawQ?.enr)].join('\t')));

    // ---- summary ----
    console.log(`\n=== Summary (${rows.length} enzymes run; ${valid.length} with >= 1 PRISM flag) ===`);
    console.log(`  PAE weighting: ${USE_PAE ? `used for ${paeUsed} of ${rows.length} enzymes` : 'off (--no-pae)'}`);
    console.log(`  PRISM median enrichment ${fx(med(enr))}x (IQR ${fx(pctile(enr, 0.25))}-${fx(pctile(enr, 0.75))}); ` +
        `> chance in ${pct(enr.filter(e => e > 1).length, enr.length)}; nominal p < 0.05 in ${pct(valid.filter(r => r.prism.p < 0.05).length, valid.length)}`);
    console.log(`  Median flag rate ${fx(med(rows.map(r => r.flagRate * 100)))}%; median precision ${fx(med(valid.map(r => r.prism.precision)))} vs expected ${fx(med(valid.map(r => r.prism.expected)))}`);
    const pair = valid.filter(r => r.rawK && r.rawK.enr != null);
    const wins = pair.filter(r => r.prism.hits > r.rawK.hits).length, losses = pair.filter(r => r.prism.hits < r.rawK.hits).length;
    console.log(`  Raw mean-AM control, SAME flag count: median enrichment ${fx(med(pair.map(r => r.rawK.enr)))}x; ` +
        `PRISM more proximal flags in ${wins}, fewer in ${losses}, tied ${pair.length - wins - losses} (exact sign test p = ${fmtP(signTest(wins, losses))})`);
    const rq = rows.filter(r => r.rawQ && r.rawQ.enr != null);
    console.log(`  Raw mean-AM control at its own q <= ${Q} (reference): median ${fx(med(rq.map(r => r.rawQ.enr)))}x, ` +
        `median flag rate ${fx(med(rows.map(r => (r.rawQ ? r.rawQ.k : 0) / r.n * 100)))}%`);
    const fk = valid.filter(r => r.fracK && r.fracK.enr != null);
    console.log(`  Raw fraction-pathogenic (>0.564) control, same flag count (reference, used up to 2.3.0): median ${fx(med(fk.map(r => r.fracK.enr)))}x`);
    const re = rows.map(r => r.recallEnr).filter(v => v != null);
    console.log(`  Recall metric used up to 2.3.0 (reference): median enrichment ${fx(med(re))}x, > chance in ${pct(re.filter(v => v > 1).length, re.length)}`);

    // ---- burial-matched comparison (same flag count; core = top-quartile coordination number, CA within 13 A) ----
    const bm = valid.filter(r => r.bP && r.bR && r.bP.k);
    const coreP = bm.map(r => r.bP.core / r.bP.k), coreR = bm.map(r => r.bR.core / r.bR.k);
    const lessCore = bm.filter(r => r.bP.core < r.bR.core).length, moreCore = bm.filter(r => r.bP.core > r.bR.core).length;
    console.log(`\n=== Burial-matched comparison (${bm.length} enzymes; core = top-quartile coordination number, median core share ${fx(med(bm.map(r => r.coreShare * 100)))}% of residues) ===`);
    console.log(`  Flags in the core: PRISM median ${fx(med(coreP) * 100)}%, raw mean-AM ${fx(med(coreR) * 100)}%; ` +
        `PRISM fewer core flags in ${lessCore}, more in ${moreCore}, tied ${bm.length - lessCore - moreCore} (exact sign test p = ${fmtP(signTest(lessCore, moreCore))})`);
    const nc = bm.filter(r => r.bP.nc && r.bR.nc && r.bP.nc.enr != null && r.bR.nc.enr != null);
    const ncW = nc.filter(r => r.bP.nc.hits > r.bR.nc.hits).length, ncL = nc.filter(r => r.bP.nc.hits < r.bR.nc.hits).length;
    console.log(`  Non-core residues only (${nc.length} enzymes with non-core flags from both): catalytic-proximal enrichment PRISM median ${fx(med(nc.map(r => r.bP.nc.enr)))}x, ` +
        `raw ${fx(med(nc.map(r => r.bR.nc.enr)))}x; PRISM more non-core proximal flags in ${ncW}, fewer in ${ncL}, tied ${nc.length - ncW - ncL} (sign test p = ${fmtP(signTest(ncW, ncL))})`);
    console.log(`  Non-core proximal flags, total: PRISM ${nc.reduce((s, r) => s + r.bP.nc.hits, 0)}, raw ${nc.reduce((s, r) => s + r.bR.nc.hits, 0)}`);
    console.log('\nPer-enzyme burial table (same flag count)');
    console.log(['uniprot', 'flags', 'core_share', 'prism_core_flags', 'raw_core_flags', 'prism_noncore_prox', 'raw_noncore_prox'].join('\t'));
    bm.forEach(r => console.log([r.id, r.bP.k, fx(r.coreShare), r.bP.core, r.bR.core, r.bP.nc ? r.bP.nc.hits : 0, r.bR.nc ? r.bR.nc.hits : 0].join('\t')));
})();
