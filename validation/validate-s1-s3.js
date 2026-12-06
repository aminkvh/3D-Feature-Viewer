/* ============================================================================
   Validation of the two published algorithms (SI S1 and S3).

   S1 — Pathogenic-variant enrichment hotspots
     Ground truth: ClinVar "practice guideline", "reviewed by expert panel" or
     "criteria provided, multiple submitters, no conflicts" pathogenic variants
     (official ClinVar >=2 stars) = high-confidence true positives; the stricter
     >=3-star tier (expert panel / practice guideline) is reported as well.
     Low evidence = "no assertion criteria provided" (official 0 stars).
     Star scale: https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
     (before 2026-11-14 this script used a shifted scale, expert panel = 4 and
     multiple submitters = 3; its "3-4 star" set is the official >=2-star set).  Tests whether spatial clustering selects for
     higher-evidence positions among those with any pathogenic annotation.
     Also measures if expert-panel positions are enriched at hotspot residues
     versus non-hotspot pathogenic positions (partially non-circular because
     the algorithm uses binary pathogenic/benign labels, not review stars).

   S3 — Mutation/phenotype burden
     Ground truth: DMS (deep mutational scanning) functional scores from MaveDB.
     Burden-positive positions should show lower (more deleterious) functional
     scores in independent experimental assays.
     Proteins: TP53 (Giacomelli 2018, nutlin selection, urn:mavedb:00000068-b-1)
               BRCA1 (SGE Exon 2, urn:mavedb:00000097-a-1)

   Run:  node validation/validate-s1-s3.js
   ============================================================================ */
const fs = require('fs'), path = require('path');

// Load DataProcessor (for extractVariants)
const dpCode = fs.readFileSync(path.join(__dirname, '..', 'data.js'), 'utf8');
let DataProcessor; eval(dpCode.replace('const DataProcessor', 'DataProcessor'));

const S1_INCLUDE_PREDICTED = process.argv.includes('--include-predicted');   // S1 case set: clinical pathogenic only by default
// Load UFVAnalysis (for computeHotspots and computeResidueBurden)
const anCode = fs.readFileSync(path.join(__dirname, '..', 'analysis.js'), 'utf8');
let UFVAnalysis; eval(anCode.replace('const UFVAnalysis', 'UFVAnalysis'));
const { runHeader, fmtP } = require('./stats.js');

async function txt(u) { const r = await fetch(u); if (!r.ok) throw new Error(u + ' -> ' + r.status); return r.text(); }
async function jsn(u) { const r = await fetch(u, { headers: { Accept: 'application/json' } }); if (!r.ok) throw new Error(u + ' -> ' + r.status); return r.json(); }

// ---- PDB CA parser ----
function pdbCA(pdb) {
    const out = [], seen = new Set();
    for (const line of pdb.split('\n')) {
        if (!line.startsWith('ATOM') || line.slice(12, 16).trim() !== 'CA') continue;
        const resi = parseInt(line.slice(22, 26));
        if (seen.has(resi)) continue; seen.add(resi);
        out.push({ resi, chain: 'A', atom: 'CA', x: +line.slice(30, 38), y: +line.slice(38, 46), z: +line.slice(46, 54) });
    }
    return out;
}

// Mock viewer that UFVAnalysis.computeHotspots needs to call viewer.getModel().selectedAtoms()
function mockViewer(caAtoms) {
    return { getModel: () => ({ selectedAtoms: () => caAtoms }) };
}

// AlphaFold-like structure stub for computeHotspots (resi == uniPos for AlphaFold)
const AF_STRUCTURE = { source: 'AlphaFold', chainIds: null, chainId: null, mappedRanges: [] };

// ClinVar review stars: one definition, DataProcessor._clinvarStars (official scale; extractVariants stores the
// max over a variant's assertions as variant.clinvarStars, null = no ClinVar review status -> 0 here).
function maxStars(variant) {
    return variant.clinvarStars ?? 0;
}

// ================================================================
// S1 VALIDATION
// ================================================================
async function validateS1(id, label) {
    console.log(`\n--- S1: ${label} (${id}) ---`);
    let variation, pdb;
    try {
        [variation, pdb] = await Promise.all([
            jsn(`https://www.ebi.ac.uk/proteins/api/variation/${id}`),
            txt(`https://alphafold.ebi.ac.uk/files/AF-${id}-F1-model_v6.pdb`)
                .catch(() => txt(`https://alphafold.ebi.ac.uk/files/AF-${id}-F1-model_v4.pdb`)),
        ]);
    } catch (e) { console.log('  SKIPPED:', e.message); return; }

    const variants = DataProcessor.extractVariants(variation);
    const cas = pdbCA(pdb);
    const viewer = mockViewer(cas);
    const caByResi = new Map(cas.map(a => [a.resi, a]));

    // Run S1 hotspot algorithm
    // 2.3.1: hotspot cases are clinical (likely) pathogenic only unless --include-predicted; the evaluation pool below uses
    // the SAME case set (a predicted-deleterious variant has no ClinVar stars and would only dilute the pool at 0 stars).
    const hotspots = UFVAnalysis.computeHotspots(viewer, variants, AF_STRUCTURE, 8, [], { includePredicted: S1_INCLUDE_PREDICTED });
    const hotPos = hotspots.merged;  // Map<uniPos, tier>

    if (!hotPos || hotPos.size === 0) {
        // Say why: too few classified residues for the test (validity gate) is different from a test that ran and found nothing.
        const caseRe = UFVAnalysis.hotspotCaseRe(S1_INCLUDE_PREDICTED);
        const cases = new Set(variants.filter(v => caseRe.test(v.consequence || '')).map(v => v.position));
        const benign = new Set(variants.filter(v => !cases.has(v.position) && /benign/i.test(v.consequence || '')).map(v => v.position));
        const why = cases.size < 3 ? 'too few case residues for the test (validity gate)'
            : `the test ran (${hotspots.method || 'n/a'}) and found no significant cluster`;
        console.log(`  No hotspots: ${why}; ${cases.size} case positions, ${benign.size} benign-only positions`);
        return { protein: label.split(' ')[0] };
    }

    // Classify positions by star rating and hotspot status
    const pathPositions = new Map(); // uniPos -> {maxStars, inHotspot}
    variants.forEach(v => {
        if (!caByResi.has(v.position)) return;
        const stars = maxStars(v);
        const isPat = UFVAnalysis.hotspotCaseRe(S1_INCLUDE_PREDICTED).test(v.consequence || '');
        if (!isPat) return;
        const ex = pathPositions.get(v.position);
        if (!ex || stars > ex.stars) pathPositions.set(v.position, { stars, inHotspot: hotPos.has(v.position) });
    });

    const all = [...pathPositions.values()];
    const inHot = all.filter(p => p.inHotspot);
    const notHot = all.filter(p => !p.inHotspot);
    const pct = (n, d) => d ? (n / d * 100).toFixed(1) + '%' : 'n/a';
    const frac = (arr, k) => arr.filter(p => p.stars >= k).length / (arr.length || 1);
    // one-sided hypergeometric P(X >= x): x high-star positions among the n hotspot positions, drawn
    // without replacement from N pathogenic positions of which K are high-star (small-sample safe)
    const lf = (() => { const c = [0]; return m => { for (let i = c.length; i <= m; i++) c[i] = c[i - 1] + Math.log(i); return c[m]; }; })();
    const lC = (a, b) => (b < 0 || b > a) ? -Infinity : lf(a) - lf(b) - lf(a - b);
    const hyperP = (x, n, K, N) => { let p = 0; for (let i = x; i <= Math.min(n, K); i++) p += Math.exp(lC(K, i) + lC(N - K, n - i) - lC(N, n)); return Math.min(1, p); };

    console.log(`  Pathogenic positions in model: ${all.length} | in hotspot: ${inHot.length} | not in hotspot: ${notHot.length}`);
    console.log(`  Hotspot tiers: ${[...new Set([...hotPos.values()])].join(', ')}`);
    const out = { protein: label.split(' ')[0], id, all: all.length, inHot: inHot.length };
    for (const [k, what] of [[2, '≥2★ (multiple submitters / expert panel / guideline)'], [3, '≥3★ (expert panel / guideline)']]) {
        const n = arr => arr.filter(p => p.stars >= k).length;
        console.log(`  ${what}: HOTSPOT ${pct(n(inHot), inHot.length)} (${n(inHot)}) | NON-HOTSPOT ${pct(n(notHot), notHot.length)} | ALL ${pct(n(all), all.length)} (${n(all)})`);
        console.log(`    Enrichment of ${k === 2 ? '≥2★' : '≥3★'} at hotspot vs overall: ${(frac(inHot, k) / (frac(all, k) || 1e-9)).toFixed(2)}×   (max possible ${(1 / (frac(all, k) || 1e-9)).toFixed(2)}×; one-sided hypergeometric p = ${hyperP(n(inHot), inHot.length, n(all), all.length).toPrecision(2)})`);
        out['s' + k] = { hot: n(inHot), all: n(all), enr: frac(inHot, k) / (frac(all, k) || 1e-9), p: hyperP(n(inHot), inHot.length, n(all), all.length) };
    }

    // Also check 0★ positions (no assertion criteria) — should be LESS represented in hotspots
    const star0Hot = inHot.filter(p => p.stars === 0).length / (inHot.length || 1);
    const star0All = all.filter(p => p.stars === 0).length / (all.length || 1);
    console.log(`  Low-evidence (0★) fraction in hotspots: ${(star0Hot*100).toFixed(1)}%  vs overall: ${(star0All*100).toFixed(1)}%  → hotspots ${star0Hot < star0All ? 'deplete' : 'do NOT deplete'} low-evidence variants`);
    out.star0Hot = star0Hot; out.star0All = star0All;
    return out;
}

// ================================================================
// S3 VALIDATION
// ================================================================
function parseHgvsPro(hgvs) {
    // Parse "p.Arg273His" → position 273, or "p.Glu32Val" → 32
    if (!hgvs || hgvs === 'NA') return null;
    const m = hgvs.match(/p\.[A-Za-z*]{1,3}(\d+)/);
    return m ? parseInt(m[1]) : null;
}

async function parseMavedbScores(urn) {
    const r = await fetch(`https://api.mavedb.org/api/v1/score-sets/${urn}/scores`);
    if (!r.ok) return null;
    const text = await r.text();
    const lines = text.split(/\r?\n/);                          // MaveDB uses CRLF
    const header = lines[0].split(',').map(h => h.trim());
    const scoreIdx = header.indexOf('score');
    const hgvsIdx = header.indexOf('hgvs_pro');
    if (scoreIdx < 0 || hgvsIdx < 0) return null;
    const byPos = new Map(); // pos -> [scores]
    for (const line of lines.slice(1)) {
        if (!line.trim()) continue;
        const cols = line.split(',');
        const hgvs = (cols[hgvsIdx] || '').trim();
        const score = parseFloat((cols[scoreIdx] || '').trim());
        const pos = parseHgvsPro(hgvs);
        if (pos == null || !Number.isFinite(score)) continue;
        // skip synonymous (p.Xxx123= ) — not informative for missense effect
        if (/=\s*$/.test(hgvs)) continue;
        if (!byPos.has(pos)) byPos.set(pos, []);
        byPos.get(pos).push(score);
    }
    // Median score per position
    const medByPos = new Map();
    byPos.forEach((scores, pos) => {
        const s = scores.slice().sort((a, b) => a - b);
        medByPos.set(pos, s[s.length >> 1]);
    });
    return medByPos;
}

function median(arr) {
    if (!arr.length) return NaN;
    const s = arr.slice().sort((a, b) => a - b);
    return s[s.length >> 1];
}
function mean(arr) { return arr.length ? arr.reduce((a, b) => a + b, 0) / arr.length : NaN; }

async function validateS3(id, label, maveUrn, maveLabel, maveOffset = 0) {
    // maveOffset: add to MaveDB position to get UniProt position (for partial constructs)
    console.log(`\n--- S3: ${label} (${id}) | DMS: ${maveLabel} ---`);
    let variation, dmsScores;
    try {
        [variation, dmsScores] = await Promise.all([
            jsn(`https://www.ebi.ac.uk/proteins/api/variation/${id}`),
            parseMavedbScores(maveUrn),
        ]);
    } catch (e) { console.log('  SKIPPED:', e.message); return; }
    if (!dmsScores || dmsScores.size === 0) { console.log('  MaveDB scores unavailable'); return; }

    const variants = DataProcessor.extractVariants(variation);
    const burden = UFVAnalysis.computeResidueBurden(variants);

    if (burden.size === 0) { console.log('  No burden-positive residues detected'); return; }

    // Map MaveDB scores to UniProt positions
    const dmsUni = new Map();
    dmsScores.forEach((score, pos) => dmsUni.set(pos + maveOffset, score));

    // Split positions into burden+ and burden-
    const burdenPos = new Set(burden);
    const burdenPosScores = [], nonBurdenScores = [];
    dmsUni.forEach((score, uniPos) => {
        if (burdenPos.has(uniPos)) burdenPosScores.push(score);
        else nonBurdenScores.push(score);
    });

    const pct = (n, d) => d ? (n / d * 100).toFixed(1) + '%' : 'n/a';
    console.log(`  Burden-positive positions: ${burdenPos.size} | with DMS coverage: ${burdenPosScores.length} | non-burden w/ DMS: ${nonBurdenScores.length}`);
    if (burdenPosScores.length === 0) { console.log('  No overlap between burden positions and DMS coverage'); return; }

    // Direction-agnostic: a functionally important position has a LARGE-MAGNITUDE DMS effect
    // (mutations there strongly change function, either gain or loss). Measure |score − neutral|
    // where neutral = the median DMS score across all positions (the bulk-tolerant baseline).
    const allScores = [...dmsUni.values()];
    const neutral = median(allScores);
    const effB = burdenPosScores.map(s => Math.abs(s - neutral));
    const effN = nonBurdenScores.map(s => Math.abs(s - neutral));
    console.log(`  DMS |effect| from neutral (median): burden+ ${median(effB).toFixed(3)}   non-burden ${median(effN).toFixed(3)}  → burden+ effects are ${median(effB) > median(effN) ? 'LARGER (expected)' : 'not larger'}`);

    // Tail enrichment: fraction of positions among the top-20% strongest |effect| genome-wide.
    const sortedEff = allScores.map(s => Math.abs(s - neutral)).sort((a, b) => b - a);
    const top20 = sortedEff[Math.floor(0.20 * sortedEff.length)];
    const fracB = effB.filter(e => e >= top20).length / effB.length;
    const fracN = effN.filter(e => e >= top20).length / effN.length;
    console.log(`  Fraction in top-20% strongest DMS effect: burden+ ${pct(effB.filter(e=>e>=top20).length,effB.length)}   non-burden ${pct(effN.filter(e=>e>=top20).length,effN.length)}`);
    console.log(`  Enrichment of strong-effect DMS at burden+ positions: ${(fracB / (fracN || 1e-9)).toFixed(2)}×`);
}

(async () => {
    runHeader('S1 (SI): pathogenic-variant enrichment hotspots vs ClinVar review status',
        ['Cases: ' + (S1_INCLUDE_PREDICTED ? 'clinical pathogenic + predicted deleterious (--include-predicted)' : 'clinical pathogenic only (2.3.1 default)'),
         'Variants: EBI Proteins variation API; structure: AlphaFold DB; review status: NCBI ClinVar']);
    const s1 = [];
    s1.push(await validateS1('P04637', 'TP53 (disease mutations, DNA-binding domain)'));
    s1.push(await validateS1('P01116', 'KRAS (cancer driver, G12 hotspot)'));
    s1.push(await validateS1('P38398', 'BRCA1 (hereditary breast cancer)'));
    console.log('\nS1 summary (p = one-sided hypergeometric)');
    console.log('protein\tpathogenic_pos\tin_hotspot\t>=2star_hot/all\tenr_2star\tp_2star\t>=3star_hot/all\tenr_3star\tp_3star\t0star_hot\t0star_all');
    s1.forEach(r => console.log(!r || !r.s2 ? `${r ? r.protein : '?'}\tno hotspots` : [r.protein, r.all, r.inHot, `${r.s2.hot}/${r.s2.all}`, r.s2.enr.toFixed(2), fmtP(r.s2.p),
        `${r.s3.hot}/${r.s3.all}`, r.s3.enr.toFixed(2), fmtP(r.s3.p), (r.star0Hot * 100).toFixed(1) + '%', (r.star0All * 100).toFixed(1) + '%'].join('\t')));

    console.log('\n\n=== S3 quick check (BRCA1 exon 2 only; the SI S2 numbers come from validate-s3-full.js) ===');
    // TP53 Giacomelli 2018 nutlin selection (negative score = deleterious to p53 function)
    await validateS3('P04637', 'TP53', 'urn:mavedb:00000068-b-1', 'Giacomelli 2018 nutlin-3', 0);
    // BRCA1 SGE Exon 2 (covers residues in RING domain, offset ~2 for construct start)
    await validateS3('P38398', 'BRCA1', 'urn:mavedb:00000097-a-1', 'Findlay SGE Exon2', 0);
})();
