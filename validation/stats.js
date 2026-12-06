/* Shared helpers for the validation scripts: run header (date, tool version, data source) and exact tests.
   No dependencies; exact log-factorial arithmetic. */
'use strict';
const fs = require('fs'), path = require('path');

const LF = [0];
function logFact(n) { for (let i = LF.length; i <= n; i++) LF[i] = LF[i - 1] + Math.log(i); return LF[n]; }
function logChoose(n, k) { return (k < 0 || k > n) ? -Infinity : logFact(n) - logFact(k) - logFact(n - k); }

/** P(X >= x) for X ~ Hypergeometric(N population, K successes, n draws). */
function hyperUpper(x, N, K, n) {
    const lo = Math.max(x, 0), hi = Math.min(K, n);
    if (lo > hi) return 0;
    const den = logChoose(N, n);
    let p = 0;
    for (let k = lo; k <= hi; k++) p += Math.exp(logChoose(K, k) + logChoose(N - K, n - k) - den);
    return Math.min(1, p);
}

/** One-sided Fisher exact test that group A has the larger hit fraction: a hits of nA vs b hits of nB. */
function fisherGreater(a, nA, b, nB) { return hyperUpper(a, nA + nB, a + b, nA); }

const fmtP = p => (p < 1e-4 ? p.toExponential(1) : p.toPrecision(2));

/** One header block for every script: what was run, when, on which data. */
function runHeader(title, extra = []) {
    const pkg = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'manifest.json'), 'utf8'));
    const snap = process.env.UFV_SNAPSHOT;
    let data = 'live APIs (fetched during this run)';
    if (snap) {
        let created = 'new';
        try { created = JSON.parse(fs.readFileSync(path.join(snap, 'manifest.json'), 'utf8')).created.slice(0, 10); } catch (_) { /* new snapshot */ }
        data = `snapshot ${path.basename(path.resolve(snap))} (created ${created}; mode ${process.env.UFV_SNAPSHOT_MODE || 'replay'})`;
    }
    console.log(`=== ${title} ===`);
    console.log(`Run ${new Date().toISOString().replace('T', ' ').slice(0, 19)} UTC | 3D Feature Viewer ${pkg.version} | Node ${process.version}`);
    console.log(`Data: ${data}`);
    extra.forEach(l => console.log(l));
}

module.exports = { hyperUpper, fisherGreater, fmtP, runHeader, logChoose };
