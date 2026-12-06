/* ============================================================================
   Frozen-input layer for the validation scripts (no change to their analysis code).

   The scripts read UniProt variation, AlphaFold DB, AlphaMissense, MaveDB and M-CSA
   live; those databases change, so the published numbers drift. Preload this module
   and every fetch() is recorded once and replayed afterwards:

     record (first run, online):
       UFV_SNAPSHOT=validation/snapshots/<YYYY-MM-DD> UFV_SNAPSHOT_MODE=record \
         node -r ./validation/snapshot.js validation/validate-s3-full.js
     replay (offline, byte-identical inputs):
       UFV_SNAPSHOT=validation/snapshots/<YYYY-MM-DD> \
         node -r ./validation/snapshot.js validation/validate-s3-full.js

   Each response is stored gzip-compressed as <sha1(method+url)>.gz; manifest.json
   lists url, method, HTTP status, retrieval time and the SHA-256 of the body, so the
   snapshot can be archived (e.g. on Zenodo) and verified.
   Modes: replay (default; a missing entry is an error), record (fetch + store
   missing entries, replay the rest), refresh (re-fetch everything).
   ============================================================================ */
const fs = require('fs'), path = require('path'), crypto = require('crypto'), zlib = require('zlib');

const DIR = process.env.UFV_SNAPSHOT;
const MODE = (process.env.UFV_SNAPSHOT_MODE || 'replay').toLowerCase();
if (DIR) {
    if (!['replay', 'record', 'refresh'].includes(MODE)) throw new Error('UFV_SNAPSHOT_MODE: replay | record | refresh');
    fs.mkdirSync(DIR, { recursive: true });
    const manPath = path.join(DIR, 'manifest.json');
    const manifest = fs.existsSync(manPath) ? JSON.parse(fs.readFileSync(manPath, 'utf8')) : { created: new Date().toISOString(), entries: {} };
    const save = () => fs.writeFileSync(manPath, JSON.stringify(manifest, null, 1));
    const liveFetch = globalThis.fetch;
    const stats = { replayed: 0, recorded: 0 };

    globalThis.fetch = async function (input, init = {}) {
        const url = typeof input === 'string' ? input : input.url;
        const method = (init.method || 'GET').toUpperCase();
        const key = crypto.createHash('sha1').update(method + ' ' + url).digest('hex');
        const file = path.join(DIR, key + '.gz');
        const ent = manifest.entries[key];
        if (ent && MODE !== 'refresh' && fs.existsSync(file)) {
            stats.replayed++;
            const body = zlib.gunzipSync(fs.readFileSync(file));
            const sha = crypto.createHash('sha256').update(body).digest('hex');
            if (sha !== ent.sha256) throw new Error(`snapshot corrupted: ${url}`);
            return new Response(method === 'HEAD' ? null : body, { status: ent.status, headers: { 'content-type': ent.type || '' } });
        }
        if (MODE === 'replay') throw new Error(`not in snapshot ${DIR} (run once with UFV_SNAPSHOT_MODE=record): ${method} ${url}`);
        const r = await liveFetch(input, init);
        const body = method === 'HEAD' ? Buffer.alloc(0) : Buffer.from(await r.arrayBuffer());
        fs.writeFileSync(file, zlib.gzipSync(body, { level: 9 }));
        manifest.entries[key] = {
            url, method, status: r.status, type: r.headers.get('content-type') || '',
            retrieved: new Date().toISOString(), bytes: body.length,
            sha256: crypto.createHash('sha256').update(body).digest('hex'),
        };
        stats.recorded++;
        if (stats.recorded % 20 === 0) save();
        return new Response(method === 'HEAD' ? null : body, { status: r.status, headers: r.headers });
    };
    process.on('exit', () => {
        save();
        process.stderr.write(`[snapshot] ${MODE}: ${stats.replayed} replayed, ${stats.recorded} recorded -> ${DIR}\n`);
    });
}
