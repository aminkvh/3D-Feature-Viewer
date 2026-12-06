/* global DataProcessor */
const UFVApi = (() => {
    'use strict';

    const ALPHAFOLD_API = (id) => `https://alphafold.ebi.ac.uk/api/prediction/${id}`;
    const FEATURES_URL = (id) => `https://www.ebi.ac.uk/proteins/api/features/${id}`;
    const VARIATION_URL = (id) => `https://www.ebi.ac.uk/proteins/api/variation/${id}`;
    const PROTEOMICS_PTM_URL = (id) => `https://www.ebi.ac.uk/proteins/api/proteomics-ptm/${id}`;
    const UNIPROT_URL = (id) => `https://rest.uniprot.org/uniprotkb/${id}.json`;
    const AM_CSV_URL = (id) => `https://alphafold.ebi.ac.uk/files/AF-${id}-F1-aa-substitutions.csv`;
    const PAE_URL = (id, ver) => `https://alphafold.ebi.ac.uk/files/AF-${id}-F1-predicted_aligned_error_v${ver}.json`;
    const PDBe_BEST = (id) => `https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/${id}`;
    const PDBe_ENTRY = (pdb) => `https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/${pdb.toLowerCase()}`;
    const PDBe_MOLECULES = (pdb) => `https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/${pdb.toLowerCase()}`;
    const PDBe_SIFTS = (pdb) => `https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/${pdb.toLowerCase()}`;
    const PDBe_RESIDUES = (pdb) => `https://www.ebi.ac.uk/pdbe/api/pdb/entry/residue_listing/${pdb.toLowerCase()}`;
    const PDBe_PDB = (pdb) => `https://www.ebi.ac.uk/pdbe/entry-files/download/pdb${pdb.toLowerCase()}.ent`;
    const PDBe_CIF = (pdb) => `https://www.ebi.ac.uk/pdbe/entry-files/download/${pdb.toLowerCase()}.cif`;
    // 3D-Beacons (PDBe-KB) aggregates computed/predicted models (SWISS-MODEL, ModelArchive,
    // AlphaFold, PED, …) for a UniProt accession alongside experimental structures.
    const BEACONS_SUMMARY = (id) => `https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/${id}.json`;
    // RCSB Chemical Component Dictionary entry for a ligand CCD code (e.g. ABU = GABA).
    const LIGAND_CCD = (ccd) => `https://data.rcsb.org/rest/v1/core/chemcomp/${encodeURIComponent(String(ccd).toUpperCase())}`;
    // PubChem PUG-REST: the published 881-bit CACTVS 2D substructure fingerprint, by InChIKey.
    const PUBCHEM_FP = (ikey) => `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/${encodeURIComponent(ikey)}/property/Fingerprint2D/JSON`;
    // PubChem compound page for a ligand, resolved by InChIKey (PubChem redirects to the CID page).
    const pubchemUrl = (ikey) => ikey ? `https://pubchem.ncbi.nlm.nih.gov/compound/${encodeURIComponent(ikey)}` : null;
    // Resolve an InChIKey to its PubChem CID (cached) — needed for the 2D/3D similarity SEARCH pages, whose
    // URL keys on the CID (`#query=CID<cid> structure&tab=similarity[_3d]`), the real similarity hit lists.
    const _cidCache = new Map();
    function pubchemCid(ikey) {
        if (!ikey) return Promise.resolve(null);
        if (_cidCache.has(ikey)) return _cidCache.get(ikey);
        const p = fetchOptionalJson(`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/${encodeURIComponent(ikey)}/cids/JSON`)
            .then(j => j?.IdentifierList?.CID?.[0] ?? null).catch(() => null);
        _cidCache.set(ikey, p);
        return p;
    }
    const pubchemSimilarity2dUrl = (cid) => cid ? `https://pubchem.ncbi.nlm.nih.gov/#query=${encodeURIComponent('CID' + cid + ' structure')}&tab=similarity` : null;
    const pubchemSimilarity3dUrl = (cid) => cid ? `https://pubchem.ncbi.nlm.nih.gov/#query=${encodeURIComponent('CID' + cid + ' structure')}&tab=similarity_3d` : null;
    // Eager (no CID round-trip) similarity links keyed by InChIKey — PubChem resolves the InChIKey to the
    // compound, so these render IMMEDIATELY; the modal upgrades the href to the CID-based query above once
    // pubchemCid() resolves. Without this the 2D/3D links never appeared when the CID lookup was slow/failed.
    const pubchemSimilarity2dByKey = (ikey) => ikey ? `https://pubchem.ncbi.nlm.nih.gov/#query=${encodeURIComponent(ikey)}&tab=similarity` : null;
    const pubchemSimilarity3dByKey = (ikey) => ikey ? `https://pubchem.ncbi.nlm.nih.gov/#query=${encodeURIComponent(ikey)}&tab=similarity_3d` : null;
    // ProtVar (EMBL-EBI) per-residue predictors that complement AlphaMissense: conservation, EVE,
    // ESM1b, M3D structural effect and FoldX ΔΔG stability — keyed by UniProt accession + position.
    const PROTVAR_SCORE = (acc, pos) => `https://www.ebi.ac.uk/ProtVar/api/score/${acc}/${pos}`;
    // CADD is genomic (not in /score). ProtVar's /mapping endpoint maps a protein variant to its codon's
    // single-nucleotide variants, each carrying a caddScore — so ONE call per position returns CADD for
    // every SNV-reachable substitution. alt '*' makes ProtVar return the whole codon's SNV set (an
    // unreachable target → "show all"), which we key by the resulting amino acid.
    const PROTVAR_MAPPING = (q) => `https://www.ebi.ac.uk/ProtVar/api/mapping?q=${encodeURIComponent(q)}&assembly=AUTO`;
    const AA3_TO_1 = { Ala: 'A', Arg: 'R', Asn: 'N', Asp: 'D', Cys: 'C', Gln: 'Q', Glu: 'E', Gly: 'G', His: 'H', Ile: 'I', Leu: 'L', Lys: 'K', Met: 'M', Phe: 'F', Pro: 'P', Ser: 'S', Thr: 'T', Trp: 'W', Tyr: 'Y', Val: 'V' };
    async function fetchCaddByMut(acc, pos, wt) {
        const ref = (wt && /^[A-Z]$/.test(wt)) ? wt : 'A'; // ProtVar corrects a wrong ref from the sequence
        const j = await fetchOptionalJson(PROTVAR_MAPPING(`${acc} ${pos} ${ref} *`));
        const gvs = j?.content?.inputs?.[0]?.derivedGenomicVariants || [];
        const out = {};
        for (const gv of gvs) {
            const g = gv.genes?.[0]; if (!g || g.caddScore == null) continue;
            const iso = (g.isoforms || []).find(i => i.canonical) || g.isoforms?.[0];
            const aa1 = AA3_TO_1[iso?.variantAA]; if (!aa1) continue;
            if (out[aa1] == null || g.caddScore > out[aa1]) out[aa1] = g.caddScore; // most deleterious codon path
        }
        return out;
    }
    const PROTVAR_FOLDX = (acc, pos) => `https://www.ebi.ac.uk/ProtVar/api/prediction/foldx/${acc}/${pos}`;
    const PROTVAR_POCKET     = (acc, pos) => `https://www.ebi.ac.uk/ProtVar/api/prediction/pocket/${acc}/${pos}`;
    // Public: the raw ProtVar pocket endpoint for a residue, so the UI can link users to the source data.
    const protVarPocketUrl = (acc, pos) => PROTVAR_POCKET(String(acc || '').replace(/-\d+$/, ''), pos);
    // Hosts we will actually fetch a computed model file from (reputable model providers only).
    const BEACON_ALLOWED_HOSTS = new Set([
        'alphafold.ebi.ac.uk', 'www.ebi.ac.uk', 'files.rcsb.org', 'swissmodel.expasy.org',
        'www.modelarchive.org', 'modelarchive.org', 'proteinensemble.org', 'pdb-ihm.org',
        'alphafill.eu',
    ]);
    const RCSB_ENTRY_INSTANCES = (pdbId) =>
        'https://data.rcsb.org/graphql?query=' + encodeURIComponent(
            `{entry(entry_id:"${pdbId.toUpperCase()}"){polymer_entities{polymer_entity_instances{rcsb_polymer_entity_instance_container_identifiers{auth_asym_id}rcsb_polymer_instance_info{modeled_residue_count}}}}}`);

    // ---- Data provenance: which source / version / date every export is built from ------------------------------
    // One entry per (accession, source): {source, version, retrieved (local YYYY-MM-DD), url}. A repeated fetch refreshes
    // `retrieved` (and `url`; a known version is kept unless the new one is known too). Sources: DataProcessor.PROVENANCE_SOURCES.
    // Later tasks record their fetches with ONE call: UFVApi.provenance.record(uid, source, version, url).
    const _pad2 = n => String(n).padStart(2, '0');
    const _provHooks = { today: () => { const d = new Date(); return `${d.getFullYear()}-${_pad2(d.getMonth() + 1)}-${_pad2(d.getDate())}`; } };
    const _provStore = new Map();      // UID -> Map(source -> entry)
    let _provUid = null;               // the protein being viewed: PDBe / RCSB / AlphaFill requests are keyed by PDB id, not by accession
    const provenance = {
        _hooks: _provHooks,
        record(uid, source, version, url) {
            const key = String(uid || '').toUpperCase();
            if (!key || !DataProcessor.PROVENANCE_SOURCES.includes(source)) return;
            if (!_provStore.has(key)) _provStore.set(key, new Map());
            const old = _provStore.get(key).get(source);
            const ver = version == null || version === '' ? (old ? old.version : null) : String(version);
            const day = old && old.retrieved > _provHooks.today() ? old.retrieved : _provHooks.today();   // latest date wins
            _provStore.get(key).set(source, { source, version: ver, retrieved: day, url: url || (old ? old.url : '') });
        },
        // gnomAD / MaveDB are recorded only once their data is IN use: after a successful merge / once the layer is applied.
        noteGnomadMerge(uid, status, version) { if (status === 'ok') this.record(uid, 'gnomAD', version || 'gnomad_r4', GNOMAD_URL); },
        noteDmsApplied(uid, urn) { this.record(uid, 'MaveDB', urn, `${MAVE_URL}/score-sets/${urn}`); },
        list(uid) {
            const m = _provStore.get(String(uid || '').toUpperCase());
            return m ? DataProcessor.PROVENANCE_SOURCES.filter(s => m.has(s)).map(s => ({ ...m.get(s) })) : [];
        },
        header(uid, used) { return DataProcessor.provenanceHeader(uid, this.list(uid), used); },
        reset() { _provStore.clear(); _provUid = null; },
    };
    // URL -> {source, uid, release} for every request the viewer makes to a provenance source (api.js fetchJson/fetchOptionalText).
    const _baseAcc = a => String(a || '').toUpperCase().replace(/-\d+$/, '');
    function _provFor(url) {
        let m;
        if ((m = /^https:\/\/rest\.uniprot\.org\/uniprotkb\/([A-Za-z0-9-]+)/.exec(url))) return { source: 'UniProt', uid: _baseAcc(m[1]), release: true };
        if ((m = /^https:\/\/www\.ebi\.ac\.uk\/proteins\/api\/[a-z-]+\/([A-Za-z0-9-]+)/.exec(url))) return { source: 'EBI variation', uid: _baseAcc(m[1]) };
        if ((m = /^https:\/\/alphafold\.ebi\.ac\.uk\/files\/AF-([A-Za-z0-9-]+?)-F1-aa-substitutions/.exec(url))) return { source: 'AlphaMissense', uid: _baseAcc(m[1]) };
        if ((m = /^https:\/\/alphafold\.ebi\.ac\.uk\/(?:api\/prediction\/|files\/AF-)([A-Za-z0-9-]+?)(?:-F1|$)/.exec(url))) return { source: 'AlphaFold DB', uid: _baseAcc(m[1]) };
        if ((m = /^https:\/\/www\.ebi\.ac\.uk\/ProtVar\/api\/(?:score|prediction\/\w+)\/([A-Za-z0-9-]+)\//.exec(url)) || (m = /^https:\/\/www\.ebi\.ac\.uk\/ProtVar\/api\/mapping\?q=([A-Za-z0-9-]+)/.exec(url))) return { source: 'ProtVar', uid: _baseAcc(m[1]) };
        if (/^https:\/\/www\.ebi\.ac\.uk\/pdbe\/api\//.test(url)) return { source: 'PDBe/SIFTS', uid: _provUid };
        if (/^https:\/\/data\.rcsb\.org\//.test(url)) return { source: 'RCSB', uid: _provUid };
        if (/^https:\/\/alphafill\.eu\//.test(url)) return { source: 'AlphaFill', uid: _provUid };
        if ((m = /^https:\/\/www\.ebi\.ac\.uk\/pdbe\/pdbe-kb\/3dbeacons\/api\/uniprot\/summary\/([A-Za-z0-9-]+)/.exec(url))) return { source: '3D-Beacons', uid: _baseAcc(m[1]) };
        if ((m = /^https:\/\/www\.ebi\.ac\.uk\/pdbe\/graph-api\/uniprot\/[a-z_]+\/([A-Za-z0-9-]+)/.exec(url))) return { source: 'PDBe-KB', uid: _baseAcc(m[1]) };
        if (/^https:\/\/api\.platform\.opentargets\.org\//.test(url)) return { source: 'Open Targets', uid: _provUid };
        if (/^https:\/\/pubchem\.ncbi\.nlm\.nih\.gov\/rest\//.test(url)) return { source: 'PubChem', uid: _provUid };
        return null;
    }
    // X-UniProt-Release is exposed to extension pages (Access-Control-Expose-Headers); when a browser hides it the version stays null.
    function _provNote(url, res) {
        const p = _provFor(url);
        if (!p || !p.uid) return;
        let rel = null;
        if (p.release) { try { rel = res.headers && res.headers.get('x-uniprot-release'); } catch (_) { rel = null; } }
        provenance.record(p.uid, p.source, rel, p.source === 'RCSB' ? url.split('?')[0] : url);   // (the RCSB GraphQL query is not part of the address)
    }

    // ---- Timeouts and the source-failure log ---------------------------------------------------------------------
    // Every request gets a timeout (DataProcessor.FETCH_TIMEOUT_MS; structure files STRUCTURE_TIMEOUT_MS) unless the caller
    // passes its own signal. A request that times out, cannot connect, or gets HTTP 5xx / 429 is logged under its source
    // name; HTTP 404 is "no such entry", not a failure. The modal reads the log (failuresSince) to say WHICH source failed
    // instead of showing an empty layer or "No 3D structures found".
    const _failLog = [];               // {seq, source, kind ('timeout'|'network'|'http <code>'), url}
    let _failSeq = 0;
    const _HOST_LABEL = { 'rest.uniprot.org': 'UniProt', 'www.ebi.ac.uk': 'EBI', 'alphafold.ebi.ac.uk': 'AlphaFold DB',
        'files.rcsb.org': 'RCSB', 'data.rcsb.org': 'RCSB', 'gnomad.broadinstitute.org': 'gnomAD', 'api.mavedb.org': 'MaveDB',
        'eutils.ncbi.nlm.nih.gov': 'ClinVar (NCBI)', 'alphafill.eu': 'AlphaFill' };
    function sourceOf(url) {
        const ep = /^https:\/\/www\.ebi\.ac\.uk\/proteins\/api\/([a-z-]+)\//.exec(url);   // name the endpoint: which layer is missing
        if (ep) return ep[1] === 'variation' ? 'EBI variation' : ep[1] === 'features' ? 'EBI features' : 'EBI ' + ep[1];
        const p = _provFor(url);
        if (p) return p.source;
        let host = '';
        try { host = new URL(url).hostname; } catch (_) { return 'network'; }
        if (host === 'www.ebi.ac.uk' && /\/ProtVar\//.test(url)) return 'ProtVar';
        return _HOST_LABEL[host] || host;
    }
    function _noteFail(url, kind) {
        _failLog.push({ seq: ++_failSeq, source: sourceOf(url), kind, url });
        if (_failLog.length > 200) _failLog.splice(0, _failLog.length - 200);
    }
    /** A mark for failuresSince (take it before a batch of requests). */
    function failMark() { return _failSeq; }
    /** Distinct failed sources since `mark`: [{source, kind}] in first-failure order. */
    function failuresSince(mark) {
        const out = new Map();
        _failLog.forEach(f => { if (f.seq > mark && !out.has(f.source)) out.set(f.source, { source: f.source, kind: f.kind }); });
        return [...out.values()];
    }
    /** One line naming the failed sources: 'EBI variation (timed out), 3D-Beacons (HTTP 503)'. */
    function failureText(list) {
        const k = x => x.kind === 'timeout' ? 'timed out' : x.kind === 'network' ? 'unreachable' : x.kind.replace(/^http /, 'HTTP ');
        return (list || []).map(x => `${x.source} (${k(x)})`).join(', ');
    }
    async function _timedFetch(url, opts = {}, ms = DataProcessor.FETCH_TIMEOUT_MS) {
        const o = { ...opts };
        if (!o.signal && ms && typeof AbortSignal !== 'undefined' && AbortSignal.timeout) o.signal = AbortSignal.timeout(ms);
        let res;
        try {
            res = await fetch(url, o);
        } catch (err) {
            _noteFail(url, err && (err.name === 'TimeoutError' || err.name === 'AbortError') ? 'timeout' : 'network');
            throw err;
        }
        if (res && (res.status >= 500 || res.status === 429)) _noteFail(url, 'http ' + res.status);
        return res;
    }

    async function fetchJson(url, options = {}) {
        const res = await _timedFetch(url, { headers: { Accept: 'application/json' }, ...options });
        if (!res.ok) throw new Error(`${url} failed: ${res.status}`);
        const j = await res.json();
        if (j !== null) _provNote(url, res);
        return j;
    }

    async function fetchOptionalJson(url) {
        try {
            return await fetchJson(url);
        } catch (_) {
            return null;
        }
    }

    async function fetchOptionalText(url) {
        try {
            const res = await _timedFetch(url);
            if (!res.ok) return null;
            _provNote(url, res);
            return res.text();
        } catch (_) {
            return null;
        }
    }

    function parseAmCsv(text) {
        if (!text) return new Map();
        const map = new Map();
        const lines = text.split('\n');
        for (let i = 1; i < lines.length; i++) {
            const line = lines[i].trim();
            if (!line) continue;
            const comma = line.indexOf(',');
            if (comma < 0) continue;
            const variant = line.slice(0, comma);
            const score = Number(line.slice(comma + 1).split(',')[0]);
            if (variant && Number.isFinite(score)) map.set(variant, score);
        }
        return map;
    }

    async function fetchText(url) {
        const res = await _timedFetch(url, {}, DataProcessor.STRUCTURE_TIMEOUT_MS);
        if (!res.ok) throw new Error(`${url} failed: ${res.status}`);
        const len = parseInt(res.headers.get('content-length') || '0', 10);
        if (len > 50 * 1024 * 1024) throw new Error('Structure file is larger than 50 MB');
        const text = await res.text();
        if (text.length > 50 * 1024 * 1024) throw new Error('Structure file is larger than 50 MB');
        return text;
    }

    // The AlphaFold DB version of `uid` (prediction lookup; no model download), recorded when not yet known. Every export built on an
    // AlphaFold model calls this first, so its header never lacks the version. -> 'v6' | null
    async function ensureAlphaFoldVersion(uid) {
        const known = provenance.list(uid).find(r => r.source === 'AlphaFold DB' && r.version);
        if (known) return known.version;
        await getAlphaFoldStructure(_baseAcc(uid), 0);       // the same lookup the viewer uses (prediction API, else version probe); records the version
        const r = provenance.list(uid).find(x => x.source === 'AlphaFold DB' && x.version);
        return r ? r.version : null;
    }

    async function getAlphaFoldStructure(id, sequenceLength) {
        let entries = [];
        try {
            const data = await fetchJson(ALPHAFOLD_API(id));
            entries = Array.isArray(data) ? data : [];
        } catch (_) {
            entries = [];
        }

        let entry = entries.find(e => e.pdbUrl) || null;
        if (!entry) {
            for (const ver of [6, 5, 4, 3]) {
                const url = `https://alphafold.ebi.ac.uk/files/AF-${id}-F1-model_v${ver}.pdb`;
                try {
                    const probe = await _timedFetch(url, { method: 'HEAD' });
                    if (probe.ok) {
                        entry = { pdbUrl: url, modelCreatedDate: '', latestVersion: ver };
                        break;
                    }
                } catch (_) {}
            }
        }
        if (!entry?.pdbUrl) return null;
        _provUid = String(id).toUpperCase();
        provenance.record(id, 'AlphaFold DB', entry.latestVersion ? `v${entry.latestVersion}` : null, ALPHAFOLD_API(id));
        return {
            id: `AF-${id}`,
            label: `AlphaFold ${id}`,
            source: 'AlphaFold',
            pdbId: null,
            chainId: null,
            url: entry.pdbUrl,
            method: 'Predicted model',
            resolution: null,
            coverage: 100,
            rangeText: sequenceLength ? `1-${sequenceLength}` : 'full sequence',
            mappedRanges: sequenceLength ? [{ uniprotStart: 1, uniprotEnd: sequenceLength, pdbStart: 1, pdbEnd: sequenceLength, chainId: null }] : [],
            otherChains: false,
            mappingStatus: 'AlphaFold numbering follows UniProt sequence positions.',
            version: entry.latestVersion || '',
        };
    }

    function normalizeBestStructure(item, sequenceLength) {
        const start = parseInt(item.uniprot_start || item.unp_start || item.start || 0, 10);
        const end = parseInt(item.uniprot_end || item.unp_end || item.end || 0, 10);
        const pdbStart = parseInt(item.pdb_start || item.start || start || 0, 10);
        const pdbEnd = parseInt(item.pdb_end || item.end || end || 0, 10);
        const covered = start && end ? Math.max(0, end - start + 1) : 0;
        // PDBe's item.coverage is "SIFTS range coverage" (unp_end-unp_start+1 / seq_length),
        // which equals 1.0 whenever the SIFTS mapping spans the whole UniProt sequence — even
        // when many loop residues inside that range are unresolved in the electron density.
        // Don't use it as a display value: it overstates observed coverage for large EM structures.
        // decoratePdbStructures overwrites this with the true RCSB modeled_residue_count ratio.
        // Use the range estimate only as a deduplication key (not as a label — that comes from RCSB).
        const coverage = sequenceLength && covered ? Math.round((covered / sequenceLength) * 1000) / 10 : 0;
        return {
            id: `${String(item.pdb_id || item.pdbId || '').toUpperCase()}_${item.chain_id || item.chain || 'A'}`,
            label: `${String(item.pdb_id || '').toUpperCase()} chain ${item.chain_id || item.chain || '?'}`,
            source: 'PDB',
            pdbId: String(item.pdb_id || '').toUpperCase(),
            chainId: item.chain_id || item.chain || '',
            url: PDBe_PDB(item.pdb_id || ''),
            cifUrl: PDBe_CIF(item.pdb_id || ''),
            method: item.experimental_method || item.method || 'Experimental',
            resolution: item.resolution || null,
            coverage,
            rangeText: start && end ? `${start}-${end}` : 'mapping unavailable',
            mappedRanges: start && end ? [{ uniprotStart: start, uniprotEnd: end, pdbStart, pdbEnd, chainId: item.chain_id || item.chain || '' }] : [],
            otherChains: false,
            mappingStatus: start && end ? 'Mapped with PDBe/SIFTS best-structure data.' : 'Residue mapping unavailable.',
        };
    }

    // Cache residue_listing responses keyed by pdbId (lower-case) so multiple chains
    // of the same structure share a single fetch.
    const _residueListing = new Map(); // pdbId → Promise<json|null>
    function fetchResidueListing(pdbId) {
        const key = pdbId.toLowerCase();
        if (!_residueListing.has(key)) _residueListing.set(key, fetchOptionalJson(PDBe_RESIDUES(pdbId)));
        return _residueListing.get(key);
    }

    // Return the raw residue array for one chain (or [] if not found).
    async function fetchChainResidues(pdbId, chainId) {
        const listing = await fetchResidueListing(pdbId);
        if (!listing) return [];
        const mols = listing[pdbId.toLowerCase()]?.molecules || [];
        for (const mol of mols)
            for (const chain of (mol.chains || []))
                if (chain.chain_id === chainId) return chain.residues || [];
        return [];
    }

    /**
     * Build a Map from SEQRES residue_number → author_residue_number for one chain.
     * Used to correct SIFTS segments where author_residue_number is null.
     */
    async function buildSeqresToAuthorMap(pdbId, chainId) {
        const residues = await fetchChainResidues(pdbId, chainId);
        if (!residues.length) return null;
        const map = new Map();
        for (const r of residues)
            if (r.author_residue_number != null) map.set(r.residue_number, r.author_residue_number);
        return map.size > 0 ? map : null;
    }

    // Cache entry-level RCSB data (one request per PDB entry covers all chains).
    const _rcsbEntryCache = new Map();
    function fetchRcsbEntry(pdbId) {
        const key = pdbId.toLowerCase();
        if (!_rcsbEntryCache.has(key))
            _rcsbEntryCache.set(key, fetchOptionalJson(RCSB_ENTRY_INSTANCES(pdbId)));
        return _rcsbEntryCache.get(key);
    }

    // Cache the per-entry SIFTS mapping (covers our protein AND all partner proteins).
    const _siftsCache = new Map();
    function fetchSifts(pdbId) {
        const key = pdbId.toLowerCase();
        if (!_siftsCache.has(key)) _siftsCache.set(key, fetchOptionalJson(PDBe_SIFTS(pdbId)));
        return _siftsCache.get(key);
    }

    // How many distinct partner accessions we will fetch variant data for (bounds network use
    // on large hetero-complexes).
    const PARTNER_ACCESSION_CAP = 8;
    // Max simultaneous structure-decoration fetch groups. Proteins mapped to dozens/hundreds of
    // PDB chains would otherwise open hundreds of parallel requests at once (a request storm that
    // hammers EBI/RCSB and can stall the browser). Bounding concurrency keeps every structure
    // available while spreading the load.
    const DECORATE_CONCURRENCY = 8;

    /** Run `fn` over `items` with at most `limit` in flight at once (bounded concurrency). */
    async function mapPool(items, limit, fn) {
        const ret = new Array(items.length);
        let next = 0;
        async function worker() {
            while (next < items.length) {
                const i = next++;
                ret[i] = await fn(items[i], i);
            }
        }
        await Promise.all(Array.from({ length: Math.min(limit, items.length) }, worker));
        return ret;
    }

    /**
     * From the per-entry SIFTS mapping, list the OTHER proteins (different UniProt accession)
     * present in this PDB entry and the chains they occupy.  Used so the 3-D hotspot test can
     * account for disease residues on neighbouring partner proteins — without annotating them.
     * Returns [{ accession, chainId, uniprotStart, uniprotEnd, startAuthor, startSeqres }].
     */
    async function extractPartnerMappings(pdbId, uniprotId, ourChainIds) {
        const sifts = await fetchSifts(pdbId);
        const uni = sifts?.[pdbId.toLowerCase()]?.UniProt;
        if (!uni) return [];
        const ourId = (uniprotId || '').toUpperCase();
        const ourBase = ourId.split('-')[0];
        const ours = new Set(ourChainIds || []);
        const out = [];
        for (const [acc, entry] of Object.entries(uni)) {
            const accU = acc.toUpperCase();
            if (accU === ourId || accU === ourBase) continue; // our protein, skip
            (entry.mappings || []).forEach(m => {
                if (ours.has(m.chain_id)) return; // chain already counted as ours
                out.push({
                    accession: acc,
                    chainId: m.chain_id,
                    uniprotStart: m.unp_start,
                    uniprotEnd: m.unp_end,
                    startAuthor: m.start?.author_residue_number ?? null,
                    startSeqres: m.start?.residue_number ?? null,
                });
            });
        }
        return out;
    }

    // Build a UniProt-position → PDB author-residue resolver for one partner chain mapping.
    async function partnerUniToAuthor(pdbId, m) {
        if (m.startAuthor != null) {
            return pos => m.startAuthor + (pos - m.uniprotStart); // linear author numbering
        }
        // Author numbers absent in SIFTS — fall back to the residue_listing seqres→author map.
        const map = await buildSeqresToAuthorMap(pdbId, m.chainId);
        if (map && m.startSeqres != null) {
            return pos => map.get(m.startSeqres + (pos - m.uniprotStart)) ?? null;
        }
        return () => null;
    }

    // Cache classified partner residues per (pdbId, structure identity) so re-opening a
    // structure doesn't refetch partner variant data.
    const _partnerClassifiedCache = new Map();

    /**
     * Fetch variant data for the partner proteins of a loaded structure and map their
     * pathogenic / benign positions to PDB author residue numbers on the partner chains.
     * Returns [{ chainId, pdbResi, path }] — `path` true = pathogenic, false = benign-only.
     * Used by computeHotspots to fold neighbouring-protein disease residues into the spatial
     * enrichment test.  Annotations for these proteins are NOT displayed.
     * Cases follow computeHotspots: clinical pathogenic only, plus predicted deleterious with includePredicted.
     */
    async function loadPartnerClassified(structure, includePredicted = false) {
        const partners = structure?.partners || [];
        if (!partners.length) return [];
        const cacheKey = `${structure.pdbId || structure.id}|${(structure.chainIds || [structure.chainId]).join(',')}|${includePredicted ? 'pred' : 'clin'}`;
        if (_partnerClassifiedCache.has(cacheKey)) return _partnerClassifiedCache.get(cacheKey);

        const promise = (async () => {
            // Group mappings by accession; cap the number of distinct proteins we fetch.
            const byAcc = new Map();
            partners.forEach(p => { if (!byAcc.has(p.accession)) byAcc.set(p.accession, []); byAcc.get(p.accession).push(p); });
            const accs = [...byAcc.keys()].slice(0, PARTNER_ACCESSION_CAP);
            const points = [];
            await Promise.all(accs.map(async acc => {
                const variation = await fetchOptionalJson(VARIATION_URL(acc));
                const variants = DataProcessor.extractVariants(variation);
                if (!variants.length) return;
                const pathSet = new Set();
                const caseRe = includePredicted ? /pathogenic|deleterious/i : /pathogenic/i;
                variants.forEach(v => { if (caseRe.test(v.consequence || '')) pathSet.add(v.position); });
                const benignSet = new Set();
                variants.forEach(v => { if (!pathSet.has(v.position) && /benign/i.test(v.consequence || '')) benignSet.add(v.position); });
                if (!pathSet.size && !benignSet.size) return;
                for (const m of byAcc.get(acc)) {
                    const resolve = await partnerUniToAuthor(structure.pdbId, m);
                    const add = (set, path) => set.forEach(pos => {
                        if (pos < m.uniprotStart || pos > m.uniprotEnd) return;
                        const author = resolve(pos);
                        if (author != null) points.push({ chainId: m.chainId, pdbResi: author, path });
                    });
                    add(pathSet, true);
                    add(benignSet, false);
                }
            }));
            return points;
        })();
        _partnerClassifiedCache.set(cacheKey, promise);
        return promise;
    }

    // Auth → mmCIF-label residue map for an RCSB strucmotif (pocket) search. Mol*'s label_seq_id (from the
    // PDBe CIF) does NOT match RCSB's deposited mmCIF, so we derive the real label ids from PDBe's
    // residue_listing: struct_asym_id = label_asym_id, residue_number = label_seq_id, keyed by auth chain +
    // author_residue_number. Cached per entry. Returns Map("authChain|authResi" -> {labelAsym, labelSeq}).
    const _resLabelCache = new Map();
    function fetchPocketLabelIds(pdbId) {
        const key = String(pdbId || '').toLowerCase();
        if (!key) return Promise.resolve(new Map());
        if (_resLabelCache.has(key)) return _resLabelCache.get(key);
        const p = (async () => {
            const map = new Map();
            const j = await fetchOptionalJson(`https://www.ebi.ac.uk/pdbe/api/pdb/entry/residue_listing/${key}`);
            for (const mol of (j?.[key]?.molecules || []))
                for (const ch of (mol.chains || [])) {
                    const labelAsym = ch.struct_asym_id, authChain = ch.chain_id;
                    if (!labelAsym) continue;
                    for (const r of (ch.residues || [])) {
                        if (r.author_residue_number == null || r.residue_number == null) continue;
                        map.set(`${authChain}|${r.author_residue_number}`, { labelAsym, labelSeq: r.residue_number });
                    }
                }
            return map;
        })();
        _resLabelCache.set(key, p);
        return p;
    }

    // Full partner-protein annotations for DISPLAY (multichain): for every partner chain, fetch that
    // protein's variants and map each annotated UniProt position to its PDB author residue on that chain,
    // keeping the full variant objects so the residue panel/sphere colouring can use them. Returns
    // [{ chainId, accession, byResi: Map(pdbResi -> { uniPos, variants }) }]. Cached per structure.
    const _partnerAnnotCache = new Map();
    async function loadPartnerAnnotations(structure) {
        const partners = structure?.partners || [];
        if (!partners.length) return [];
        const cacheKey = `A|${structure.pdbId || structure.id}|${(structure.chainIds || [structure.chainId]).join(',')}`;
        if (_partnerAnnotCache.has(cacheKey)) return _partnerAnnotCache.get(cacheKey);
        const promise = (async () => {
            const byAcc = new Map();
            partners.forEach(p => { if (!byAcc.has(p.accession)) byAcc.set(p.accession, []); byAcc.get(p.accession).push(p); });
            const accs = [...byAcc.keys()].slice(0, PARTNER_ACCESSION_CAP);
            const out = [];
            await Promise.all(accs.map(async acc => {
                // Disease variants + PTMs + sites: used for OUR-cutoff focus colouring of partner neighbours,
                // the Nearby list, and the opt-in partner sphere layers (Partners accordion).
                const [variation, features] = await Promise.all([fetchOptionalJson(VARIATION_URL(acc)), fetchOptionalJson(FEATURES_URL(acc))]);
                const variants = DataProcessor.extractVariants(variation);
                DataProcessor.computeDiseaseColors(variants); // assign each partner variant a per-disease colour
                const ptms = DataProcessor.extractPTMs(features);
                DataProcessor.groupPTMsByCategory(ptms); // assigns each PTM a category colour (mutates items)
                const sites = DataProcessor.extractSites(features);
                if (!variants.length && !ptms.length && !sites.length) return;
                const byUni = new Map();
                const ensure = (pos) => { if (!byUni.has(pos)) byUni.set(pos, { variants: [], ptms: [], sites: [] }); return byUni.get(pos); };
                variants.forEach(v => ensure(v.position).variants.push(v));
                ptms.forEach(p => { ensure(p.position).ptms.push(p); if (p.endPosition && p.endPosition !== p.position) ensure(p.endPosition).ptms.push({ ...p, position: p.endPosition }); });
                sites.forEach(s => { const end = s.endPosition || s.position; for (let pos = s.position; pos <= end; pos++) ensure(pos).sites.push(s); });
                for (const m of byAcc.get(acc)) {
                    const resolve = await partnerUniToAuthor(structure.pdbId, m);
                    const byResi = new Map();
                    byUni.forEach((data, uniPos) => {
                        if (uniPos < m.uniprotStart || uniPos > m.uniprotEnd) return;
                        const author = resolve(uniPos);
                        if (author != null) byResi.set(author, { uniPos, variants: data.variants, ptms: data.ptms, sites: data.sites });
                    });
                    if (byResi.size) out.push({ chainId: m.chainId, accession: acc, byResi });
                }
            }));
            return out;
        })();
        _partnerAnnotCache.set(cacheKey, promise);
        return promise;
    }

    // Fetch modelled residue count matching by author chain ID (auth_asym_id),
    // not label_asym_id, so auxiliary/accessory subunits don't get mixed up.
    async function fetchModelledResidueCount(pdbId, chainId) {
        const data = await fetchRcsbEntry(pdbId);
        const entities = data?.data?.entry?.polymer_entities || [];
        for (const entity of entities)
            for (const inst of (entity.polymer_entity_instances || []))
                if (inst.rcsb_polymer_entity_instance_container_identifiers?.auth_asym_id === chainId)
                    return inst.rcsb_polymer_instance_info?.modeled_residue_count ?? null;
        return null;
    }

    async function decoratePdbStructures(structures, uniprotId, sequenceLength) {
        await mapPool(structures, DECORATE_CONCURRENCY, async s => {
            if (!s.pdbId) return;
            const [summary, molecules, sifts] = await Promise.all([
                fetchOptionalJson(PDBe_ENTRY(s.pdbId)),
                fetchOptionalJson(PDBe_MOLECULES(s.pdbId)),
                uniprotId ? fetchSifts(s.pdbId) : Promise.resolve(null),
            ]);
            const sum = summary?.[s.pdbId.toLowerCase()]?.[0];
            if (sum) {
                s.method = sum.experimental_method?.[0] || s.method;
                s.resolution = s.resolution || sum.resolution;
                s.title = sum.title || '';
            }
            const mols = molecules?.[s.pdbId.toLowerCase()] || [];
            const currentChains = new Set([s.chainId]);
            s.otherChains = mols.some(m => (m.in_chains || []).some(c => !currentChains.has(c)));
            const chainMol = mols.find(m => (m.in_chains || []).includes(s.chainId));
            if (chainMol) s.chainName = chainMol.molecule_name?.[0] || chainMol.molecule_type || '';

            // ⚛ Chimeric flag — ONLY when OUR protein's own chain is the chimera: its entity spans >1 source
            // organism, OR SIFTS maps >1 distinct UniProt entry to it (a fusion). A complex that merely
            // CONTAINS other-organism chains (e.g. a mouse Fab fiducial on a human target) is NOT flagged —
            // our protein there is not chimeric, and its mapping is intact.
            const ourOrgs = [...new Set((chainMol?.source || []).map(src => src.organism_scientific_name).filter(Boolean))];
            let ourAccCount = 0;
            const siftsUni0 = sifts?.[s.pdbId.toLowerCase()]?.UniProt;
            if (siftsUni0) for (const acc of Object.keys(siftsUni0)) { if ((siftsUni0[acc].mappings || []).some(m => m.chain_id === s.chainId)) ourAccCount++; }
            s.organisms = ourOrgs;
            s.chimeric = ourOrgs.length > 1 || ourAccCount > 1;

            // Override mappedRanges with accurate SIFTS per-segment mappings
            if (uniprotId && sifts) {
                const siftsUni = sifts?.[s.pdbId.toLowerCase()]?.UniProt;
                if (siftsUni) {
                    let siftsEntry = siftsUni[uniprotId] || siftsUni[uniprotId.split('-')[0]];
                    if (!siftsEntry) {
                        const key = Object.keys(siftsUni).find(k => k.toUpperCase() === uniprotId.toUpperCase());
                        if (key) siftsEntry = siftsUni[key];
                    }
                    if (siftsEntry?.mappings) {
                        const rawMappings = siftsEntry.mappings.filter(m => m.chain_id === s.chainId);

                        // Detect segments where SIFTS didn't provide author_residue_number.
                        // In that case we look up the residue_listing API to get the exact
                        // author numbering (the number 3Dmol.js reads from ATOM records).
                        const needsCorrection = rawMappings.some(
                            m => m.start?.author_residue_number == null && m.start?.residue_number != null
                        );
                        let seqresToAuthor = null;
                        if (needsCorrection) {
                            seqresToAuthor = await buildSeqresToAuthorMap(s.pdbId, s.chainId);
                        }

                        /** Resolve the correct PDB author residue number for one endpoint. */
                        function resolveAuthorResi(endpoint, unpFallback) {
                            if (endpoint?.author_residue_number != null) return endpoint.author_residue_number;
                            if (seqresToAuthor && endpoint?.residue_number != null) {
                                const author = seqresToAuthor.get(endpoint.residue_number);
                                if (author != null) return author;
                            }
                            return unpFallback; // last resort: identity with UniProt position
                        }

                        const chainMappings = rawMappings
                            .map(m => ({
                                uniprotStart: m.unp_start,
                                uniprotEnd: m.unp_end,
                                pdbStart: resolveAuthorResi(m.start, m.unp_start),
                                pdbEnd: resolveAuthorResi(m.end, m.unp_end),
                                chainId: m.chain_id,
                            }))
                            .sort((a, b) => a.uniprotStart - b.uniprotStart);

                        if (chainMappings.length > 0) {
                            s.mappedRanges = chainMappings;
                            const uniStart = Math.min(...chainMappings.map(r => r.uniprotStart));
                            const uniEnd = Math.max(...chainMappings.map(r => r.uniprotEnd));
                            s.rangeText = `${uniStart}-${uniEnd}`;
                            s.mappingStatus = `Mapped with SIFTS (${chainMappings.length} segment${chainMappings.length > 1 ? 's' : ''})`;
                        }
                    } else {
                        // SIFTS was fetched but has no entry for this protein (e.g. chimeric
                        // or engineered structures like 6CDU).  best_structures returns
                        // sequential SEQRES positions in start/end, which differ from the
                        // author residue numbers actually stored in the PDB ATOM records.
                        // Fetch the residue_listing to build a SEQRES→author map so that
                        // viewer.js can resolve every UniProt position to the correct resi.
                        const seqresToAuthor = await buildSeqresToAuthorMap(s.pdbId, s.chainId);
                        if (seqresToAuthor) {
                            s.seqresToAuthor = seqresToAuthor;
                            s.mappedRanges = s.mappedRanges.map(r => ({
                                ...r,
                                // Save original SEQRES start so per-residue lookup can work.
                                seqresStart: r.pdbStart,
                                // Update range endpoints to author numbers for display / range checks.
                                pdbStart: seqresToAuthor.get(r.pdbStart) ?? r.pdbStart,
                                pdbEnd:   seqresToAuthor.get(r.pdbEnd)   ?? r.pdbEnd,
                            }));
                            s.mappingStatus = 'Mapped via residue_listing (no SIFTS entry for this protein).';
                        }
                    }
                }
            }
            // Use RCSB GraphQL modeled_residue_count for this chain — the most direct
            // and reliable coverage figure available before the structure is loaded.
            if (sequenceLength > 0) {
                try {
                    const modelled = await fetchModelledResidueCount(s.pdbId, s.chainId);
                    if (modelled != null && modelled > 0)
                        s.coverage = DataProcessor.structureCoveragePct(modelled, s.mappedRanges, sequenceLength);
                } catch (_) {}
            }
        });
        return structures;
    }

    async function getExperimentalStructures(id, sequenceLength) {
        _provUid = String(id).toUpperCase();
        const data = await fetchOptionalJson(PDBe_BEST(id));
        if (data) provenance.record(id, 'PDBe/SIFTS', null, PDBe_BEST(id));      // (explicit accession; _provUid is only the fallback for PDB-id URLs)
        const list = data?.[id] || data?.[id.toUpperCase()] || [];
        // Deduplicate same (pdbId, chainId) entries from multiple assemblies first
        const dedupMap = new Map();
        for (const item of list.filter(i => i.pdb_id)) {
            const s = normalizeBestStructure(item, sequenceLength);
            if (!s.pdbId || !s.mappedRanges.length) continue;
            const key = s.id;
            const prev = dedupMap.get(key);
            if (!prev || (s.coverage || 0) > (prev.coverage || 0)) dedupMap.set(key, s);
        }
        // Decorate every deduped chain (keeps all structures available — proteins with many PDB
        // entries still show all of them). decoratePdbStructures bounds its own request
        // concurrency so a large list can't fan out into a request storm.
        const decorated = await decoratePdbStructures([...dedupMap.values()], id, sequenceLength);
        // Merge all chains of the same PDB entry that map to this protein into one entry.
        // This handles homodimers / homo-oligomers: show "7QNE-A,D" instead of separate rows.
        const byPdb = new Map();
        for (const s of decorated) {
            if (!byPdb.has(s.pdbId)) {
                byPdb.set(s.pdbId, {
                    ...s,
                    chainIds: [s.chainId],
                    chainMappings: { [s.chainId]: s.mappedRanges },
                    chainSeqresToAuthor: { [s.chainId]: s.seqresToAuthor || null },
                });
            } else {
                const merged = byPdb.get(s.pdbId);
                if (!merged.chainIds.includes(s.chainId)) {
                    merged.chainIds.push(s.chainId);
                    merged.chainMappings[s.chainId] = s.mappedRanges;
                    merged.chainSeqresToAuthor[s.chainId] = s.seqresToAuthor || null;
                    // Promote higher-coverage chain as primary (drives mappedRanges / analysis)
                    if ((s.coverage || 0) > (merged.coverage || 0)) {
                        merged.chainId    = s.chainId;
                        merged.mappedRanges  = s.mappedRanges;
                        merged.coverage   = s.coverage;
                        merged.rangeText  = s.rangeText;
                        merged.mappingStatus = s.mappingStatus;
                    }
                }
            }
        }
        for (const s of byPdb.values()) {
            s.chainIds.sort();
            if (s.chainIds.length > 1) {
                s.id = `${s.pdbId}_${s.chainIds.join(',')}`;
                s.otherChains = false; // all copies of this protein are represented
            }
        }
        // Attach neighbouring (partner) protein chains from the entry SIFTS so the hotspot
        // analysis can account for their disease residues (e.g. other subunits of a GABA-A
        // receptor).  SIFTS is cached, so this adds no extra network beyond what decorate did.
        await Promise.all([...byPdb.values()].map(async s => {
            s.partners = await extractPartnerMappings(s.pdbId, id, s.chainIds);
        }));
        return [...byPdb.values()];
    }

    // Binding-pocket ONLY (one lightweight endpoint), so the residue panel can show the pocket box on click
    // without waiting for the full per-substitution Predictions fetch. Returns
    //   { count, buriedness, score, pockets: [{ pocketId, buriedness, score, meanPlddt, resid: [uniprot pos…] }] }
    // (best pocket's buriedness/score lifted to the top for the summary boxes), or null (the endpoint 404s
    // for residues that don't line a pocket). The per-pocket `resid` lets the UI list / highlight the actual
    // residues lining each pocket. ProtVar predicts pockets with AutoSite (NAR 2024); `score` is AutoSite's
    // per-pocket ranking score (~hundreds), NOT a 0–1 druggability probability (no druggability is provided).
    // Cached separately.
    const _pocketCache = new Map();
    function normalizePockets(arr) {
        const raw = (Array.isArray(arr) ? arr : (arr ? [arr] : [])).filter(o => o && typeof o === 'object');
        return raw
            .map(o => ({
                pocketId: o.pocketId,
                buriedness: o.buriedness,
                score: o.score,
                meanPlddt: o.meanPlddt,
                radGyration: o.radGyration,   // radius of gyration (Å) — pocket compactness/extent (AutoSite)
                energyPerVol: o.energyPerVol, // AutoSite affinity energy per pocket volume
                resid: Array.isArray(o.resid) ? o.resid.filter(Number.isFinite) : [],
            }))
            .sort((a, b) => (b.score || 0) - (a.score || 0)); // best (highest pocket score) first
    }
    function fetchProtVarPocket(acc, pos) {
        const canonAcc = acc.replace(/-\d+$/, '');
        const key = `${canonAcc}:${pos}`;
        if (_pocketCache.has(key)) return _pocketCache.get(key);
        const p = (async () => {
            const pockets = normalizePockets(await fetchOptionalJson(PROTVAR_POCKET(canonAcc, pos)));
            if (!pockets.length) return null;
            const best = pockets[0];
            return { count: pockets.length, buriedness: best.buriedness, score: best.score, pockets };
        })();
        _pocketCache.set(key, p);
        return p;
    }
    // ProtVar has no protein-level pocket endpoint — /pocket/{acc} (no position) 404s. The only way to
    // discover every pocket is to crawl /pocket/{acc}/{pos} across all residues and de-dupe by pocketId
    // (each call returns only the pockets that contain that residue). Mirrors fetchProtVarAll's
    // concurrency-limited full-length crawl. Cached per accession so repeat "Show all" clicks are free.
    const _allPocketCache = new Map();
    function fetchAllProtVarPockets(acc, length, onProgress) {
        const canonAcc = acc.replace(/-\d+$/, '');
        const key = `${canonAcc}:${length}`;
        if (_allPocketCache.has(key)) return _allPocketCache.get(key);
        const p = (async () => {
            const byId = new Map();
            const CONC = 8;
            let idx = 0, done = 0;
            async function worker() {
                while (idx < length) {
                    const pos = (idx++) + 1;
                    try {
                        const pockets = normalizePockets(await fetchOptionalJson(PROTVAR_POCKET(canonAcc, pos)));
                        for (const pk of pockets) if (pk.pocketId != null && !byId.has(pk.pocketId)) byId.set(pk.pocketId, pk);
                    } catch (_) {}
                    done++;
                    if (onProgress) onProgress(done, length);
                }
            }
            await Promise.all(Array.from({ length: Math.min(CONC, length || 0) }, worker));
            const pockets = [...byId.values()].sort((a, b) => (b.score || 0) - (a.score || 0));
            if (!pockets.length) return null;
            return { count: pockets.length, pockets };
        })();
        _allPocketCache.set(key, p);
        return p;
    }

    const _protVarCache = new Map();
    function _summ(vals) {
        const v = vals.filter(x => Number.isFinite(x));
        if (!v.length) return null;
        return { min: Math.min(...v), max: Math.max(...v), mean: v.reduce((a, b) => a + b, 0) / v.length, n: v.length };
    }

    /**
     * ProtVar per-residue predictors for a UniProt accession + position. /score gives a flat array
     * of typed objects (one CONSERV per position; ~19 EVE and ~19 ESM per substitution but WITHOUT
     * amino-acid labels, so we summarise; ~19 AM — we already have AlphaMissense; one M3D structural
     * effect). /prediction/foldx gives per-substitution FoldX ΔΔG WITH wt/mut labels. Cached.
     */
    async function fetchProtVar(acc, pos, wt) {
        const canonAcc = acc.replace(/-\d+$/, '');
        const key = `${canonAcc}:${pos}`;
        if (_protVarCache.has(key)) return _protVarCache.get(key);
        const [scoreArr, foldxArr, pocketArr, caddByMut] = await Promise.all([
            fetchOptionalJson(PROTVAR_SCORE(canonAcc, pos)),
            fetchOptionalJson(PROTVAR_FOLDX(canonAcc, pos)),
            fetchOptionalJson(PROTVAR_POCKET(canonAcc, pos)),
            fetchCaddByMut(canonAcc, pos, wt).catch(() => ({})),
        ]);
        let conservation = null, m3d = null; const eveRaw = [], esmRaw = [], eveClsRaw = [];
        for (const o of (scoreArr || [])) {
            if (o.type === 'CONSERV') conservation = o.score;
            else if (o.type === 'EVE') { eveRaw.push(o.score); eveClsRaw.push(o.eveClass || null); }
            else if (o.type === 'ESM') esmRaw.push(o.score);
            else if (o.type === 'M3D' && !m3d) m3d = { prediction: o.prediction, feature: o.damagingFeature };
        }
        const byMut = {}; const ddg = [];
        for (const o of (foldxArr || [])) {
            if (o.mutatedType && Number.isFinite(o.foldxDdg)) { byMut[o.mutatedType] = o.foldxDdg; ddg.push(o.foldxDdg); }
        }
        // Pocket: predicted (potentially ligand-binding) pocket(s) this residue lines.
        let pocket = null;
        const pockets = (Array.isArray(pocketArr) ? pocketArr : (pocketArr ? [pocketArr] : [])).filter(p => p && typeof p === 'object');
        if (pockets.length) {
            const best = pockets.reduce((a, b) => ((b.score || 0) > (a.score || 0) ? b : a));
            pocket = { count: pockets.length, buriedness: best.buriedness, score: best.score };
        }
        const result = {
            score: {
                conservation, m3d, eveRaw, eveClsRaw, esmRaw, caddByMut: caddByMut || {}, eve: _summ(eveRaw), esm: _summ(esmRaw),
                evePath: eveClsRaw.filter(c => String(c).toUpperCase() === 'PATHOGENIC').length,
                eveN: eveClsRaw.filter(Boolean).length,
            },
            foldx: { byMut, summary: _summ(ddg) },
            pocket,
        };
        _protVarCache.set(key, result);
        return result;
    }

    /**
     * Bulk ProtVar /score for every residue 1..length (one request per position, bounded
     * concurrency) → Map<pos, {conservation, eveMean, esmMin, m3dDamaging}> for the CSV. Slow for
     * large proteins (no bulk endpoint exists), so it's opt-in. onProgress(done, total) for status.
     */
    async function fetchProtVarAll(acc, length, onProgress) {
        const canonAcc = acc.replace(/-\d+$/, '');
        const out = new Map();
        const CONC = 8;
        let idx = 0, done = 0;
        const finite = a => a.filter(Number.isFinite);
        async function worker() {
            while (idx < length) {
                const p = (idx++) + 1;
                try {
                    const arr = await fetchOptionalJson(PROTVAR_SCORE(canonAcc, p));
                    if (Array.isArray(arr) && arr.length) {
                        let conservation = null, m3dDamaging = '';
                        const eve = [], esm = [];
                        for (const o of arr) {
                            if (o.type === 'CONSERV') conservation = o.score;
                            else if (o.type === 'EVE') eve.push(o.score);
                            else if (o.type === 'ESM') esm.push(o.score);
                            else if (o.type === 'M3D' && m3dDamaging === '') m3dDamaging = String(o.prediction || '').toLowerCase().startsWith('damag') ? 1 : 0;
                        }
                        const ev = finite(eve), es = finite(esm);
                        if (conservation != null || ev.length || es.length || m3dDamaging !== '') {
                            out.set(p, {
                                conservation,
                                eveMean: ev.length ? ev.reduce((a, b) => a + b, 0) / ev.length : null,
                                esmMin: es.length ? Math.min(...es) : null,
                                m3dDamaging,
                            });
                        }
                    }
                } catch (_) { /* skip a failed position */ }
                done++;
                if (onProgress && (done % 25 === 0 || done === length)) onProgress(done, length);
            }
        }
        await Promise.all(Array.from({ length: CONC }, worker));
        return out;
    }

    async function loadFeatureData(id) {
        _provUid = String(id).toUpperCase();
        const mark = failMark();
        const [featuresData, variationData, proteomicsPtmData, uniprotData, amCsvText] = await Promise.all([
            fetchOptionalJson(FEATURES_URL(id)),
            fetchOptionalJson(VARIATION_URL(id)),
            fetchOptionalJson(PROTEOMICS_PTM_URL(id)),
            fetchOptionalJson(UNIPROT_URL(id)),
            fetchOptionalText(AM_CSV_URL(id)),
        ]);
        const amMap = parseAmCsv(amCsvText);
        let ptms = DataProcessor.extractPTMs(featuresData);
        if (proteomicsPtmData) {
            const seen = new Set(ptms.map(p => `${p.position}-${p.category}`));
            DataProcessor.extractProteomicsPTMs(proteomicsPtmData).forEach(p => {
                const key = `${p.position}-${p.category}`;
                if (!seen.has(key)) {
                    seen.add(key);
                    ptms.push(p);
                }
            });
        }
        const variants = DataProcessor.extractVariants(variationData, amMap);
        // Sites: prefer the richer UniProt-entry-JSON features (ligand name + note), then add any
        // proteins-API sites at positions UniProt didn't cover. Dedup by position range.
        const sitesUni = DataProcessor.extractSitesUniProt(uniprotData);
        const sitesApi = DataProcessor.extractSites(featuresData);
        const siteByKey = new Map();
        [...sitesUni, ...sitesApi].forEach(s => { const k = `${s.position}-${s.endPosition}`; if (!siteByKey.has(k)) siteByKey.set(k, s); });
        const sites = [...siteByKey.values()].sort((a, b) => a.position - b.position);
        const topology = DataProcessor.extractTopology(featuresData);
        const domains = DataProcessor.extractDomains(uniprotData);
        const sequence = uniprotData?.sequence?.value || featuresData?.sequence || variationData?.sequence || '';
        const protnlm = DataProcessor.extractProtNLM(uniprotData);
        const mutagenesis = DataProcessor.extractMutagenesis(uniprotData);
        const functionContext = DataProcessor.extractFunction(uniprotData);
        const failedSources = failuresSince(mark);   // e.g. EBI variation timed out: variants are missing, not absent
        return { featuresData, variationData, proteomicsPtmData, uniprotData, ptms, variants, sites, topology, domains, sequence, amMap, protnlm, mutagenesis, functionContext, failedSources,
            gene: (uniprotData && uniprotData.genes && uniprotData.genes[0] && uniprotData.genes[0].geneName && uniprotData.genes[0].geneName.value) || '' };
    }

    /**
     * Parse an AlphaFold predicted-aligned-error (PAE) JSON into a flat Float32Array.
     * Handles both the current AFDB format ({ predicted_aligned_error: [[…]] }) and the
     * legacy triplet format ({ residue1, residue2, distance }).  Returns { n, data } where
     * data[(i-1)*n + (j-1)] is the PAE between 1-based residues i and j, or null.
     * Capped at 2500 residues to bound the NxN memory / downstream O(N²) cost in-browser.
     */
    function parsePae(json) {
        if (!json) return null;
        const obj = Array.isArray(json) ? json[0] : json;
        if (!obj) return null;
        const m = obj.predicted_aligned_error;
        if (Array.isArray(m) && Array.isArray(m[0])) {
            const n = m.length;
            if (n === 0 || n > 2500) return null;
            const data = new Float32Array(n * n);
            for (let i = 0; i < n; i++) {
                const row = m[i];
                for (let j = 0; j < n; j++) data[i * n + j] = +row[j] || 0;
            }
            return { n, data };
        }
        if (Array.isArray(obj.distance) && Array.isArray(obj.residue1) && Array.isArray(obj.residue2)) {
            const r1 = obj.residue1, r2 = obj.residue2, d = obj.distance;
            let n = 0;
            for (let k = 0; k < r1.length; k++) { if (r1[k] > n) n = r1[k]; if (r2[k] > n) n = r2[k]; }
            if (n === 0 || n > 2500) return null;
            const data = new Float32Array(n * n);
            for (let k = 0; k < d.length; k++) data[(r1[k] - 1) * n + (r2[k] - 1)] = +d[k] || 0;
            return { n, data };
        }
        return null;
    }

    // id → Promise<{n, data}|null>. A definitive miss (HTTP 404 / unparsable file) is cached; a NETWORK failure is not: it is
    // remembered for PAE_FAIL_TTL_MS only (paeFailedRecently), so one hiccup does not disable PAE for the session.
    const _paeCache = new Map();
    const _paeFail = new Map();      // id -> time of the last network failure
    const PAE_FAIL_TTL_MS = 60000;
    const _paeHooks = { now: () => Date.now() };      // injectable clock (tests)
    const _paeNow = () => _paeHooks.now();
    function paeFailedRecently(id) {
        const t = _paeFail.get(String(id).toUpperCase());
        return t !== undefined && _paeNow() - t < PAE_FAIL_TTL_MS;
    }
    function getPaeMatrix(id, version) {
        const key = id.toUpperCase();
        if (_paeCache.has(key)) return _paeCache.get(key);
        if (paeFailedRecently(key)) return Promise.resolve(null);
        const p = (async () => {
            const versions = [version, 4, 3].filter((v, i, a) => v && a.indexOf(v) === i);
            for (const ver of versions) {
                let j;
                try { j = await fetchJson(PAE_URL(id, ver)); }
                catch (e) {
                    if (/failed: (404|410)$/.test(String(e && e.message))) continue;     // definitive: no file at this version
                    _paeFail.set(key, _paeNow());                                        // network / server trouble: not cached
                    return null;
                }
                const parsed = parsePae(j);
                if (parsed) { _paeFail.delete(key); provenance.record(_baseAcc(id), 'AlphaFold DB', null, PAE_URL(id, ver)); return parsed; }
            }
            return null;
        })();
        _paeCache.set(key, p);
        p.then(v => { if (v === null && paeFailedRecently(key)) _paeCache.delete(key); });
        return p;
    }

    /**
     * Computed / predicted models from the 3D-Beacons network (SWISS-MODEL, ModelArchive, PED,
     * isoform models, …).  Experimental entries (already covered by PDBe best_structures) and
     * AlphaFold DB (already loaded as our primary model) are skipped, as are formats the viewer
     * can't parse (BCIF) and providers we don't allowlist.  Residue numbering for these models is
     * assumed to follow UniProt positions (true for SWISS-MODEL / AlphaFold-derived models).
     */
    async function get3DBeaconsModels(id, sequenceLength) {
        const data = await fetchOptionalJson(BEACONS_SUMMARY(id));
        const list = data?.structures || [];
        const seen = new Set();
        const out = [];
        for (const entry of list) {
            const sm = entry?.summary || entry;
            if (!sm?.model_url) continue;
            const category = String(sm.model_category || '').toUpperCase();
            const provider = sm.provider || 'Computed model';
            if (category.includes('EXPERIMENTAL')) continue;   // covered by best_structures
            // Include AlphaFold DB models EXCEPT the canonical F1 we already load as the primary
            // model — this brings in non-canonical AlphaFold models (e.g. multi-fragment models
            // for very long proteins) that would otherwise be hidden.
            if (/alphafold/i.test(provider) && String(sm.model_identifier || '').toUpperCase() === `AF-${String(id).toUpperCase()}-F1`) continue;
            const fmt = String(sm.model_format || '').toUpperCase();
            if (fmt !== 'PDB' && fmt !== 'MMCIF') continue;     // skip BCIF / unknown
            let host;
            try { host = new URL(sm.model_url).hostname; } catch (_) { continue; }
            if (!BEACON_ALLOWED_HOSTS.has(host)) continue;
            const mid = sm.model_identifier || sm.model_url;
            if (seen.has(mid)) continue;
            seen.add(mid);
            const uStart = parseInt(sm.uniprot_start || 1, 10);
            const uEnd = parseInt(sm.uniprot_end || sequenceLength || 0, 10);
            const cov = sm.coverage != null
                ? Math.round(sm.coverage * 1000) / 10
                : (sequenceLength && uEnd ? Math.round(((uEnd - uStart + 1) / sequenceLength) * 1000) / 10 : null);
            out.push({
                id: `BCN-${mid}`,
                label: provider,
                source: 'Computed',
                provider,
                modelCategory: sm.model_category || '',
                pdbId: null,
                chainId: null,
                url: sm.model_url,
                cifUrl: fmt === 'MMCIF' ? sm.model_url : null,
                format: fmt === 'MMCIF' ? 'mmcif' : 'pdb',
                method: `${provider} model`,
                resolution: sm.resolution || null,
                coverage: cov,
                rangeText: (uStart && uEnd) ? `${uStart}-${uEnd}` : (sequenceLength ? `1-${sequenceLength}` : ''),
                mappedRanges: (uStart && uEnd) ? [{ uniprotStart: uStart, uniprotEnd: uEnd, pdbStart: uStart, pdbEnd: uEnd, chainId: null }] : [],
                otherChains: false,
                mappingStatus: `${provider} computed model — residue numbering assumed to follow UniProt positions.`,
                modelPageUrl: sm.model_page_url || '',
                confidence: sm.confidence_avg_local_score ?? null,
            });
        }
        return out.slice(0, 25); // cap so the structure selector isn't flooded
    }

    /**
     * Collect the VAR_SEQ / "Alternative sequence" edits (`sequenceIds`, e.g. VSP_001031) that
     * define one isoform, as {start, end, newLen} in canonical coordinates.  An empty replacement
     * is a deletion (newLen 0); otherwise newLen is the substituted segment's length.
     */
    function isoformVsps(uniprotData, vspIds) {
        const byId = new Map();
        (uniprotData?.features || []).forEach(f => {
            if (f.type === 'Alternative sequence' && f.featureId) byId.set(f.featureId, f);
        });
        const out = [];
        (vspIds || []).forEach(vid => {
            const f = byId.get(vid);
            const s = f?.location?.start?.value, e = f?.location?.end?.value;
            if (s == null || e == null) return;
            const alt = f.alternativeSequence?.alternativeSequences;
            const newLen = Array.isArray(alt) && alt.length ? String(alt[0]).length : 0;
            out.push({ start: s, end: e, newLen });
        });
        return out;
    }

    /**
     * Build segmented mappedRanges (canonical UniProt position <-> isoform residue number) from an
     * isoform's VSP edits.  Unedited stretches map 1:1 with a running offset; canonical positions
     * inside an edited (deleted/substituted) region get no isoform counterpart, so annotations
     * there are simply not drawn — which is correct, those residues genuinely differ.  The result
     * uses the same {uniprotStart,uniprotEnd,pdbStart,pdbEnd} shape the viewer already uses for
     * gapped PDB mappings, so isoform annotations/clicks flow through the normal mapping path.
     */
    function buildIsoformMappedRanges(canonLen, vsps) {
        const sorted = vsps.slice().sort((a, b) => a.start - b.start);
        const ranges = [];
        let canon = 1, iso = 1;
        for (const v of sorted) {
            if (v.start < canon) continue; // overlapping/duplicate edit — skip defensively
            if (v.start > canon) {
                const len = v.start - canon;
                ranges.push({ uniprotStart: canon, uniprotEnd: v.start - 1, pdbStart: iso, pdbEnd: iso + len - 1, chainId: null });
                iso += len;
            }
            iso += v.newLen;      // replacement residues occupy isoform space but map to no canonical position
            canon = v.end + 1;
        }
        if (canon <= canonLen) {
            const len = canonLen - canon + 1;
            ranges.push({ uniprotStart: canon, uniprotEnd: canonLen, pdbStart: iso, pdbEnd: iso + len - 1, chainId: null });
        }
        return ranges;
    }

    /**
     * AlphaFold models for the protein's NON-canonical isoforms (e.g. AF-P35498-2-F1). These are
     * not listed in the 3D-Beacons summary of the canonical accession, so we read the isoform IDs
     * from the UniProt entry and probe AlphaFold DB for each. Residue numbering follows the
     * isoform sequence; we derive a real canonical<->isoform mapping from the isoform's VSP edits
     * so annotations land on the correct residues (see buildIsoformMappedRanges).
     */
    async function getIsoformAlphaFoldStructures(id, sequenceLength) {
        const base = String(id).split('-')[0];
        const u = await fetchOptionalJson(UNIPROT_URL(base));
        const isoMap = new Map(); // isoformId -> VSP ids
        (u?.comments || []).forEach(c => {
            if (c.commentType === 'ALTERNATIVE PRODUCTS') (c.isoforms || []).forEach(iso =>
                (iso.isoformIds || []).forEach(iid => isoMap.set(iid, iso.sequenceIds || [])));
        });
        const targets = [...isoMap.keys()].filter(iid => iid && iid !== base && iid !== `${base}-1`);
        const out = [];
        // Resolve each isoform's AlphaFold model via its 3D-Beacons summary. We can't HEAD-probe
        // the AlphaFold file directly: alphafold.ebi.ac.uk returns CORS headers on GET but NOT on
        // HEAD, so an in-browser HEAD is blocked. The Beacons summary (www.ebi.ac.uk) is CORS-OK
        // and gives the GET-able model URL.
        await Promise.all(targets.map(async iid => {
            const d = await fetchOptionalJson(BEACONS_SUMMARY(iid));
            const af = (d?.structures || []).map(e => e?.summary || e).find(sm => sm?.model_url && /alphafold/i.test(sm.provider || ''));
            if (!af) return;
            const fmt = String(af.model_format || '').toUpperCase();
            const vsps = isoformVsps(u, isoMap.get(iid));
            const mappedRanges = sequenceLength
                ? (vsps.length ? buildIsoformMappedRanges(sequenceLength, vsps)
                               : [{ uniprotStart: 1, uniprotEnd: sequenceLength, pdbStart: 1, pdbEnd: sequenceLength, chainId: null }])
                : [];
            const mappingStatus = vsps.length
                ? `AlphaFold isoform model — canonical annotations mapped across ${mappedRanges.length} segment${mappedRanges.length === 1 ? '' : 's'}; residues inside spliced regions are not shown.`
                : 'AlphaFold isoform model — no alternative-sequence data found; positions assumed identical to canonical.';
            out.push({
                id: `AF-${iid}`, label: `AlphaFold ${iid}`, source: 'AlphaFold', isoform: iid,
                pdbId: null, chainId: null,
                url: af.model_url,
                cifUrl: fmt === 'MMCIF' ? af.model_url : null,
                format: fmt === 'PDB' ? 'pdb' : 'mmcif',
                method: 'Predicted model (isoform)', resolution: null, coverage: null,
                rangeText: `isoform ${iid}`,
                mappedRanges,
                otherChains: false,
                mappingStatus,
                version: '',
            });
        }));
        return out;
    }

    async function getStructures(id, sequenceLength) {
        const mark = failMark();
        const [alphaFold, isoforms, pdbs, beacons] = await Promise.all([
            getAlphaFoldStructure(id, sequenceLength),
            getIsoformAlphaFoldStructures(id, sequenceLength),
            getExperimentalStructures(id, sequenceLength),
            get3DBeaconsModels(id, sequenceLength),
        ]);
        // Order: canonical AlphaFold, then isoform AlphaFold, then experimental, then computed.
        const rank = s => s.source === 'AlphaFold' ? (s.isoform ? 0.5 : 0) : s.source === 'Computed' ? 2 : 1;
        const list = [alphaFold, ...isoforms, ...pdbs, ...beacons].filter(Boolean).sort((a, b) => {
            if (rank(a) !== rank(b)) return rank(a) - rank(b);
            return (b.coverage || 0) - (a.coverage || 0);
        });
        list.failed = failuresSince(mark);   // sources that could not be reached: the list may be incomplete
        return list;
    }

    // Ligand chemistry from the RCSB Chemical Component Dictionary, keyed by 3-letter CCD code.
    // Returns { id, name, formula, smiles, inchikey, drugbank }. Cached (promise) per code.
    const _ligandCache = new Map();
    function getLigandInfo(ccd) {
        if (!ccd) return Promise.resolve(null);
        const key = String(ccd).toUpperCase();
        if (_ligandCache.has(key)) return _ligandCache.get(key);
        const p = (async () => {
            const j = await fetchOptionalJson(LIGAND_CCD(key));
            const d = j?.rcsb_chem_comp_descriptor || {};
            const db = (j?.rcsb_chem_comp_related || []).find(x => x.resource_name === 'DrugBank');
            const info = j?.rcsb_chem_comp_info || {};
            return {
                id: key,
                name: j?.chem_comp?.name || null,
                formula: j?.chem_comp?.formula || null,
                weight: typeof j?.chem_comp?.formula_weight === 'number' ? j.chem_comp.formula_weight : null, // Da (M6 descriptor)
                hbondDonors: typeof info.atom_count_hydrogen_bond_donors === 'number' ? info.atom_count_hydrogen_bond_donors : null,
                hbondAcceptors: typeof info.atom_count_hydrogen_bond_acceptors === 'number' ? info.atom_count_hydrogen_bond_acceptors : null,
                smiles: d.SMILES_stereo || d.SMILES || null,
                inchikey: d.InChIKey || null,
                drugbank: db?.resource_accession_code || null,
            };
        })();
        _ligandCache.set(key, p);
        return p;
    }

    // PubChem 2D substructure fingerprint (881-bit CACTVS keys) as a Uint8Array(881), by InChIKey.
    // Published/standard fingerprint, decoded client-side; used for rigorous Tanimoto similarity.
    const _fpCache = new Map();
    function b64ToBytes(b64) {
        const s = atob(b64);
        const a = new Uint8Array(s.length);
        for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i);
        return a;
    }
    function getLigandFingerprint(inchikey) {
        if (!inchikey) return Promise.resolve(null);
        if (_fpCache.has(inchikey)) return _fpCache.get(inchikey);
        const p = (async () => {
            const j = await fetchOptionalJson(PUBCHEM_FP(inchikey));
            const b64 = j?.PropertyTable?.Properties?.[0]?.Fingerprint2D;
            if (!b64) return null;
            const bin = b64ToBytes(b64); // first 4 bytes are a length prefix, then the 881 bits
            const bits = new Uint8Array(881);
            for (let i = 0; i < 881; i++) { const byte = bin[4 + (i >> 3)] || 0; bits[i] = (byte >> (7 - (i & 7))) & 1; }
            return bits;
        })();
        _fpCache.set(inchikey, p);
        return p;
    }

    // ChEMBL: link-outs only (compound report card / search); the viewer downloads no ChEMBL data.
    const chemblCompoundUrl = (id) => id ? `https://www.ebi.ac.uk/chembl/compound_report_card/${encodeURIComponent(id)}/` : null;
    const chemblSearchUrl = (smiles) => smiles ? `https://www.ebi.ac.uk/chembl/g/#search_results/all/query=${encodeURIComponent(smiles)}` : null;

    // AlphaFill transplant metadata: maps each transplanted ligand's chain (label/auth asym_id, which
    // equals the loaded structure's auth chain) to its donor sequence identity, clash score, donor PDB
    // and RMSD. Used to filter overlapping low-identity transplants (the "blob") like the AlphaFill site.
    const _affCache = new Map();
    function getAlphaFillTransplants(affId) {
        if (!affId) return Promise.resolve(null);
        const key = String(affId).toUpperCase();
        if (_affCache.has(key)) return _affCache.get(key);
        const p = (async () => {
            const j = await fetchOptionalJson(`https://alphafill.eu/v1/aff/${encodeURIComponent(key)}/json`);
            if (!j || !Array.isArray(j.hits)) return null;
            const map = new Map(); // asym_id (= structure auth chain) -> { identity, clash, compound, donorPdb, rmsd }
            for (const h of j.hits) {
                const identity = h.alignment && typeof h.alignment.identity === 'number' ? h.alignment.identity : null;
                const donorPdb = h.pdb_id || null;
                for (const t of (h.transplants || [])) {
                    if (!t.asym_id) continue;
                    map.set(String(t.asym_id), {
                        identity,
                        clash: t.clash && typeof t.clash.score === 'number' ? t.clash.score : null,
                        compound: t.compound_id || null,
                        donorPdb,
                        rmsd: typeof t.local_rmsd === 'number' ? t.local_rmsd : null,
                    });
                }
            }
            return map;
        })();
        _affCache.set(key, p);
        return p;
    }

    // ─── Open Targets: target-level druggability (tractability) ──────────────────────────────────
    // Druggability is answerable at the TARGET level, not per-pocket. Open Targets gives tractability
    // buckets per modality (small molecule / antibody / PROTAC). Keyed by Ensembl gene id, so we map
    // UniProt→Ensembl first (via UniProt's own xref). Cached. CORS-clean.
    const _ensgCache = new Map();
    async function ensemblGeneForUniProt(acc) {
        const canon = String(acc || '').replace(/-\d+$/, '');
        if (_ensgCache.has(canon)) return _ensgCache.get(canon);
        const p = (async () => {
            const j = await fetchOptionalJson(`https://rest.uniprot.org/uniprotkb/${canon}.json?fields=xref_ensembl`);
            for (const r of (j?.uniProtKBCrossReferences || [])) {
                if (r.database !== 'Ensembl') continue;
                const g = (r.properties || []).find(x => x.key === 'GeneId');
                if (g?.value) return g.value.split('.')[0]; // ENSG00000169432.19 → ENSG00000169432
            }
            return null;
        })();
        _ensgCache.set(canon, p);
        return p;
    }
    const OT_GQL = 'https://api.platform.opentargets.org/api/v4/graphql';
    const _otCache = new Map();
    function fetchOpenTargets(acc) {
        const canon = String(acc || '').replace(/-\d+$/, '');
        if (_otCache.has(canon)) return _otCache.get(canon);
        const p = (async () => {
            const ensg = await ensemblGeneForUniProt(canon);
            if (!ensg) return null;
            const query = `{ target(ensemblId:"${ensg}"){ approvedSymbol tractability{ label modality value } } }`;
            let j = null;
            try {
                const res = await _timedFetch(OT_GQL, { method: 'POST', headers: { 'Content-Type': 'application/json', Accept: 'application/json' }, body: JSON.stringify({ query }) });
                if (res.ok) { j = await res.json(); if (j?.data?.target) provenance.record(canon, 'Open Targets', null, OT_GQL); }
            } catch (_) {}
            const t = j?.data?.target;
            if (!t) return null;
            // Keep only the POSITIVE tractability evidence, grouped by modality.
            const MOD = { SM: 'Small molecule', AB: 'Antibody', PR: 'PROTAC', OC: 'Other' };
            const byMod = {};
            (t.tractability || []).forEach(x => { if (x.value) { (byMod[x.modality] ||= []).push(x.label); } });
            const groups = Object.entries(byMod).map(([mod, labels]) => ({ modality: MOD[mod] || mod, labels }));
            return { symbol: t.approvedSymbol, ensemblId: ensg, groups, url: `https://platform.opentargets.org/target/${ensg}` };
        })();
        _otCache.set(canon, p);
        return p;
    }

    // ─── PDBe-KB: per-residue ligand-binding & PPI-interface context (experimental, whole-PDB) ───────
    // ligand_sites/{acc} and interface_residues/{acc} are UniProt-indexed: each ligand / partner lists the
    // UniProt residues it contacts (across ALL PDB structures of the protein). We invert them to per-position
    // maps for the residue panel. Free EBI, CORS-clean, instant. Cached per accession.
    const PDBEKB = (ep, acc) => `https://www.ebi.ac.uk/pdbe/graph-api/uniprot/${ep}/${acc}`;
    const _pdbeKbCache = new Map();
    function fetchPdbeKbContext(acc) {
        const canon = String(acc || '').replace(/-\d+$/, '');
        if (_pdbeKbCache.has(canon)) return _pdbeKbCache.get(canon);
        const p = (async () => {
            const [lig, iface] = await Promise.all([
                fetchOptionalJson(PDBEKB('ligand_sites', canon)),
                fetchOptionalJson(PDBEKB('interface_residues', canon)),
            ]);
            const ligandByPos = new Map();    // pos → [{ code, name, drugbank, chembl, pdbCount }]
            const interfaceByPos = new Map(); // pos → [{ accession, name, pdbCount }]
            const addRange = (map, item, residues) => {
                for (const r of (residues || [])) {
                    const a = r.startIndex, b = r.endIndex ?? r.startIndex;
                    const entries = r.interactingPDBEntries || r.allPDBEntries || [];
                    const pdb = (entries[0] && (entries[0].pdbId || entries[0])) || null; // a representative PDB entry
                    for (let pos = a; pos <= b; pos++) {
                        if (!map.has(pos)) map.set(pos, []);
                        map.get(pos).push({ ...item, pdb, pdbCount: entries.length });
                    }
                }
            };
            const ligData = lig && lig[canon] && lig[canon].data;
            (ligData || []).forEach(d => {
                const ad = d.additionalData || {};
                addRange(ligandByPos, { code: d.accession, name: d.name, drugbank: ad.drugBankId || null, chembl: ad.chemblId || null }, d.residues);
            });
            const ifData = iface && iface[canon] && iface[canon].data;
            (ifData || []).forEach(d => addRange(interfaceByPos, { accession: d.accession, name: d.name }, d.residues));
            if (!ligandByPos.size && !interfaceByPos.size) return null;
            return { ligandByPos, interfaceByPos };
        })();
        _pdbeKbCache.set(canon, p);
        return p;
    }

    // ---- gnomAD v4 allele counts (on demand, one gene query per protein) ---------------------------
    // GRCh38 / gnomad_r4. Cached per session; at most one request per GNOMAD_MIN_GAP_MS from this client.
    // variants[].hgvsp is the protein change on that row's own transcript, so only rows on the gene's
    // canonical transcript are kept (otherwise alternative-transcript changes read as a mismatch).
    const GNOMAD_URL = 'https://gnomad.broadinstitute.org/api';
    const GNOMAD_MIN_GAP_MS = 6000;
    const GNOMAD_QUERY = 'query($g:String!){gene(gene_symbol:$g, reference_genome: GRCh38){canonical_transcript_id ' +
        'variants(dataset: gnomad_r4){variant_id hgvsp transcript_id exome{ac an homozygote_count} genome{ac an homozygote_count}}}}';
    const _gnomadHooks = {
        now: () => Date.now(),
        sleep: ms => new Promise(r => setTimeout(r, ms)),
        cache: new Map(), last: null, chain: Promise.resolve(),
        reset() { this.cache.clear(); this.last = null; this.chain = Promise.resolve(); },
    };
    async function _gnomadRequest(gene) {
        const h = _gnomadHooks;
        if (h.last !== null) {
            const wait = h.last + GNOMAD_MIN_GAP_MS - h.now();
            if (wait > 0) await h.sleep(wait);
        }
        h.last = h.now();
        let res;
        try {
            res = await _timedFetch(GNOMAD_URL, {
                method: 'POST',
                headers: { 'Content-Type': 'application/json', Accept: 'application/json' },
                body: JSON.stringify({ query: GNOMAD_QUERY, variables: { g: gene } }),
            });
        } catch (_) { return { error: 'network' }; }
        if (res.status === 429) return { error: 'rate_limited' };
        if (!res.ok) return { error: 'network' };
        let j;
        try { j = await res.json(); } catch (_) { return { error: 'network' }; }
        const errs = (j && j.errors) || [];
        const g = j && j.data && j.data.gene;
        if (!g) return errs.length && !errs.some(e => /not found/i.test((e && e.message) || '')) ? { error: 'network' } : { error: 'not_found' };
        const canon = g.canonical_transcript_id;
        const rows = (g.variants || []).filter(v => !canon || !v.transcript_id || v.transcript_id === canon);
        return { version: 'gnomad_r4', variants: rows.map(v => ({ variant_id: v.variant_id, hgvsp: v.hgvsp, exome: v.exome || null, genome: v.genome || null })) };
    }
    function getGnomadCounts(gene) {
        const key = String(gene || '').trim().toUpperCase();
        if (!key) return Promise.resolve({ error: 'not_found' });
        const cache = _gnomadHooks.cache;
        if (cache.has(key)) return cache.get(key);
        const p = (_gnomadHooks.chain = _gnomadHooks.chain.then(() => _gnomadRequest(key))).then(r => {
            if (r.error === 'network' || r.error === 'rate_limited') cache.delete(key); // retry later
            return r;
        });
        cache.set(key, p);
        return p;
    }

    // ---- MaveDB deep mutational scanning (score sets of one gene; on demand, cached per session) ----------------
    // Sent to api.mavedb.org: the gene symbol (search) or a score-set URN. Results are {error} objects, never thrown.
    const MAVE_URL = 'https://api.mavedb.org/api/v1';
    const MAVE_SEARCH_CAP = 200;      // at most this many text-search hits are read
    const MAVE_URN = /^urn:mavedb:\d{8}-[A-Za-z0-9]+-\d+$/;
    const _maveHooks = {
        search: new Map(), sets: new Map(), scores: new Map(),
        reset() { this.search.clear(); this.sets.clear(); this.scores.clear(); },
    };
    const _maveLicense = l => (l && (l.longName || l.shortName)) || '';
    // Cache a promise per key; failures ({error: network|not_found...}) are dropped so a later call retries.
    function _maveCached(map, key, make) {
        if (map.has(key)) return map.get(key);
        const p = make().then(r => { if (r && r.error) map.delete(key); return r; });
        map.set(key, p);
        return p;
    }
    async function _maveFetch(url, opts) {
        let res;
        try { res = await _timedFetch(url, opts); } catch (_) { return { error: 'network' }; }
        if (res.status === 404) return { error: 'not_found' };
        if (!res.ok) return { error: 'network' };
        return { res };
    }
    /** Score sets of `gene` whose target is that gene (mappedHgncName) or that UniProt accession.
     *  -> [{urn, title, numVariants, license, licenseUrl, calibrations}] | {error} */
    function searchMaveScoreSets(gene, accession) {
        const g = String(gene || '').trim(), acc = String(accession || '').trim().toUpperCase();
        if (!g) return Promise.resolve([]);
        return _maveCached(_maveHooks.search, g + '|' + acc, async () => {
            const post = async body => {
                const f = await _maveFetch(`${MAVE_URL}/score-sets/search`, {
                    method: 'POST', headers: { 'Content-Type': 'application/json', Accept: 'application/json' }, body: JSON.stringify(body) });
                if (f.error) return f;
                try { return (await f.res.json()) || {}; } catch (_) { return { error: 'network' }; }
            };
            const j = await post({ targets: [g] });                       // the spec'd call: exact target names
            if (j.error) return j;
            // Free-text search finds sets whose target name differs ("TP53 (P72R)"); paged with offset until numScoreSets
            // or MAVE_SEARCH_CAP hits. A failing text search only loses these extra sets.
            const hits = (j.scoreSets || []).slice();
            for (let off = 0; off < MAVE_SEARCH_CAP;) {
                const t = await post(off ? { text: g, offset: off } : { text: g });
                const page = t.scoreSets || [];
                if (t.error || !page.length) break;
                hits.push(...page);
                off += page.length;
                if (off >= (t.numScoreSets || 0)) break;
            }
            const seen = new Set();
            return hits
                .filter(s => s.urn && !seen.has(s.urn) && seen.add(s.urn))
                .filter(s => (s.targetGenes || []).some(t => t.mappedHgncName === g || (acc && t.uniprotIdFromMappedMetadata === acc)))
                .map(s => ({ urn: s.urn, title: s.title, numVariants: s.numVariants, license: _maveLicense(s.license),
                    licenseUrl: (s.license && s.license.link) || '', calibrations: s.scoreCalibrations || null }));
        });
    }
    /** One score-set record (calibrations and target genes are only in the record, not in the search hits).
     *  -> {urn, title, numVariants, license, licenseUrl, calibrations, genes, uniprotIds} | {error} */
    function getMaveScoreSet(urn) {
        if (!MAVE_URN.test(String(urn))) return Promise.resolve({ error: 'urn' });
        return _maveCached(_maveHooks.sets, urn, async () => {
            const f = await _maveFetch(`${MAVE_URL}/score-sets/${urn}`, { headers: { Accept: 'application/json' } });
            if (f.error) return f;
            let s;
            try { s = await f.res.json(); } catch (_) { return { error: 'network' }; }
            const tg = (s && s.targetGenes) || [];
            return { urn: s.urn || urn, title: s.title, numVariants: s.numVariants, license: _maveLicense(s.license),
                licenseUrl: (s.license && s.license.link) || '', calibrations: s.scoreCalibrations || null,
                genes: tg.map(t => t.mappedHgncName).filter(Boolean), uniprotIds: tg.map(t => t.uniprotIdFromMappedMetadata).filter(Boolean) };
        });
    }
    function _csvFields(line) {
        if (line.indexOf('"') < 0) return line.split(',');
        const out = [];
        let cur = '', q = false;
        for (let i = 0; i < line.length; i++) {
            const c = line[i];
            if (q) { if (c === '"') { if (line[i + 1] === '"') { cur += '"'; i++; } else q = false; } else cur += c; }
            else if (c === '"') q = true;
            else if (c === ',') { out.push(cur); cur = ''; }
            else cur += c;
        }
        out.push(cur);
        return out;
    }
    /** Scores of a set (CSV from the scores endpoint) -> [{hgvsPro, score}] (rows without hgvs_pro dropped; score null
     *  when NA). Parsed in slices so a very large set does not freeze the page. | {error} */
    function getMaveScores(urn) {
        if (!MAVE_URN.test(String(urn))) return Promise.resolve({ error: 'urn' });
        return _maveCached(_maveHooks.scores, urn, async () => {
            const f = await _maveFetch(`${MAVE_URL}/score-sets/${urn}/scores`, { headers: { Accept: 'text/csv' } });
            if (f.error) return f;
            let text;
            try { text = await f.res.text(); } catch (_) { return { error: 'network' }; }
            const lines = text.split(/\r?\n/);
            const head = _csvFields(lines[0] || '').map(h => h.trim());
            const hi = head.indexOf('hgvs_pro'), si = head.indexOf('score');
            if (hi < 0 || si < 0) return { error: 'format' };
            const rows = [];
            for (let i = 1; i < lines.length; i++) {
                if (i % 5000 === 0) await new Promise(r => setTimeout(r, 0));   // yield to the page
                if (!lines[i]) continue;
                const c = _csvFields(lines[i]);
                const h = (c[hi] || '').trim();
                if (!h || h === 'NA') continue;
                const v = parseFloat((c[si] || '').trim());
                rows.push({ hgvsPro: h, score: Number.isFinite(v) ? v : null });
            }
            return rows;
        });
    }

    // ---- ClinVar details of one RCV (NCBI E-utilities; only on an explicit click) ------------------------------
    // Sent to eutils.ncbi.nlm.nih.gov: the ClinVar accession and tool=3DFeatureViewer (no email, no other user data).
    // esearch (RCV -> variation uid) then esummary. Spaced >= CLINVAR_MIN_GAP_MS apart (3 requests/s without a key),
    // cached per session; one esummary covers every RCV of its variation. Results are {error} objects, never thrown.
    const CLINVAR_EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils';
    const CLINVAR_TOOL = '3DFeatureViewer';
    const _clinvarHooks = {
        now: () => Date.now(), sleep: ms => new Promise(r => setTimeout(r, ms)),
        last: null, failAt: null, chain: Promise.resolve(), rcvUid: new Map(), summaries: new Map(),    // RCV -> variation uid; uid -> Promise<esummary>
        reset() { this.last = null; this.failAt = null; this.chain = Promise.resolve(); this.rcvUid.clear(); this.summaries.clear(); },
    };
    // Wait for this request's turn (serialised, so concurrent callers also stay spaced).
    function _clinvarSlot() {
        const h = _clinvarHooks;
        const p = h.chain.then(async () => {
            if (h.last !== null) { const wait = h.last + DataProcessor.CLINVAR_MIN_GAP_MS - h.now(); if (wait > 0) await h.sleep(wait); }
            h.last = h.now();
        });
        h.chain = p.catch(() => {});
        return p;
    }
    // One 429 (NCBI's limit is per IP, shared with other tools) is retried once after CLINVAR_RETRY_MS.
    async function _clinvarJson(path) {
        const h = _clinvarHooks;
        for (let attempt = 0; ; attempt++) {
            // host-level negative cache: after a network failure NCBI is not asked again for CLINVAR_FAIL_TTL_MS
            if (h.failAt !== null && h.now() - h.failAt < DataProcessor.CLINVAR_FAIL_TTL_MS) return { error: 'network' };
            await _clinvarSlot();
            let res;
            try {
                const opts = typeof AbortSignal !== 'undefined' && AbortSignal.timeout ? { signal: AbortSignal.timeout(DataProcessor.CLINVAR_TIMEOUT_MS) } : undefined;
                res = await fetch(`${CLINVAR_EUTILS}/${path}&retmode=json&tool=${CLINVAR_TOOL}`, opts);
            } catch (_) { h.failAt = h.now(); return { error: 'network' }; }
            if (res.status === 429) {
                if (attempt === 0) { await _clinvarHooks.sleep(DataProcessor.CLINVAR_RETRY_MS); continue; }
                return { error: 'rate_limited' };
            }
            if (!res.ok) { h.failAt = h.now(); return { error: 'network' }; }
            h.failAt = null;
            try { return (await res.json()) || {}; } catch (_) { return { error: 'network' }; }
        }
    }
    /** ClinVar details of one RCV -> {rcv, vcv, version, reviewStatus, lastEvaluated, condition, url, stars, rcvs} | {error}.
     *  `uniprotAcc` (optional): the protein it belongs to; the fetch is then recorded as a data source. The summary is per
     *  variation (germline classification), so sibling RCVs of the same variant are answered without another request. */
    async function getClinvarSummary(rcv, uniprotAcc) {
        const id = String(rcv || '').trim();
        if (!/^RCV\d{9}$/.test(id)) return { error: 'accession' };
        const h = _clinvarHooks;
        let uid = h.rcvUid.get(id);
        if (!uid) {
            const j = await _clinvarJson(`esearch.fcgi?db=clinvar&term=${encodeURIComponent(id + '[rcvacc]')}`);
            if (j.error) return j;
            uid = String(((j.esearchresult || {}).idlist || [])[0] || '');
            if (!uid) return { error: 'not_found' };
            h.rcvUid.set(id, uid);
        }
        if (!h.summaries.has(uid)) {
            h.summaries.set(uid, _clinvarJson(`esummary.fcgi?db=clinvar&id=${encodeURIComponent(uid)}`).then(j => {
                if (j.error) h.summaries.delete(uid);          // failures are not cached: a later click retries
                else (DataProcessor.clinvarSummary(j, id, uid).rcvs || []).forEach(x => { if (!h.rcvUid.has(x)) h.rcvUid.set(x, uid); });
                return j;
            }));
        }
        const j = await h.summaries.get(uid);
        if (j.error) return j;
        const s = DataProcessor.clinvarSummary(j, id, uid);
        if (!s.error && uniprotAcc) provenance.record(uniprotAcc, 'ClinVar (NCBI)', s.version, s.url);   // only after a successful fetch
        return s;
    }

    // ---- ProtVar predicted complexes (data.js protvarComplexes) ------------------------------------------------------
    // The interaction endpoint needs a residue position (404 without one, and 404 for a position outside every interface), so a protein
    // is asked at up to DataProcessor.PROTVAR_QUERY_POSITIONS of its pathogenic-variant positions (the first one included), one request
    // at a time, >= PROTVAR_MIN_GAP_MS apart; the partners are de-duplicated. Only the accession and a position are sent. Results are
    // {error} objects, never thrown; answers are cached for the session; a network failure is not asked again for PROTVAR_FAIL_TTL_MS.
    const PROTVAR_INTERACTION = (acc, pos) => `https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/${acc}/${pos}`;
    const PROTVAR_COMPLEX_MODEL = (a, b) => `https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/${a}/${b}/model`;
    const UNIPROT_GENES = (accs) => `https://rest.uniprot.org/uniprotkb/accessions?accessions=${accs.join(',')}&fields=accession,gene_primary&format=tsv`;
    const _RE_PV_ACC = /^[A-Z][A-Z0-9]{5,9}$/;
    const _protvarHooks = {
        now: () => Date.now(), sleep: ms => new Promise(r => setTimeout(r, ms)),
        last: null, failAt: null, chain: Promise.resolve(),
        inter: new Map(), complexes: new Map(), genes: new Map(), models: new Map(),      // key -> Promise (answers) / gene
        reset() { this.last = null; this.failAt = null; this.chain = Promise.resolve(); this.inter.clear(); this.complexes.clear(); this.genes.clear(); this.models.clear(); },
    };
    function _protvarSlot() {
        const h = _protvarHooks;
        const p = h.chain.then(async () => {
            if (h.last !== null) { const wait = h.last + DataProcessor.PROTVAR_MIN_GAP_MS - h.now(); if (wait > 0) await h.sleep(wait); }
            h.last = h.now();
        });
        h.chain = p.catch(() => {});
        return p;
    }
    // One throttled GET -> {res} | {notFound: true} | {error: 'network'}.
    async function _protvarGet(url) {
        const h = _protvarHooks;
        if (h.failAt !== null && h.now() - h.failAt < DataProcessor.PROTVAR_FAIL_TTL_MS) return { error: 'network' };
        await _protvarSlot();
        let res;
        try {
            const opts = typeof AbortSignal !== 'undefined' && AbortSignal.timeout ? { signal: AbortSignal.timeout(DataProcessor.PROTVAR_TIMEOUT_MS) } : undefined;
            res = await fetch(url, opts);
        } catch (_) { h.failAt = h.now(); return { error: 'network' }; }
        if (res.status === 404) { h.failAt = null; return { notFound: true }; }
        if (!res.ok) { h.failAt = h.now(); return { error: 'network' }; }
        h.failAt = null;
        return { res };
    }
    // The rows of one position -> {rows} | {error}; cached per session (a 404 is the answer "no complex here": cached as empty).
    function _protvarAt(acc, pos) {
        const h = _protvarHooks, key = `${acc}|${pos}`;
        if (!h.inter.has(key)) {
            h.inter.set(key, (async () => {
                const g = await _protvarGet(PROTVAR_INTERACTION(acc, pos));
                if (g.error) return g;
                if (g.notFound) return { rows: [] };
                let j;
                try { j = await g.res.json(); } catch (_) { return { error: 'format' }; }
                return Array.isArray(j) ? { rows: j } : { error: 'format' };
            })().then(r => { if (r.error) h.inter.delete(key); return r; }));
        }
        return h.inter.get(key);
    }
    async function _protvarRows(acc, positions) {
        const rows = [], used = [];
        let err = null;
        for (const pos of positions) {
            const r = await _protvarAt(acc, pos);
            if (r.error) { err = err || r; if (r.error === 'network') break; continue; }
            if (r.rows.length) used.push(pos);
            rows.push(...r.rows);
        }
        return err && !rows.length ? err : err ? { rows, positions, used, partial: true } : { rows, positions, used };   // partial: some positions failed
    }
    /** The predicted complexes of `acc` that have a residue at `pos` in their interface -> {rows: [{a, aresidues, b, bresidues, pdockq,
     *  pdbModel}], positions} | {error: accession | position | network | format}. Without `pos` the positions are derived from the
     *  protein's pathogenic variants (see DataProcessor.protvarQueryPositions) and the rows are merged. */
    async function getProtvarInteractions(acc, pos) {
        const a = String(acc || '').toUpperCase();
        if (!_RE_PV_ACC.test(a)) return { error: 'accession' };
        if (pos === undefined || pos === null) {
            const variants = DataProcessor.extractVariants(await fetchOptionalJson(VARIATION_URL(a)));
            const r = await _protvarRows(a, DataProcessor.protvarQueryPositions(variants));
            return r.error ? r : { rows: r.rows, positions: r.positions };
        }
        if (!Number.isInteger(pos) || pos < 1) return { error: 'position' };
        const r = await _protvarRows(a, [pos]);
        return r.error ? r : { rows: r.rows, positions: r.positions };
    }
    // { accession: gene } for the partners: ONE UniProt request per 100 accessions (the interaction rows carry no gene); {} on failure.
    async function _protvarGenes(accs) {
        const h = _protvarHooks;
        const todo = accs.filter(x => !h.genes.has(x));
        for (let i = 0; i < todo.length; i += 100) {
            const part = todo.slice(i, i + 100);
            try {
                const res = await _timedFetch(UNIPROT_GENES(part));
                if (!res.ok) continue;
                const g = DataProcessor.protvarParseGenes(await res.text());
                part.forEach(x => h.genes.set(x, g[x] || null));
            } catch (_) { /* labels fall back to the accession */ }
        }
        const out = {};
        accs.forEach(x => { if (h.genes.get(x)) out[x] = h.genes.get(x); });
        return out;
    }
    /** The predicted complexes of `acc` as structure entries (DataProcessor.protvarComplexes: sorted, the low-confidence subgroup last) ->
     *  {complexes} | {error}. `opts.variants`: the protein's variants (where to ask); `opts.sequenceLength`: for the chain mapping.
     *  ProtVar is recorded as a data source (with the accession) only once complexes were fetched. */
    async function getProtvarComplexes(acc, opts = {}) {
        const a = String(acc || '').toUpperCase();
        if (!_RE_PV_ACC.test(a)) return { error: 'accession' };
        const positions = DataProcessor.protvarQueryPositions(opts.variants, null, opts.sequenceLength);
        if (!positions.length) return { complexes: [] };
        const h = _protvarHooks, key = `${a}|${positions.join(',')}|${opts.sequenceLength || 0}`;
        if (!h.complexes.has(key)) {
            h.complexes.set(key, (async () => {
                const r = await _protvarRows(a, positions);
                if (r.error) return r;
                const partners = [...new Set(r.rows.map(x => x && [x.a, x.b]).flat().map(x => String(x || '').toUpperCase()).filter(x => x !== a && _RE_PV_ACC.test(x)))];
                const genes = partners.length ? await _protvarGenes(partners) : {};
                const complexes = DataProcessor.protvarComplexes(a, r.rows, genes, opts.sequenceLength);
                if (complexes.length) provenance.record(a, 'ProtVar', null, PROTVAR_INTERACTION(a, r.used[0] || positions[0]));
                return r.partial ? { complexes, partial: true } : { complexes };
            })().then(r => { if (r.error || r.partial) h.complexes.delete(key); return r; }));   // an incomplete listing is not cached
        }
        return h.complexes.get(key);
    }
    /** The model file of the predicted complex of accessions a (chain A) and b (chain B) -> {url, text, chains} | {error: accession |
     *  not_found | network | format | too_large}. (The listing's `pdbModel` field omits "/prediction" and 404s: the documented path is used.) */
    function getProtvarComplexModel(a, b) {
        const x = String(a || '').toUpperCase(), y = String(b || '').toUpperCase();
        if (!_RE_PV_ACC.test(x) || !_RE_PV_ACC.test(y)) return Promise.resolve({ error: 'accession' });
        const h = _protvarHooks, key = `${x}|${y}`, url = PROTVAR_COMPLEX_MODEL(x, y);
        if (!h.models.has(key)) {
            h.models.set(key, (async () => {
                const g = await _protvarGet(url);
                if (g.error) return g;
                if (g.notFound) return { error: 'not_found' };
                const text = await g.res.text();
                if (text.length > 50 * 1024 * 1024) return { error: 'too_large' };
                if (!/^ATOM/m.test(text)) return { error: 'format' };
                const chains = [...new Set(text.split('\n').filter(l => l.startsWith('ATOM')).map(l => l[21]))];
                return { url, text, chains };
            })().then(r => { if (r.error) h.models.delete(key); return r; }));
        }
        return h.models.get(key);
    }

    // getPrimaryStructure: just the canonical AlphaFold model, fetched fast so the viewer can paint
    // immediately while getStructures streams in the experimental/isoform/computed list behind it.
    return { loadFeatureData, getStructures, getPrimaryStructure: getAlphaFoldStructure, fetchText, loadPartnerClassified, loadPartnerAnnotations, fetchPocketLabelIds, fetchProtVarPocket, fetchAllProtVarPockets, protVarPocketUrl, getPaeMatrix, paeFailedRecently, _paeHooks, paeBetween: DataProcessor.paeBetween, getLigandInfo, getLigandFingerprint, pubchemUrl, pubchemCid, pubchemSimilarity2dUrl, pubchemSimilarity3dUrl, pubchemSimilarity2dByKey, pubchemSimilarity3dByKey, chemblCompoundUrl, chemblSearchUrl, getAlphaFillTransplants, fetchProtVar, fetchProtVarAll, fetchOpenTargets, fetchPdbeKbContext, getGnomadCounts, _gnomadHooks, getClinvarSummary, _clinvarHooks, getProtvarInteractions, getProtvarComplexes, getProtvarComplexModel, _protvarHooks, searchMaveScoreSets, getMaveScoreSet, getMaveScores, _maveHooks, provenance, provenanceHeader: (uid, used) => provenance.header(uid, used), ensureAlphaFoldVersion, failMark, failuresSince, failureText, sourceOf };
})();
