/* Shareable view state (schema v1, see doc/state-schema.md). Pure functions only: no DOM, no network.
 * The Python twin is state_validate / state_encode / state_decode / state_url in plugins/ufv_core.py; both must
 * produce byte-identical payloads for the same state (tests/parity/check_parity.py compares them).
 *
 * A link is UNTRUSTED input: decode() caps the size, uses JSON.parse only, type-checks every key, bounds numbers,
 * caps and character-checks strings, ignores unknown keys and drops unknown layer / colour names with a note. */
const UFVShare = (() => {
    'use strict';

    const VERSION = 1;
    const MAX_PAYLOAD = 8192;            // characters of the base64url payload
    const MAX_QUERY = 200;
    const MAX_LAYERS = 32;
    const MAX_CHAINS = 32;
    const FOCUS_MAX = 100000;            // longest UniProt sequence is ~35 k residues
    const NEARBY_RANGE = [3, 15];        // Angstrom, the Nearby radius slider
    const POCKETQ_RANGE = [0.01, 0.40];  // constraint-pocket FDR sensitivity
    const NEARBY_DEFAULT = 5, POCKETQ_DEFAULT = 0.1, FADE_DEFAULT = 70;
    const POCKET_BASES = Object.freeze(['burial', 'raw']);   // constraint basis; 'burial' = default (written only when 'raw')
    const URL_BASE = 'https://www.uniprot.org/uniprotkb/';

    // Layers = annotation categories (core ANN_CATS without the user's custom rows). Order is canonical.
    const LAYERS = Object.freeze(['ptm', 'var', 'site', 'mutag', 'dom', 'lig', 'prt', 'kb']);
    const SOURCES = Object.freeze(['AlphaFold', 'PDB', 'ProtVar-complex']);
    // Colour = ONE primary colouring: a cartoon mode (the extension's colour menu values) or, when the cartoon is
    // not coloured, a variant colour profile (core variant_colour_profile()).
    const COLOURS = Object.freeze(['default', 'plddt', 'bfactor', 'topology', 'hotspots', 'distantContacts', 'alphaMissense',
        'residueBurden', 'prism', 'dms', 'paeDomains', 'consequence', 'disease', 'provenance', 'frequency', 'clinvar', 'substitution']);
    // Facet tokens of the search query, in the order of DataProcessor.AF_CATEGORIES / SUBST_CATEGORIES / CLINVAR_CATEGORIES.
    const AF_TOKENS = Object.freeze(['absent', 'ultrarare', 'rare', 'common']);
    const SUB_TOKENS = Object.freeze(['stop', 'gpc', 'charge', 'hydrophobicity', 'conservative', 'complex']);
    const CV_TOKENS = Object.freeze(['4', '3', '2', '1', '0', 'none']);
    const TOKEN_ALIAS = {
        af: { nognomad: 'absent', 'ultra-rare': 'ultrarare', ultra: 'ultrarare' },
        sub: { nonsense: 'stop', gly: 'gpc', pro: 'gpc', cys: 'gpc', hydro: 'hydrophobicity', indel: 'complex', other: 'complex' },
    };
    // cons: / src: = the Consequence / Provenance checkbox sets (tokens in the order of CONSEQUENCE_CATEGORIES / PROVENANCE_CATEGORIES);
    // dis: = disease names or ids; dms: = the MaveDB score facet (DataProcessor.parseDmsFacet; tokens in DataProcessor.DMS_FACET_BANDS).
    const CONS_TOKENS = Object.freeze(['pathogenic', 'deleterious', 'benign', 'uncertain']);
    const SRC_TOKENS = Object.freeze(['uniprot', 'clinvar', 'cancer', 'population', 'other']);
    const SRC_ALIAS = { reviewed: ['uniprot'], uniprot: ['uniprot'], clinvar: ['clinvar'], clingen: ['clinvar'], cancer: ['cancer'], cosmic: ['cancer'],
        tcga: ['cancer'], somatic: ['cancer'], population: ['population'], gnomad: ['population'], other: ['other'],
        large: ['cancer', 'population', 'other'], 'large-scale': ['cancer', 'population', 'other'], largescale: ['cancer', 'population', 'other'],
        large_scale: ['cancer', 'population', 'other'] };
    const FACET_NAMES = { af: 'af', freq: 'af', frequency: 'af', sub: 'sub', subst: 'sub', substitution: 'sub', cv: 'cv', stars: 'cv', plddt: 'plddt',
        cons: 'cons', consequence: 'cons', src: 'src', source: 'src', prov: 'src', provenance: 'src', dis: 'dis', disease: 'dis', dms: 'dms' };

    const RE_ACC = /^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$/;
    const RE_ISOFORM = /^([A-Z0-9]{6,10})-[0-9]{1,3}$/;
    const RE_URN = /^urn:mavedb:\d{8}-[A-Za-z0-9]{1,16}-\d{1,6}$/;
    const RE_ID = /^[A-Za-z0-9_.:-]{1,64}$/;
    const RE_CHAIN = /^[A-Za-z0-9]{1,4}$/;
    const RE_QUERY = /^[\x20-\x7e]*$/;
    const RE_B64U = /^[A-Za-z0-9_-]*$/;

    class UnsupportedStateVersion extends Error {
        constructor(v) {
            const shown = typeof v !== 'number' ? '(missing)' : (Number.isInteger(v) && Math.abs(v) < 1e15 ? String(v) : '(invalid)');
            super('unsupported state version ' + shown + ' (this build reads version ' + VERSION + ')');
            this.name = 'UnsupportedStateVersion';
        }
    }

    const hasOwn = (o, k) => Object.prototype.hasOwnProperty.call(o, k);
    const isObj = x => x !== null && typeof x === 'object' && !Array.isArray(x);
    const fail = (key, why) => { throw new Error("invalid state: '" + key + "' " + why); };
    const r4 = x => { const n = Number(x.toFixed(4)); return n === 0 ? 0 : n; };
    const defaultNote = msg => { try { console.warn('[UFV] ' + msg); } catch (_) { /* no console */ } };

    function intIn(v, key, lo, hi) {
        if (typeof v !== 'number' || !Number.isInteger(v) || v < lo || v > hi) fail(key, 'must be an integer ' + lo + '..' + hi);
        return v;
    }
    function numIn(v, key, lo, hi) {
        if (typeof v !== 'number' || !Number.isFinite(v) || v < lo || v > hi) fail(key, 'must be a number ' + lo + '..' + hi);
        return r4(v);
    }

    /** Raw object -> normalised state (all keys present, canonical order of layers). Throws Error naming the bad key. */
    function validate(d, note) {
        note = note || defaultNote;
        if (!isObj(d)) fail('state', 'must be an object');
        const get = k => (hasOwn(d, k) && d[k] !== null && d[k] !== undefined ? d[k] : undefined);   // null = absent (nullable keys read d[k] directly)
        if (!hasOwn(d, 'v') || d.v !== VERSION) throw new UnsupportedStateVersion(d.v);
        if (typeof d.acc !== 'string' || !RE_ACC.test(d.acc)) fail('acc', 'must be a UniProt accession');
        const acc = d.acc;
        const out = { v: VERSION, acc };

        let iso = hasOwn(d, 'isoform') ? d.isoform : null;
        if (iso !== null) {
            const m = typeof iso === 'string' ? RE_ISOFORM.exec(iso) : null;
            if (!m || m[1] !== acc) fail('isoform', 'must be null or <accession>-<n> of the same entry');
        }
        out.isoform = iso;

        const st = get('structure');
        if (st === undefined) out.structure = { source: 'AlphaFold', id: 'AF-' + acc };
        else {
            if (!isObj(st)) fail('structure', 'must be an object');
            if (typeof st.source !== 'string' || !SOURCES.includes(st.source)) fail('structure.source', 'must be one of ' + SOURCES.join(', '));
            if (typeof st.id !== 'string' || !RE_ID.test(st.id)) fail('structure.id', 'must be 1-64 characters of A-Z a-z 0-9 _ . : -');
            out.structure = { source: st.source, id: st.id };
            if (hasOwn(st, 'chains') && st.chains !== null) {
                if (!Array.isArray(st.chains) || st.chains.length > MAX_CHAINS || !st.chains.every(c => typeof c === 'string' && RE_CHAIN.test(c))) {
                    fail('structure.chains', 'must be at most ' + MAX_CHAINS + ' chain ids of 1-4 letters / digits');
                }
                out.structure.chains = st.chains.slice();
            }
        }

        const col = get('color');
        if (col === undefined) out.color = 'default';
        else {
            if (typeof col !== 'string' || col.length > 64) fail('color', 'must be a colour name');
            if (COLOURS.includes(col)) out.color = col;
            else { note("state: unknown colour '" + col.slice(0, 40) + "' ignored (default colouring used)"); out.color = 'default'; }
        }

        const lay = get('layers');
        if (lay === undefined) out.layers = [];
        else {
            if (!Array.isArray(lay) || lay.length > MAX_LAYERS) fail('layers', 'must be a list of at most ' + MAX_LAYERS + ' layer names');
            const want = new Set();
            for (const l of lay) {
                if (typeof l !== 'string' || l.length > 64) fail('layers', 'must hold only layer names');
                if (LAYERS.includes(l)) want.add(l);
                else note("state: unknown layer '" + l.slice(0, 40) + "' ignored");
            }
            out.layers = LAYERS.filter(l => want.has(l));
        }

        const q = get('query');
        if (q === undefined) out.query = '';
        else {
            if (typeof q !== 'string' || q.length > MAX_QUERY || !RE_QUERY.test(q)) fail('query', 'must be printable ASCII text of at most ' + MAX_QUERY + ' characters');
            out.query = q.trim();
        }

        out.focus = hasOwn(d, 'focus') && d.focus !== null ? intIn(d.focus, 'focus', 1, FOCUS_MAX) : null;
        const nb = get('nearby');
        out.nearby = nb === undefined ? NEARBY_DEFAULT : numIn(nb, 'nearby', NEARBY_RANGE[0], NEARBY_RANGE[1]);
        const pq = get('pocketQ');
        out.pocketQ = pq === undefined ? POCKETQ_DEFAULT : numIn(pq, 'pocketQ', POCKETQ_RANGE[0], POCKETQ_RANGE[1]);
        const cf = get('confidenceFade');
        if (cf === undefined) out.confidenceFade = FADE_DEFAULT;
        else if (cf === false) out.confidenceFade = false;
        else out.confidenceFade = numIn(cf, 'confidenceFade', 0, 100);
        const mv = hasOwn(d, 'mavedb') ? d.mavedb : null;
        if (mv !== null && (typeof mv !== 'string' || mv.length > 64 || !RE_URN.test(mv))) fail('mavedb', 'must be null or a MaveDB score-set URN');
        out.mavedb = mv;
        // Optional (schema v1 addendum): hotspots also count predicted-deleterious variants. Written only when true.
        const hp = get('hotspotPred');
        if (hp !== undefined && hp !== null && typeof hp !== 'boolean') fail('hotspotPred', 'must be true or false');
        if (hp === true) out.hotspotPred = true;
        // Optional (schema v1 addendum): constraint basis of the pocket overlay. Written only when 'raw'.
        const pb = get('pocketBasis');
        if (pb !== undefined && (typeof pb !== 'string' || !POCKET_BASES.includes(pb))) fail('pocketBasis', "must be 'burial' or 'raw'");
        if (pb === 'raw') out.pocketBasis = 'raw';
        return out;
    }

    // Canonical JSON: keys sorted, no whitespace.
    function canon(v) {
        if (Array.isArray(v)) return '[' + v.map(canon).join(',') + ']';
        if (isObj(v)) return '{' + Object.keys(v).sort().map(k => JSON.stringify(k) + ':' + canon(v[k])).join(',') + '}';
        return JSON.stringify(v);
    }
    function toB64u(str) {
        const bytes = new TextEncoder().encode(str);
        let bin = '';
        for (let i = 0; i < bytes.length; i++) bin += String.fromCharCode(bytes[i]);
        return btoa(bin).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
    }
    function fromB64u(s) {
        const b = s.replace(/-/g, '+').replace(/_/g, '/');
        const bin = atob(b + '='.repeat((4 - (b.length % 4)) % 4));
        const bytes = new Uint8Array(bin.length);
        for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
        return new TextDecoder('utf-8', { fatal: true }).decode(bytes);
    }

    /** state -> 'ufv=<base64url of canonical JSON>' (the state is validated and normalised first). */
    function encode(state, note) {
        return 'ufv=' + toB64u(canon(validate(state, note)));
    }
    /** 'ufv=<payload>' | '#ufv=<payload>' | '<payload>' -> validated state. Throws UnsupportedStateVersion / Error. */
    function decode(str, note) {
        let p = String(str === null || str === undefined ? '' : str);
        if (p[0] === '#') p = p.slice(1);
        if (p.startsWith('ufv=')) p = p.slice(4);
        if (p.length > MAX_PAYLOAD) throw new Error('invalid state payload: larger than ' + MAX_PAYLOAD + ' characters');
        if (!p || !RE_B64U.test(p) || p.length % 4 === 1) throw new Error('invalid state payload: not base64url');
        let obj;
        try { obj = JSON.parse(fromB64u(p)); } catch (_) { throw new Error('invalid state payload: not valid UTF-8 JSON'); }
        if (!isObj(obj)) fail('state', 'must be an object');
        return validate(obj, note);
    }
    function url(state, note) {
        const s = validate(state, note);
        return URL_BASE + s.acc + '/entry#' + encode(s, note);
    }
    /** The payload of a '#...ufv=<payload>' location hash, or null. */
    function fromHash(hash) {
        const h = String(hash || '').replace(/^#/, '');
        for (const part of h.split('&')) if (part.startsWith('ufv=')) return part.slice(4);
        return null;
    }
    /** May a state for state.acc be applied on the page of `pageAcc`? -> {ok, message} */
    function checkPage(state, pageAcc) {
        const page = String(pageAcc || '').toUpperCase().replace(/-\d+$/, '');
        if (!page) return { ok: false, message: 'open a UniProtKB entry page to use this link' };
        if (page === state.acc) return { ok: true, message: '' };
        return { ok: false, message: 'this link is for ' + state.acc };
    }

    // ---- the search query <-> the extension's variant facet sets (af / sub / cv / cons / src / dis, plddt and dms facets) ---------
    function splitTerms(q) {
        const out = [];
        const re = /(?:[^\s"]|"[^"]*")+/g;
        let m;
        while ((m = re.exec(q || ''))) out.push(m[0]);
        return out;
    }
    // 'a|"b|c"|d' -> ['a', '"b|c"', 'd'] ('|' splits only outside double quotes)
    function splitAlts(v) {
        const out = [];
        let cur = '', inq = false;
        for (const ch of String(v)) {
            if (ch === '"') inq = !inq;
            if (ch === '|' && !inq) { out.push(cur); cur = ''; } else cur += ch;
        }
        out.push(cur);
        return out;
    }
    function resolveToken(facet, v) {
        const toks = facet === 'af' ? AF_TOKENS : SUB_TOKENS;
        v = (TOKEN_ALIAS[facet][v] || v);
        return toks.includes(v) ? v : (v ? toks.find(t => t.startsWith(v)) || null : null);
    }
    function cvTokens(v) {
        v = String(v || '').trim().toLowerCase();
        if (['none', 'no', 'notinclinvar'].includes(v)) return ['none'];       // 'none' = Not in ClinVar
        if (/^[0-4]\+$/.test(v)) return CV_TOKENS.filter(t => /^\d$/.test(t) && +t >= +v[0]);
        return CV_TOKENS.includes(v) ? [v] : [];                                // 'nil' (what an empty selection is written as) = nothing
    }
    function consTokens(v) {
        v = String(v || '').trim().toLowerCase();
        if (!v || v === 'none') return [];
        if (v === 'vus') return ['uncertain'];
        const t = CONS_TOKENS.find(x => x.startsWith(v));
        return t ? [t] : [];
    }
    function srcTokens(v) {
        v = String(v || '').trim().toLowerCase();
        if (!v || v === 'none') return [];
        return SRC_ALIAS[v] || SRC_TOKENS.filter(t => t.startsWith(v)).slice(0, 1);
    }
    /** query -> {af, sub, cv, cons, src: Set of DataProcessor category keys | null, dis: [lower-case names / ids] | null,
     *  plddt: {op, n} | null, dms: {band} | {op, n} | null, ignored: [terms]}. Free text and facets with no browser filter
     *  (cat:, pos:, a second dis: / dms: term, unparsable plddt: / dms:) are listed in `ignored`. */
    function queryToFacets(query, DP) {
        const cats = { af: Object.keys(DP.AF_CATEGORIES), sub: Object.keys(DP.SUBST_CATEGORIES), cv: Object.keys(DP.CLINVAR_CATEGORIES),
            cons: Object.keys(DP.CONSEQUENCE_CATEGORIES), src: Object.keys(DP.PROVENANCE_CATEGORIES) };
        const toks = { af: AF_TOKENS, sub: SUB_TOKENS, cv: CV_TOKENS, cons: CONS_TOKENS, src: SRC_TOKENS };
        const res = { af: null, sub: null, cv: null, cons: null, src: null, dis: null, plddt: null, dms: null, ignored: [] };
        for (const term of splitTerms(query)) {
            const i = term.indexOf(':');
            const facet = i > 0 ? FACET_NAMES[term.slice(0, i).toLowerCase()] : undefined;
            if (!facet) { res.ignored.push(term); continue; }
            if (facet === 'plddt') {
                const p = DP.parsePlddtFacet(term);
                if (p) res.plddt = p; else res.ignored.push(term);
                continue;
            }
            if (facet === 'dms') {
                const p = DP.parseDmsFacet(term);
                if (p && !res.dms) res.dms = p; else res.ignored.push(term);
                continue;
            }
            if (facet === 'dis') {
                if (res.dis) { res.ignored.push(term); continue; }      // several dis: terms (AND) cannot be one checkbox set
                res.dis = splitAlts(term.slice(i + 1)).map(v => v.replace(/"/g, '').trim().toLowerCase()).filter(v => v && v !== 'none');
                continue;
            }
            const want = new Set();
            for (const v of splitAlts(term.slice(i + 1))) {
                const lv = v.toLowerCase();
                if (facet === 'cv') cvTokens(lv).forEach(t => want.add(t));
                else if (facet === 'cons') consTokens(lv).forEach(t => want.add(t));
                else if (facet === 'src') srcTokens(lv).forEach(t => want.add(t));
                else { const t = resolveToken(facet, lv); if (t) want.add(t); }
            }
            const keys = new Set(cats[facet].filter((_, k) => want.has(toks[facet][k])));
            res[facet] = res[facet] ? new Set([...res[facet]].filter(k => keys.has(k))) : keys;   // several terms = AND
        }
        return res;
    }
    const quoteVal = s => { s = String(s).replace(/"/g, ''); return /[\s|:]/.test(s) ? '"' + s + '"' : s; };
    const fmtNum = n => String(Number(Number(n).toFixed(6)));
    /** {af, sub, cv, cons, src: Set | null, dis: Set | array of names | null, plddt, dms} -> canonical query text (a full set = no filter
     *  = no term; an EMPTY set = nothing shown: 'cons:none', 'cv:nil' - for cv 'none' means Not in ClinVar). Inverse of queryToFacets.
     *  Disease names must be printable ASCII (the caller checks: see captureShareState). */
    function facetsToQuery(f, DP) {
        const cats = { af: Object.keys(DP.AF_CATEGORIES), sub: Object.keys(DP.SUBST_CATEGORIES), cv: Object.keys(DP.CLINVAR_CATEGORIES),
            cons: Object.keys(DP.CONSEQUENCE_CATEGORIES), src: Object.keys(DP.PROVENANCE_CATEGORIES) };
        const toks = { af: AF_TOKENS, sub: SUB_TOKENS, cv: CV_TOKENS, cons: CONS_TOKENS, src: SRC_TOKENS };
        const parts = [];
        for (const facet of ['af', 'sub', 'cv', 'cons', 'src']) {
            const set = f[facet];
            if (!set || cats[facet].every(k => set.has(k))) continue;
            const t = toks[facet].filter((_, k) => set.has(cats[facet][k]));
            if (!t.length) { parts.push(facet + (facet === 'cv' ? ':nil' : ':none')); continue; }
            const digits = t.filter(x => /^\d$/.test(x)).map(Number);
            const top = digits.length ? Math.min(...digits) : -1;
            const isPlus = facet === 'cv' && !t.includes('none') && digits.length === 5 - top && top >= 0 && digits.every(n => n >= top);
            parts.push(facet + ':' + (isPlus ? top + '+' : t.join('|')));
        }
        if (f.dis) {
            const names = [...f.dis].map(x => String(x)).sort();
            parts.push('dis:' + (names.length ? names.map(quoteVal).join('|') : 'none'));
        }
        if (f.plddt) parts.push('plddt:' + f.plddt.op + f.plddt.n);
        if (f.dms) parts.push('dms:' + (f.dms.band ? f.dms.band : f.dms.op + fmtNum(f.dms.n)));
        return parts.join(' ');
    }

    return { VERSION, MAX_PAYLOAD, LAYERS, SOURCES, COLOURS, AF_TOKENS, SUB_TOKENS, CV_TOKENS, NEARBY_RANGE, POCKETQ_RANGE, POCKET_BASES,
        UnsupportedStateVersion, validate, encode, decode, url, fromHash, checkPage, queryToFacets, facetsToQuery, CONS_TOKENS, SRC_TOKENS };
})();
