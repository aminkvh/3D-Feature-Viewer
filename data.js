/* ============================================
   Data Processing — Chrome Extension
   ============================================ */

// 50-colour disease palette, ORDERED so that consecutive entries come from different hue families
// (blue, orange, pink, green, purple, yellow, teal, brown, indigo, light-blue …). Diseases are coloured
// in order, so this guarantees the first handful are maximally distinct — the previous grouping (5 blues,
// then 5 purples, …) made 5-6 diseases look like near-duplicates. Colourblind-safe across families.
const DISEASE_PALETTE = [
    // first 10: one strongly-distinct hue per family (covers the common "few diseases" case)
    '#1565c0', '#bf360c', '#880e4f', '#33691e', '#7b1fa2', '#f9a825', '#00897b', '#6d4c41', '#3949ab', '#039be5',
    // next 10: a second, shifted shade from each family
    '#0288d1', '#e65100', '#c2185b', '#558b2f', '#9c27b0', '#fbc02d', '#004d40', '#795548', '#5c6bc0', '#29b6f6',
    // remaining shades, still interleaved across families
    '#0097a7', '#ef6c00', '#e91e63', '#689f38', '#4527a0', '#ff6f00', '#4db6ac', '#a1887f', '#7986cb', '#80deea',
    '#00838f', '#ffa000', '#ec407a', '#7cb342', '#ba68c8', '#ffe082', '#26a69a', '#bcaaa4', '#9fa8da', '#006064',
    '#311b92', '#f06292', '#9ccc65', '#7c4dff', '#01579b', '#0277bd', '#ff8f00', '#00695c', '#4e342e', '#fdd835',
];

const DataProcessor = {

    // ---- PTM Colors — colorblind-safe palette; no hex shared with CONSEQUENCE_CATEGORIES ----
    PTM_COLORS: {
        'Phosphorylation':              '#8b5cf6',  // violet
        'N6-acetyllysine':              '#06b6d4',  // cyan
        'N6-succinyllysine':            '#0e7490',  // dark cyan
        'N6-methyllysine':              '#16a34a',  // green
        'N6,N6-dimethyllysine':         '#15803d',  // dark green
        'Omega-N-methylarginine':       '#65a30d',  // lime
        'Symmetric dimethylarginine':   '#4ade80',  // light green
        'Asymmetric dimethylarginine':  '#86efac',  // pale green
        'Glycyl lysine isopeptide':     '#c026d3',  // fuchsia
        'Ubiquitination':               '#e879f9',  // magenta
        'Ubiquitinated lysine':         '#e879f9',  // magenta
        'SUMOylation':                  '#9333ea',  // purple
        'ADP-ribosylation':             '#6366f1',  // indigo
        'Glycosylation':                '#be185d',  // rose
        'Disulfide bond':               '#0d9488',  // teal
        'Lipidation':                   '#f472b6',  // pink
        'Cross-link':                   '#a78bfa',  // lavender
        'Acetylation':                  '#22d3ee',  // sky cyan
        'Methylation':                  '#22c55e',  // medium green
        'Citrulline':                   '#2dd4bf',  // turquoise
        'Hydroxyproline':               '#38bdf8',  // light blue
        'Hydroxylation':                '#a3e635',  // yellow-green
        'Nitration':                    '#facc15',  // yellow
        'Pyroglutamic acid':            '#fbbf24',  // amber-yellow
        'S-nitrosocysteine':            '#4f46e5',  // deep indigo
        'Deamidation':                  '#818cf8',  // periwinkle
        'Modified residue':             '#546e7a',  // slate (distinct from consequence grey #9e9e9e)
        'default':                      '#ff8fab',  // light rose
    },

    // Well-separated hues for PTM categories that have no specific PTM_COLORS entry (e.g. N-terminal
    // acetylation, large-scale "sumoylation"/"acetylation" labels) — without this they all collapse to
    // the single 'default' pink and become indistinguishable. Assigned per present category at grouping.
    PTM_FALLBACK_PALETTE: [
        '#8b5cf6', '#06b6d4', '#f59e0b', '#ec4899', '#10b981', '#3b82f6',
        '#ef4444', '#a3e635', '#f97316', '#14b8a6', '#d946ef', '#eab308',
    ],

    // ---- Consequence categories — colorblind-safe (vermillion / amber / blue / grey) ----
    // Replaces the old red/green pair that deuteranopes cannot distinguish.
    CONSEQUENCE_CATEGORIES: {
        'Likely pathogenic or pathogenic': { color: '#d55e00' },  // vermillion
        'Predicted deleterious':           { color: '#e6a817' },  // amber
        'Likely benign or benign':         { color: '#0072b2' },  // blue
        'Uncertain significance':          { color: '#9e9e9e' },  // grey
    },

    // ---- Provenance categories ----
    // Large-scale imports are split by the source named in the variant's xrefs (EBI variation API),
    // so somatic cancer and population cohorts can be told apart. One bucket per variant, first match wins.
    PROVENANCE_CATEGORIES: {
        'UniProt reviewed':             { color: '#42a5f5' },
        'ClinVar / ClinGen':            { color: '#ab47bc' },
        'Cancer somatic (COSMIC/TCGA)': { color: '#e65100' },
        'Population (gnomAD/ExAC/TOPMed)': { color: '#26c6da' },
        'Other large-scale studies':    { color: '#78909c' },
    },

    // ---- gnomAD allele-frequency bins (max AF across gnomAD releases in the variation payload) ----
    AF_CATEGORIES: {
        'No gnomAD frequency':    { color: '#d55e00' },
        'Ultra-rare (<0.01%)':    { color: '#e69f00' },
        'Rare (0.01–1%)':         { color: '#56b4e9' },
        'Common (≥1%)':           { color: '#0072b2' },
    },

    // ---- ClinVar review status on the official star scale (max over a variant's assertions) ----
    CLINVAR_CATEGORIES: {
        '4★ practice guideline':             { color: '#08306b' },
        '3★ expert panel':                   { color: '#2171b5' },
        '2★ multiple submitters':            { color: '#6baed6' },
        '1★ single submitter / conflicting': { color: '#c6dbef' },
        '0★ no assertion criteria':          { color: '#f0f0f0' },
        'Not in ClinVar':                    { color: '#bdbdbd' },
    },

    // ---- Substitution class: physico-chemical character of the wild-type → mutant change ----
    SUBST_CATEGORIES: {
        'Stop gained':             { color: '#a1887f' },
        'Gly / Pro / Cys change':  { color: '#cc79a7' },
        'Charge change':           { color: '#d55e00' },
        'Hydrophobicity change':   { color: '#e69f00' },
        'Conservative':            { color: '#0072b2' },
        'Other (indel / complex)': { color: '#9e9e9e' },
    },

    /**
     * Extract PTMs from EBI features API response.
     * Each PTM has a .position (residue number) we render as a Cα sphere.
     */
    extractPTMs(featuresData) {
        if (!featuresData || !featuresData.features) return [];

        const ptmTypes = ['MOD_RES', 'CROSSLNK', 'LIPID', 'CARBOHYD', 'DISULFID'];
        const ptms = [];

        featuresData.features.forEach(f => {
            if (!ptmTypes.includes(f.type)) return;
            const pos = parseInt(f.begin);
            if (isNaN(pos)) return;

            const category = this._categorizePTM(f.description || '', f.type);

            ptms.push({
                position: pos,
                endPosition: parseInt(f.end) || pos,
                type: f.type,
                description: f.description || 'Unknown modification',
                category: category,
                color: this.PTM_COLORS[category] || this.PTM_COLORS['default'],
                evidences: f.evidences || [],
            });
        });

        return ptms;
    },

    /**
     * Extract large-scale PTMs from EBI proteomics-ptm API.
     * These come from PRIDE/PTMeXchange and include phosphorylation etc.
     * The API returns peptide-level data with relative PTM positions.
     */
    extractProteomicsPTMs(proteomicsPtmData) {
        if (!proteomicsPtmData || !proteomicsPtmData.features) return [];
        const ptms = [];
        const seen = new Set(); // deduplicate by position+name

        proteomicsPtmData.features.forEach(f => {
            if (f.type !== 'PROTEOMICS_PTM') return;
            if (!f.ptms || !Array.isArray(f.ptms)) return;

            const peptideStart = parseInt(f.begin);
            if (isNaN(peptideStart)) return;

            f.ptms.forEach(ptm => {
                // ptm.position is relative to the peptide (1-based)
                const absPos = peptideStart + (ptm.position - 1);
                const key = `${absPos}-${ptm.name}`;
                if (seen.has(key)) return;
                seen.add(key);

                const desc = ptm.name || 'Unknown modification';
                const category = this._categorizePTM(desc.toLowerCase(), 'MOD_RES');
                const sources = (ptm.sources || []).join(', ');

                ptms.push({
                    position: absPos,
                    endPosition: absPos,
                    type: 'MOD_RES',
                    description: `${desc} (large scale data, ${sources})`,
                    category: category,
                    color: this.PTM_COLORS[category] || this.PTM_COLORS['default'],
                    evidences: f.evidences || [],
                    isLargeScale: true,
                });
            });
        });

        return ptms;
    },

    /**
     * Extract UniProt "Site" annotations (feature type SITE) — interesting single residues or
     * peptide bonds not covered by other subsections: cleavage sites, protease-inhibitory sites,
     * fusion-protein breakpoints, etc. A site may be one residue (begin === end) or a peptide bond
     * represented by its two flanking residues (begin, end).
     */
    extractSites(featuresData) {
        if (!featuresData || !featuresData.features) return [];
        // Point-like "interesting site" feature types. DNA_BIND is deliberately excluded — it is a
        // region/domain, not a single site, and would render misleading endpoint spheres.
        const SITE_LABELS = { SITE: 'Site', ACT_SITE: 'Active site', BINDING: 'Binding site', METAL: 'Metal binding' };
        const out = [];
        featuresData.features.forEach(f => {
            const typeLabel = SITE_LABELS[f.type];
            if (!typeLabel) return;
            const pos = parseInt(f.begin);
            if (isNaN(pos)) return;
            // SITE descriptions already name the site type (e.g. "Cleavage; by thrombin"). For
            // BINDING/METAL the bound molecule lives in f.ligand (description is often empty), so
            // fold the ligand name in (e.g. "Binding site: ATP" / "Binding site: 4-aminobutanoate").
            const ligandName = f.ligand?.name || '';
            let description;
            if (f.type === 'SITE') {
                description = f.description || 'Site';
            } else {
                const parts = [ligandName, f.description].filter(Boolean);
                description = parts.length ? `${typeLabel}: ${parts.join(' — ')}` : typeLabel;
            }
            out.push({
                position: pos,
                endPosition: parseInt(f.end) || pos,
                description,
                ligand: ligandName || null,
                ligandRef: f.ligand?.dbReference || null,
                category: 'Site',
                color: this.SITE_COLOR,
                evidences: f.evidences || [],
            });
        });
        return out;
    },

    /**
     * Extract "interesting site" features from the UniProt entry JSON (rest.uniprot.org). Richer
     * than the proteins-API features endpoint: binding sites carry the ligand name AND a note
     * (e.g. "ligand shared with the neighboring beta subunit", "agonist"), which the proteins API
     * omits. Used as the preferred site source, merged with the proteins-API sites.
     */
    extractSitesUniProt(uniprotData) {
        if (!uniprotData || !Array.isArray(uniprotData.features)) return [];
        const LABELS = { 'Site': 'Site', 'Active site': 'Active site', 'Binding site': 'Binding site', 'Metal binding': 'Metal binding' };
        const out = [];
        uniprotData.features.forEach(f => {
            const typeLabel = LABELS[f.type];
            if (!typeLabel) return;
            const pos = f.location?.start?.value;
            if (pos == null) return;
            const end = f.location?.end?.value || pos;
            const ligandName = f.ligand?.name || '';
            const ligandNote = f.ligand?.note || '';
            let description;
            if (f.type === 'Site') {
                description = f.description || 'Site';
            } else {
                const parts = [ligandName, ligandNote, f.description].filter(Boolean);
                description = parts.length ? `${typeLabel}: ${parts.join('; ')}` : typeLabel;
            }
            out.push({
                position: pos,
                endPosition: end,
                description,
                ligand: ligandName || null,
                ligandRef: f.ligand?.id || f.featureCrossReferences?.[0]?.id || null,
                category: 'Site',
                color: this.SITE_COLOR,
                evidences: f.evidences || [],
            });
        });
        return out;
    },

    SITE_COLOR: '#fbc02d', // amber — distinct from PTM and variant palettes

    TOPOLOGY_COLORS: {
        transmembrane: '#f9a825', intramembrane: '#ef6c00',
        cytoplasmic: '#1e88e5', extracellular: '#e53935', lumenal: '#43a047',
        periplasmic: '#26a69a', nuclear: '#8e24aa', mitochondrial: '#00897b', other: '#7e57c2',
    },

    /**
     * Extract membrane topology features (TOPO_DOM, TRANSMEM, INTRAMEM) as coloured sequence
     * segments. Returns [{ start, end, type, label, color }] (empty when the entry has none).
     */
    extractTopology(featuresData) {
        if (!featuresData || !featuresData.features) return [];
        const C = this.TOPOLOGY_COLORS;
        const out = [];
        featuresData.features.forEach(f => {
            if (!['TOPO_DOM', 'TRANSMEM', 'INTRAMEM'].includes(f.type)) return;
            const start = parseInt(f.begin), end = parseInt(f.end) || start;
            if (isNaN(start)) return;
            let label, color;
            if (f.type === 'TRANSMEM') { label = 'Transmembrane' + (f.description ? ` (${f.description})` : ''); color = C.transmembrane; }
            else if (f.type === 'INTRAMEM') { label = 'Intramembrane' + (f.description ? ` (${f.description})` : ''); color = C.intramembrane; }
            else {
                const d = (f.description || '').toLowerCase();
                label = f.description || 'Topological domain';
                color = d.includes('cytoplasm') ? C.cytoplasmic
                    : d.includes('extracellular') ? C.extracellular
                    : d.includes('lumen') ? C.lumenal
                    : d.includes('periplasm') ? C.periplasmic
                    : d.includes('nuclear') ? C.nuclear
                    : d.includes('mitochond') ? C.mitochondrial
                    : C.other;
            }
            out.push({ start, end, type: f.type, label, color });
        });
        return out;
    },

    // Feature types that make up the UniProt "Family & Domains" section.
    DOMAIN_TYPES: ['Domain', 'Region', 'Repeat', 'Compositional bias', 'Zinc finger', 'Coiled coil', 'Motif', 'DNA binding'],
    // Qualitatively-distinct palette cycled so every domain feature gets its own colour.
    DOMAIN_PALETTE: ['#1e88e5', '#43a047', '#fb8c00', '#8e24aa', '#00897b', '#e53935', '#3949ab',
        '#c0ca33', '#6d4c41', '#00acc1', '#d81b60', '#5e35b1', '#7cb342', '#f4511e', '#039be5', '#fdd835'],

    /**
     * Extract Family & Domains features (domain / region / repeat / compositional bias / zinc
     * finger / coiled coil / motif / DNA binding) from the UniProt entry JSON. Each gets its own
     * colour. `isRange` is true for multi-residue features (rendered as cartoon colouring) and
     * false for single-residue ones (rendered as a sphere). Returns [] when the entry has none.
     */
    extractDomains(uniprotData) {
        const feats = (uniprotData?.features || []).filter(f => this.DOMAIN_TYPES.includes(f.type));
        const out = [];
        feats.forEach((f, i) => {
            const start = f.location?.start?.value;
            if (start == null) return;
            const end = f.location?.end?.value ?? start;
            const desc = f.description || f.type;
            out.push({
                position: start,
                endPosition: end,
                type: f.type,
                description: f.type === 'Compositional bias' ? `${desc} (compositional bias)`
                    : f.type === desc ? desc : `${desc} (${f.type.toLowerCase()})`,
                color: this.DOMAIN_PALETTE[i % this.DOMAIN_PALETTE.length],
                isRange: end > start,
                visible: true,
            });
        });
        return out.sort((a, b) => a.position - b.position);
    },

    /**
     * UniProt's ProtNLM (and ProtNLM2) AI model names proteins that would otherwise be
     * 'uncharacterized', predicted from sequence alone. Such names appear in the entry's
     * proteinDescription attributed to source 'Google' / id 'ProtNLM' (with a CAUTION note).
     * Returns { name, isAI, source, caution, reviewed } or null. Rule-based automatic names
     * (ARBA/RuleBase/HAMAP) are deliberately NOT flagged as AI.
     */
    extractProtNLM(uniprotData) {
        if (!uniprotData) return null;
        const desc = uniprotData.proteinDescription || {};
        const rec = desc.recommendedName?.fullName;
        const sub = (desc.submissionNames || []).map(s => s.fullName).find(Boolean);
        const fn = (rec && rec.value) ? rec : (sub && sub.value ? sub : null);
        if (!fn || !fn.value) return null;
        let isAI = false, source = '';
        for (const e of (fn.evidences || [])) {
            const tag = `${e.source || ''} ${e.id || ''}`.trim();
            if (tag.toLowerCase().includes('protnlm') || (e.source || '').toLowerCase() === 'google') {
                isAI = true; source = tag; break;
            }
        }
        let caution = '';
        for (const c of (uniprotData.comments || [])) {
            if (c.commentType !== 'CAUTION') continue;
            for (const t of (c.texts || [])) {
                if ((t.value || '').toLowerCase().includes('protnlm')) { caution = t.value; isAI = true; }
            }
        }
        const et = (uniprotData.entryType || '').toLowerCase();
        const reviewed = et.includes('reviewed') && !et.includes('unreviewed');
        return { name: fn.value, isAI, source: source || (isAI ? 'ProtNLM' : ''), caution, reviewed };
    },

    /** UniProt 'Mutagenesis' features — residues experimentally mutated, with the observed effect. */
    extractMutagenesis(uniprotData) {
        const out = [];
        ((uniprotData?.features) || []).filter(f => f.type === 'Mutagenesis').forEach(f => {
            const start = f.location?.start?.value;
            if (start == null) return;
            const end = f.location?.end?.value ?? start;
            const alt = f.alternativeSequence || {};
            const pubmed = (f.evidences || []).filter(e => e.source === 'PubMed' && e.id).map(e => e.id);
            out.push({
                position: start, endPosition: end,
                wildType: alt.originalSequence || '',
                mutants: alt.alternativeSequences || [],
                effect: f.description || '', pubmed, color: '#6d4c41',
            });
        });
        return out.sort((a, b) => a.position - b.position);
    },

    /** Protein-level function context: short summary, subcellular locations, catalytic activity. */
    extractFunction(uniprotData) {
        if (!uniprotData) return null;
        const strip = (t) => (t || '').replace(/\s*\(PubMed:[^)]*\)/g, '').replace(/\s*\(By similarity\)/g, '')
            .replace(/\s*\(Ref\.[^)]*\)/g, '').replace(/\s+/g, ' ').trim();
        let summary = ''; const locations = [], catalytic = [];
        (uniprotData.comments || []).forEach(c => {
            if (c.commentType === 'FUNCTION' && !summary) summary = strip(c.texts?.[0]?.value);
            else if (c.commentType === 'SUBCELLULAR LOCATION') (c.subcellularLocations || []).forEach(sl => {
                const v = sl.location?.value; if (v && !locations.includes(v)) locations.push(v);
            });
            else if (c.commentType === 'CATALYTIC ACTIVITY') { const r = c.reaction?.name; if (r && !catalytic.includes(r)) catalytic.push(r); }
        });
        return (summary || locations.length || catalytic.length) ? { summary, locations, catalytic } : null;
    },

    _categorizePTM(desc, type) {
        const d = desc.toLowerCase();
        if (type === 'DISULFID') return 'Disulfide bond';
        if (type === 'LIPID')    return 'Lipidation';
        if (type === 'CARBOHYD') return 'Glycosylation';
        if (type === 'CROSSLNK') {
            if (d.includes('ubiquitin')) return 'Ubiquitination';
            if (d.includes('sumo'))      return 'SUMOylation';
            return 'Cross-link';
        }
        // Phosphorylation — all variants consolidated into one category
        if (d.includes('phospho'))         return 'Phosphorylation';
        // Acetylation / methylation
        if (d.includes('n6-acetyl'))       return 'N6-acetyllysine';
        if (d.includes('n6-succinyl'))     return 'N6-succinyllysine';
        if (d.includes('n6,n6-dimethyl'))  return 'N6,N6-dimethyllysine';
        if (d.includes('n6-methyl'))       return 'N6-methyllysine';
        if (d.includes('omega-n-methyl'))  return 'Omega-N-methylarginine';
        if (d.includes('symmetric dimethyl')) return 'Symmetric dimethylarginine';
        if (d.includes('asymmetric dimethyl')) return 'Asymmetric dimethylarginine';
        // ADP-ribosylation
        if (d.includes('adp-ribos'))       return 'ADP-ribosylation';
        // Ubiquitinated lysine (MOD_RES type)
        if (d.includes('ubiquitin'))       return 'Ubiquitinated lysine';
        if (d.includes('glycyl lysine isopeptide')) return 'Glycyl lysine isopeptide';
        // Other modified residues
        if (d.includes('citrulline'))      return 'Citrulline';
        if (d.includes('hydroxyproline'))  return 'Hydroxyproline';
        if (d.includes('hydroxylysine'))   return 'Hydroxylation';
        if (d.includes('hydroxylation'))   return 'Hydroxylation';
        if (d.includes('nitrated'))        return 'Nitration';
        if (d.includes('pyroglutam'))      return 'Pyroglutamic acid';
        if (d.includes('s-nitrosocysteine')) return 'S-nitrosocysteine';
        if (d.includes('deamidated'))      return 'Deamidation';
        // Fallback: use the description text before semicolon as category name
        const label = desc.split(';')[0].trim();
        return label || 'Modified residue';
    },

    /**
     * Group PTMs by category, returning { category: { color, items[], visible } }
     */
    groupPTMsByCategory(ptms) {
        const groups = {};
        ptms.forEach(p => {
            if (!groups[p.category]) {
                groups[p.category] = { category: p.category, color: p.color, items: [], visible: true };
            }
            groups[p.category].items.push(p);
        });
        // Categories that resolved to the shared 'default' pink (no specific PTM_COLORS entry) would all
        // render the same colour — give each a distinct fallback hue, skipping any already in use, and
        // propagate it to the items so spheres/sticks match the legend.
        const used = new Set(Object.values(groups).map(g => g.color).filter(c => c !== this.PTM_COLORS.default));
        const pal = this.PTM_FALLBACK_PALETTE.filter(c => !used.has(c));
        let fi = 0;
        Object.values(groups).forEach(g => {
            if (g.color !== this.PTM_COLORS.default) return;
            const color = pal[fi++ % pal.length] || g.color;
            g.color = color;
            g.items.forEach(it => { it.color = color; });
        });
        return groups;
    },

    /**
     * 2.3.4: a record whose stated wild-type residue(s) differ from the canonical sequence at its position is mis-mapped
     * upstream (e.g. NCI-TCGA entries carrying nucleotide changes such as G>T in the amino-acid fields) and is dropped.
     * Positions outside the sequence and non-residue wild types ('*', '-') are left to the existing handling.
     */
    _refMismatch(f, pos, seq) {
        const wt = f.wildType;
        if (!seq || !wt || !/^[A-Z]+$/.test(wt)) return false;
        const end = parseInt(f.end);
        const stop = isNaN(end) ? pos : end;
        if (pos < 1 || stop > seq.length) return false;
        return seq.slice(pos - 1, stop) !== wt;
    },

    /**
     * Extract variants from EBI variation API response.
     * Each variant has .position (residue number).
     */
    extractVariants(variationData, amMap = null) {
        if (!variationData || !variationData.features) return [];

        const variants = [];
        const seq = typeof variationData.sequence === 'string' ? variationData.sequence : '';
        variationData.features.forEach(f => {
            if (f.type !== 'VARIANT') return;
            const pos = parseInt(f.begin);
            if (isNaN(pos)) return;
            if (this._refMismatch(f, pos, seq)) return;
            // Keep stop-gain / nonsense variants (alternativeSequence === '*'); only skip
            // entries with no substituted residue at all. AlphaMissense lookups for '*' simply
            // return null (it scores missense only), which the impact extractor handles.
            if (!f.alternativeSequence) return;

            const consequence = this._classifyConsequence(f);
            const provenance  = this._classifyProvenance(f);
            const diseaseData = this._extractDiseaseData(f);
            const impact = this._extractImpactMetadata(f, amMap);

            variants.push({
                position:         pos,
                wildType:         f.wildType || '?',
                mutant:           f.alternativeSequence,
                consequence:      consequence,
                consequenceColor: this.CONSEQUENCE_CATEGORIES[consequence]?.color || '#9e9e9e',
                clinical:         this._hasClinicalCall(f),
                provenance:       provenance,
                provenanceColor:  this.PROVENANCE_CATEGORIES[provenance]?.color || '#26c6da',
                description:      this._variantDesc(f),
                sourceType:       f.sourceType || 'unknown',
                diseases:         diseaseData.labels,
                diseaseIds:       diseaseData.ids,
                diseasePairs:     diseaseData.pairs,
                clinVarSignificance: impact.clinVarSignificance,
                clinVarReviewStatus: impact.clinVarReviewStatus,
                rsIds:            impact.rsIds,
                alphaMissenseScore: impact.alphaMissenseScore,
                gnomadAf:         impact.gnomadAf,
                afBin:            this._classifyAf(impact.gnomadAf),
                clinvarStars:     impact.clinvarStars,
                cvBin:            this._clinvarBin(impact.clinvarStars),
                substClass:       this._classifySubstitution(f.wildType, f.alternativeSequence),
                genomicLocation:  impact.genomicLocation,
                xrefs:            f.xrefs || [],
            });
        });

        return variants;
    },

    // The variant carries a clinical classification (pathogenic / benign / uncertain significance from ClinVar or
    // UniProt curation), as opposed to only a computational prediction. ufv_core._has_clinical_call.
    _hasClinicalCall(v) {
        return (v.clinicalSignificances || []).some(s => /pathogenic|benign|uncertain/i.test(s.type || ''));
    },

    _classifyConsequence(v) {
        const sigs = v.clinicalSignificances || [];
        const types = sigs.map(s => (s.type || '').toLowerCase());
        const isPath = types.some(t => t.includes('pathogenic') && !t.includes('benign') && !t.includes('uncertain') && !t.includes('conflicting'));
        const isBenign = types.some(t => t.includes('benign') && !t.includes('pathogenic'));
        if (isPath && isBenign) return 'Uncertain significance';   // conflicting submissions: uncertain, as ClinVar does
        if (isPath) return 'Likely pathogenic or pathogenic';
        if (isBenign) return 'Likely benign or benign';
        for (const sig of sigs) {
            const t = (sig.type || '').toLowerCase();
            if (t.includes('uncertain'))
                return 'Uncertain significance';
        }
        const predictedDeleterious = (v.predictions || []).some(p => {
            const label = [
                p.predictionValType,
                p.predictionVal,
                p.value,
                p.name,
            ].filter(Boolean).join(' ').toLowerCase();
            return /\b(deleterious|damaging|pathogenic)\b/.test(label)
                && !/\b(benign|tolerated)\b/.test(label);
        });
        if (predictedDeleterious) return 'Predicted deleterious';
        return 'Uncertain significance';
    },

    _classifyProvenance(v) {
        const src = (v.sourceType || '').toLowerCase();
        if (src === 'uniprot' || src === 'mixed') return 'UniProt reviewed';
        const names = (v.xrefs || []).map(x => (x.name || '').toLowerCase());
        if (names.some(n => n.includes('clinvar') || n.includes('clingen'))) return 'ClinVar / ClinGen';
        if (names.some(n => n.includes('cosmic') || n.includes('tcga'))) return 'Cancer somatic (COSMIC/TCGA)';
        if (names.some(n => /gnomad|exac|topmed|1000genomes|^esp$/.test(n))) return 'Population (gnomAD/ExAC/TOPMed)';
        return 'Other large-scale studies';
    },

    _classifyAf(af) {
        if (!Number.isFinite(af) || af <= 0) return 'No gnomAD frequency';
        if (af < 1e-4) return 'Ultra-rare (<0.01%)';
        if (af < 1e-2) return 'Rare (0.01–1%)';
        return 'Common (≥1%)';
    },

    /** Official ClinVar stars for review-status strings: max over assertions; null when there are none. */
    _clinvarStars(statuses) {
        let best = null;
        (statuses || []).forEach(raw => {
            const t = String(raw || '').trim().toLowerCase();
            if (!t) return;
            let n = 0; // unknown non-empty strings count as 0
            if (t.includes('practice guideline')) n = 4;
            else if (t.includes('reviewed by expert panel')) n = 3;
            else if (t.includes('no assertion') || t.includes('no classification')) n = 0;
            else if (t.includes('conflicting')) n = 1;
            else if (t.includes('multiple submitters')) n = 2;
            else if (t.includes('single submitter')) n = 1;
            if (best === null || n > best) best = n;
        });
        return best;
    },

    _clinvarBin(stars) {
        return Object.keys(this.CLINVAR_CATEGORIES)[stars === null || stars === undefined ? 5 : 4 - stars];
    },

    // ---- ClinVar link-outs and on-demand details (api.js getClinvarSummary; NCBI is contacted only on a click) -----
    CLINVAR_FAIL_TTL_MS: 60000,  // after a network failure NCBI is not asked again for this long (host-level negative cache)
    CLINVAR_TIMEOUT_MS: 15000,   // a hung request is given up after this long
    CLINVAR_RETRY_MS: 1000,      // one retry of a 429 after this long
    CLINVAR_MIN_GAP_MS: 334,     // NCBI E-utilities allow 3 requests/s without an API key: spaced >= 334 ms apart
    CLINVAR_URL: 'https://www.ncbi.nlm.nih.gov/clinvar/',

    /** The RCV accessions in a variant's xrefs (name 'ClinVar'), in order, de-duplicated. */
    clinvarIds(v) {
        const out = [];
        ((v && v.xrefs) || []).forEach(x => {
            const id = String((x && x.id) || '').trim();
            if (/^clinvar$/i.test((x && x.name) || '') && /^RCV\d+$/.test(id) && !out.includes(id)) out.push(id);
        });
        return out;
    },

    /** '2024/09/06 00:00' (or 2024-09-06) -> '2024-09-06'; '' when absent or malformed. */
    _clinvarDate(d) {
        const m = /^(\d{4})[/-](\d{2})[/-](\d{2})/.exec(String(d || ''));
        return m ? `${m[1]}-${m[2]}-${m[3]}` : '';
    },

    /** An NCBI esummary (db=clinvar) -> {rcv, vcv, version, reviewStatus, lastEvaluated, condition, url, stars, rcvs} | {error}.
     *  Reads germline_classification (newer records), else clinical_significance (older). `uid` picks the record; the
     *  first listed uid is used when it is absent. The record is per variation: every RCV of it shares one summary. */
    _clinvarVariationUrl(vcv) {
        const m = /^VCV0*(\d+)$/.exec(String(vcv || ''));
        return m ? `${this.CLINVAR_URL}variation/${m[1]}/` : '';
    },

    clinvarSummary(j, rcv, uid) {
        const res = j && j.result;
        const rec = res && ((uid != null && res[uid]) || (res.uids && res.uids.length && res[res.uids[0]]));
        if (!rec || typeof rec !== 'object') return { error: 'not_found' };
        const cls = rec.germline_classification || rec.clinical_significance || {};
        const names = [];
        (cls.trait_set || []).forEach(t => { const n = String((t && t.trait_name) || '').trim(); if (n && !names.includes(n)) names.push(n); });
        const reviewStatus = String(cls.review_status || '');
        const sub = rec.supporting_submissions || {};
        return { rcv, vcv: rec.accession || '', version: rec.accession_version || rec.accession || '', reviewStatus,
            lastEvaluated: this._clinvarDate(cls.last_evaluated), condition: names.join('; '),
            url: `${this.CLINVAR_URL}${rcv}/`, variationUrl: this._clinvarVariationUrl(rec.accession), stars: this._clinvarStars([reviewStatus]), rcvs: (sub.rcv || []).slice() };
    },

    _starsText(stars, status) {
        return Number.isFinite(stars) ? `${'\u2605'.repeat(stars)}${'\u2606'.repeat(4 - stars)} (${status})` : status;
    },

    /** 'ClinVar now: ★★★☆ (reviewed by expert panel), last evaluated 2024-09-06, <condition>'. When the variant's
     *  UniProt/EBI-derived star count differs, both are shown ('...; UniProt/EBI: ★★☆☆') - nothing is overwritten. */
    clinvarDetailText(s, ebiStars) {
        const head = s.reviewStatus ? this._starsText(s.stars, s.reviewStatus) : 'no review status';
        let t = `ClinVar now: ${head}`;
        if (s.lastEvaluated) t += `, last evaluated ${s.lastEvaluated}`;
        if (s.condition) t += `, ${s.condition}`;
        if (Number.isFinite(ebiStars) && ebiStars !== s.stars) t += `; UniProt/EBI: ${this._starsText(ebiStars, '').replace(/ \(\)$/, '')}`;
        return t;
    },

    // ---- ProtVar predicted complexes (api.js getProtvarComplexes; one entry per partner, loadable as a structure) ---------------
    // GET /ProtVar/api/prediction/interaction/<acc>/<position> lists the predicted complexes whose interface contains that position
    // ({a, aresidues, b, bresidues, pdockq, pdbModel}: no gene, no position-free form); the model is
    // /ProtVar/api/prediction/interaction/<a>/<b>/model (the `pdbModel` field omits /prediction and 404s). Chain A is accession `a`, chain B
    // accession `b`, residues carry UniProt numbering and the B-factors read as pLDDT (AlphaFold-Multimer output; checked empirically, 0-100 values).
    PROTVAR_PDOCKQ_MIN: 0.23,           // pDockQ below this is a low-confidence model (the published acceptable-model threshold)
    PROTVAR_QUERY_POSITIONS: 5,         // positions asked per protein: evenly spaced over its pathogenic-variant positions (first and last included)
    PROTVAR_MIN_GAP_MS: 300,            // ProtVar is asked at most one request per this long per client
    PROTVAR_FAIL_TTL_MS: 60000,         // after a network failure ProtVar is not asked again for this long
    PROTVAR_TIMEOUT_MS: 20000,
    PROTVAR_GROUP: 'Predicted complexes (ProtVar)',
    PROTVAR_LOW_GROUP: 'low confidence',
    PROTVAR_BADGE: 'predicted',
    PROTVAR_PARTNER_END: 100000,        // partner chains are numbered by UniProt position: no length is known without fetching the partner

    /** Positions to ask ProtVar about: the distinct pathogenic-variant positions (any variant when none is pathogenic), ascending,
     *  sampled evenly down to `k` (the first and the last are kept). Positions beyond `maxPos` (the sequence length, when given) are ignored
     *  (the variation feed also lists variants of other isoforms). [] when there are no variants. */
    protvarQueryPositions(variants, k, maxPos) {
        k = k === undefined || k === null ? this.PROTVAR_QUERY_POSITIONS : k;
        const list = Array.isArray(variants) ? variants.filter(v => v && Number.isInteger(v.position) && v.position > 0 && !(maxPos > 0 && v.position > maxPos)) : [];
        const uniq = vs => [...new Set(vs.map(v => v.position))].sort((a, b) => a - b);
        let p = uniq(list.filter(v => /pathogenic|deleterious/i.test(v.consequence || '')));
        if (!p.length) p = uniq(list);
        if (p.length <= k) return p;
        if (k <= 1) return [p[0]];
        const out = [];
        for (let i = 0; i < k; i++) out.push(p[Math.floor(i * (p.length - 1) / (k - 1) + 0.5)]);
        return [...new Set(out)];
    },

    /** UniProt "accessions" TSV (Entry <tab> Gene Names (primary)) -> { accession: gene }. */
    protvarParseGenes(tsv) {
        const out = {};
        String(tsv || '').split(/\r?\n/).slice(1).forEach(line => {
            const c = line.split('\t');
            if (c[0] && c[1] && c[1].trim()) out[c[0].trim().toUpperCase()] = c[1].trim().split(/[\s;]/)[0];
        });
        return out;
    },

    /** 'WDR5 (P61964) \u00b7 pDockQ 0.67 \u00b7 predicted' (+ ' \u00b7 low confidence'). pDockQ is rounded half up to 2 decimals. */
    protvarLabel(acc, gene, pdockq, low) {
        return `${gene ? `${gene} (${acc})` : acc} \u00b7 pDockQ ${(Math.floor(pdockq * 100 + 0.5) / 100).toFixed(2)} \u00b7 ${this.PROTVAR_BADGE}${low ? ` \u00b7 ${this.PROTVAR_LOW_GROUP}` : ''}`;
    },

    /** The ProtVar interaction rows of protein `uid` -> structure entries, sorted: confident models first, the low-confidence subgroup
     *  (pDockQ < PROTVAR_PDOCKQ_MIN) after them (listed, not hidden), pDockQ descending within each group. Rows of other proteins,
     *  non-numeric pDockQ and malformed accessions are dropped; a pair listed twice keeps its better model.
     *  Entry: {key:'protvar:<A>-<B>', source:'ProtVar-complex', partner:{acc, gene}, pdockq, chains:{A:<acc A>, B:<acc B>}, ourChain,
     *  partnerChain, ...} + the fields the viewer's structure machinery reads (identity numbering on both chains: the partner chain is
     *  described by `partners` exactly like a PDB partner). `genes`: { accession: gene }. */
    protvarComplexes(uid, rows, genes, seqLen) {
        const acc = String(uid || '').toUpperCase().split('-')[0];
        const RE = /^[A-Z][A-Z0-9]{5,9}$/;
        const best = new Map();
        for (const r of (Array.isArray(rows) ? rows : [])) {
            if (!r || typeof r.a !== 'string' || typeof r.b !== 'string' || typeof r.pdockq !== 'number' || !Number.isFinite(r.pdockq)) continue;
            const a = r.a.toUpperCase(), b = r.b.toUpperCase();
            if (!RE.test(a) || !RE.test(b) || (a !== acc && b !== acc)) continue;
            const pair = [a, b].sort().join('|');
            const prev = best.get(pair);
            if (!prev || r.pdockq > prev.pdockq) best.set(pair, { a, b, pdockq: r.pdockq });
        }
        const g = genes || {};
        const out = [...best.values()].map(({ a, b, pdockq }) => {
            const key = `protvar:${a}-${b}`;
            const ourChain = a === acc ? 'A' : 'B', partnerChain = ourChain === 'A' ? 'B' : 'A';
            const partnerAcc = ourChain === 'A' ? b : a;
            const gene = g[partnerAcc] || null;
            const lowConfidence = pdockq < this.PROTVAR_PDOCKQ_MIN;
            const n = seqLen > 0 ? seqLen : 0;
            return {
                key, id: key, source: 'ProtVar-complex', label: this.protvarLabel(partnerAcc, gene, pdockq, lowConfidence),
                partner: { acc: partnerAcc, gene }, pdockq, lowConfidence, chains: { A: a, B: b }, ourChain, partnerChain,
                pdbId: null, chainId: ourChain, chainIds: [ourChain],
                url: `https://www.ebi.ac.uk/ProtVar/api/prediction/interaction/${a}/${b}/model`, format: 'pdb',
                method: 'Predicted complex (ProtVar)', resolution: null, coverage: null,
                rangeText: n ? `1-${n}` : 'full sequence',
                mappedRanges: n ? [{ uniprotStart: 1, uniprotEnd: n, pdbStart: 1, pdbEnd: n, chainId: ourChain }] : [],
                otherChains: true,
                mappingStatus: 'ProtVar predicted complex (AlphaFold-Multimer): both chains are numbered by UniProt position; B-factors are pLDDT.',
                version: '',
                partners: [{ accession: partnerAcc, chainId: partnerChain, uniprotStart: 1, uniprotEnd: this.PROTVAR_PARTNER_END, startAuthor: 1, startSeqres: 1, name: gene || '' }],
            };
        });
        out.sort((x, y) => (x.lowConfidence - y.lowConfidence) || (y.pdockq - x.pdockq) || (x.key < y.key ? -1 : x.key > y.key ? 1 : 0));
        return out;
    },

    /** {acc, pos} the residue `resi` of `chain` stands for in a ProtVar complex (identity numbering on both chains), else null. */
    protvarResidueAccession(entry, chain, resi) {
        const acc = entry && entry.chains ? entry.chains[chain] : null;
        return acc && Number.isInteger(resi) && resi > 0 ? { acc, pos: resi } : null;
    },

    // ---- gnomAD v4 allele counts (merged on demand; see api.js getGnomadCounts) ---------------
    GNOMAD_MIN_AGREEMENT: 0.98,
    _AA3: { Ala: 'A', Arg: 'R', Asn: 'N', Asp: 'D', Cys: 'C', Gln: 'Q', Glu: 'E', Gly: 'G', His: 'H', Ile: 'I',
            Leu: 'L', Lys: 'K', Met: 'M', Phe: 'F', Pro: 'P', Ser: 'S', Thr: 'T', Trp: 'W', Tyr: 'Y', Val: 'V' },

    /** 'p.Arg273His' -> ['R', 273, 'H'] ('Ter' -> '*'); null for synonymous (=, same residue), fs, del, ins, ext, ?. */
    _parseHgvsp(h) {
        const m = /^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$/.exec(String(h || ''));
        if (!m) return null;
        const wt = this._AA3[m[1]];
        const mt = m[3] === 'Ter' ? '*' : this._AA3[m[3]];
        if (!wt || !mt || wt === mt) return null;
        return [wt, parseInt(m[2], 10), mt];
    },

    /**
     * Merge gnomAD counts (from UFVApi.getGnomadCounts) into variants. Several gnomAD nucleotide changes
     * giving one protein change are summed (AC, hom; AN = the largest per-allele AN). Merged only when the
     * gnomAD residues agree with `sequence` at >= GNOMAD_MIN_AGREEMENT of the distinct missense positions
     * (out-of-range positions disagree). -> {merged, agreement, status}
     */
    mergeGnomad(variants, gnomad, sequence) {
        if (!gnomad || gnomad.error) {
            const st = gnomad && gnomad.error ? gnomad.error : 'not_found';
            return { merged: 0, agreement: 0, status: st };
        }
        const sum = (o, k) => (o && Number.isFinite(o[k]) ? o[k] : 0);
        const byKey = new Map(), sites = new Map();
        (gnomad.variants || []).forEach(g => {
            const p = this._parseHgvsp(g.hgvsp);
            if (!p) return;
            const [wt, pos, mt] = p;
            if (mt !== '*') sites.set(`${pos}|${wt}`, [pos, wt]); // distinct (position, wt) pairs
            const key = `${pos}|${wt}|${mt}`;
            const e = byKey.get(key) || { ac: 0, an: 0, hom: 0, exomeAc: 0, genomeAc: 0 };
            e.ac += sum(g.exome, 'ac') + sum(g.genome, 'ac');
            e.hom += sum(g.exome, 'homozygote_count') + sum(g.genome, 'homozygote_count');
            e.exomeAc += sum(g.exome, 'ac');
            e.genomeAc += sum(g.genome, 'ac');
            e.an = Math.max(e.an, sum(g.exome, 'an') + sum(g.genome, 'an'));
            byKey.set(key, e);
        });
        if (!sites.size) return { merged: 0, agreement: 0, status: 'not_found' };
        const seq = String(sequence || '');
        let agree = 0;
        sites.forEach(([pos, wt]) => { if (pos >= 1 && pos <= seq.length && seq[pos - 1] === wt) agree++; });
        const agreement = agree / sites.size;
        if (agreement < this.GNOMAD_MIN_AGREEMENT) return { merged: 0, agreement, status: 'transcript_mismatch' };
        let merged = 0;
        (variants || []).forEach(v => {
            const e = byKey.get(`${v.position}|${v.wildType}|${v.mutant}`);
            if (!e) return;
            const af = e.an > 0 ? e.ac / e.an : null;
            v.gnomad = { ac: e.ac, an: e.an, af, hom: e.hom, exomeAc: e.exomeAc, genomeAc: e.genomeAc, version: gnomad.version || 'gnomad_r4' };
            if (af !== null) { v.gnomadAf = af; v.afBin = this._classifyAf(af); }
            merged++;
        });
        return { merged, agreement, status: 'ok' };
    },

    /** Were gnomAD v4 counts merged into any variant? (mergeGnomad writes v.gnomad; the plugins' merge_gnomad writes v['gnomadCounts'] - has_gnomad_counts.) */
    hasGnomadCounts(variants) { return (variants || []).some(v => v && v.gnomad && typeof v.gnomad === 'object'); },

    /** After mergeGnomad rewrote v.afBin: a variant that moved from a ticked bin into a new bin stays visible
     *  (the new bin is ticked); variants whose old bin was unticked stay hidden. `oldBins` = Map(variant -> old afBin). */
    reconcileAfBins(variants, oldBins, active) {
        (variants || []).forEach(v => {
            const old = oldBins.get(v);
            if (old !== undefined && old !== v.afBin && active.has(old)) active.add(v.afBin);
        });
        return active;
    },

    /** Variant-block line for merged counts (v.gnomad): 'gnomAD v4: AC 3 / AN 1,461,874 (AF 2.1e-6), 0 hom · exomes 3, genomes 0'. */
    gnomadText(v) {
        const g = v && v.gnomad;
        if (!g) return '';
        const af = g.af === null || g.af === undefined ? 'n/a' : g.af === 0 ? '0' : g.af < 0.001 ? g.af.toExponential(1) : g.af.toFixed(4);
        const n = x => Number(x).toLocaleString('en-US');
        return `gnomAD v4: AC ${n(g.ac)} / AN ${n(g.an)} (AF ${af}), ${g.hom} hom · exomes ${g.exomeAc}, genomes ${g.genomeAc}`;
    },

    // ---- PAE (AlphaFold predicted aligned error) -------------------------------------------------
    // A residue pair is "uncertain" when AlphaFold's PAE for it exceeds this many Angstrom (AlphaFold models with a
    // PAE file only; mirrored by PAE_UNCERTAIN_DEFAULT in plugins/ufv_core.py).
    PAE_UNCERTAIN_DEFAULT: 15,
    // PAE plot colour ramp (viridis stops, low error = dark) over PAE 0..PAE_RAMP_MAX Angstrom.
    PAE_RAMP: ['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'],
    PAE_RAMP_MAX: 30,

    /** PAE value (Angstrom) -> [0, 1] ramp position; null when the value is not a finite number. */
    paeUnit(v) {
        if (typeof v !== 'number' || !Number.isFinite(v)) return null;
        return Math.min(1, Math.max(0, v / DataProcessor.PAE_RAMP_MAX));
    },

    /** Symmetric PAE for residues i, j (1-based): max(PAE[i,j], PAE[j,i]). pae = {n, data} (row-major, flat). */
    paeBetween(pae, i, j) {
        if (!pae || !pae.data || !Number.isInteger(i) || !Number.isInteger(j)) return null;
        const n = pae.n;
        if (i < 1 || j < 1 || i > n || j > n) return null;
        const a = pae.data[(i - 1) * n + (j - 1)], b = pae.data[(j - 1) * n + (i - 1)];
        return Math.max(+a || 0, +b || 0);
    },

    // ---- PAE-derived predicted domains: one definition, mirrored by PAE_DOMAIN_* / pae_domain* in plugins/ufv_core.py ----
    // Exact average-linkage clustering of D = (PAE + PAE^T) / 2: merge the closest pair of clusters until the closest pair's mean D
    // exceeds the cutoff; clusters of >= minSize residues are domains 1, 2, ... in order of first residue, the rest are 0 (unassigned).
    // Implementation: nearest-neighbour chain with Lance-Williams average-linkage updates (average linkage is reducible, so it gives
    // the same dendrogram as the naive search, in O(n^2)), float64, ties -> the lowest cluster index (the previous chain element wins
    // a tie so the chain cannot cycle). Cutting the dendrogram where the merge height exceeds the cutoff = the stopping rule.
    PAE_DOMAIN_CUTOFF: 5,                  // Angstrom: stop when the closest pair of clusters has mean D above this
    PAE_DOMAIN_MIN_SIZE: 10,               // residues: smaller clusters are left unassigned
    PAE_DOMAIN_WINDOW_THRESHOLD: 1500,     // proteins longer than this are clustered on windows
    PAE_DOMAIN_WINDOW: 2,                  // residues per window (the mean of the 2 x 2 block of D)
    PAE_DOMAIN_NOTE: 'Protein longer than 1500 residues: clustered in 2-residue windows (mean PAE of each 2x2 block), then expanded back to residues.',
    PAE_DOMAIN_PALETTE: ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f3c8d', '#11a579', '#e68310'],
    PAE_DOMAIN_UNASSIGNED: '#b9c2cf',      // residues in no predicted domain (the usual grey base)
    // UniProt feature types named next to a predicted domain in the legend: the domain-like ones (not Region / Motif / Compositional bias,
    // which are many and mostly interaction sites). P04637's DNA-binding domain is a 'DNA binding' feature, not a 'Domain' one.
    PAE_DOMAIN_LEGEND_TYPES: ['Domain', 'Repeat', 'Zinc finger', 'DNA binding', 'Coiled coil'],

    paeDomainWindowed(n) { return n > DataProcessor.PAE_DOMAIN_WINDOW_THRESHOLD; },

    /** Generator behind paeDomains / paeDomainsAsync: yields every few hundred steps so a caller can hand the thread back. Returns Int32Array(L). */
    *_paeDomainsGen(pae, opts) {
        const DP = DataProcessor;
        const o = opts || {};
        const cutoff = Number.isFinite(o.cutoff) ? o.cutoff : DP.PAE_DOMAIN_CUTOFF;
        const minSize = Number.isFinite(o.minSize) ? o.minSize : DP.PAE_DOMAIN_MIN_SIZE;
        const n = pae && pae.data ? pae.n : 0;
        if (!Number.isInteger(n) || n < 1) return new Int32Array(0);
        const P = pae.data;
        const win = DP.paeDomainWindowed(n) ? DP.PAE_DOMAIN_WINDOW : 1;
        const m = Math.ceil(n / win);
        const wid = new Float64Array(m);
        for (let a = 0; a < m; a++) wid[a] = Math.min(win, n - a * win);
        const sym = (i, j) => {
            let x = +P[i * n + j], y = +P[j * n + i];
            if (!Number.isFinite(x)) x = 0;
            if (!Number.isFinite(y)) y = 0;
            return (x + y) / 2;
        };
        const D = new Float64Array(m * m);
        for (let a = 0; a < m; a++) {
            const i0 = a * win, i1 = Math.min(n, i0 + win);
            for (let b = a + 1; b < m; b++) {
                const j0 = b * win, j1 = Math.min(n, j0 + win);
                let s = 0;
                for (let i = i0; i < i1; i++) for (let j = j0; j < j1; j++) s += sym(i, j);
                const d = s / (wid[a] * wid[b]);
                D[a * m + b] = d; D[b * m + a] = d;
            }
            D[a * m + a] = Infinity;
            if (a % 16 === 15) yield;
        }
        const uf = new Int32Array(m);
        for (let a = 0; a < m; a++) uf[a] = a;
        const find = x => { while (uf[x] !== x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; };
        const act = new Int32Array(m);
        for (let a = 0; a < m; a++) act[a] = a;
        let na = m;
        const chain = new Int32Array(m);
        let cl = 0, steps = 0;
        while (na > 1) {
            if (cl === 0) chain[cl++] = act[0];
            const a = chain[cl - 1], prev = cl >= 2 ? chain[cl - 2] : -1;
            let best = prev, bd = prev >= 0 ? D[a * m + prev] : Infinity;
            const row = a * m;
            for (let t = 0; t < na; t++) {
                const k = act[t], d = D[row + k];
                if (d < bd) { bd = d; best = k; }
            }
            if (best < 0) best = act[0] === a ? act[1] : act[0];      // only when every distance is infinite
            if (best === prev) {
                cl -= 2;
                const i = Math.min(a, prev), j = Math.max(a, prev);
                if (bd <= cutoff) uf[find(j)] = find(i);
                const ni = wid[i], nj = wid[j], tot = ni + nj;
                for (let t = 0; t < na; t++) {
                    const k = act[t];
                    if (k === i || k === j) continue;
                    const d = (ni * D[i * m + k] + nj * D[j * m + k]) / tot;
                    D[i * m + k] = d; D[k * m + i] = d;
                }
                wid[i] = tot;
                let pos = 0;
                while (act[pos] !== j) pos++;
                act.copyWithin(pos, pos + 1, na);
                na--;
            } else {
                chain[cl++] = best;
            }
            if (++steps % 256 === 0) yield;
        }
        // components -> residues (wid[] now holds merged sizes, so count residues from the windows)
        const cnt = new Int32Array(m);
        for (let r = 0; r < n; r++) cnt[find(Math.floor(r / win))]++;
        const idOf = new Int32Array(m);
        const out = new Int32Array(n);
        let next = 1;
        for (let r = 0; r < n; r++) {
            const rt = find(Math.floor(r / win));
            if (cnt[rt] < minSize) continue;
            if (!idOf[rt]) idOf[rt] = next++;
            out[r] = idOf[rt];
        }
        return out;
    },

    /** Predicted domains of a PAE matrix {n, data} (flat row-major): Int32Array(L), domain id >= 1, 0 = unassigned. */
    paeDomains(pae, opts) {
        const g = DataProcessor._paeDomainsGen(pae, opts);
        for (;;) { const r = g.next(); if (r.done) return r.value; }
    },

    /** Same result as paeDomains, but hands the thread back (setTimeout 0, then `onYield`) every few hundred steps. */
    async paeDomainsAsync(pae, opts, onYield) {
        const g = DataProcessor._paeDomainsGen(pae, opts);
        for (;;) {
            const r = g.next();
            if (r.done) return r.value;
            if (typeof onYield === 'function') onYield();
            await new Promise(res => setTimeout(res, 0));
        }
    },

    /** Domain id (>= 1) -> colour; ids cycle through PAE_DOMAIN_PALETTE. */
    paeDomainColour(id) {
        const p = DataProcessor.PAE_DOMAIN_PALETTE;
        return p[(id - 1) % p.length];
    },

    /** [{id, ranges: [[start, end], ...] (1-based, contiguous runs), size}] for the domains of a label array. */
    paeDomainRanges(labels) {
        const by = new Map();
        for (let i = 0; i < labels.length; i++) {
            const id = labels[i];
            if (!id) continue;
            if (!by.has(id)) by.set(id, { id, ranges: [], size: 0 });
            const e = by.get(id), pos = i + 1, last = e.ranges[e.ranges.length - 1];
            if (last && last[1] === pos - 1) last[1] = pos; else e.ranges.push([pos, pos]);
            e.size++;
        }
        return [...by.values()].sort((a, b) => a.id - b.id);
    },

    /** [[3, 5], [9, 10], [12, 12]] -> '3-5, 9-10, 12'. */
    paeDomainRangeText(ranges) { return ranges.map(([s, e]) => (s === e ? String(s) : `${s}-${e}`)).join(', '); },

    /** Map of UniProt position (1-based) -> domain colour for every assigned residue (unassigned residues are absent). */
    paeDomainColours(labels) {
        const m = new Map();
        for (let i = 0; i < labels.length; i++) if (labels[i]) m.set(i + 1, DataProcessor.paeDomainColour(labels[i]));
        return m;
    },

    /** UniProt feature name for the legend: the description without the ' (<type>)' suffix extractDomains appends. */
    paeDomainFeatureName(f) {
        const desc = String(f.description || f.type || '');
        const suf = ` (${String(f.type || '').toLowerCase()})`;
        return desc.endsWith(suf) ? desc.slice(0, -suf.length) : desc;
    },

    /**
     * Legend rows, one per predicted domain: [{id, colour, size, ranges: '94-292, 301-320', names: [...], text}]. `names` are the
     * UniProt features of the PAE_DOMAIN_LEGEND_TYPES types that overlap at least one residue of the domain, in order of position;
     * text = 'ranges \u00b7 name; name' (just the ranges when no feature overlaps).
     */
    paeDomainLegend(labels, features) {
        const DP = DataProcessor;
        const feats = (features || []).filter(f => DP.PAE_DOMAIN_LEGEND_TYPES.includes(f.type) && Number.isInteger(f.position))
            .map(f => ({ s: f.position, e: Number.isInteger(f.endPosition) ? f.endPosition : f.position, name: DP.paeDomainFeatureName(f) }))
            .sort((a, b) => a.s - b.s || a.e - b.e || (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
        return DP.paeDomainRanges(labels).map(d => {
            const names = [];
            feats.forEach(f => {
                if (d.ranges.some(([s, e]) => f.s <= e && f.e >= s) && !names.includes(f.name)) names.push(f.name);
            });
            const ranges = DP.paeDomainRangeText(d.ranges);
            return { id: d.id, colour: DP.paeDomainColour(d.id), size: d.size, ranges, names, text: names.length ? `${ranges} \u00b7 ${names.join('; ')}` : ranges };
        });
    },

    // ---- AlphaMissense map (20 amino acids x residues): one definition, mirrored by AM_* / am_* in plugins/ufv_core.py ----
    // AlphaMissense classes (Cheng et al. 2023), checked against the AFDB am_class column of P04637 (0 disagreements in 7467 rows):
    AM_BENIGN_MAX: 0.34,       // score <= this: likely benign
    AM_PATH_MIN: 0.564,        // score > this: likely pathogenic (between the two: ambiguous)
    AM_HIGH_MIN: 0.78,         // score >= this: the extra "high" band of the 3D colouring / legend
    AM_BAND_COLORS: { benign: '#3d85c8', ambiguous: '#b9c2cf', pathogenic: '#e06666', high: '#b71c1c' },   // 3D colouring bands (position mean)
    AM_ROWS: 'ACDEFGHIKLMNPQRSTVWY',
    // Ramp stops are evenly spaced; amUnit() maps the score so that 0.34 sits at 0.25 and 0.564 at 0.75.
    AM_RAMP: ['#3d85c8', '#3d85c8', '#b9c2cf', '#e06666', '#b71c1c'],
    AM_NAN_COLOR: '#eeeeee',   // wild-type and missing cells
    AM_CELL_W: 4, AM_CELL_H: 10,   // plugin PNG: pixels per residue column / per amino-acid row
    AM_MAX_COLS: 2500,         // plugin PNG: residues beyond this are not drawn (note shown; titin-scale proteins are out of scope)

    /** AlphaMissense score -> [0, 1] ramp position (piecewise linear through the two class thresholds); null if not finite. */
    amUnit(s) {
        if (typeof s !== 'number' || !Number.isFinite(s)) return null;
        const lo = DataProcessor.AM_BENIGN_MAX, hi = DataProcessor.AM_PATH_MIN;
        if (s <= 0) return 0;
        if (s <= lo) return s / lo * 0.25;
        if (s <= hi) return 0.25 + (s - lo) / (hi - lo) * 0.5;
        return Math.min(1, 0.75 + (s - hi) / (1 - hi) * 0.25);
    },

    /** The one class rule: 'benign' (s <= AM_BENIGN_MAX), 'pathogenic' (s > AM_PATH_MIN), else 'ambiguous'; '' when not finite. */
    amClassKey(s) {
        if (typeof s !== 'number' || !Number.isFinite(s)) return '';
        return s <= DataProcessor.AM_BENIGN_MAX ? 'benign' : s > DataProcessor.AM_PATH_MIN ? 'pathogenic' : 'ambiguous';
    },
    amClass(s) {
        const k = DataProcessor.amClassKey(s);
        return k ? { benign: 'likely benign', pathogenic: 'likely pathogenic', ambiguous: 'ambiguous' }[k] : '';
    },
    /** 3D colouring band colour of a (position-mean) score: high (>= AM_HIGH_MIN) / pathogenic / ambiguous / benign; '' if not finite. */
    amBandColor(s) {
        const k = DataProcessor.amClassKey(s);
        if (!k) return '';
        return DataProcessor.AM_BAND_COLORS[k === 'pathogenic' && s >= DataProcessor.AM_HIGH_MIN ? 'high' : k];
    },

    /** Position x substitution matrix: rows = AM_ROWS, columns = residues 1..L, row-major Float32Array(20 * L).
     *  NaN for the wild-type cell and for missing / non-finite scores. amMap = Map('<wt><pos><mut>' -> score). */
    amMatrix(amMap, sequence) {
        const rows = DataProcessor.AM_ROWS, seq = sequence || '', L = seq.length;
        const matrix = new Float32Array(rows.length * L).fill(NaN);
        if (amMap && L) {
            for (let j = 0; j < L; j++) {
                const wt = seq[j];
                for (let i = 0; i < rows.length; i++) {
                    if (rows[i] === wt) continue;
                    const s = amMap.get(`${wt}${j + 1}${rows[i]}`);
                    if (typeof s === 'number' && Number.isFinite(s)) matrix[i * L + j] = s;
                }
            }
        }
        return { rows, matrix };
    },

    /** Observed variants as heatmap cell outlines: [{i: row of the mutant, j: position - 1, color: consequence colour}]
     *  (single-amino-acid substitutions inside the sequence; the first variant of a cell wins). */
    amOverlay(variants, sequence) {
        const rows = DataProcessor.AM_ROWS, L = (sequence || '').length, seen = new Set(), out = [];
        for (const v of variants || []) {
            const i = typeof v.mutant === 'string' && v.mutant.length === 1 ? rows.indexOf(v.mutant) : -1, j = v.position - 1;
            if (i < 0 || !Number.isInteger(j) || j < 0 || j >= L || sequence[j] === v.mutant) continue;
            if (seen.has(i * L + j)) continue;
            seen.add(i * L + j);
            out.push({ i, j, color: v.consequenceColor || '#9e9e9e' });
        }
        return out;
    },

    /** Heatmap cell (i, j) -> {pos, aa, mut, wt}: the residue (1-based) and substitution it stands for; null outside the map. */
    amCell(i, j, sequence) {
        const rows = DataProcessor.AM_ROWS;
        if (!Number.isInteger(i) || !Number.isInteger(j) || i < 0 || i >= rows.length || j < 0 || j >= (sequence || '').length) return null;
        return { pos: j + 1, aa: sequence[j], mut: rows[i], wt: rows[i] === sequence[j] };
    },

    // ---- pLDDT confidence fade (AlphaFold / predicted models only) --------------------------------
    PLDDT_FADE_DEFAULT: 70,
    FADE_BLEND: 0.6, FADE_TARGET: '#d0d0d0', FADE_RADIUS_SCALE: 0.7,

    /** True when a residue of a predicted model (AlphaFold; ProtVar complex: its B-factors are pLDDT) has pLDDT < thr. Experimental sources and unknown pLDDT never fade. */
    isLowConfidence(plddt, source, thr = 70) {
        const src = String(source || '').toLowerCase();
        if (src !== 'alphafold' && src !== 'predicted' && src !== 'protvar-complex') return false;
        return typeof plddt === 'number' && Number.isFinite(plddt) && plddt < thr;
    },

    /** 'plddt:<70' / 'plddt:>=70' (or the bare '<70') -> { op, n }; null when it is not a pLDDT facet. */
    parsePlddtFacet(text) {
        const m = /^\s*(?:plddt:)?\s*(<=|>=|<|>)\s*(\d+(?:\.\d+)?)\s*$/i.exec(String(text || ''));
        return m ? { op: m[1], n: parseFloat(m[2]) } : null;
    },

    /** Does a residue's pLDDT satisfy the facet? Rows without pLDDT (experimental structures) never match. */
    plddtFacetMatch(facet, plddt) {
        if (!facet || typeof plddt !== 'number' || !Number.isFinite(plddt)) return false;
        return facet.op === '<' ? plddt < facet.n : facet.op === '<=' ? plddt <= facet.n
            : facet.op === '>' ? plddt > facet.n : plddt >= facet.n;
    },

    /** Residue-report tag, e.g. 'low confidence (pLDDT 54)'. */
    confidenceTag(plddt) { return `low confidence (pLDDT ${Math.round(plddt)})`; },

    /** Faded marker colour: `c` blended FADE_BLEND of the way to FADE_TARGET (#rrggbb in, #rrggbb out). */
    fadeColor(c) {
        const rgb = h => { const m = /^#?([0-9a-f]{6})$/i.exec(String(h || '')); return m ? [0, 2, 4].map(i => parseInt(m[1].substr(i, 2), 16)) : null; };
        const a = rgb(c), b = rgb(this.FADE_TARGET);
        if (!a) return c;
        return '#' + a.map((x, i) => Math.round(x * (1 - this.FADE_BLEND) + b[i] * this.FADE_BLEND).toString(16).padStart(2, '0')).join('');
    },

    GNOMAD_STATUS_TEXT: { transcript_mismatch: 'gnomAD transcript ≠ UniProt canonical', not_found: 'gene not found in gnomAD',
        rate_limited: 'gnomAD rate limit - try again shortly', network: 'gnomAD request failed' },

    // ---- MaveDB deep mutational scanning (api.js searchMaveScoreSets / getMaveScores; mirrored in ufv_core.py) -------
    // A score set is applied only when its wild-type residues agree with the UniProt sequence at >= DMS_MIN_AGREEMENT
    // under the best offset (UniProt position = target position + offset); below that the layer is refused.
    DMS_MIN_AGREEMENT: 0.95,
    // Diverging ramp over the unit interval: 0 = normal / low score (blue), 1 = abnormal / high score (red).
    DMS_RAMP: ['#2166ac', '#67a9cf', '#f7f7f7', '#ef8a62', '#b2182b'],
    // Sequence strip (mirrored in ufv_core.py seq_marks / seq_text_colour): B-factor ramp and mark colours.
    BFACTOR_RAMP: ['#313695', '#f7f7f7', '#d73027'],
    BFACTOR_MAX: 100,
    SEQ_MARK_COLOURS: { variant: '#ef5350', ptm: '#ffab40', nearby: '#7b1fa2', missing_bg: '#eceff1', missing_fg: '#b0bec5' },
    DMS_UNCALIBRATED_LABEL: 'uncalibrated: higher = ? (see assay)',
    DMS_CALIBRATED_LABEL: 'calibrated: blue = normal, red = abnormal',
    // Data provenance: the tool version written to every export header and the sources in canonical order.
    TOOL_VERSION: '2.3.4',
    PROVENANCE_SOURCES: ['UniProt', 'EBI variation', 'AlphaFold DB', 'AlphaMissense', 'ProtVar', 'gnomAD', 'MaveDB', 'ClinVar (NCBI)', 'PDBe/SIFTS', 'RCSB', 'AlphaFill',
                         '3D-Beacons', 'PDBe-KB', 'Open Targets', 'PubChem'],
    FETCH_TIMEOUT_MS: 30000,        // api.js _timedFetch: a request that has not answered after this long is abandoned and logged
    STRUCTURE_TIMEOUT_MS: 120000,   // structure files (up to 50 MB)
    _AA1_TO_3: { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile',
                 L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val' },

    /** 'p.Arg273His' / 'NP_009225.1:p.Cys27Phe' -> {wt:'R', pos:273, mt:'H'} (mt '=' synonymous, '*' Ter); null for
     *  multi-mutants, indels, '?', non-protein rows and an unknown wild type (e.g. Ter). */
    parseMaveHgvs(h) {
        const m = /^(?:[A-Za-z0-9_.]+:)?p\.([A-Z][a-z]{2})(\d+)(=|[A-Z][a-z]{2})$/.exec(String(h == null ? '' : h));
        if (!m) return null;
        const wt = this._AA3[m[1]];
        const mt = m[3] === '=' ? '=' : m[3] === 'Ter' ? '*' : this._AA3[m[3]];
        if (!wt || !mt) return null;
        return { wt, pos: parseInt(m[2], 10), mt };
    },

    /** Offset (UniProt position = target position + offset) maximising the fraction of rows whose wild type equals the
     *  UniProt residue; ties go to the smallest |offset|. rows = [{hgvsPro, score}] -> {offset, agreement, n}. */
    maveOffset(rows, sequence) {
        const seq = String(sequence || ''), L = seq.length;
        const counts = new Map();                           // 'pos|wt' -> rows
        let n = 0;
        (rows || []).forEach(r => {
            const p = this.parseMaveHgvs(r && r.hgvsPro);
            if (!p) return;
            n++;
            const k = p.pos + '|' + p.wt;
            counts.set(k, (counts.get(k) || 0) + 1);
        });
        if (!n || !L) return { offset: 0, agreement: 0, n };
        const sites = [...counts.entries()].map(([k, c]) => { const [pos, wt] = k.split('|'); return [parseInt(pos, 10), wt, c]; });
        let best = 0, bestAgree = -1;
        for (let step = 0; step <= L; step++) {
            for (const off of step === 0 ? [0] : [step, -step]) {
                let agree = 0;
                for (const [pos, wt, c] of sites) { const i = pos + off; if (i >= 1 && i <= L && seq[i - 1] === wt) agree += c; }
                if (agree > bestAgree) { bestAgree = agree; best = off; }
            }
        }
        return { offset: best, agreement: bestAgree / n, n };
    },

    /** The score set's normal / abnormal score ranges from its scoreCalibrations (MaveDB record): one calibration
     *  (primary, else not superseded, else the first) that has functional classifications; each class's ranges are
     *  merged to [lo, hi] (null = open end). -> {normal: [lo, hi] | null, abnormal: [lo, hi] | null}. */
    dmsBands(calibrations) {
        const none = { normal: null, abnormal: null };
        const list = (Array.isArray(calibrations) ? calibrations : []).filter(c => c && Array.isArray(c.functionalClassifications) && c.functionalClassifications.length);
        if (!list.length) return none;
        const live = list.filter(c => !/superseded/i.test(c.title || ''));
        const pool = live.length ? live : list;
        const cal = pool.find(c => c.primary) || pool[0];
        const merge = cls => {
            const rs = cal.functionalClassifications.filter(f => f.functionalClassification === cls && Array.isArray(f.range));
            if (!rs.length) return null;
            const lo = rs.some(f => f.range[0] === null || f.range[0] === undefined) ? null : Math.min(...rs.map(f => f.range[0]));
            const hi = rs.some(f => f.range[1] === null || f.range[1] === undefined) ? null : Math.max(...rs.map(f => f.range[1]));
            return [lo, hi];
        };
        return { normal: merge('normal'), abnormal: merge('abnormal') };
    },

    /** Per-position and per-substitution scores of missense rows at UniProt positions (target position + offset);
     *  synonymous, nonsense, multi-mutant, non-parsable and non-finite-score rows are skipped.
     *  -> {byPos: Map(pos -> {median, min, max, n}), bySub: Map('pos:mt1' -> score), bands}. */
    aggregateDms(rows, offset, calibrations) {
        const median = a => { const s = a.slice().sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
        const pos = new Map(), sub = new Map();
        (rows || []).forEach(r => {
            const p = this.parseMaveHgvs(r && r.hgvsPro);
            if (!p || p.mt === '=' || p.mt === '*' || p.mt === p.wt) return;
            const sc = r.score;
            if (typeof sc !== 'number' || !Number.isFinite(sc)) return;
            const u = p.pos + (offset || 0);
            if (u < 1) return;
            if (!pos.has(u)) pos.set(u, []);
            pos.get(u).push(sc);
            const k = u + ':' + p.mt;
            if (!sub.has(k)) sub.set(k, []);
            sub.get(k).push(sc);
        });
        const byPos = new Map(), bySub = new Map();
        pos.forEach((v, u) => byPos.set(u, { median: median(v), min: Math.min(...v), max: Math.max(...v), n: v.length }));
        sub.forEach((v, k) => bySub.set(k, median(v)));
        return { byPos, bySub, bands: this.dmsBands(calibrations) };
    },

    // Calibrated scale: both bands finite on facing sides. d = +1 when abnormal lies above normal. null otherwise.
    _dmsScale(bands) {
        const n = bands && bands.normal, a = bands && bands.abnormal;
        if (!n || !a) return null;
        let d, nEdge, aEdge;
        if (n[1] !== null && a[0] !== null && n[1] <= a[0]) { d = 1; nEdge = n[1]; aEdge = a[0]; }
        else if (a[1] !== null && n[0] !== null && a[1] <= n[0]) { d = -1; nEdge = n[0]; aEdge = a[1]; }
        else return null;
        const w = Math.abs(aEdge - nEdge);
        return { d, mid: (nEdge + aEdge) / 2, w: w > 0 ? w : 1 };
    },
    dmsMode(bands) { return this._dmsScale(bands) ? 'calibrated' : 'uncalibrated'; },

    /** Per-position ramp position in [0, 1] (0 = normal / lowest, 1 = abnormal / highest). Calibrated: the normal and
     *  abnormal band edges sit at 0.25 / 0.75. Uncalibrated: mid-rank quantile of the position medians. -> Map(pos -> unit). */
    dmsUnits(agg) {
        const out = new Map();
        const sc = this._dmsScale(agg.bands);
        if (sc) {
            agg.byPos.forEach((e, pos) => out.set(pos, Math.min(1, Math.max(0, 0.5 + sc.d * (e.median - sc.mid) / (2 * sc.w)))));
            return out;
        }
        const vals = [...agg.byPos.values()].map(e => e.median).sort((x, y) => x - y);
        const rank = new Map();                              // value -> [rows below, rows equal]
        vals.forEach((v, i) => { const r = rank.get(v); if (r) r[1]++; else rank.set(v, [i, 1]); });
        agg.byPos.forEach((e, pos) => { const [lt, eq] = rank.get(e.median); out.set(pos, (lt + 0.5 * eq) / vals.length); });
        return out;
    },

    /** Per-position '#rrggbb' on DMS_RAMP. rampRgb = UFVHeatmap.rampRgb (the one ramp -> RGB implementation). */
    dmsColours(agg, rampRgb) {
        const out = new Map();
        this.dmsUnits(agg).forEach((u, pos) => out.set(pos, '#' + rampRgb(this.DMS_RAMP, u).map(x => x.toString(16).padStart(2, '0')).join('')));
        return out;
    },

    /** Per-residue flags for the sequence strip (index i = position i+1; positions outside 1..seqLen ignored; args are arrays or Sets).
     *  covered null/undefined or whole = nothing missing. Mirrors ufv_core.py seq_marks. */
    seqMarks(seqLen, covered, ptmPos, varPos, shownPos, nearbyPos, selected, fadedPos, whole) {
        const inset = v => new Set(Array.from(v || []).filter(p => Number.isInteger(p) && p >= 1 && p <= seqLen));
        const cov = covered == null || whole ? null : inset(covered);
        const ptm = inset(ptmPos), vr = inset(varPos), shown = inset(shownPos), near = inset(nearbyPos), fade = inset(fadedPos);
        const out = [];
        for (let p = 1; p <= seqLen; p++) out.push({ missing: cov !== null && !cov.has(p), ptm: ptm.has(p), variant: vr.has(p), shown: shown.has(p), nearby: near.has(p), selected: p === selected, faded: fade.has(p) });
        return out;
    },

    /** Letter colour on a residue cell: '#ffffff' when the WCAG relative luminance of '#rrggbb' / 'rgb(r,g,b)' is < 0.45, else '#111827'. */
    seqTextColour(colour) {
        const s = String(colour).trim();
        let m = /^#([0-9a-f]{2})([0-9a-f]{2})([0-9a-f]{2})$/i.exec(s), rgb;
        if (m) rgb = [1, 2, 3].map(i => parseInt(m[i], 16));
        else { m = /^rgb\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)$/i.exec(s); rgb = m ? [1, 2, 3].map(i => parseInt(m[i], 10)) : [0, 0, 0]; }
        const [r, g, bl] = rgb.map(c => { c /= 255; return c <= 0.03928 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4); });
        return 0.2126 * r + 0.7152 * g + 0.0722 * bl < 0.45 ? '#ffffff' : '#111827';
    },

    /** B-factor cartoon colour: 'rgb(r,g,b)' along BFACTOR_RAMP at clamp(b,0,100)/BFACTOR_MAX (rampRgb = UFVHeatmap.rampRgb). */
    bfactorColour(b, rampRgb) {
        const v = Math.max(0, Math.min(this.BFACTOR_MAX, Number(b)));
        return 'rgb(' + rampRgb(this.BFACTOR_RAMP, v / this.BFACTOR_MAX).join(',') + ')';
    },

    /** UniProt position -> cartoon colour for one chain. resolved: Map 'chain|resi' ('' chain = any) -> colour; reverse: Map pdbResi -> uniprotPos
     *  (the structure's mapped residues); base: colour of residues with no override (default '#d0d0d0'). */
    uniColours(resolved, base, reverse, chain) {
        const out = new Map(), key = chain == null ? '' : chain;
        // No chain known (an AlphaFold model has no chainIds): per-atom colorfunc modes (pLDDT, B-factor) still key
        // their colours by the atom's chain ('A|resi') -> fall back to any chain's colour for that residue number.
        let anyChain = null;
        if (chain == null) {
            anyChain = new Map();
            resolved.forEach((c, k) => { const i = k.indexOf('|'); if (i > 0) { const r = k.slice(i + 1); if (!anyChain.has(r)) anyChain.set(r, c); } });
        }
        reverse.forEach((uni, pdb) => out.set(uni, resolved.get(key + '|' + pdb) ?? resolved.get('|' + pdb) ??
            (anyChain && anyChain.get(String(pdb))) ?? base ?? '#d0d0d0'));
        return out;
    },

    /** Render model of one sequence-strip track: [{aa, pos, bg, fg, classes}] (colours: object or Map by position -> css colour; missing cells carry no inline colours). */
    seqTrackModel(sequence, colours, marks) {
        const get = p => (colours instanceof Map ? colours.get(p) : (colours || {})[p]);
        return Array.from(sequence).map((aa, i) => {
            const pos = i + 1, mk = marks[i] || {}, classes = [];
            if (mk.missing) classes.push('missing');
            if (mk.ptm) classes.push('ptm');
            if (mk.variant) classes.push('variant');
            if (mk.shown) classes.push('visible');
            if (mk.nearby) classes.push('nearby');
            if (mk.selected) classes.push('selected');
            if (mk.faded) classes.push('faded');
            if (mk.missing) return { aa, pos, bg: this.SEQ_MARK_COLOURS.missing_bg, fg: this.SEQ_MARK_COLOURS.missing_fg, classes };
            const c = get(pos);
            return { aa, pos, bg: c || null, fg: c ? this.seqTextColour(c) : null, classes };
        });
    },

    // ---- dms: search facet (mirrored in ufv_core.py parse_dms_facet / dms_facet_match; tokens in DMS_FACET_BANDS) ---------------
    // dms:abnormal | dms:normal | dms:intermediate  the position's median score lies in the score set's abnormal / normal band, else
    //                                               in between (CALIBRATED sets only; abnormal wins an edge shared with normal)
    // dms:<N | <=N | >N | >=N                       the position's median score compared with N (any score set; N may be negative)
    // A row spanning several residues matches when any of its scored residues matches. With no MaveDB layer applied it matches nothing.
    DMS_FACET_BANDS: ['abnormal', 'normal', 'intermediate'],
    parseDmsFacet(text) {
        const body = String(text || '').trim().replace(/^dms:\s*/i, '');
        const b = body.toLowerCase();
        if (this.DMS_FACET_BANDS.includes(b)) return { band: b };
        const m = /^(<=|>=|<|>)\s*(-?\d+(?:\.\d+)?)$/.exec(body);
        return m ? { op: m[1], n: parseFloat(m[2]) } : null;
    },
    /** 'abnormal' | 'normal' | 'intermediate' for a position median under the score set's bands (needs both bands). */
    dmsBandOf(median, bands) {
        const inr = r => r && (r[0] === null || r[0] === undefined || median >= r[0]) && (r[1] === null || r[1] === undefined || median <= r[1]);
        return inr(bands.abnormal) ? 'abnormal' : inr(bands.normal) ? 'normal' : 'intermediate';
    },
    /** Does the score at UniProt positions pos..end (aggregation `agg`, null = no layer) satisfy the facet? */
    dmsFacetMatch(facet, agg, pos, end) {
        if (!facet || !agg || !agg.byPos || !Number.isInteger(pos)) return false;
        if (facet.band && !this._dmsScale(agg.bands)) return false;
        const last = Math.min(Number.isInteger(end) ? end : pos, pos + 2000);
        for (let p = pos; p <= last; p++) {
            const e = agg.byPos.get(p);
            if (!e) continue;
            const m = e.median;
            const hit = facet.band ? this.dmsBandOf(m, agg.bands) === facet.band
                : facet.op === '<' ? m < facet.n : facet.op === '<=' ? m <= facet.n : facet.op === '>' ? m > facet.n : m >= facet.n;
            if (hit) return true;
        }
        return false;
    },
    /** Why a dms: facet cannot match anything ('' when it can). */
    dmsFacetNote(facet, agg) {
        if (!facet) return '';
        if (!agg) return 'dms: needs an applied MaveDB score set';
        if (facet.band && !this._dmsScale(agg.bands)) return 'dms:' + facet.band + ' needs a calibrated score set (this one is uncalibrated; use dms:<N or dms:>N)';
        return '';
    },

    dmsSubScore(agg, pos, mt) { const v = agg && agg.bySub.get(pos + ':' + mt); return v === undefined ? null : v; },
    dmsCsvColumn(urn) { return 'dms_' + String(urn).replace(/[^A-Za-z0-9_]/g, '_').replace(/_+/g, '_'); },
    /** Export header line: '# 3D Feature Viewer <ver> | <uid> | <Source version> ... | retrieved <latest date>'. Only sources with a
     *  version, in PROVENANCE_SOURCES order; the date is the latest `retrieved` among ALL entries (none: no date part). */
    provenanceHeader(uid, entries, used) {
        if (used) entries = (entries || []).filter(e => used.includes(e.source));   // `used`: only the sources whose data is IN the export
        const by = new Map((entries || []).map(e => [e.source, e]));
        const parts = ['# 3D Feature Viewer ' + this.TOOL_VERSION, String(uid || '').toUpperCase()];
        // A source without a published version is still listed, with the date its data was downloaded (2.3.1).
        for (const s of this.PROVENANCE_SOURCES) {
            const e = by.get(s); if (!e) continue;
            if (e.version != null && e.version !== '') parts.push(s + ' ' + e.version);
            else if (e.retrieved) parts.push(s + ' (no version; retrieved ' + e.retrieved + ')');
        }
        const dates = (entries || []).map(e => e.retrieved).filter(Boolean).sort();
        if (dates.length) parts.push('retrieved ' + dates[dates.length - 1]);
        // Exactly one line: control characters (a CR/LF in a network-supplied version string) become one space, so CSV readers can
        // always skip the first line (pandas skiprows=1). Core provenance_header_text does the same.
        return parts.join(' | ').replace(/[\x00-\x1f\x7f]+/g, ' ');
    },
    /** Sources whose data is present in a CSV export (argument of provenanceHeader): UniProt always; AlphaMissense with AM values;
     *  AlphaFold DB when the exported structure is an AlphaFold-based model; gnomAD with merged counts; MaveDB with a dms_ column. */
    provenanceUsed(hasAm, hasGnomad, hasDms, alphafold) {
        const u = ['UniProt', 'EBI variation'];     // the variant columns come from the EBI Proteins variation API
        if (hasAm) u.push('AlphaMissense');
        if (alphafold) u.push('AlphaFold DB');
        if (hasGnomad) u.push('gnomAD');
        if (hasDms) u.push('MaveDB');
        return u;
    },
    dmsLegendLabel(mode) { return mode === 'calibrated' ? this.DMS_CALIBRATED_LABEL : this.DMS_UNCALIBRATED_LABEL; },

    /** Offset check + aggregation for one score set. Refused (nothing to colour) below DMS_MIN_AGREEMENT:
     *  {ok:false, error, message (names the URN and the agreement), offset, agreement, n}; else
     *  {ok:true, urn, offset, agreement, n, agg, mode, label}. */
    dmsLayer(urn, rows, sequence, calibrations) {
        const o = this.maveOffset(rows, sequence);
        if (!o.n) return { ok: false, error: 'no_rows', message: `MaveDB ${urn} not applied: it has no protein-level (hgvs_pro) rows.`, ...o };
        if (o.agreement < this.DMS_MIN_AGREEMENT) {
            return { ok: false, error: 'low_agreement', ...o,
                message: `MaveDB ${urn} not applied: its wild-type residues match the UniProt sequence at only ${(o.agreement * 100).toFixed(1)}% (best offset ${o.offset}; at least ${this.DMS_MIN_AGREEMENT * 100}% needed). Nothing was coloured.` };
        }
        const agg = this.aggregateDms(rows, o.offset, calibrations);
        const mode = this.dmsMode(agg.bands);
        return { ok: true, urn, ...o, agg, mode, label: this.dmsLegendLabel(mode) };
    },

    /** Plain-object summary of an aggregation for the JS / core parity check (sorted, JSON-able). */
    dmsSummary(rows, offset, calibrations, rampRgb) {
        const agg = this.aggregateDms(rows, offset, calibrations);
        const cols = this.dmsColours(agg, rampRgb);
        const num = (a, b) => a - b;
        return {
            byPos: [...agg.byPos.keys()].sort(num).map(p => { const e = agg.byPos.get(p); return [p, e.median, e.min, e.max, e.n]; }),
            bySub: [...agg.bySub.keys()].sort().map(k => [k, agg.bySub.get(k)]),
            bands: agg.bands, mode: this.dmsMode(agg.bands),
            colours: [...cols.keys()].sort(num).map(p => [p, cols.get(p)]),
        };
    },

    // First matching rule wins, ordered by expected structural severity.
    _classifySubstitution(wt, mt) {
        if (mt === '*') return 'Stop gained';
        if (!wt || !mt || wt.length !== 1 || mt.length !== 1 || wt === '?') return 'Other (indel / complex)';
        if ('GPC'.includes(wt) || 'GPC'.includes(mt)) return 'Gly / Pro / Cys change';
        const charge = aa => 'KR'.includes(aa) ? 1 : 'DE'.includes(aa) ? -1 : 0;
        if (charge(wt) !== charge(mt)) return 'Charge change';
        const hydrophobic = aa => 'AVILMFW'.includes(aa);
        if (hydrophobic(wt) !== hydrophobic(mt)) return 'Hydrophobicity change';
        return 'Conservative';
    },

    _variantDesc(v) {
        if (v.descriptions && v.descriptions.length)
            return v.descriptions.map(d => d.value).join('; ');
        const sigs = v.clinicalSignificances || [];
        if (sigs.length) return sigs.map(s => s.type).join(', ');
        return '';
    },

    /**
     * Extract disease names from variant data.
     * Primary source: association[] array from the EBI variation API.
     * Returns:
     *   labels  – all disease display-labels (abbreviation or full name)
     *   ids     – all disease UniProt IDs (DI-xxxxx) from association entries
     *   pairs   – [{id, label}] with CORRECT 1-to-1 mapping per association entry
     */
    _extractDiseaseData(v) {
        const labels = new Set();
        const ids = new Set();
        const pairs = [];

        // 1) From association array – structured disease data with proper id↔label pairing
        if (v.association && Array.isArray(v.association)) {
            v.association.forEach(a => {
                const id = a.id || a.accession || '';
                if (id) ids.add(id);
                if (a.disease === true && a.name) {
                    const abbrMatch = a.name.match(/\(([A-Z][A-Z0-9]+)\)\s*$/);
                    const label = abbrMatch ? abbrMatch[1] : a.name;
                    labels.add(label);
                    pairs.push({ id: id || '', label }); // correct 1-to-1
                }
            });
        }

        // 2) From descriptions array – fallback labels only, no reliable IDs
        if (v.descriptions && Array.isArray(v.descriptions)) {
            v.descriptions.forEach(d => {
                if (!d.value) return;
                const abbrMatch = d.value.match(/^([A-Z][A-Z0-9]{1,15})(?:;|$)/);
                if (abbrMatch) {
                    const abbr = abbrMatch[1];
                    if (!['ECO', 'MIM', 'NCI', 'VAR', 'PRO'].includes(abbr) && abbr.length > 1) {
                        labels.add(abbr);
                    }
                }
            });
        }

        // 3) Last-resort fallback on flat description text
        if (labels.size === 0) {
            const desc = v.description || '';
            const matches = desc.match(/\bin\s+([A-Z][A-Z0-9]{1,10}(?:\s+and\s+[A-Z][A-Z0-9]{1,10})*)\b/g);
            if (matches) {
                matches.forEach(m => {
                    const parts = m.replace(/^in\s+/, '').split(/\s+and\s+/);
                    parts.forEach(p => {
                        const trimmed = p.trim();
                        if (trimmed && !['dbSNP'].includes(trimmed) && trimmed.length > 1) {
                            labels.add(trimmed);
                        }
                    });
                });
            }
        }

        return { labels: Array.from(labels), ids: Array.from(ids), pairs };
    },

    _extractImpactMetadata(v, amMap = null) {
        const xrefs = v.xrefs || [];
        const sigs = v.clinicalSignificances || [];
        const rsIds = new Set();
        xrefs.forEach(x => {
            const val = x.id || x.name || x.value || '';
            if (/^rs\d+$/i.test(val)) rsIds.add(val);
            if ((x.database || x.name || '').toLowerCase().includes('dbsnp') && val) rsIds.add(val);
        });

        let alphaMissenseScore = null;
        // Primary: look up per-variant score from AlphaMissense CSV (AF-{id}-F1-aa-substitutions.csv)
        if (amMap && v.wildType && v.alternativeSequence && v.alternativeSequence.length === 1) {
            const key = `${v.wildType}${v.begin}${v.alternativeSequence}`;
            const s = amMap.get(key);
            if (Number.isFinite(s)) alphaMissenseScore = s;
        }
        // Fallback: EBI variation API predictions (uses predAlgorithmNameType field)
        if (alphaMissenseScore === null) {
            (v.predictions || []).forEach(p => {
                const label = `${p.predAlgorithmNameType || p.predictionName || ''} ${p.name || ''}`.toLowerCase();
                const score = Number(p.score ?? p.predictionVal ?? p.value);
                if (label.includes('alphamissense') && Number.isFinite(score)) alphaMissenseScore = score;
            });
        }

        // gnomAD allele frequency + genomic HGVS — already present in the EBI variation payload.
        let gnomadAf = null;
        (v.populationFrequencies || []).forEach(pf => {
            if ((pf.source || '').toLowerCase().includes('gnomad') && Number.isFinite(pf.frequency)) {
                gnomadAf = gnomadAf === null ? pf.frequency : Math.max(gnomadAf, pf.frequency);
            }
        });
        const genomicLocation = Array.isArray(v.genomicLocation) ? (v.genomicLocation[0] || null) : (v.genomicLocation || null);

        return {
            clinVarSignificance: sigs.map(s => s.type).filter(Boolean).join(', '),
            clinVarReviewStatus: sigs.map(s => s.reviewStatus || s.review_status).filter(Boolean).join(', '),
            clinvarStars: this._clinvarStars(sigs.map(s => s.reviewStatus || s.review_status)),
            rsIds: Array.from(rsIds),
            alphaMissenseScore,
            gnomadAf,
            genomicLocation,
        };
    },

    /** Summary counts for consequence categories (skip 0-count) */
    getConsequenceSummary(variants) {
        const s = {};
        for (const cat of Object.keys(this.CONSEQUENCE_CATEGORIES))
            s[cat] = { count: 0, color: this.CONSEQUENCE_CATEGORIES[cat].color };
        variants.forEach(v => { if (s[v.consequence]) s[v.consequence].count++; });
        // Remove 0-count entries
        Object.keys(s).forEach(k => { if (s[k].count === 0) delete s[k]; });
        return s;
    },

    /** Summary counts for provenance categories (skip 0-count) */
    getProvenanceSummary(variants) {
        return this.getCategorySummary(variants, 'provenance', this.PROVENANCE_CATEGORIES);
    },

    /** Summary counts for any categorical variant field (category order kept, 0-count skipped). */
    /** Coverage (% of the sequence, 1 decimal) for the structure selector. RCSB's modelled-residue count is per chain,
     *  so a chimeric chain also counts its fusion partner: cap it by the residues mapped to this protein (each counted
     *  once) and by the sequence length. */
    structureCoveragePct(modelled, mappedRanges, sequenceLength) {
        if (!(sequenceLength > 0) || !(modelled > 0)) return 0;
        let n = modelled;
        if (mappedRanges && mappedRanges.length) {
            const seen = new Set();
            mappedRanges.forEach(r => { for (let i = r.uniprotStart; i <= r.uniprotEnd && i <= sequenceLength; i++) seen.add(i); });
            n = Math.min(n, seen.size);
        }
        return Math.round((Math.min(n, sequenceLength) / sequenceLength) * 1000) / 10;
    },

    /** Variants a disease-filtered window can draw: those with one of `names` (null / empty = no disease filter, all).
     *  Sidebar row counts use this, so a row never promises variants that ticking it cannot show. */
    variantsInDiseases(variants, names) {
        if (!names || !names.length) return variants;
        const set = new Set(names);
        return variants.filter(v => (v.diseases || []).some(d => set.has(d)));
    },

    getCategorySummary(variants, field, categories) {
        const s = {};
        for (const cat of Object.keys(categories)) s[cat] = { count: 0, color: categories[cat].color };
        variants.forEach(v => { if (s[v[field]]) s[v[field]].count++; });
        Object.keys(s).forEach(k => { if (s[k].count === 0) delete s[k]; });
        return s;
    },

    /** Enrich each variant with a stable diseaseColor (first disease's palette color, or grey). */
    computeDiseaseColors(variants) {
        const colorMap = new Map(); // disease name → color
        let idx = 0;
        variants.forEach(v => {
            (v.diseases || []).forEach(d => {
                if (!colorMap.has(d)) colorMap.set(d, DISEASE_PALETTE[idx++ % DISEASE_PALETTE.length]);
            });
        });
        variants.forEach(v => {
            const firstDisease = (v.diseases || [])[0];
            v.diseaseColor = firstDisease ? colorMap.get(firstDisease) : '#9e9e9e';
        });
        return colorMap;
    },

    /** Get disease summary from variants */
    getDiseaseSummary(variants) {
        const s = {};
        let colorIdx = 0;
        variants.forEach(v => {
            (v.diseases || []).forEach(d => {
                if (!s[d]) {
                    s[d] = { count: 0, color: DISEASE_PALETTE[colorIdx++ % DISEASE_PALETTE.length] };
                }
                s[d].count++;
            });
        });
        // Also count "Unclassified" variants (no disease)
        const noDisease = variants.filter(v => !v.diseases || v.diseases.length === 0).length;
        if (noDisease > 0) {
            s['Unclassified'] = { count: noDisease, color: '#9e9e9e' };
        }
        return s;
    },

    /** Filter variants by active sets (additive model — see modal.js toggleVariantFilter).
     *  Intersection across the three axes, with one key rule: consequence / provenance only block a
     *  variant whose value is a KNOWN category; a missing or uncategorised value is never filtered out
     *  (so disease variants with no consequence/provenance still appear). An empty disease set shows
     *  nothing (additive model). */
    filterVariants(variants, activeConsequences, activeProvenances, activeDiseases, activeAfBins = null, activeSubstClasses = null, activeCvBins = null) {
        return variants.filter(v => {
            if (this.CONSEQUENCE_CATEGORIES[v.consequence] && !activeConsequences.has(v.consequence)) return false;
            if (this.PROVENANCE_CATEGORIES[v.provenance] && !activeProvenances.has(v.provenance)) return false;
            if (activeAfBins && this.AF_CATEGORIES[v.afBin] && !activeAfBins.has(v.afBin)) return false;
            if (activeSubstClasses && this.SUBST_CATEGORIES[v.substClass] && !activeSubstClasses.has(v.substClass)) return false;
            if (activeCvBins && this.CLINVAR_CATEGORIES[v.cvBin] && !activeCvBins.has(v.cvBin)) return false;
            if (activeDiseases) {
                return (v.diseases || []).some(d => activeDiseases.has(d));
            }
            return true;
        });
    }
};
