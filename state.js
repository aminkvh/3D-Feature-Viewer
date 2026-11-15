const UFVState = (() => {
    'use strict';

    const defaults = {
        copyFormat: 'pymol',
        defaultStructure: 'alphafold',
        coloringMode: 'default',
        showClinVar: true,
        showAlphaMissense: true,
        showExploratoryAlgorithms: true,
        nearbyDistance: 5,    // Å — residue focus neighbourhood radius
        proxPtmRadius: 8,    // Å — PTM search radius in proximity panel
        proxVarRadius: 12,   // Å — pathogenic variant search radius in proximity panel
        fontScale: 0,        // modal font size step: -1 (smaller) / 0 (default) / +1 (larger)
    };

    const state = {
        uniprotId: null,
        pageContext: null,
        currentMode: 'ptm',
        theme: 'auto',
        loaded: false,
        annotationsLoaded: false,
        loadingPromise: null,
        featuresData: null,
        variationData: null,
        ptms: [],
        ptmGroups: {},
        variants: [],
        sites: [],
        sitesVisible: false, // "Site" annotation spheres — off by default (opt-in overlay)
        topology: [],        // membrane topology segments (TOPO_DOM / TRANSMEM / INTRAMEM)
        sequence: '',
        gene: '',            // UniProt genes[0].geneName.value (gnomAD query key)
        gnomadStatus: null,  // null until requested, then ok | transcript_mismatch | not_found | rate_limited | network
        dms: null,           // applied MaveDB layer (modal.js dmsApply): {urn, title, license, offset, agreement, agg, mode, label, colours}
        dmsFacet: null,      // dms: search facet (DataProcessor.parseDmsFacet): variants whose residue's MaveDB score matches
        structures: [],
        selectedStructureIndex: 0,
        activeConsequences: new Set(),
        activeProvenances: new Set(),
        activeAfBins: new Set(),
        activeSubstClasses: new Set(),
        activeCvBins: new Set(),
        activeDiseases: null,
        variantPtmCats: new Set(), // PTM categories co-displayed in the Disease & Variants view
        scrapedDiseases: [],
        displayedPositions: [],
        selectedResidue: null,
        selectedChain: null,
        selectedLigand: null, // {resn, resi, chain} when a ligand (not a residue) is focused
        ligands: [],          // ligand instances present in the loaded model (AlphaFill etc.)
        nearbyResidues: new Set(),
        amMap: null,
        amHighlight: null,    // {pos, mut}: the substitution picked on the AlphaMissense map (marked in the prediction table)
        settings: { ...defaults },
        analysis: { hotspots: null, hotspotsByChain: null, hotspotMethod: null, distantContacts: null, distantContactsByChain: null, alphaMissense: new Map(), residueBurden: new Set(), prism: null, ptmVariantProximity: null },
    };

    function resetForProtein(id) {
        state.uniprotId = id;
        state.pageContext = null;
        state.loaded = false;
        state.annotationsLoaded = false;
        state.loadingPromise = null;
        state.featuresData = null;
        state.variationData = null;
        state.ptms = [];
        state.ptmGroups = {};
        state.variants = [];
        state.sites = [];
        state.sitesVisible = false;
        state.topology = [];
        state.domains = [];
        state.featDiseases = new Set(); // diseases selected in the secondary "Disease variants" group
        state.sequence = '';
        state.gene = '';
        state.gnomadStatus = null;
        state.dms = null;
        state.dmsFacet = null;
        state.structures = [];
        state.selectedStructureIndex = 0;
        state.activeConsequences = new Set();
        state.activeProvenances = new Set();
        state.activeAfBins = new Set();
        state.activeSubstClasses = new Set();
        state.activeCvBins = new Set();
        state.activeDiseases = null;
        state.variantPtmCats = new Set();
        state.scrapedDiseases = [];
        state.displayedPositions = [];
        state.selectedResidue = null;
        state.selectedChain = null;
        state.selectedLigand = null;
        state.ligands = [];
        state.nearbyResidues = new Set();
        state.amMap = null;
        state.amHighlight = null;
        state.analysis = { hotspots: null, hotspotsByChain: null, hotspotMethod: null, distantContacts: null, distantContactsByChain: null, alphaMissense: new Map(), residueBurden: new Set(), prism: null, ptmVariantProximity: null };
    }

    async function loadSettings() {
        const loaded = await new Promise(resolve => {
            try {
                if (typeof chrome !== 'undefined' && chrome.storage?.local) {
                    chrome.storage.local.get(defaults, resolve);
                    return;
                }
            } catch (_) {}
            try {
                resolve({ ...defaults, ...JSON.parse(localStorage.getItem('ufv-settings') || '{}') });
            } catch (_) {
                resolve({ ...defaults });
            }
        });
        state.settings = { ...defaults, ...loaded };
        return state.settings;
    }

    async function saveSettings(patch) {
        state.settings = { ...state.settings, ...patch };
        try {
            if (typeof chrome !== 'undefined' && chrome.storage?.local) {
                chrome.storage.local.set(state.settings);
                return state.settings;
            }
        } catch (_) {}
        try {
            localStorage.setItem('ufv-settings', JSON.stringify(state.settings));
        } catch (_) {}
        return state.settings;
    }

    function selectedStructure() {
        return state.structures[state.selectedStructureIndex] || null;
    }

    return { state, resetForProtein, loadSettings, saveSettings, selectedStructure };
})();
