# Privacy Policy

> Last updated: June 2026

This extension does **not** collect, store, or share any personal data of any kind.

---

## How It Works

The extension operates entirely within your browser. When you open a UniProt entry page, it reads the page URL to identify the protein accession, then fetches publicly available scientific data from external APIs to populate the 3D viewer and annotation panels. No information about you, your searches, or your browser is included in any of these requests.

---

## External Services Accessed

All network requests are read-only calls to public scientific APIs. The requests contain only the protein accession or structure identifier needed to retrieve data. No user identifiers or browsing history are transmitted beyond the network metadata inherent to any web request.

| Service | Data Retrieved | Privacy Information |
|---|---|---|
| [UniProt](https://www.uniprot.org) | Protein sequence, variants, PTMs, functional features | [uniprot.org/help/privacy](https://www.uniprot.org/help/privacy) |
| [PDBe / EBI](https://www.ebi.ac.uk) | Experimental structures, residue mapping, binding sites, PDBe-KB annotations, 3D-Beacons structure index | [ebi.ac.uk/data-protection](https://www.ebi.ac.uk/data-protection) |
| [AlphaFold DB](https://alphafold.ebi.ac.uk) | Predicted protein structures and AlphaMissense scores | [ebi.ac.uk/data-protection](https://www.ebi.ac.uk/data-protection) |
| [AlphaFill](https://alphafill.eu) | Transplanted ligand metadata for AlphaFold models | [alphafill.eu](https://alphafill.eu) |
| [ProtVar](https://www.ebi.ac.uk/ProtVar) | Per-substitution effect predictions (EVE, ESM1b, FoldX, CADD, conservation) and predicted protein complexes with their pDockQ. Sent: the UniProt accession and residue positions. Opening a viewer automatically looks up up to five positions of the protein (plus, for complexes, a partner-gene lookup at rest.uniprot.org); further positions only when you ask | [ebi.ac.uk/data-protection](https://www.ebi.ac.uk/data-protection) |
| [Open Targets Platform](https://platform.opentargets.org) | Drug tractability and clinical evidence | [platform.opentargets.org/privacy-policy](https://platform.opentargets.org/privacy-policy) |
| [gnomAD](https://gnomad.broadinstitute.org) (Broad Institute) | Population allele counts (gnomAD v4). Sent: the gene symbol, only when you switch on "gnomAD counts" | [broadinstitute.org/privacy-policy](https://www.broadinstitute.org/privacy-policy) |
| [MaveDB](https://www.mavedb.org) (api.mavedb.org) | Deep mutational scanning score sets and scores. Sent: the gene symbol (to list score sets) and a score-set URN (to read one set), when you open "Find score sets" in the colour menu, and also when you open a shared link that carries a MaveDB score-set URN (the URN is read from the link and sent) | [mavedb.org](https://www.mavedb.org) |
| [ClinVar / NCBI](https://www.ncbi.nlm.nih.gov/clinvar/) (eutils.ncbi.nlm.nih.gov) | Review status, last-evaluated date and condition of a ClinVar record. Sent: the ClinVar accession (RCV), only when you click "ClinVar details" on a variant | [ncbi.nlm.nih.gov/home/about/policies](https://www.ncbi.nlm.nih.gov/home/about/policies) |
| [RCSB PDB](https://www.rcsb.org) | Structure coordinate files and structural motif search | [rcsb.org/pages/privacy-policy](https://www.rcsb.org/pages/privacy-policy) |
| [PubChem](https://pubchem.ncbi.nlm.nih.gov) | Ligand chemical descriptors and fingerprints | [ncbi.nlm.nih.gov/home/about/policies](https://www.ncbi.nlm.nih.gov/home/about/policies) |
| [SWISS-MODEL](https://swissmodel.expasy.org) | Comparative homology models | [expasy.org/terms-of-use](https://www.expasy.org/terms-of-use) |
| [ModelArchive](https://www.modelarchive.org) | Deposited computed models | [modelarchive.org](https://www.modelarchive.org) |

Data sent beyond accessions and structure identifiers (only when you request it):

- gnomAD (Broad Institute): the gene symbol, on request.
- MaveDB: the gene symbol, on request; the score-set URN, on request or when a shared link carries one.
- ClinVar (NCBI): the ClinVar accession (RCV), on request.

---

## Local Data Storage

The extension uses `chrome.storage.local` (or `localStorage` as a fallback) exclusively to store your **settings** (default structure preference, color mode, search radii, font scale). This data:

- Never leaves your device
- Contains no personal information
- Can be cleared at any time via your browser's extension management page

No session data, viewed proteins, residue selections, or analysis results are persisted between sessions.

---

## What This Extension Does NOT Do

- Collect any personal or identifying information
- Track which proteins you view or which residues you click
- Store data beyond your settings preferences
- Share, sell, or transmit any data to third parties
- Use cookies, analytics, or telemetry of any kind
- Make requests to any server operated by this extension (there is no backend)

---

## Browser Permissions

The extension requests the following permissions:

| Permission | Why |
|---|---|
| `storage` | Save your settings (structure preference, color mode, etc.) locally |
| Host permissions for listed scientific APIs | Fetch protein and structure data from those services |

No other permissions are requested or used.

---

## Contact

If you have questions or concerns, please open an issue on [GitHub](https://github.com/aminkvh/3D-Feature-Viewer/issues).
