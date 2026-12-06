# 3D Feature Viewer: User Guide

This guide explains what the extension does and how to use it.

---

## Table of Contents

1. [What This Extension Does](#what-this-extension-does)
2. [Opening the Viewer](#opening-the-viewer)
3. [Choosing a Structure](#choosing-a-structure)
4. [Using Your Own PDB Structure](#using-your-own-pdb-structure)
5. [Navigating the 3D View](#navigating-the-3d-view)
6. [Annotation Panels: What You Can Show on the Structure](#annotation-panels)
   - [PTMs](#ptms-post-translational-modifications)
   - [Disease Variants](#disease-variants)
   - [Functional Sites](#functional-sites)
   - [Domains](#domains)
   - [Ligands](#ligands)
   - [Chimeric Partner Regions](#chimeric-partner-regions)
7. [Color Modes](#color-modes)
8. [Clicking a Residue: The Details Panel](#clicking-a-residue-the-details-panel)
9. [Clicking a Ligand: The Ligand Panel](#clicking-a-ligand-the-ligand-panel)
10. [Exporting Your Results](#exporting-your-results)
11. [Settings](#settings)
12. [PyMOL and VMD Plugins](#pymol-and-vmd-plugins)

---

## What This Extension Does

UniProt annotates proteins richly: post-translational modifications, disease-associated variants, functional sites, domain boundaries, and more. These annotations are presented as flat text lists organized by category. What is hard to see from a list is how these annotations relate to each other in three-dimensional space, and what their structural context is.

This extension maps all of those annotation layers onto the protein's 3D structure simultaneously, directly inside the UniProt page. You can see a disease-associated variant at position 52, a phosphorylation site at position 50, and a known active-site residue at position 48 all at once, on the structure, with their spatial relationships visible. Switching between annotation types, color modes, and structures happens without leaving the page or re-entering residue numbers.

The viewer also provides, for each residue you click, aggregated information from several external databases: clinical variant classifications, per-substitution effect predictions from multiple models, binding pocket evidence, and drug tractability data.

---

## Opening the Viewer

When you visit a UniProt protein entry (for example `https://www.uniprot.org/uniprotkb/P14867/entry`), the extension adds **View in 3D** buttons directly next to relevant sections on the page. Click the button closest to the annotation type you want to start with.

| Button | Where it appears | What it opens the viewer with |
|---|---|---|
| **View PTMs in 3D** | PTM / Processing section | PTM sites shown as colored spheres |
| **View Variants in 3D** | Disease & Variants section | Disease-associated variants shown as colored spheres |
| **View Sites in 3D** | Function section | Active sites and binding residues shown |
| **View Domains in 3D** | Family & Domains section | Domain boundaries shown and colored |
| **View in 3D** | Structure section | Full structure, all annotation layers available |
| **View in 3D** | Subcellular Location | Structure colored by membrane topology |

The viewer opens on the right side of the page. The UniProt page remains on the left so you can read annotations and see them on the structure at the same time.

---

## Choosing a Structure

The **structure selector** is at the top of the viewer. Use the **← →** arrows or the dropdown menu to switch between available structures.

**What loads and in what order:**
1. **AlphaFold model:** A computationally predicted structure from AlphaFold (Jumper et al., 2021, *Nature*) is available for most reviewed UniProt entries and loads first. AlphaFold models cover the full sequence but are predicted; confidence varies by region (see pLDDT in Color Modes).
2. **Experimental PDB structures:** Crystal structures, cryo-EM maps, and NMR ensembles from the PDB are discovered in the background. These are determined from physical experiments but may cover only part of the sequence, may be from a truncated or mutant construct, and represent the protein under specific experimental conditions.
3. **Isoform models:** AlphaFold models for reviewed isoforms, where available. Discovered via the 3D-Beacons network (Varadi et al., 2022, *Nucleic Acids Res*).
4. **Other computed models:** Comparative homology models from SWISS-MODEL (template-based models built from structures in the PDB) and computationally deposited models from ModelArchive, surfaced through the 3D-Beacons network. Coverage and reliability depend on template availability and the depositing group's methods.

Each entry in the dropdown shows the sequence coverage (as a percentage) and, for experimental structures, the method and resolution. A **⚛** icon means the structure contains chains from more than one organism.

For multi-chain structures, the **Other chains** button lists partner proteins with links to their UniProt pages. The **Partners** button overlays annotations from partner chains onto the same view.

Which structure type loads by default can be set in [Settings](#settings).

### Overlaying other structures

The **Overlay** button in the title row lists the other structures of this protein. Tick up to four to superpose them onto the current structure as translucent, single-colored cartoons, for example to compare an AlphaFold model with an experimental structure, or apo and ligand-bound forms. Each overlay is fitted on the Cα atoms of the residues both structures share (matched by UniProt position, so no sequence alignment is needed), and its Cα RMSD to the current structure is shown next to it. Overlays are for display only: annotations, clicks, and exports stay on the current structure, and switching structures clears them.

---

## Using Your Own PDB Structure

If none of the discovered structures fit, choose **+ Custom PDB…** at the bottom of the structure dropdown. You can load a local `.pdb`/`.ent` file or paste a direct URL. The extension detects the chains present from the file's ATOM records and lists them for you to configure.

Unlike the structures the extension discovers automatically, it has no prior knowledge of which UniProt protein each chain represents or how its residue numbers line up with UniProt's, so for each chain you set:
- **Accession:** The UniProt accession this chain represents. Type it directly, or pick from suggestions built from the current protein and any structures already loaded, including their partner chains.
- **Mapping:**
  - **Offset:** Enter the UniProt position that the chain's first residue corresponds to; the rest of the chain is numbered from there.
  - **Adopt:** Reuse the residue mapping from another already-loaded structure that shares the same accession, useful when your file follows the same numbering as a known PDB entry.
  - **⊘:** Show the chain in the 3D view without annotations.

Once loaded, a custom structure behaves like any other: annotation layers apply to its mapped chains, and it appears in the structure dropdown labeled "Custom: *filename*". Custom structures are session-only and are not kept after the page is reloaded.

---

## Navigating the 3D View

**Mouse controls:**

| Action | What it does |
|---|---|
| Click a residue | Opens the details panel for that position |
| Click a ligand | Opens the ligand panel |
| Double-click | Closes the details panel and resets the view |
| Scroll wheel | Zoom in and out |
| Click and drag | Rotate the structure |
| Right-click and drag | Pan without rotating |

**Residue markers:** The residue you have selected is marked with a small green sphere. Selecting a different residue keeps a small amber sphere on the previous one, so you can see where you navigated from as you move across the structure.

Hovering over any residue in an experimentally determined structure also shows its PDB author residue number alongside the UniProt position, since the two numbering schemes often differ (cropped constructs, engineered tags, alternate start codons).

**Buttons in the top bar:**

- **Reset:** Returns to the default structure, default coloring, and no focused residue.
- **☀ / ☾:** Switch between light and dark background.
- **📷 Screenshot:** Save an image of the current view.
- **Tractability:** Drug tractability assessment for this protein from Open Targets (Ochoa et al., 2021, *Nat Genet*), including approved drugs, clinical candidates, and small-molecule or antibody tractability assessments.
- **Download:** All export options (see [Exporting Your Results](#exporting-your-results)).
- **✕:** Close the viewer.

**The sequence track** below the 3D canvas shows the full protein sequence as a scrollable strip. Positions are colored to show annotation status. Grey means the residue is not present in the loaded structure; blue means it is modeled. Orange underlines mark PTM sites; red dots mark variant positions. Click any modeled residue to select it and center the 3D view on it. Hovering works both ways: hover a residue in the strip to highlight it in 3D, or hover a residue in 3D to outline it in the strip.

---

## Annotation Panels

The right-side panel controls which annotation layers are visible on the structure. Every section is collapsible. **All** and **None** toggle all items in a section. The **C** button changes the coloring scheme for spheres in that layer.

The key capability here is layering: you can show PTMs, disease-associated variants, functional sites, and domains simultaneously on the same structure, with different sphere colors per layer, so their spatial relationships become visible.

### PTMs (Post-Translational Modifications)

Post-translational modifications are covalent chemical changes made to a protein after translation, such as phosphorylation, glycosylation, ubiquitination, and acetylation. These are annotated in UniProt from the literature and curated databases.

The PTM panel groups modifications by type. Expand any category to see individual sites. Each row has a zoom button that centers the 3D view on that residue.

Other annotation layers (variants, functional sites, domains, ligands) can be overlaid in the same view using the additional sections in the panel.

### Disease Variants

These are amino acid positions where variants have been reported in the context of disease or where computational tools predict a change would be deleterious. The annotations are drawn from UniProt, which integrates ClinVar, the published literature, and computational predictors.

**Filtering options:**
- **By disease:** Restrict to variants associated with a specific disease.
- **By consequence:** Filter by annotation confidence. Categories include Likely pathogenic, Predicted deleterious, Uncertain significance, and Likely benign, following ClinVar's classification framework. A variant with both pathogenic and benign submissions is counted as Uncertain significance. In the variant lists, an **underlined** label means the call is a clinical classification (ClinVar or UniProt curation); a label that is not underlined is a computational prediction only. Colours are unchanged.
- **By provenance:** Filter by annotation source: UniProt reviewed, ClinVar / ClinGen, cancer somatic studies (COSMIC/TCGA), population cohorts (gnomAD, ExAC, TOPMed, 1000 Genomes), or other large-scale studies.
- **By allele frequency:** Filter by gnomAD population frequency: no gnomAD frequency, ultra-rare (<0.01%), rare (0.01–1%), or common (≥1%).
- **By substitution type:** Filter by the physico-chemical character of the amino acid change: stop gained, glycine/proline/cysteine change, charge change, hydrophobicity change, conservative, or other (indels and complex changes).

- **By ClinVar review status (`cv:`):** ClinVar stars on the official scale: 4 practice guideline, 3 reviewed by expert panel, 2 criteria provided with multiple submitters and no conflicts, 1 criteria provided from a single submitter or with conflicting classifications, 0 no assertion criteria, or none (not in ClinVar). `cv:2+` means at least two stars.
- **By model confidence (`plddt:`):** `plddt:<70` and similar (`<=`, `>`, `>=`); AlphaFold and other predicted models only, experimental structures never match.
- **By deep mutational scanning (`dms:`):** `dms:abnormal`, `dms:normal`, `dms:intermediate` or `dms:<N`, `>=N` on the position's median score; needs an applied MaveDB score set.

Every filter section has a **C** button that colors the variant spheres by that section's categories, for example by allele frequency to see where rare variants cluster.

### Functional Sites

Residues annotated in UniProt as directly involved in the protein's biochemical activity: catalytic residues, ligand-binding residues, metal-coordinating residues, and similar functional annotations derived from the literature and curated resources such as the Catalytic Site Atlas.

### Domains

Annotated domains, regions, coiled coils, transmembrane segments, and signal peptides from UniProt. The **C (color)** button assigns a distinct color to each domain along the protein backbone, making it easy to see which part of the 3D structure corresponds to which annotated region.

### Ligands

Small molecules present in the loaded structure. For AlphaFold models, the extension integrates **AlphaFill** (Hekkelman et al., 2023, *Nat Methods*), which transplants ligands from experimentally determined structures of homologous proteins into the AlphaFold model at structurally equivalent positions.

- Each ligand is listed by its CCD code (e.g. ATP, HEM, ZN).
- For AlphaFill transplants, the donor protein's sequence identity to the query and the source PDB entry are shown. Transplant accuracy is expected to increase with sequence identity, but the placement is a structural inference, not an experimentally determined position for this protein.
- The **exclude ions** toggle hides monoatomic ions (Na+, Cl-, Mg2+, etc.) that are often crystallographic rather than functional.
- Click the zoom button or ligand name to focus the view and open the [Ligand Panel](#clicking-a-ligand-the-ligand-panel).

### Custom Annotations

Every annotation panel ends with a **Custom annotations** section for your own residue-level data, such as a list of mutations from your lab, a deep mutational scan, or residues from a screen. Click **Load** and choose a CSV or TSV file:

| Column | Required | Example |
|---|---|---|
| `position` (or `residue`, `variant`, `mutation`) | Yes | `123`, `R123W`, `p.Arg123Trp`, or a range `120-130` |
| `label` (or `category`, `group`) | No | `DMS hit`; each label becomes its own checkable group |
| `value` (or `score`) | No | `0.92`; shown on hover |
| `color` | No | `#d55e00`; overrides the group color |
| `note` (or `description`) | No | free text, shown on hover |

A file without a header row is read as position, label, value. Rows without a valid position are skipped and counted. The annotations appear as spheres in every window, can be shown or hidden by group, and are added as a `custom_annotation` column to the CSV export. They are kept for the current session only.

### Chimeric Partner Regions

Some experimental structures splice in a sequence from a different organism or a fusion tag alongside your protein, for example a construct engineered to aid crystallization. When a loaded structure's **⚛** icon indicates this, every annotation panel (PTMs, Variants, Sites, Domains) shows an additional **Chimeric partner** section listing how many residues in the chain belong to that non-native sequence. Use **All** to gray out those residues in the 3D view, distinguishing them at a glance from residues UniProt actually annotates, or **None** to restore normal coloring. Clicking a chimeric residue shows a short notice instead of annotation data, since UniProt has nothing to report for it.

---

## Color Modes

The **color mode** dropdown changes how the protein backbone is colored. Annotation spheres keep their own colors regardless of the backbone color mode.

| Mode | What it shows |
|---|---|
| **Default** | Uniform backbone color; annotation spheres are most visible here |
| **pLDDT score** | Per-residue pLDDT from the AlphaFold model, a measure of local structural confidence used by AlphaFold authors (Jumper et al., 2021): blue (pLDDT > 90, high local confidence) to red (pLDDT < 50, low confidence, often disordered). Not applicable to experimental structures. |
| **Experimental B-factor** | Crystallographic or NMR B-factor per residue, reflecting atomic displacement in the experimental data: blue (low B-factor, more ordered) to red (high B-factor, more disordered or flexible). Applicable to experimental structures only. |
| **Membrane topology** | Colors transmembrane, cytoplasmic, and extracellular segments when topology annotations are present in UniProt. |
| **AlphaMissense summary** | Mean AlphaMissense pathogenicity score (Cheng et al., 2023, *Science*) across all 19 possible amino acid substitutions at each position. A high mean score indicates that most substitutions at that position are predicted to be damaging, suggesting the position is functionally constrained. |

**Exploratory modes** are research-oriented overlays for hypothesis generation. They appear only when enabled in [Settings](#settings). None of these constitute clinical evidence.

| Mode | What it shows |
|---|---|
| **Pathogenic variant hotspots** | Residues where clinically pathogenic variants are more spatially concentrated than expected by permutation, using an approach analogous to published spatial clustering methods (e.g. Kamburov et al., 2015, *PNAS*). Tiered by statistical support (strong, moderate, weak). The switch *Include predicted deleterious* (shown with this mode) also counts variants that only have a computational "predicted deleterious" call. |
| **Contact-network centrality** | Residues with high betweenness centrality in the Ca-Ca contact graph (8 Å cutoff), computed with Brandes' exact algorithm. High-centrality residues lie on many shortest paths through the contact network and may be relevant to structural communication or stability. |
| **Recurrent phenotype residues** | Positions that accumulate multiple distinct disease or phenotype labels across independent variant reports, scored by a composite of variant count and phenotype diversity. |
| **Constraint pocket clusters** | Residue groups forming geometrically buried, evolutionarily constrained cavities, identified using a heuristic analogous to pocket detection methods. A sensitivity slider controls the FDR threshold. |

---

## Clicking a Residue: The Details Panel

Click any modeled residue in the 3D canvas or the sequence strip to open the details panel. It aggregates annotations and predictions for that specific position from multiple sources.

### Residue header

Shows the three-letter amino acid code and UniProt sequence position (e.g. **ALA 421**). For experimental structures, the header also lists the PDB author residue number when it differs from the UniProt position (e.g. **ALA 421 · PDB B 423**). Colored flags indicate which exploratory overlays have flagged this residue:

- Red: Pathogenic variant hotspot
- Orange: Recurrent phenotype residue
- Purple: Contact-network hub
- Teal: Constraint pocket cluster

### Nearby residues

A distance slider (default 5 Å, range 2 to 30 Å) lists all residues within that radius in the current structure. Each entry is color-coded by its annotation type. Click any residue in the list to move the focus there.

This is one of the core uses of the extension: selecting a disease-associated variant and immediately seeing which PTMs, functional sites, and other variants are spatially close to it on the structure.

### PTMs, Sites, and Mutagenesis

PTM annotations, functional site annotations, and experimental mutagenesis results at this position are shown as labeled chips.

### Variants

All variants annotated at this position in UniProt. For each variant:
- The amino acid change (e.g. W123M: tryptophan to methionine at position 123)
- Associated disease or phenotype labels
- Clinical significance classification (Pathogenic, Likely pathogenic, Variant of uncertain significance, Likely benign, Benign) following ClinVar's five-tier framework

Click **Show evidence** to expand each variant and see: the ClinVar review status (number of independent submitting laboratories), the dbSNP identifier, the gnomAD population allele frequency (Karczewski et al., 2020, *Nature*), and the genomic coordinates. A variant that is very rare in large population cohorts is more consistent with pathogenicity than one that is common, though rarity alone does not establish disease association.

### PTM–Variant Proximity

Two distance sliders search for PTMs or disease-associated variants within a configurable radius of the selected residue. Results are shown as colored chips. This highlights spatial co-occurrence of different annotation types, such as a variant landing adjacent to a phosphorylation site.

### Binding & Pockets

**Predicted pockets** (from ProtVar/AutoSite): Geometric cavities identified computationally from the structure. For each pocket near this residue:
- The residues lining the pocket (click to highlight them in 3D)
- Buriedness (0 = surface-exposed, 1 = fully buried interior)
- pLDDT or B-factor at pocket residues, as a local confidence indicator
- Radius of gyration (a measure of the cavity's spatial extent)
- Amino acid composition of the pocket lining (fractions hydrophobic, aromatic, acidic, basic, polar)
- **Find Similar Motifs:** Links to RCSB's structural motif search for this pocket geometry across all PDB structures
- A **↗** link next to the section header opens the protein's full record on ProtVar

These are predicted cavities. Their relevance as binding sites depends on additional evidence.

To see every predicted pocket across the whole protein at once, rather than just those near the selected residue, use the **All Pockets** button next to the color mode dropdown. No residue needs to be selected first. It lists every pocket with a color swatch, AutoSite score, and residue count, each with its own zoom button, and an **Overlay all** toggle that renders every pocket's surface at the same time, each in a different color.

**Experimental binding** (from PDBe-KB): Ligand contacts and protein-protein interface residues observed at this position in experimentally determined structures in the PDB. This is direct structural evidence that the position contacts a ligand or an interacting protein. A **↗** link next to the section header opens the protein's page on PDBe-KB.

### Predictions

Per-position and per-substitution computational predictions from ProtVar (Nightingale et al., 2023, *Nat Biotechnol*).

**Per-position:**
- **Conservation** (0 to 1): Evolutionary conservation score. A score near 1 indicates the amino acid at this position is nearly invariant across homologous sequences, consistent with functional or structural constraint.
- **M3D:** A structure-based predictor of mutational impact at this position, including the structural feature identified as the main driver (e.g. buried position, active site proximity).

**Per-substitution table** (one row per possible amino acid change):
- **AlphaMissense** (Cheng et al., 2023, *Science*): A missense pathogenicity score from 0 to 1. Values above 0.564 are classified as likely pathogenic; at most 0.34 as likely benign; the interval between is ambiguous. Trained on evolutionary and structural features.
- **EVE** (Fraternali et al. / Fraternali group): An unsupervised evolutionary model scoring variant fitness from deep sequence alignments. More negative values indicate a substitution less consistent with the evolutionary record.
- **CADD** (Kircher et al., 2014, *Nat Genet*): A combined annotation score integrating many genomic and functional features. Phred-scaled; values above 20 correspond to the top 1% of deleteriousness across the human genome.
- **ESM-1b** (Rives et al., 2021, *PNAS*): A protein language model likelihood ratio score. More negative values indicate a substitution less expected by the model trained on millions of protein sequences.
- **FoldX DDG** (Schymkowitz et al., 2005, *Nucleic Acids Res*): Predicted change in folding free energy in kcal/mol. Positive values indicate the substitution is predicted to destabilize the folded structure.

Variants already documented in UniProt are shown in bold. Click any row to open the full ProtVar record.

---

## Clicking a Ligand: The Ligand Panel

Click any ligand in the 3D view or in the Ligands section to open the ligand panel.

If the same ligand appears in more than one binding site in the structure, use the left and right arrows to navigate between copies.

### Nearby residues

Same distance slider as the residue panel. Lists protein residues within range of the ligand, annotated by their type.

### AlphaFill transplant evidence

For ligands placed by AlphaFill (Hekkelman et al., 2023, *Nat Methods*):
- **Sequence identity:** The pairwise sequence identity between the donor protein and this protein. Higher identity supports a more reliable structural transfer.
- **Donor PDB entry:** The experimentally determined structure the ligand was taken from.
- **Clash score:** An estimate of how well the transplanted ligand fits the AlphaFold model geometry (low = few steric conflicts, high = significant overlap with model atoms).

These are structural inferences. Binding of this ligand to this protein has not necessarily been demonstrated experimentally.

### Chemical information

Loaded from RCSB: the ligand's IUPAC name, molecular formula, molecular weight, hydrogen-bond donor and acceptor counts. Copy buttons are provided for the SMILES string and InChIKey.

### Pocket evidence

Same predicted pocket and experimental binding data as the residue panel, restricted to the region surrounding this ligand.

### External links

- **PubChem:** Compound record with bioassay and literature data
- **DrugBank:** Drug and pharmacological target information where applicable
- **Similarity search:** PubChem 2D or 3D similarity search for structurally related compounds

### Ligand similarity

Other ligands in the same structure ranked by Tanimoto similarity of their CACTVS 881-bit fingerprints (a standard 2D structural fingerprint). A score of 1.0 indicates identical fingerprints; 0 indicates no shared bits. Click any entry to navigate to that ligand.

---

### Variant evidence (2.3.0)

- **gnomAD counts:** on request, one query per gene (gnomAD v4, GRCh38) adds allele counts, allele numbers and homozygote counts to variants and to the CSV. Counts are merged only if the gnomAD transcript agrees with the UniProt sequence at 98% or more of missense positions; otherwise the viewer says "gnomAD transcript is not the UniProt canonical" and merges nothing.
- **ClinVar details:** the residue panel shows review status with stars, last-evaluated date and condition for a variant's ClinVar records, fetched from NCBI on request (the ClinVar accession is sent).
- **MaveDB:** lists the gene's deep mutational scanning score sets with title, URN and licence, and colours residues by the per-position median score. Positions are mapped by the offset with the best wild-type agreement and refused below 95%. The licence and URN are always shown.
- **pLDDT fade:** annotation markers on residues with pLDDT below 70 are faded; this applies to AlphaFold and other predicted models only.
- **PAE:** a plot of the predicted aligned error for canonical AlphaFold models, a "Predicted domains (PAE)" colour mode (average-linkage clustering of the PAE), and uncertain-pair marking (default 15 A).
- **AlphaMissense map:** all 20 amino acids by all residues (Download menu), blue = likely benign (score at most 0.34), red = likely pathogenic (above 0.564), grey in between; observed variants are outlined.
- **Predicted complexes:** ProtVar's predicted protein-protein complexes appear in the structure list next to the other structures.
- **Data sources and sharing:** the Data sources panel lists every source with version and retrieval date, and the same header starts every CSV. If a source cannot be reached (timeout, network error, server error), an orange bar under the title names it and says the affected layers are missing rather than empty; **Retry** fetches them again. "Copy link to this view" produces a link that reopens the same structure, colouring, layers and variant filters; PyMOL (`ufv_state url`) and VMD read the same links.

## Exporting Your Results

Click **Download** in the top bar for all export options.

### CSV annotation table

Exported CSVs start with one `# 3D Feature Viewer ...` provenance line (version, protein, each data source whose data is in the file with its version, or with `(no version; retrieved <date>)` when the source publishes none, and the latest retrieval date) before the column header. Example: `# 3D Feature Viewer 2.3.2 | P04637 | UniProt 2026_04 | EBI variation (no version; retrieved 2026-12-05) | AlphaFold DB v6 | AlphaMissense (no version; retrieved 2026-12-05) | retrieved 2026-12-05`. The provenance line is always exactly one line, so skip it by count: `pandas.read_csv(path, skiprows=1)` or R `read.csv(path, skip=1)`. Avoid `comment='#'` / `comment.char='#'`: they also cut a row at any `#` inside a text cell.

A tabular file with one row per UniProt residue position. Columns include: amino acid identity, PTM annotations (one column per category), disease-associated variant counts and labels, functional site flags, gnomAD population frequencies, AlphaMissense per-position statistics, exploratory algorithm outputs, and nearby ligand CCD codes.

**Download CSV + ProtVar predictions** extends this with per-residue conservation scores and per-position EVE, ESM-1b, FoldX, and CADD summaries from ProtVar. This requires one additional network request to the ProtVar API.

### PyMOL session

For live work in PyMOL or VMD, use the [plugins](#pymol-and-vmd-plugins) instead. A `.pml` script that reproduces the current view in PyMOL (Schrodinger LLC). The protein cartoon, annotation spheres, ligand representations, and (if a residue is focused) the zoomed selection are all included with the same coloring as the extension. Useful for figure preparation or further analysis.

### VMD session

A `.vmd` script that reproduces the current view in VMD (Humphrey et al., 1996, *J Mol Graph*).

### Copy to clipboard

A residue selection string in PyMOL (`resi` syntax) or VMD (`resid` syntax), listing the currently visible annotated residues. The format is set in [Settings](#settings).

---

## Settings

Open the settings page from your browser's extension management menu. Changes apply the next time you open the viewer.

| Setting | What it controls |
|---|---|
| **Default structure** | Which structure type loads first: AlphaFold model, experimental (PDB), or highest sequence coverage |
| **Default color mode** | The backbone coloring applied when the viewer opens |
| **Clipboard format** | Whether copied selections use PyMOL or VMD syntax |
| **PTM search radius** | Default radius for nearby PTM search in the details panel |
| **Variant search radius** | Default radius for nearby variant search in the details panel |
| **Font size** | Text size in the annotation panels |
| **Show exploratory algorithms** | When off, the four investigational color modes are hidden from the color dropdown |

---

## PyMOL and VMD Plugins

The same annotations, predictors and analyses inside PyMOL and VMD, on any structure you open, including MD trajectories and NMR ensembles. Each plugin has a panel and a matching set of console commands.

- **Annotations:** pick a category, tick rows to show them in 3D, and type in the search box to filter. Double-click a row to zoom.
- **Colouring and analyses:** domains, AlphaMissense, hotspots, contact hubs, pockets (with the same pocket-character radar as the extension).
- **Trajectories:** RMSF, distances, pocket dynamics and contact occupancy, plotted per frame.
- **Export:** per-residue CSV, or a PDB with any score in the B-factor column.
- **New in 2.3.1:** `ufv_data save | load | info | unload` (a dated, reloadable, offline-capable copy of a protein's data, including gnomAD, ClinVar, MaveDB and ProtVar complexes), `ufv_hotspot_pred` (hotspots also count predicted-deleterious variants), and named messages when a data source cannot be reached. See [plugins/REFERENCE.md](../plugins/REFERENCE.md).
- **New in 2.3.0:** `ufv_gnomad`, `ufv_confidence`, `ufv_pae`, `ufv_pae_domains`, `ufv_mavedb`, `ufv_provenance`, `ufv_state`, `ufv_am_heatmap`, `ufv_clinvar` and `ufv_traj_ions` (bulk counterions in trajectory ligand analyses), with the same names in PyMOL and VMD.
- **Sequence strip (2.3.0):** the panel's Sequence section (below Structures) shows one track per chain. Each letter's background is that residue's current 3D colour, read back from what the viewer shows, with white or dark text for contrast. Marks: red bar above = variant, orange bar below = PTM, bold box = shown in 3D, purple outline = nearby, thick outline = selected, faded letter = low confidence (faded in 3D), pale grey = not in the structure (not clickable). Click a letter for the residue report and to focus that chain's residue (the only camera move). There is no hover in PyMOL and VMD. The box has a fixed height and scrolls. With no structure loaded the sequence is grey and a click gives the report only.
- **VMD B-factor colouring (2.3.0):** `ufv_bfactor` uses the extension gradient (#313695, #f7f7f7, #d73027 over B 0 to 100, clamped) through a borrowed colour scale; your colour-scale method is restored when the colouring is removed. Without the plugin backend it falls back to VMD's BWR scale. Changing VMD's colour-scale midpoint, min or max while it is on restores plain BWR; re-apply `ufv_bfactor`. In PyMOL a `color` typed in the console reaches the strip at the next panel or layer action (PyMOL has no colour-change callback).
- **pip and Jupyter:** `pip install ufv3d` (Python 3.9 or newer) gives the `ufv3d` command; `ufv3d[notebook]` adds a Jupyter widget that shows the canonical AlphaFold model only and refuses colours and filters it cannot paint. A PyPI release is not published yet; install from a local checkout (`pip install ./plugins`).

Install and commands: [plugins/README.md](../plugins/README.md).
