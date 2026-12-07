# Plugin command reference

Install and first steps: [README.md](README.md). Open the panel with `ufv_gui`, or script it:


```
ufv_load P35498            # download AlphaFold model + annotate
ufv_ptms                   # PTM spheres        (also: ufv_variants, ufv_sites, ufv_ligands)
ufv_alphamissense          # colour cartoon     (also: ufv_domains, ufv_hotspots, ufv_pockets…)
ufv_report 1378            # residue report + zoom in
ufv_csv out.csv            # per-residue matrix
ufv_clear
```

More commands (all take an optional object / accession; the panel has the same controls):

| Command | What it does |
|---|---|
| `ufv_nearby 8` | Nearby radius, 3–15 Å (default 5): focus sticks, the report's Nearby list (+ other chains) and ligand pockets |
| `ufv_pockets_all` | Every ProtVar (AutoSite) pocket: scans all residues once (cached), colours each pocket, lists them |
| `ufv_show_pocket obj, pocket=67` | One pocket's lining as sticks + surface (also `ufv_show_pocket obj, 12+15+40`) |
| `ufv_motif_search obj, pocket=67` | RCSB Structure Motif Search for a pocket (PDB entries and AlphaFold/AlphaFill models) |
| `ufv_binding 108` / `ufv_pdbekb` | PDBe-KB experimental ligands / PPI interfaces at a residue / as a sphere layer |
| `ufv_tractability` | Open Targets tractability (small molecule, antibody, PROTAC) |
| `ufv_gnomad` | gnomAD v4 allele counts for the protein's gene (on request, merged only if residues agree >= 98%); adds gnomad_ac / gnomad_an / gnomad_hom to the CSV |
| `ufv_data save\|load\|info\|unload` | A dated, reloadable copy of the protein's data (see Data bundles) |
| `ufv_provenance [uid]` | Data sources of the protein: one row per source (UniProt release, AlphaFold DB version, gnomAD dataset, MaveDB URN, ...) with version, retrieval date and URL. The same sources and date head every CSV (`ufv_csv`, `ufv_traj_csv`) as line 1, a `# ` comment |
| `ufv_state save <file.json>` / `load <file.json or link>` / `url` | The shareable view state (schema v1, `doc/state-schema.md`; the same one the browser extension's "Copy link to this view" uses). `save` writes the current view (structure, colouring, layers, variant query, focused residue, Nearby, pocket q and constraint basis, pLDDT fade, MaveDB set) as canonical JSON; `load` fetches the accession and structure and applies it (a pasted link works too); `url` prints the UniProt link that opens the same view in the browser. A bad file names the bad key |
| `ufv_clinvar <residue>` | ClinVar link-outs and on-demand details for the variants at that residue: per RCV its ClinVar link, review status with stars, last-evaluated date and condition (asks NCBI, sending the accession, only when run) |
| `ufv_mavedb list` / `load <urn>` / `clear` | MaveDB deep mutational scanning: list the gene's score sets (title, URN, variants, licence), colour residues by the per-position median score (offset chosen by wild-type agreement, refused below 95%), add the `dms_<urn>` CSV column. Sends the gene symbol / URN to api.mavedb.org. In VMD the ramp is shown in the nearest of the plugin's 32 palette colours (quantised; hex and CSV are exact) |
| `ufv_confidence on\|off [thr]` | Fade annotation markers on low-pLDDT residues (translucent spheres in PyMOL and VMD; faded colour/size in the extension). Default: on, pLDDT < 70, for AlphaFold / predicted models only; experimental structures never fade. On a user structure or an MD trajectory (source not AlphaFold) nothing fades until you run `ufv_confidence on`, which then treats it as predicted (its B-factor column is read as pLDDT). `on 50` sets the threshold (it persists until changed), `off` disables. The search box also takes `plddt:<70` / `plddt:>=70` (also `<N`, `>=N`); rows without pLDDT (experimental) never match |
| `ufv_pae [obj]` | PAE plot of an AlphaFold model (canonical models with a PAE file): a fixed-size window (PyMOL Qt dialog / VMD Tk photo, same PNG from core `pae_png`, viridis, dark = confident) of the predicted aligned error; clicking cell (i, j) selects residues i and j (PyMOL selection `ufv_pae_pair`; VMD macro + representation `ufv_pae_pair`) without moving the camera. Without a GUI the PNG is written to a temp file (`ufv_pae obj, 420, path.png` / `ufv_pae mol 420 path.png`). Residue-report rows (PTMs / pathogenic variants within the proximity radii, Nearby) whose PAE with the reported residue exceeds 15 A get a `?` |
| `ufv_pae_domains [cutoff [, obj]]` | Colour the cartoon by domains predicted from the AlphaFold PAE (canonical AlphaFold models with a PAE file; the extension's colour menu has the same mode, "Predicted domains (PAE)"). Exact average-linkage clustering of the symmetrised PAE, stopped when the closest pair of clusters has mean PAE above `cutoff` (default 5 A); clusters of at least 10 residues are domains 1, 2, ... (palette colours), everything else is grey (unassigned). Prints each domain's residue ranges next to the overlapping UniProt domain-like features (Domain, Repeat, Zinc finger, DNA binding, Coiled coil). Proteins over 1500 residues are clustered in 2-residue windows (the legend says so). Same labels in all three front ends (nearest-neighbour-chain algorithm, float64; `tests/py/test_pae_domains.py`). PyMOL runs it in a background thread. |
| `ufv_am_heatmap [obj [, size [, path]]]` | AlphaMissense map of the protein (annotations must be loaded): 20 amino acids (rows, `ACDEFGHIKLMNPQRSTVWY`) x residues, blue = likely benign (<= 0.34), red = likely pathogenic (> 0.564), grey = ambiguous in between, observed variants outlined in their consequence colour. A fixed-size window (PyMOL Qt dialog / VMD Tk photo; horizontal scroll for long proteins; same PNG from core `am_heatmap_png`, `size` = pixels per residue column, default 4, residues beyond 2500 are not drawn and a note says so) - clicking a cell focuses that residue (a view action) and marks the substitution in the residue report's prediction table. The extension has the same map in its Download menu ("AlphaMissense map"). Headless: the PNG is written to `path` or a temporary file. |
| `ufv_ligand_identity 50` | AlphaFill: show transplants with ≥ 50 % donor identity (presets 25–70) |
| `ufv_hotspot_pred on\|off [, obj]` | Hotspot cases: by default only variants with a clinical (likely) pathogenic call; `on` also counts variants with only a computational "predicted deleterious" call (the panel's *+ predicted* tick, shown with Hotspots colouring; the extension's *Include predicted deleterious* switch). Recolours objects showing hotspots; no argument prints the setting. Saved in the share state (`hotspotPred`) |
| `ufv_pocket_basis burial\|raw [, obj]` | Constraint basis of the constraint-pocket overlay (`ufv_pockets`). *Burial-adjusted* (`burial`, default): constrained sites not explained by burial, e.g. exposed functional sites. *Raw AlphaMissense* (`raw`): constrained clusters including the buried core, which favours buried catalytic sites. Case-insensitive; other values are refused. Recolours objects showing the pockets (each basis is computed once, then cached; q still recolours without recomputing); no argument prints the setting. Also `ufv_pockets obj, uid, q, raw` / `ufv_pocket_q 0.2, obj, uid, raw` (PyMOL), `ufv_pockets ?molid? ?q? ?basis?` / `ufv_pocket_q ?q? ?molid? ?basis?` (VMD). The panels have a *Burial-adjusted / Raw AlphaMissense* drop-down next to the q box, the extension one under its sensitivity slider. Saved in the share state (`pocketBasis`, only when `raw`) |
| `ufv_save_bfactor out.pdb, obj, hotspots` | PDB with an analysis in the B-factor column (`alphamissense`, `hotspots`, `hubs`, `burden`, `pocket`, `plddt`, `selected`) |
| `ufv_select` | PyMOL selection of the residues shown in 3D |
| `ufv_show_annotations obj, variants, search=pathogenic` | Tick annotation rows from a script (`all`, row ids, or `search=`; add `add` to keep existing ticks) |
| `ufv_reset_annotations` | Untick every annotation in every category (the panel's ↺) |
| `ufv_load_annotations my.csv` | Your own residue annotations (CSV / TSV: position, label, value, color, note — the extension's format) as the *Custom* category; the panel's **+**. `ufv_unload_annotations` removes them |
| `ufv_align` | Superpose every loaded structure of the protein on the first one, fitted on Cα atoms matched by UniProt position (falls back to sequence alignment below 10 shared residues) |

The residue report adds CADD to the per-substitution predictor table, one block per ProtVar
pocket, PDBe-KB experimental binding, analysis flags (● hotspot / burden / hub / pocket, once
computed) and the Nearby list. The ligand panel shows molecular weight, H-bond donors/acceptors,
PubChem / DrugBank / 2D-3D similarity / ChEMBL links, the pocket's mean pLDDT or B-factor,
functional sites, residue character and the closest-contact clash band (AlphaFill: donor identity
and clash score). The CSV's `nearby_ligands` column lists ligands within 5 Å of each residue.

## Sequence strip (PyMOL and VMD)

The panel's Sequence section sits below Structures, one track per chain in a fixed-height box
that scrolls. Each letter's background is that residue's current 3D colour, read back from what
the viewer shows (white or dark text by contrast).

| Mark | Meaning |
|---|---|
| red bar above | variant |
| orange bar below | PTM |
| bold box | shown in 3D |
| purple outline | nearby |
| thick outline | selected |
| faded letter | low confidence (faded in 3D, see `ufv_confidence`) |
| pale grey | not in the structure (not clickable) |

Click a letter for the residue report and to focus that chain's residue; this is the only camera
move. There is no hover. With no structure loaded the sequence is grey and a click gives the
report only. In PyMOL a `color` typed in the console reaches the strip at the next panel or layer
action (PyMOL has no colour-change callback).

VMD `ufv_bfactor` colours with the extension gradient #313695, #f7f7f7, #d73027 over B 0 to 100
(clamped; above 100 is full red) using a borrowed colour scale, restored when the colouring is
removed. Without the plugin backend it falls back to VMD's BWR scale. Changing VMD's colour-scale
midpoint, min or max while it is on restores plain BWR; re-apply `ufv_bfactor`.

## Search facets, share links and complexes

The search box of the annotation list (and `ufv_show_annotations ... search=`, `FeatureViewer.filter`) takes free text plus `facet:value` terms; `+` separates several values of one facet, and terms combine with AND. Facets: `cons:` `src:` `dis:` `cat:` `pos:` `af:` `sub:` `cv:` `plddt:` `dms:`.

| Facet | Values |
|---|---|
| `cons:` | `pathogenic`, `deleterious`, `benign`, `uncertain` |
| `src:` | `uniprot`, `clinvar`, `cancer`, `population`, `other` |
| `af:` | `absent`, `ultrarare`, `rare`, `common` |
| `sub:` | `stop`, `gpc`, `charge`, `hydrophobicity`, `conservative`, `complex` |
| `cv:` | ClinVar review stars `4`, `3`, `2`, `1`, `0`, or `none` (not in ClinVar); `cv:2+` = at least 2 stars (official ClinVar scale) |
| `plddt:` | `plddt:<70`, `<=`, `>`, `>=` with a number; residues of AlphaFold / predicted models only (experimental structures never match) |
| `dms:` | `dms:abnormal`, `dms:normal`, `dms:intermediate` (calibrated MaveDB sets only) or `dms:<N`, `<=N`, `>N`, `>=N` on the position's median score; needs an applied MaveDB score set (otherwise it matches nothing and says why) |

Share links: `ufv_state url` (and the extension's "Copy link to this view") encode structure, colouring, layers, focused residue and the variant filters (`cons:`, `src:`, `dis:`, `cv:`, `plddt:`, `dms:`, `pos:` runs). If the shown variants cannot be reproduced exactly by a filter of at most 200 characters, a note says so and the link shows all variants. All front ends read each other's links.

Predicted complexes: ProtVar's predicted protein-protein complexes are listed in `ufv_structures` and loaded with `ufv_load_structure` like any other structure (up to five positions are queried automatically; partner genes are looked up at rest.uniprot.org).

Notebook limits: the Jupyter widget shows only the canonical AlphaFold model (no PDB entries, complexes, AlphaFold fragments or isoforms). Colours: `default`, `plddt` and the variant profiles `consequence`, `disease`, `provenance`, `frequency`, `clinvar`, `substitution`. It refuses (raises ValueError) any other colour and any `plddt:` or `dms:` filter term, because the widget has no pLDDT map or MaveDB layer; `from_state` warns and drops them.

## Install options

- pip from a local checkout (Python >= 3.9): `pip install ./plugins` (extra `[numpy]`); gives `ufv_core` plus `ufv3d --version`, `ufv3d annotate <UniProt> --csv out.csv` (the structure-independent residue CSV, same as VMD `ufv_csv`: no hotspot / hub / pocket / proximity / ligand-contact columns, which need coordinates; line 1 is the provenance header) and `ufv3d serve` (the VMD backend loop). Future: `pip install ufv3d` from PyPI.
- Jupyter: `pip install "./plugins[notebook]"` (adds anywidget) gives `from ufv3d_widget import FeatureViewer`: `v = FeatureViewer("P04637"); v.filter("cv:2+"); v.show("variants"); v.color("clinvar"); v.focus(175); v.to_state()` (schema v1; `FeatureViewer.from_state(dict_or_ufv_state_file)`). Only the canonical AlphaFold model is supported (PDB entries, ProtVar complexes, AlphaFold fragments F2+ and isoform states raise ValueError: no UniProt numbering map in the widget). Example: `examples/notebook/P04637.ipynb`.
- PyMOL: Plugin Manager, Install from URL, with the `pymol-plugin-v<version>.zip` GitHub release asset.
- VMD: installer unchanged.

## Residue numbering

Loaded residue numbers rarely equal UniProt positions. Pick one (panel → *Numbering*, or
`ufv_map` / `ufv_chain`):

- **Identity** — `resi == UniProt position` (AlphaFold / UniProt-numbered models).
- **SIFTS** — map through PDBe/SIFTS for a PDB id (handles gaps and author numbering).
- **Manual** — anchor each chain by hand; ideal for trajectories with custom numbering.

If SIFTS has no residue mapping for an entry, only the chains whose author-numbered sequence
matches the UniProt entry are mapped (with the offset found); otherwise nothing is projected and
a warning tells you to set the numbering by hand.

## Trajectories (MD, NMR ensembles)

Load a multi-state object (`load top.pdb, traj` + `load_traj run.dcd, traj`, or a multi-model
PDB), map it (`ufv_map traj, P35498, identity` / `ufv_chainmap …`) and use the layers as usual:
they follow every frame, and focus / Nearby / the report use the frame shown. Hotspots, hubs and
pockets are computed on the current frame and cached per frame (`ufv_traj_tiers traj, pockets, 250`).
For big trajectories the plugin switches PyMOL to `defer_builds_mode 3` once, so recolouring stays
fast (revert with `set defer_builds_mode, 0`).

**Periodic boundaries:** make molecules whole and centred before loading (`gmx trjconv -pbc mol -center`,
VMD `pbc unwrap`, MDAnalysis `transformations.unwrap`). Every analysis checks the window for bonded
Cα pairs more than 6 Å apart. That is a molecule split across the box, and the result then starts
with a WARNING, because its RMSD, RMSF, distances and contacts are not meaningful.

| Command | What it does |
|---|---|
| `ufv_traj_frames 1, 0, 5, 0` | analysis window: start, stop (0 = last), stride, reference (0 = first) |
| `ufv_traj_rmsf` | Cα RMSD per frame + per-residue RMSF; cartoon blue → red; mean RMSF of PTM / pathogenic / site / pocket / hotspot residues vs the rest |
| `ufv_traj_dist traj, auto` | distance time series: `120~245` (Cα), `120~lig:ATP` (closest atoms), `10+12+15~200` (centroids); `auto` = PTM ↔ nearest pathogenic variant + ligand ↔ lining; pairs changing > 2 Å flagged and drawn in ONE measurement object |
| `ufv_traj_pockets traj, auto` | pocket size / Rg / buriedness per frame, opening–closing events, lining persistence (constraint-pocket clusters, ProtVar pockets, ligand pockets, or `120+124+156`) |
| `ufv_traj_contacts traj, ligand` / `partner` | contact occupancy (heavy atoms ≤ 4.5 Å) per residue, cartoon coloured by occupancy |
| `ufv_traj_annot` / `ufv_traj_nearby traj, 1378` | annotated residues' ligand / partner contact occupancy; Nearby occupancy: one row per neighbouring residue / ligand of the residue (fraction of frames within the Nearby distance), cartoon coloured by occupancy |
| `ufv_traj_ions exclude` / `include` | bulk counterions (Na⁺, K⁺, Cl⁻ …: NA, SOD, K, POT, CL, CLA, …) in the ligand analyses; default exclude. Structural metals (Zn, Mg, Ca, Fe) always count as ligands |
| `ufv_traj_csv prefix` / `ufv_save_bfactor out.pdb, traj, rmsf` | per-frame + per-residue CSV; RMSF / `ligocc` / `partnerocc` in the B-factor column |

The panel's *Trajectory* box (shown for multi-state objects) runs the same analyses off the UI
thread, plots them (click or drag on the plot to jump to a frame; a red cursor follows the frame)
and lists residues / pairs / pockets (click a row to focus it or draw that distance). Timings for
500 frames of a 16 k-atom model: RMSF 0.7 s, distances 0.1 s + drawing, pockets 0.3 s, Nearby
occupancy 0.5 s.

## CSV provenance line

Exported CSVs start with one `# 3D Feature Viewer ...` provenance line (version, protein, each data source whose data is in the file with its version, or with `(no version; retrieved <date>)` when the source publishes none, and the latest retrieval date) before the column header. Example: `# 3D Feature Viewer 2.3.4 | P04637 | UniProt 2026_04 | EBI variation (no version; retrieved 2026-12-05) | AlphaFold DB v6 | AlphaMissense (no version; retrieved 2026-12-05) | retrieved 2026-12-05`. The provenance line is always exactly one line, so skip it by count: `pandas.read_csv(path, skiprows=1)` or R `read.csv(path, skip=1)`. Avoid `comment='#'` / `comment.char='#'`: they also cut a row at any `#` inside a text cell.

## Cache

Annotation and metadata downloads, structure files (≤ 64 MB each) and ProtVar scores are cached in
`~/.ufv_cache` for 7 days, which makes reloads 5–12× faster; delete the folder any time to free the
disk space (override the folder
with `UFV_CACHE_DIR`, the lifetime with `UFV_CACHE_TTL_DAYS`, or disable it with
`UFV_NO_CACHE=1`). `ufv_fetch <uid>` always downloads a fresh copy. When the network fails, an
expired cached copy is used instead of nothing; `UFV_OFFLINE=1` never touches the network (cache and a
loaded data bundle only). gnomAD, ClinVar, MaveDB and ProtVar interaction / complex requests are not
disk-cached: offline they are available only from a data bundle (`ufv_data`, below).

**Unreachable sources.** Every request has a timeout (60 s; ClinVar 15 s, ProtVar 20 s). A source that times
out, cannot be reached or answers HTTP 5xx / 429 is named, with the reason, in the console and the panel status,
e.g. `could not reach EBI variation (timed out) - those layers are missing, not empty`; an HTTP 404 is an answer
("no such entry"), not a failure. An annotation set with a missing source is fetched again by the next command
that needs it (after 60 s), and an incomplete structure list is not kept, so one network hiccup does not stay
for the session. If no structure source answers, the message says so instead of "no structures".

## Data bundles (`ufv_data`)

`ufv_data save [file [, uniprot]]` writes every response fetched for the protein in this session (UniProt, EBI,
AlphaFold DB, AlphaMissense, structure files, PDBe/SIFTS, RCSB, 3D-Beacons, AlphaFill, ProtVar incl. complexes,
gnomAD, ClinVar, MaveDB, PDBe-KB, Open Targets, PubChem), each with its download date, plus the provenance table
and the save time, to one gzip JSON file (default `ufv_<UID>_<date>.ufvdata`). `ufv_data load file [, offline]`
answers every recorded request from that file (before the network and the disk cache), restores the provenance
with the original download dates (so CSV headers made later show when the data was really fetched) and fetches
the protein again from it; with `offline` nothing else is fetched and a request that is not in the file is named
`not in bundle`. `ufv_data info file` summarises a file; `ufv_data unload` returns to the network. The panels show
`Data from <file> (saved <time>)` while a bundle is loaded. Bundles are plain data (JSON + base64), validated on
load and never executed; the same files work in PyMOL and VMD (VMD: `ufv_data save ?file? ?uid?`,
`ufv_data load file ?offline?`).

## Commands (PyMOL and VMD)

Both plugins have the same command names, and they give the same numbers. The backend
(`ufv_core.py`) is shared. The suites check parity for groups, tiers, CSV, B-factor PDBs and
trajectory series.

The argument syntax differs. PyMOL takes comma-separated arguments with the object first
(`ufv_ptms myobj, P35498`). VMD takes Tcl words, and the molecule id is optional: it defaults to
the current molecule, which is the last one loaded or the one chosen with `ufv_use`.

| Group | Commands |
|---|---|
| Data, loading | `ufv_fetch` `ufv_structures` `ufv_load` `ufv_use` `ufv_align` `ufv_info` (VMD also `ufv_load_structure <key>`) |
| Numbering | `ufv_map` `ufv_chain` `ufv_chainmap` `ufv_custom` `ufv_chimera` |
| Marker layers | `ufv_load_annotations` `ufv_unload_annotations` `ufv_ptms` `ufv_variants` `ufv_diseases` `ufv_sites` `ufv_mutagenesis` `ufv_ligands` `ufv_ligands_hide` `ufv_partners` `ufv_partner_layers` `ufv_pdbekb` `ufv_prox` `ufv_hide` `ufv_select` `ufv_clear` (VMD also `ufv_show`, `ufv_layers`) |
| Cartoon colourings | `ufv_domains` `ufv_topology` `ufv_alphamissense` `ufv_plddt` `ufv_bfactor` `ufv_burden` `ufv_hotspots` `ufv_hotspot_pred` `ufv_contacthubs` `ufv_pockets` `ufv_pocket_q` `ufv_pocket_basis` `ufv_pockets_all` (VMD also `ufv_cartoon plain`) |
| Residue, ligand | `ufv_report` `ufv_focus` `ufv_resetview` `ufv_nearby` `ufv_ligand_focus` `ufv_show_pocket` `ufv_motif_search` `ufv_binding` `ufv_tractability` `ufv_ligand_identity` (VMD also `ufv_residue`, `ufv_ligand_info`, `ufv_open_uniprot`) |
| Export | `ufv_csv` `ufv_save_bfactor` |
| Trajectory | `ufv_traj` `ufv_traj_frames` `ufv_traj_rmsf` `ufv_traj_dist` `ufv_traj_pockets` `ufv_traj_contacts` `ufv_traj_annot` `ufv_traj_nearby` `ufv_traj_tiers` `ufv_traj_csv` (VMD also `ufv_traj_bfactor`, `ufv_traj_show`, `ufv_traj_engine`, `ufv_traj_cancel`, `ufv_traj_gui`) |
| Panel, backend | `ufv_gui` (VMD also `ufv_python`, `ufv_core`, `ufv_backend`) |

### Annotations in VMD

- **Layers.** Each annotation is a layer (`ufv_ptms`, `ufv_variants`, and so on). `ufv_hide` and
  `ufv_show` toggle a layer instantly.
- **Cartoon colourings** are exclusive, and switching between them is instant. `ufv_cartoon plain`
  removes them.
- **`ufv_clear`** removes only the plugin's representations.
- **Text size on scaled Windows displays.** VMD 2's Tk assumes 96 dpi, so on a 150 % display the panel text
  was two-thirds of the normal Windows size. Since 2.3.2 the panel sets Tk's scaling from the Windows display
  DPI (VMD 2 only; VMD 1.9.x is enlarged by Windows itself), and a panel size saved by an earlier version is
  enlarged to match. `UFV_TK_SCALING=<pixels per point>` (for example `2.0` at 150 %) sets the scaling yourself;
  `UFV_TK_SCALING=off` keeps Tk's own value.
- **Your own files.** To annotate a molecule you loaded yourself, use `ufv_use <molid> <uid>`. If
  the file is a local copy (or an MD topology) of a listed structure, add its key, for example
  `ufv_use 0 P35498 AF-P35498`. That structure's entry then applies, including the AlphaFold PAE
  gate for constraint pockets and the motif search.
- **Colours.** The plugin defines VMD colour ids 17-32 once and maps other colours to the nearest
  defined one.

### Trajectories in VMD

Load a topology and its frames (`mol new top.pdb` + `mol addfile run.dcd waitfor all`), run
`ufv_use <molid> <uid> ?key?`, then use the commands above. The analyses match the PyMOL plugin's
definitions and numbers:

- `ufv_traj_frames 0 end 5 first`: sets the window (start, stop, stride, reference). Frames are
  0-based.
- `ufv_traj_rmsf`, `ufv_traj_dist auto`, `ufv_traj_pockets auto`, `ufv_traj_contacts ligand|partner`,
  `ufv_traj_annot`, `ufv_traj_nearby 1378`: the analyses.
- `ufv_traj_tiers pockets 250`: hotspots, hubs or constraint pockets on one frame, cached per frame.
- `ufv_traj_csv <prefix>` and `ufv_traj_bfactor out.pdb rmsf`: export.

Analyses run as background jobs, so VMD stays responsive, and `ufv_traj_cancel` stops one.
`ufv_traj_engine auto|native|backend` chooses the engine. `native` uses VMD's `measure`; `backend`
uses the shared numpy code. `auto` picks the faster engine for each analysis.

Per-frame values are written to the `user` field. RMSF and occupancy colour the cartoon, and
distance pairs are drawn as labels that follow the frames. The panel's *Trajectory* section
(or `ufv_traj_gui`) appears for multi-frame molecules. It plots the series (click to jump to a
frame) and lists residues, pairs and pockets.

Timings for 500 frames of a 16 k-atom model:

| Analysis | Time |
|---|---|
| RMSF | 0.25 s |
| Distances | 0.04-0.07 s |
| Pockets | 0.2-0.3 s |
| Nearby occupancy | 0.34 s |

---

`ufv_core.py` also works on its own:

- **Request server.** `python ufv_core.py --serve` reads JSON lines (`{"id", "op", "args"}`) and
  replies with `{"id", "ok", "result"}`. The VMD plugin uses it.
- **One-shot CLI.** For example `--emit-tcl <uid>`, `--structures`, `--residue`, `--csv` and
  `--download <uid>`.

It runs with any Python >= 3.8 and never imports PyMOL. This is the standalone `ufv_core.py` that the VMD plugin runs. The pip package `ufv3d` (CLI and Jupyter widget) requires Python >= 3.9.
