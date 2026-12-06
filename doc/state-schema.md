# Shareable view state, schema v1

One state describes a view of one UniProt entry. The browser extension ("Copy link to this view" in the Download menu), the PyMOL plugin and the VMD plugin (`ufv_state save | load | url`) read and write the same schema, so a view made in one program opens in the others. Definitions: `share.js` (`UFVShare`) and `plugins/ufv_core.py` (`state_validate`, `state_encode`, `state_decode`, `state_url`); `tests/parity/check_parity.py` checks that both produce byte-identical payloads.

## Fields

| Key | Type | Meaning |
|---|---|---|
| `v` | `1` | Schema version. Anything else is refused (`UnsupportedStateVersion`). Required. |
| `acc` | string | UniProt accession (`P04637`, `A0A024R161`). Required. |
| `isoform` | string or `null` | `<acc>-<n>` of the same entry when an isoform model is shown. |
| `structure` | object | `{source, id, chains?}`. `source` is `AlphaFold`, `PDB` or `ProtVar-complex`. `id`: `AF-<acc or isoform>` for AlphaFold, the 4-character entry id for PDB, the model id for a ProtVar complex. `chains`: optional list of chain ids (PDB). Default: `{source: "AlphaFold", id: "AF-<acc>"}`. |
| `color` | string | One primary colouring: a cartoon mode (`plddt`, `bfactor`, `topology`, `hotspots`, `distantContacts`, `alphaMissense`, `residueBurden`, `prism`, `dms`, `paeDomains` = AlphaFold PAE-derived predicted domains) or, when the cartoon is not coloured, a variant colour profile (`consequence`, `disease`, `provenance`, `frequency` = gnomAD allele frequency bin, `clinvar` = ClinVar review stars, `substitution`). `default` = plain. |
| `layers` | list | Annotation categories drawn: `ptm`, `var`, `site`, `mutag`, `dom`, `lig`, `prt`, `kb`. Stored in that order, no duplicates. |
| `query` | string | The search text filtering the variant rows, e.g. `cv:2+ plddt:<70` (facets `af:`, `sub:`, `cv:`, `plddt:`; PyMOL / VMD also accept `cons:`, `src:`, `dis:`, positions). The browser maps `af:`, `sub:`, `cv:` and `plddt:` to its checkbox filters and lists the other terms in a note. |
| `focus` | integer or `null` | UniProt position of the focused residue (1..100000). |
| `nearby` | number | Nearby radius in Angstrom, 3..15 (default 5). |
| `pocketQ` | number | Constraint-pocket sensitivity (FDR q), 0.01..0.40 (default 0.10). |
| `confidenceFade` | number or `false` | pLDDT fade: the threshold (0..100, default 70), or `false` = off. Applies to AlphaFold models only. |
| `mavedb` | string or `null` | MaveDB score-set URN (`urn:mavedb:00000068-b-1`) loaded as a DMS layer. |
| `hotspotPred` | boolean | Optional (added in 2.3.1). `true` = the hotspot analysis also counts variants with only a computational "predicted deleterious" call; by default it counts clinical (likely) pathogenic variants only. Written only when `true`, so links made before 2.3.1 keep their exact text. |
| `pocketBasis` | string | Optional. Constraint basis of the constraint-pocket overlay: `burial` (default; Burial-adjusted: constrained sites not explained by burial) or `raw` (Raw AlphaMissense: constrained clusters including the buried core). Any other value is refused. Written only when `raw`, so older links keep their exact text and load as `burial`. |

Missing keys take the defaults above; `null` for a key that is not nullable counts as missing. Numbers are rounded to 4 decimals and whole numbers are written without a decimal point, so both languages print the same text.

## Canonical form and link

Canonical JSON: keys sorted, no whitespace, UTF-8. Payload: base64url of that text, no padding, prefixed `ufv=`. Link: `https://www.uniprot.org/uniprotkb/<acc>/entry#ufv=<payload>`. `ufv_state save` writes the canonical JSON (plus a newline) to a file.

## Untrusted input

A link or file may come from anyone. The decoder:

- refuses a payload longer than 8192 characters, and anything that is not base64url / UTF-8 / JSON;
- uses `JSON.parse` / `json.loads` only (no `eval`); NaN and Infinity are rejected;
- type-checks every key and bounds numbers; accession, isoform, structure id, chain ids and URN must match their patterns; strings are length-capped (query 200, printable ASCII only);
- ignores unknown keys, and drops unknown layer or colour names with a console / printed note;
- never inserts decoded text into the page as HTML (the browser shows notes with `textContent`);
- names the bad key in the error (`invalid state: 'focus' must be an integer 1..100000`).

## Applying a state

- Browser: only on a UniProtKB entry page. A link made for another accession is refused with "this link is for `<acc>`". Applying does not move the camera, except that `focus` focuses the residue (a view action).
- PyMOL / VMD: `ufv_state load <file | link>` fetches the accession and the structure, then applies fade, Nearby, pocket q, the MaveDB layer, the colouring, the layers with the query, and finally the focus. `ufv_state url` prints the link.
- `structure.source = ProtVar-complex` is accepted; its `id` is the complex key `protvar:<accA>-<accB>`. Opening one downloads the predicted complex from ProtVar (identity numbering on both chains). A complex that is no longer listed gives the note "structure <id> is not available".
- Layers the browser cannot show together (it has one layer window at a time) are noted, and the first by priority `var`, `ptm`, `site`, `dom` is opened.
