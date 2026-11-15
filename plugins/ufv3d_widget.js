// 3D Feature Viewer Jupyter widget front end (anywidget ESM). Renders model.get("layers") on a structure with Mol*,
// the same way viewer-frame.js does in the extension: cartoon overpaint per colour group plus C-alpha spacefill
// spheres. Mol* is loaded from jsDelivr at the version bundled in the extension (lib/molstar.js, PLUGIN_VERSION).
const MOLSTAR_VERSION = "5.10.1";
const MOLSTAR_JS = "https://cdn.jsdelivr.net/npm/molstar@5.10.1/build/viewer/molstar.js";
const MOLSTAR_CSS = "https://cdn.jsdelivr.net/npm/molstar@5.10.1/build/viewer/molstar.css";
const GREY = 0xcfd8dc;

let loading = null;
function loadMolstar() {
  if (window.molstar && window.molstar.Viewer) return Promise.resolve(window.molstar);
  if (!loading) {
    loading = new Promise((resolve, reject) => {
      if (!document.querySelector('link[data-ufv-molstar]')) {
        const css = document.createElement("link");
        css.rel = "stylesheet"; css.href = MOLSTAR_CSS; css.setAttribute("data-ufv-molstar", "1");
        document.head.appendChild(css);
      }
      const s = document.createElement("script");
      s.src = MOLSTAR_JS;
      s.onload = () => (window.molstar && window.molstar.Viewer) ? resolve(window.molstar) : reject(new Error("Mol* did not load"));
      s.onerror = () => { loading = null; reject(new Error("could not load " + MOLSTAR_JS)); };
      document.head.appendChild(s);
    });
  }
  return loading;
}

async function structureUrl(st, acc0) {
  // Only the canonical AlphaFold model: its label_seq_id equals the UniProt position (PDB entries and AF fragments F2+ do not).
  if (st.source !== "AlphaFold" || !/^AF-[A-Z0-9]+(-F1)?$/i.test(st.id) || (acc0 && st.id.toUpperCase().indexOf("AF-" + acc0) !== 0)) {
    throw new Error("The notebook widget supports only the canonical AlphaFold model (AF-<accession>); " + st.source + " " + st.id + " would not match UniProt numbering.");
  }
  {
    const acc = st.id.replace(/^AF-/i, "").replace(/-F1$/i, "");
    const r = await fetch("https://alphafold.ebi.ac.uk/api/prediction/" + acc);
    if (!r.ok) throw new Error("AlphaFold DB has no model for " + acc);
    const j = await r.json();
    const e = j[0] || {};
    if (e.cifUrl) return { url: e.cifUrl, format: "mmcif" };
    if (e.pdbUrl) return { url: e.pdbUrl, format: "pdb" };
    throw new Error("AlphaFold DB returned no model file for " + acc);
  }
  throw new Error("structure source " + st.source + " is not supported in the notebook widget");
}

const hexInt = (c) => parseInt(String(c).replace("#", ""), 16);

async function render({ model, el }) {
  el.innerHTML = "";
  const box = document.createElement("div");
  box.style.cssText = "position:relative;width:100%;height:460px;";
  const msg = document.createElement("div");
  msg.style.cssText = "font:12px sans-serif;color:#555;padding:4px 0;";
  msg.textContent = "Loading Mol* " + MOLSTAR_VERSION + " ...";
  el.appendChild(msg);
  el.appendChild(box);

  let viewer, data = null, loadedId = null, lastFocus = null, markerRefs = [], overpaintRefs = [], busy = Promise.resolve();
  try {
    const ms = await loadMolstar();
    viewer = await ms.Viewer.create(box, {
      layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowSequence: false,
      layoutShowLog: false, layoutShowLeftPanel: false, viewportShowExpand: false, viewportShowSelectionMode: false,
      viewportShowAnimation: false, collapseLeftPanel: true,
    });
  } catch (e) { msg.textContent = String(e.message || e); return; }

  const L = window.molstar.lib;
  const plugin = viewer.plugin;

  function currentStructure() {
    const s = plugin.managers.structure.hierarchy.current.structures[0];
    return s ? s : null;
  }

  function bundleFor(residues, caOnly) {
    const Q = L.structure.Queries, SP = L.structure.StructureProperties, QC = L.structure.QueryContext;
    const set = new Set(residues);
    const q = Q.generators.atoms({
      entityTest: (ctx) => SP.entity.type(ctx.element) === "polymer",
      atomTest: (ctx) => !caOnly || SP.atom.label_atom_id(ctx.element) === "CA",
      residueTest: (ctx) => set.has(SP.residue.label_seq_id(ctx.element)),
    });
    return L.structure.StructureElement.Bundle.fromSelection(q(new QC(data)));
  }

  async function paint(layers, st) {
    const T = L.plugin.StateTransforms;
    const Q = L.structure.Queries, QC = L.structure.QueryContext;
    const struct = currentStructure();
    if (!struct || !data) return;
    const b = plugin.build();
    overpaintRefs.forEach((r) => { try { b.delete(r); } catch (_) {} });
    markerRefs.forEach((r) => { try { b.delete(r); } catch (_) {} });
    overpaintRefs = []; markerRefs = [];
    await b.commit();

    const wantBase = st.color !== "plddt";
    const all = L.structure.StructureElement.Bundle.fromSelection(Q.generators.all(new QC(data)));
    const ovLayers = (wantBase ? [{ bundle: all, color: GREY, clear: false }] : [])
      .concat(layers.map((g) => ({ bundle: bundleFor(g.positions, false), color: hexInt(g.color), clear: false })));
    const b2 = plugin.build();
    for (const comp of struct.components) {
      for (const rep of comp.representations) {
        const p = rep.cell.transform.params;
        if (!p || !p.type || p.type.name !== "cartoon") continue;
        const node = b2.to(rep.cell.transform.ref).apply(T.Representation.OverpaintStructureRepresentation3DFromBundle, { layers: ovLayers });
        overpaintRefs.push(node.ref);
      }
    }
    await b2.commit();

    const structRef = struct.cell.transform.ref;
    for (const g of layers) {
      const sel = await plugin.build().to(structRef)
        .apply(T.Model.StructureSelectionFromBundle, { bundle: bundleFor(g.positions, true), label: "ufv-" + g.tag }, { tags: "ufv-marker" })
        .commit();
      const rep = await plugin.builders.structure.representation.addRepresentation(sel, {
        type: "spacefill", color: "uniform", colorParams: { value: hexInt(g.color) }, size: "uniform", sizeParams: { value: 1.6 },
      });
      markerRefs.push(sel.ref);
      if (rep && rep.ref) markerRefs.push(rep.ref);
    }
  }

  function focusResidue(pos) {
    if (!pos || !data) return;
    try {
      const loci = L.structure.StructureElement.Bundle.toLoci(bundleFor([pos], true), data);
      plugin.managers.camera.focusLoci(loci);
    } catch (e) { /* the residue is not in this structure */ }
  }

  async function sync() {
    const st = model.get("state") || {};
    const layers = model.get("layers") || [];
    if (!st.structure) return;
    const id = st.structure.source + ":" + st.structure.id;
    if (id !== loadedId) {
      msg.textContent = "Loading " + st.structure.id + " ...";
      const { url, format } = await structureUrl(st.structure, st.acc);
      await plugin.clear();
      await viewer.loadStructureFromUrl(url, format, false);
      const struct = currentStructure();
      data = struct && struct.cell.obj ? struct.cell.obj.data : null;
      loadedId = id;
    }
    await paint(layers, st);
    msg.textContent = "";
    const f = st.focus == null ? null : st.focus;
    if (f !== lastFocus) { lastFocus = f; focusResidue(f); }   // the camera moves only when the focus itself changed
  }

  const run = () => { busy = busy.then(sync).catch((e) => { msg.textContent = String(e.message || e); }); };
  model.on("change:layers", run);
  model.on("change:state", run);
  run();
  return () => { try { plugin.dispose(); } catch (_) {} };
}

export { render };
export default { render };
