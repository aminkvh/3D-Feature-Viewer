"""3D Feature Viewer as a Jupyter widget (pip install "ufv3d[notebook]").

    from ufv3d_widget import FeatureViewer
    v = FeatureViewer("P04637")
    v.filter("cv:2+")          # the same search / facet engine as the PyMOL panel and VMD search
    v.show("variants")         # layers: ptm, var, site, mutag, dom
    v.color("clinvar")         # a shareable-state colour name
    v.focus(175)
    v.to_state()               # schema v1 dict (doc/state-schema.md); FeatureViewer.from_state(d_or_file)

All logic lives in plain Python (_Core); the anywidget class is a thin shell that adds the synced traits `state`
(the schema-v1 dict) and `layers` ([{tag, color, positions}]) and the ESM front end ufv3d_widget.js (Mol* from
jsDelivr). Without anywidget the same class works as a plain object (no display)."""
import os
import re

import ufv_core as core
from ufv_core import fetch_annotations          # module attribute: tests replace it with a fixture loader

MOLSTAR_VERSION = "5.10.1"                      # = lib/molstar.js (PLUGIN_VERSION); pinned in ufv3d_widget.js too
JS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ufv3d_widget.js")
WIDGET_LAYERS = ("ptm", "var", "site", "mutag", "dom")      # the shareable-state layers drawn from annotations


def _layer_key(name):
    key = core.ann_category(name)
    if key not in WIDGET_LAYERS:
        raise ValueError("unknown layer %r (use one of: %s)" % (name, ", ".join(WIDGET_LAYERS)))
    return key


def _structure_dict(structure, acc):
    if structure is None:
        return {"source": "AlphaFold", "id": "AF-" + acc}
    if isinstance(structure, dict):
        return dict(structure)
    s = str(structure).strip()
    return {"source": "AlphaFold", "id": s} if s.upper().startswith("AF-") else {"source": "PDB", "id": s.upper()}


def _require_canonical(st, acc):
    """Annotation positions are UniProt numbers; they match label_seq_id only on the canonical AlphaFold model
    (AF-<acc>[-F1]). PDB entries, ProtVar complexes and AlphaFold fragments F2+ are refused (no SIFTS mapping here)."""
    if st.get("source") != "AlphaFold" or not re.fullmatch(r"AF-%s(-F1)?" % re.escape(acc), str(st.get("id") or ""), re.I):
        raise ValueError("the notebook widget supports only the canonical AlphaFold model of %s (AF-%s); structure %s %s "
                         "is not supported because residue numbering would not match UniProt (no SIFTS mapping in the widget)"
                         % (acc, acc, st.get("source"), st.get("id")))
    return st


class _Core(object):
    """Annotation loading, filter, layers and state round-trip (no anywidget needed)."""

    def __init__(self, uid, structure=None, annotations=None, **kw):
        super(_Core, self).__init__(**kw)
        acc = str(uid).strip().upper()
        self._acc = acc
        self._structure = _require_canonical(_structure_dict(structure, acc), acc)
        self._ann = annotations if annotations is not None else fetch_annotations(acc)
        self._shown, self._query, self._color, self._focus = [], "", "default", None
        self._chains = None
        self._refresh()

    # -- state / layers ---------------------------------------------------------------------------
    def _raw_state(self):
        st = dict(self._structure)
        if self._chains:
            st["chains"] = list(self._chains)
        return {"v": core.STATE_VERSION, "acc": self._acc, "isoform": None, "structure": st, "color": self._color,
                "layers": [k for k in core.STATE_LAYERS if k in self._shown], "query": self._query, "focus": self._focus}

    def to_state(self):
        """The view as a shareable-state schema-v1 dict (validated)."""
        return core.state_validate(self._raw_state(), lambda m: None)

    def _compute_layers(self):
        ann = self._ann
        profile = self._color if self._color in core.STATE_VARIANT_PROFILES else "consequence"
        out = []
        for key in core.STATE_LAYERS:
            if key not in self._shown:
                continue
            rows = core.ann_rows(ann, key)
            keep = set(core.ann_search(rows, self._query)) if self._query else None
            if key == "var":
                vs = [v for i, v in enumerate(ann.get("variants") or []) if keep is None or "var:%d" % i in keep]
                groups = core.ann_variant_groups(ann, vs, profile)
            else:
                groups = {}
                for r in rows:
                    if keep is None or r["id"] in keep:
                        groups.setdefault(r.get("color") or core.UNCLASSIFIED_COLOR, set()).update(r["pts"])
            for color in sorted(groups):
                out.append({"tag": key, "color": color, "positions": sorted(groups[color])})
        return out

    def _refresh(self):
        layers, state = self._compute_layers(), self.to_state()
        self.layers = layers                     # plain attributes, or synced traits on the anywidget class
        self.state = state

    # -- user API ---------------------------------------------------------------------------------
    def _set(self, **changes):
        """Apply changes, validate the resulting state, roll back on error, then refresh."""
        old = dict(shown=self._shown, query=self._query, color=self._color, focus=self._focus)
        for k, v in changes.items():
            setattr(self, "_" + k, v)
        try:
            self.to_state()
        except ValueError:
            for k, v in old.items():
                setattr(self, "_" + k, v)
            raise
        self._refresh()
        return self

    def show(self, layer):
        key = _layer_key(layer)
        return self._set(shown=self._shown + [key] if key not in self._shown else self._shown)

    def hide(self, layer):
        key = _layer_key(layer)
        return self._set(shown=[k for k in self._shown if k != key])

    def color(self, mode):
        """A shareable-state colour name (plddt, clinvar, consequence, dms, ...)."""
        if mode not in core.STATE_COLOURS:
            raise ValueError("unknown colour %r (use one of: %s)" % (mode, ", ".join(core.STATE_COLOURS)))
        return self._set(color=mode)

    def focus(self, pos=None):
        """Centre the view on a UniProt residue (None clears it)."""
        if pos is not None:
            n = len((self._ann or {}).get("sequence") or "") or core.STATE_FOCUS_MAX
            if isinstance(pos, bool) or not isinstance(pos, int) or not 1 <= pos <= n:
                raise ValueError("focus must be an integer 1..%d" % n)
        return self._set(focus=pos)

    def filter(self, query=""):
        """Variant / annotation search query (facets af: sub: cv: cons: src: dis: plddt: ...); '' clears it."""
        return self._set(query=(query or "").strip())

    @classmethod
    def from_state(cls, d, **kw):
        """A state dict, or the path of a file written by `ufv_state save`."""
        s = core.state_load_file(d) if isinstance(d, (str, os.PathLike)) else core.state_validate(d, lambda m: None)
        if s["isoform"] is not None:
            raise ValueError("the notebook widget does not support isoform views (%s): positions would be numbered against the canonical sequence" % s["isoform"])
        v = cls(s["acc"], structure=s["structure"], **kw)
        v._chains = s["structure"].get("chains")
        v._set(shown=list(s["layers"]), query=s["query"], color=s["color"], focus=s["focus"])
        return v


def _make_viewer_class():
    try:
        import anywidget
        import traitlets
    except ImportError:
        class FeatureViewer(_Core):
            """anywidget is not installed (pip install "ufv3d[notebook]"): same API, nothing is displayed."""
        return FeatureViewer, False

    class FeatureViewer(_Core, anywidget.AnyWidget):
        _esm = open(JS_PATH, encoding="utf-8").read() if os.path.isfile(JS_PATH) else None
        state = traitlets.Dict().tag(sync=True)
        layers = traitlets.List().tag(sync=True)

    if FeatureViewer._esm is None:
        raise ImportError("ufv3d_widget.js not found next to %s (reinstall ufv3d)" % __file__)
    return FeatureViewer, True


FeatureViewer, HAVE_ANYWIDGET = _make_viewer_class()
