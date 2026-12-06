"""Checks that data.js, plugins/ufv_core.py and the VMD GUI agree on shared definitions.

Run: py -3.12 tests/parity/check_parity.py   (exit 0 = parity, 1 = drift report)
"""
import importlib.util
import json
import os
import re
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

# (path into dump_js.js output, name in ufv_core.py). Later tasks append here.
PARITY = [
    ("AF_CATEGORIES", "AF_COLORS"),
    ("SUBST_CATEGORIES", "SUBST_COLORS"),
    ("CLINVAR_CATEGORIES", "CV_COLORS"),
    ("GNOMAD_STATUS_TEXT", "GNOMAD_STATUS_TEXT"),
    ("GNOMAD_MIN_AGREEMENT", "GNOMAD_MIN_AGREEMENT"),
    ("PLDDT_FADE_DEFAULT", "PLDDT_FADE_DEFAULT"),
    ("PAE_UNCERTAIN_DEFAULT", "PAE_UNCERTAIN_DEFAULT"),
    ("PAE_RAMP", "PAE_RAMP"),
    ("PAE_RAMP_MAX", "PAE_RAMP_MAX"),
    ("PAE_DOMAIN_CUTOFF", "PAE_DOMAIN_CUTOFF"),             # PAE-derived predicted domains
    ("PAE_DOMAIN_MIN_SIZE", "PAE_DOMAIN_MIN_SIZE"),
    ("PAE_DOMAIN_WINDOW_THRESHOLD", "PAE_DOMAIN_WINDOW_THRESHOLD"),
    ("PAE_DOMAIN_WINDOW", "PAE_DOMAIN_WINDOW"),
    ("PAE_DOMAIN_NOTE", "PAE_DOMAIN_NOTE"),
    ("PAE_DOMAIN_PALETTE", "PAE_DOMAIN_PALETTE"),
    ("PAE_DOMAIN_UNASSIGNED", "PAE_DOMAIN_UNASSIGNED"),
    ("PAE_DOMAIN_LEGEND_TYPES", "PAE_DOMAIN_LEGEND_TYPES"),
    ("AM_BENIGN_MAX", "AM_BENIGN_MAX"),
    ("AM_PATH_MIN", "AM_PATH_MIN"),
    ("AM_HIGH_MIN", "AM_HIGH_MIN"),
    ("AM_BAND_COLORS", "AM_BAND_COLORS"),
    ("AM_ROWS", "AM_AAS"),
    ("AM_RAMP", "AM_RAMP"),
    ("AM_NAN_COLOR", "AM_NAN_COLOR"),
    ("AM_CELL_W", "AM_CELL_W"),             # plugin AlphaMissense PNG geometry (px per residue column / amino-acid row, max columns)
    ("AM_CELL_H", "AM_CELL_H"),
    ("AM_MAX_COLS", "AM_MAX_COLS"),
    ("DMS_RAMP", "DMS_RAMP"),
    ("DMS_MIN_AGREEMENT", "DMS_MIN_AGREEMENT"),
    ("DMS_UNCALIBRATED_LABEL", "DMS_UNCALIBRATED_LABEL"),
    ("DMS_CALIBRATED_LABEL", "DMS_CALIBRATED_LABEL"),
    ("CLINVAR_MIN_GAP_MS", "CLINVAR_MIN_GAP_MS"),         # ClinVar details: NCBI request spacing and link base
    ("CLINVAR_URL", "CLINVAR_URL"),
    ("CLINVAR_RETRY_MS", "CLINVAR_RETRY_MS"),
    ("CLINVAR_FAIL_TTL_MS", "CLINVAR_FAIL_TTL_MS"),
    ("CLINVAR_TIMEOUT_MS", "CLINVAR_TIMEOUT_MS"),
    ("PROTVAR_PDOCKQ_MIN", "PROTVAR_PDOCKQ_MIN"),           # ProtVar predicted complexes: the published pDockQ threshold, request spacing, labels
    ("PROTVAR_QUERY_POSITIONS", "PROTVAR_QUERY_POSITIONS"),
    ("PROTVAR_MIN_GAP_MS", "PROTVAR_MIN_GAP_MS"),
    ("PROTVAR_FAIL_TTL_MS", "PROTVAR_FAIL_TTL_MS"),
    ("PROTVAR_TIMEOUT_MS", "PROTVAR_TIMEOUT_MS"),
    ("PROTVAR_GROUP", "PROTVAR_GROUP"),
    ("PROTVAR_LOW_GROUP", "PROTVAR_LOW_GROUP"),
    ("PROTVAR_BADGE", "PROTVAR_BADGE"),
    ("PROTVAR_PARTNER_END", "PROTVAR_PARTNER_END"),
    ("TOOL_VERSION", "TOOL_VERSION"),
    ("PROVENANCE_SOURCES", "PROVENANCE_SOURCES"),
    ("STATE_LAYERS", "STATE_LAYERS"),
    ("STATE_SOURCES", "STATE_SOURCES"),
    ("STATE_COLOURS", "STATE_COLOURS"),
    ("STATE_MAX_PAYLOAD", "STATE_MAX_PAYLOAD"),
    ("STATE_NEARBY_RANGE", "STATE_NEARBY_RANGE"),
    ("STATE_POCKETQ_RANGE", "STATE_POCKETQ_RANGE"),
    ("STATE_POCKET_BASES", "STATE_POCKET_BASES"),
    ("ANN_AF_TOKENS", "ANN_AF_TOKENS"),         # share.js facet tokens (the query <-> checkbox conversion)
    ("ANN_SUB_TOKENS", "ANN_SUB_TOKENS"),
    ("ANN_CV_TOKENS", "ANN_CV_TOKENS"),
    ("ANN_CONS_TOKENS", "ANN_CONS_TOKENS"),     # cons: / src: facets (extension checkbox sets <-> tokens) and the dms: facet bands
    ("ANN_SRC_TOKENS", "ANN_SRC_TOKENS"),
    ("DMS_FACET_BANDS", "DMS_FACET_BANDS"),
    ("BFACTOR_RAMP", "BFACTOR_RAMP"),           # sequence strip
    ("BFACTOR_MAX", "BFACTOR_MAX"),
    ("SEQ_MARK_COLOURS", "SEQ_MARK_COLOURS"),
]
# (classifier key in dump_js.js output, function in ufv_core.py)
CLASSIFIERS = [("classifyAf", "_classify_af"), ("clinvarStars", "_clinvar_stars"),
               ("gnomadHgvsp", "_gnomad_parse_hgvsp"), ("gnomadText", "_gnomad_counts_text"),
               ("isLowConfidence", "is_low_confidence"), ("paeBetween", "pae_between"), ("paeUnit", "pae_unit"),
               ("paeDomains", "pae_domains"), ("paeDomainLegend", "pae_domain_legend"), ("paeDomainColour", "pae_domain_colour"),
               ("amUnit", "am_unit"), ("amClass", "am_class"), ("amClassKey", "am_class_key"), ("amBandColor", "am_band_color"), ("amMatrixSha", "am_matrix_checksum"), ("amOverlay", "am_overlay"), ("amCell", "am_cell"),
               ("rampRgb", "ramp_rgb"), ("maveOffset", "mave_offset"), ("dmsSummary", "dms_summary"), ("dmsFacet", "dms_facet_probe"),
               ("provenanceHeader", "provenance_header_text"), ("provenanceUsed", "provenance_used"),
               ("clinvarIds", "clinvar_ids"), ("clinvarSummary", "clinvar_parse_summary"), ("clinvarDetailText", "clinvar_detail_text"),
               ("protvarComplexes", "protvar_complex_rows"), ("protvarPositions", "protvar_query_positions"), ("protvarGenes", "protvar_parse_genes"),
               ("protvarResidue", "protvar_residue_accession"),
               ("stateUrl", "state_url_or_error"),
               ("seqMarks", "seq_marks"), ("seqTextColour", "seq_text_colour"),
               ("classifyConsequence", "_classify_consequence"), ("hasClinicalCall", "_has_clinical_call"),
               ("sourceOf", "source_of"), ("failureText", "failure_text")]
MULTI_ARG = {"isLowConfidence", "paeBetween", "paeDomains", "paeDomainLegend", "rampRgb", "maveOffset", "dmsSummary", "dmsFacet", "provenanceHeader", "provenanceUsed", "amMatrixSha", "amOverlay", "amCell", "clinvarSummary", "clinvarDetailText", "protvarComplexes", "protvarResidue", "protvarPositions", "seqMarks"}      # classifiers called with the input list spread as arguments
# (key in ::ufv::gui::FACTOK, name in ufv_core.py)
TOKEN_LISTS = [("af", "ANN_AF_TOKENS"), ("sub", "ANN_SUB_TOKENS"), ("cv", "ANN_CV_TOKENS")]


def load_core():
    spec = importlib.util.spec_from_file_location("ufv_core", os.path.join(ROOT, "plugins", "ufv_core.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def dump_js():
    out = subprocess.run(["node", os.path.join(ROOT, "tests", "parity", "dump_js.js")],
                         capture_output=True, text=True, encoding="utf-8", check=True)
    return json.loads(out.stdout)


def tcl_token_list(tcl, key):
    m = re.search(r"set ::ufv::gui::FACTOK \[dict create(.*?)\n\s*alias", tcl, re.S)
    if not m:
        return None
    m = re.search(r"(?<![\w])%s \{([^{}]*)\}" % re.escape(key), m.group(1))
    return m.group(1).split() if m else None


def main():
    js, core, errors = dump_js(), load_core(), []
    for js_name, py_name in PARITY:
        j, p = js[js_name], getattr(core, py_name)
        if isinstance(p, tuple):
            p = list(p)
        if isinstance(j, dict):     # (ordered tables compare as item lists; scalars as themselves)
            j, p = list(j.items()), list(p.items())
        if j != p:
            errors.append("%s vs %s differ:\n  js: %s\n  py: %s" % (js_name, py_name, j, p))
    for key, fn in CLASSIFIERS:
        for x, expected in js["classifiers"][key]:
            got = getattr(core, fn)(*x) if key in MULTI_ARG else getattr(core, fn)(x)
            if got != expected:
                errors.append("%s(%r): js=%r py=%r" % (fn, x, expected, got))
    with open(os.path.join(ROOT, "plugins", "vmd", "ufv_gui.tcl"), encoding="utf-8") as fh:
        tcl = fh.read()
    for key, py_name in TOKEN_LISTS:
        t, p = tcl_token_list(tcl, key), list(getattr(core, py_name))
        if t != p:
            errors.append("ufv_gui.tcl FACTOK %s vs %s differ:\n  tcl: %s\n  py:  %s" % (key, py_name, t, p))
    if errors:
        print("PARITY FAIL\n" + "\n".join(errors))
        return 1
    print("PARITY OK (%d tables, %d classifier, %d token lists)" % (len(PARITY), len(CLASSIFIERS), len(TOKEN_LISTS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
