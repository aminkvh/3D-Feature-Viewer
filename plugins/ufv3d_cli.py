"""ufv3d - command line entry for the 3D Feature Viewer core (pip install ufv3d).

  ufv3d --version
  ufv3d annotate <UniProt accession> --csv out.csv   residue CSV (line 1 = provenance header)
  ufv3d serve                                        the VMD backend loop (same as: python ufv_core.py --serve)

The version is ufv_core.TOOL_VERSION (the single definition; pyproject.toml reads it too).
"""
import argparse
import os
import re
import sys

_ACC = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$")   # UniProt accession


def _core():
    import ufv_core
    return ufv_core


def version_text():
    return _core().TOOL_VERSION


def annotate_csv_text(uid, fetch=None):
    """The VMD `--csv` residue CSV for a UniProt accession: structure-independent columns only (no hotspot / hub /
    pocket / proximity / ligand-contact tiers, which need coordinates); line 1 is the provenance header."""
    core = _core()
    ann = core._quiet(fetch or core.fetch_annotations, uid)      # fetch progress goes to stderr, not stdout
    if not ann:
        return ""
    return core._residue_csv_text(ann, None, None)


def _serve():
    core = _core()
    core._serve()
    sys.stdout.flush()
    os._exit(0)                 # same exit as `ufv_core.py --serve`: do not wait for abandoned worker threads


def main(argv=None, fetch=None, serve=None):
    ap = argparse.ArgumentParser(prog="ufv3d", description="3D Feature Viewer core: UniProt annotations for structures.")
    ap.add_argument("--version", action="store_true", help="print the version and exit")
    sub = ap.add_subparsers(dest="cmd")
    a = sub.add_parser("annotate", help="write the residue CSV for a UniProt accession")
    a.add_argument("uniprot", help="UniProt accession, e.g. P04637")
    a.add_argument("--csv", required=True, metavar="OUT.csv", help="output file")
    sub.add_parser("serve", help="run the VMD backend loop on stdin/stdout")
    args = ap.parse_args(argv)
    if args.version:
        print(version_text())
        return 0
    if args.cmd == "annotate":
        uid = args.uniprot.strip().upper()
        if not _ACC.match(uid):
            sys.stderr.write("ufv3d: '%s' is not a UniProt accession (e.g. P04637)\n" % args.uniprot)
            return 1
        try:
            text = annotate_csv_text(uid, fetch)
        except Exception as e:
            sys.stderr.write("ufv3d: could not fetch annotations for %s: %s: %s\n" % (uid, type(e).__name__, e))
            return 1
        if not text:
            sys.stderr.write("ufv3d: no annotations for %s\n" % uid)
            return 1
        try:
            with open(args.csv, "w", encoding="utf-8", newline="") as fh:
                fh.write(text)
        except OSError as e:
            sys.stderr.write("ufv3d: cannot write %s: %s\n" % (args.csv, e))
            return 1
        return 0
    if args.cmd == "serve":
        (serve or _serve)()
        return 0
    ap.print_usage(sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
