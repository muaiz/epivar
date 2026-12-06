#!/usr/bin/env python3
"""Subprocess adapter: run the clinical-variant-prioritizer skill for epivar.

The prioritizer ships no CLI - its public interface is ``api.run(genotypes,
options)`` (see skills/clinical-variant-prioritizer/SKILL.md). This adapter
loads that ``api.py`` unchanged via importlib and calls it, so epivar can run
the skill as an isolated subprocess with its own exit code. It never modifies
or re-implements the prioritizer's logic.

Exit codes: 0 ok | 2 bad input | 1 prioritizer raised.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skill-dir", required=True, help="clinical-variant-prioritizer folder")
    ap.add_argument("--genotypes", required=True, help="JSON file: {variant_id_or_rsid: genotype}")
    ap.add_argument("--panel", default="", help="clinical panel JSON (optional; default = skill's bundled panel)")
    ap.add_argument("--output", required=True, help="JSON file to write api.run()'s full result to")
    a = ap.parse_args(argv)

    api_path = Path(a.skill_dir).resolve() / "api.py"
    if not api_path.is_file():
        print("clinical-variant-prioritizer api.py not found at %s" % api_path, file=sys.stderr)
        return 2
    try:
        genotypes = json.loads(Path(a.genotypes).read_text())
    except (OSError, ValueError) as exc:
        print("cannot read genotypes JSON %s: %s" % (a.genotypes, exc), file=sys.stderr)
        return 2

    spec = importlib.util.spec_from_file_location("clinical_variant_prioritizer_api", api_path)
    api = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(api)
        options = {"panel_path": a.panel} if a.panel else None
        result = api.run(genotypes, options=options)
    except Exception as exc:  # surfaced to epivar as a stage failure, never hidden
        print("clinical-variant-prioritizer failed: %s: %s" % (type(exc).__name__, exc), file=sys.stderr)
        return 1
    Path(a.output).write_text(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
