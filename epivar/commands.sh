#!/usr/bin/env bash
# epivar: reproduce the demo and the test suite from a ClawBio checkout root.
# The methylation stage needs metilene3 (~/metilene3 or $METILENE3_DIR) and the
# differential-methylation skill (skills/differential-methylation or $EPIVAR_DM_DIR);
# without them the demo falls back to the bundled synthetic DMR table and says so.
set -euo pipefail
cd "$(dirname "$0")/../.."

uv run python skills/epivar/epivar.py --demo --output /tmp/epivar-demo
uv run pytest skills/epivar/tests/ -v

column -t -s $'\t' /tmp/epivar-demo/enhanced_shortlist.tsv | cut -c1-160
