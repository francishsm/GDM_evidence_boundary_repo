#!/usr/bin/env bash
# Create a Zenodo deposition and return a permanent DOI, using the author's token.
# Prerequisite: a Zenodo account and a personal access token (with deposit:write).
# Usage:  bash publish_to_zenodo.sh <zenodo-token>
set -euo pipefail

TOKEN="${1:?Usage: publish_to_zenodo.sh <zenodo-token>}"
cd "$(dirname "$0")"

# Zip the repository contents (excluding this helper's own git metadata).
ARCHIVE="GDM_evidence_boundary_repo.zip"
zip -r "$ARCHIVE" README.md LICENSE DATA_LICENSE.md scripts results \
  -x '*.pyc' '__pycache__/*'

echo "Uploading to Zenodo sandbox? (set ZENODO_SANDBOX=1 for a dry run)"

if [ "${ZENODO_SANDBOX:-0}" = "1" ]; then
  BASE="https://sandbox.zenodo.org/api"
else
  BASE="https://zenodo.org/api"
fi

# 1. Create deposition
DEP=$(curl -sS -X POST "$BASE/deposit/depositions" \
  -H "Authorization: Bearer $TOKEN" \
  -H "Content-Type: application/json" \
  -d '{}')
ID=$(printf '%s' "$DEP" | python3 -c 'import sys,json;print(json.load(sys.stdin)["id"])')
BUCKET=$(printf '%s' "$DEP" | python3 -c 'import sys,json;print(json.load(sys.stdin)["links"]["bucket"])')

# 2. Upload archive
curl -sS -X PUT "$BUCKET/$ARCHIVE" \
  -H "Authorization: Bearer $TOKEN" \
  --data-binary "@$ARCHIVE"

# 3. Attach metadata (title, creators, licence, description)
curl -sS -X PUT "$BASE/deposit/depositions/$ID" \
  -H "Authorization: Bearer $TOKEN" \
  -H "Content-Type: application/json" \
  -d '{
    "metadata": {
      "title": "Evidence-boundary framework for pregnancy glycemic loci: companion code and results",
      "creators": [
        {"name": "He, Songming"},
        {"name": "Tian, Jinhua"},
        {"name": "Li, Hongming"}
      ],
      "description": "Curated analysis scripts and pre-computed results for a summary-level, multi-source re-evaluation of gestational diabetes and glycemic-trait loci. Code MIT; derived data CC BY 4.0.",
      "license": "mit",
      "resource_type": {"type": "software"}
    }
  }' >/dev/null

# 4. Publish (irreversible) and print DOI
DOI=$(curl -sS -X POST "$BASE/deposit/depositions/$ID/actions/publish" \
  -H "Authorization: Bearer $TOKEN" \
  | python3 -c 'import sys,json;print(json.load(sys.stdin)["doi"])')

echo "Published. Permanent DOI: $DOI"
echo "Add this DOI to the Code availability statement of the manuscript."
