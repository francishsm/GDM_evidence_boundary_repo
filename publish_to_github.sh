#!/usr/bin/env bash
# Publish this curated repository to GitHub using the author's own credentials.
# Prerequisite: run `gh auth login` once (in a browser-capable environment).
# Usage:  bash publish_to_github.sh <repo-name> [github-org]
set -euo pipefail

REPO_NAME="${1:?Usage: publish_to_github.sh <repo-name> [github-org]}"
ORG="${2:-}"

cd "$(dirname "$0")"

if ! gh auth status >/dev/null 2>&1; then
  echo "ERROR: GitHub CLI is not authenticated. Run 'gh auth login' first." >&2
  exit 1
fi

if [ -n "$ORG" ]; then
  gh repo create "$ORG/$REPO_NAME" --public --source=. --remote=origin --push
else
  gh repo create "$REPO_NAME" --public --source=. --remote=origin --push
fi

echo "Done. Repository created and code pushed to GitHub."
echo "Next: 'gh api repos/{owner}/$REPO_NAME --jq .html_url' to get the URL."
