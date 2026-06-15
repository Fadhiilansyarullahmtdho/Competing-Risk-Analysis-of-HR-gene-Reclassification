#!/usr/bin/env bash
# setup_github.sh — prepare and publish this repository to GitHub in one command.
# Run from the repository root (the folder containing scripts/, data/, outputs/).
# Author, affiliation, ORCID, and repository name are already locked in the files.
set -euo pipefail

REPO="Competing-Risk-Analysis-of-HR-gene-Reclassification"

echo "== GitHub repository setup =="
read -rp "GitHub username                 : " GHUSER
read -rp "Commit email (optional)         : " EMAIL
read -rp "Visibility (public/private) [public]: " VIS; VIS=${VIS:-public}

# 1) Fill the GitHub username placeholder (everything else is already set)
for f in README.md CITATION.cff; do
  [ -f "$f" ] || continue
  sed -i.bak "s|__GHUSER__|${GHUSER}|g" "$f"; rm -f "$f.bak"
done

# 2) Remove unnecessary files
rm -rf __MACOSX outputs.zip
[ -f data_README.md ] && mv -f data_README.md data/README.md || true

# 3) Initialise Git
command -v git >/dev/null || { echo "ERROR: git not found."; exit 1; }
git init -q
[ -n "${EMAIL}" ] && git config user.email "${EMAIL}" || true
git config user.name "Fadhiil Ansyarullah Murtadho" || true
git add .

# 4) Safety check: refuse any staged file > 95 MB
BIG=$(git ls-files | while read -r p; do sz=$(du -m "$p" 2>/dev/null | cut -f1); [ "${sz:-0}" -gt 95 ] && echo "$sz MB  $p"; done || true)
if [ -n "${BIG}" ]; then
  echo "ABORTED: staged file(s) > 95 MB (check .gitignore):"; echo "${BIG}"; exit 1
fi

git commit -qm "Initial commit: competing-risk analysis of HR-gene reclassification" -q
git branch -M main

# 5) Create the repository and push
if command -v gh >/dev/null; then
  gh repo create "${REPO}" --"${VIS}" --source=. --remote=origin --push
  echo "DONE -> https://github.com/${GHUSER}/${REPO}"
else
  git remote add origin "https://github.com/${GHUSER}/${REPO}.git" 2>/dev/null || true
  echo "GitHub CLI (gh) is not installed."
  echo "1) Create an empty repository named '${REPO}' at https://github.com/new (no README/license)."
  echo "2) Then run:  git push -u origin main"
fi
