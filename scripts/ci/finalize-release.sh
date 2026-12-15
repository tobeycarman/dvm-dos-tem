#!/usr/bin/env bash
#
# Validate the merged release manifest and create the immutable annotated tag.
# Publishing artifacts happens only after this step and after exact-tag tests.

set -euo pipefail

REPO_ROOT="$(git rev-parse --show-toplevel)"
cd "$REPO_ROOT"

manifest=".github/release-manifest.yml"
[[ -f "$manifest" ]] || { echo "Missing $manifest" >&2; exit 1; }

version="$(sed -n 's/^version: *//p' "$manifest" | head -n 1)"
source_commit="$(sed -n 's/^source_commit: *//p' "$manifest" | head -n 1)"
notes_file="$(sed -n 's/^release_notes: *//p' "$manifest" | head -n 1)"

[[ "$version" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || {
  echo "Manifest version is not vMAJOR.MINOR.PATCH: $version" >&2
  exit 1
}
[[ "$source_commit" =~ ^[0-9a-f]{40}$ ]] || {
  echo "Manifest source_commit must be a full commit SHA." >&2
  exit 1
}
[[ -f "$notes_file" ]] || { echo "Missing release notes: $notes_file" >&2; exit 1; }

git fetch --prune origin master --tags
git merge-base --is-ancestor "$source_commit" HEAD || {
  echo "Manifest source_commit is not an ancestor of the merged release commit." >&2
  exit 1
}

existing="$(git show-ref --tags --verify --quiet "refs/tags/$version" && git rev-list -n 1 "$version" || true)"
if [[ -n "$existing" ]]; then
  [[ "$existing" == "$(git rev-parse HEAD)" ]] || {
    echo "Tag $version already exists at a different commit." >&2
    exit 1
  }
  echo "Tag $version already points at this release commit."
else
  git tag -a "$version" "$(git rev-parse HEAD)" \
    -m "Release ${version}"
  git push origin "$version"
  echo "Created immutable annotated tag $version."
fi

if [[ -n "${GITHUB_OUTPUT:-}" ]]; then
  echo "tag=${version}" >> "$GITHUB_OUTPUT"
fi
