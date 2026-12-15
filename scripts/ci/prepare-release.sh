#!/usr/bin/env bash
#
# Prepare or update the scheduled release PR.
#
# A scheduled run is deliberately a proposal, not a publication. It counts
# merged PRs into develop, creates a release branch from develop, writes the
# reviewable manifest and notes, and opens or updates one PR into master.
# The final release is created only after that PR is reviewed and merged.
#
# The script uses only git, gh, jq, and the standard shell tools available on
# GitHub-hosted runners. RELEASE_FORCE=1 bypasses the cadence and PR-count
# gates for a maintainer-requested manual release.

set -euo pipefail

REPO_ROOT="$(git rev-parse --show-toplevel)"
cd "$REPO_ROOT"

POLICY=".github/release-policy.yml"
PRODUCTION_BRANCH="${RELEASE_PRODUCTION_BRANCH:-master}"
INTEGRATION_BRANCH="${RELEASE_INTEGRATION_BRANCH:-develop}"
BRANCH_PREFIX="${RELEASE_BRANCH_PREFIX:-release/}"
MINIMUM_PRS="$(sed -n 's/^minimum_merged_prs: *\([0-9][0-9]*\).*/\1/p' "$POLICY")"
DEFAULT_BUMP="$(sed -n 's/^default_bump: *\([a-z]*\).*/\1/p' "$POLICY")"
FORCE="${RELEASE_FORCE:-0}"
REQUESTED_VERSION="${RELEASE_VERSION:-}"

if [[ -z "${GH_TOKEN:-}" && -n "${GITHUB_TOKEN:-}" ]]; then
  export GH_TOKEN="$GITHUB_TOKEN"
fi

if [[ -z "${GH_TOKEN:-}" ]]; then
  echo "GH_TOKEN or GITHUB_TOKEN is required." >&2
  exit 2
fi

if [[ "$FORCE" != 1 ]]; then
  month="$(date -u +%-m)"
  day="$(date -u +%-d)"
  weekday="$(date -u +%A)"
  case ",1,3,5,7,9,11," in
    *,"$month",*) ;;
    *) echo "This month is outside the configured release cadence."; exit 0 ;;
  esac
  if [[ "$day" -gt 7 || "$weekday" != Monday ]]; then
    echo "Today is not the first Monday of a release month."; exit 0
  fi
fi

git fetch --prune origin "$INTEGRATION_BRANCH" "$PRODUCTION_BRANCH" --tags

latest_tag="$(git tag --list 'v[0-9]*' --sort=-v:refname | head -n 1 || true)"
if [[ -n "$latest_tag" ]]; then
  since="$(git show -s --format=%cs "$latest_tag")"
else
  since="2000-01-01"
fi

prs_json="$(mktemp)"
trap 'rm -f "$prs_json"' EXIT
gh pr list \
  --repo "$GITHUB_REPOSITORY" \
  --base "$INTEGRATION_BRANCH" \
  --state merged \
  --search "merged:>=$since" \
  --limit 100 \
  --json number,title,url,labels,mergedAt > "$prs_json"

merged_count="$(jq 'length' "$prs_json")"
if [[ "$FORCE" != 1 && "$merged_count" -lt "$MINIMUM_PRS" ]]; then
  echo "Only ${merged_count} PR(s) merged since ${latest_tag:-the beginning};"
  echo "the policy requires ${MINIMUM_PRS}. No release PR created."
  exit 0
fi

mapfile -t recognized_labels < <(
  sed -n '/^release_note_labels:/,/^[^ ]/p' "$POLICY" |
    sed -n 's/^  [^:]*: *//p'
)
if [[ "${#recognized_labels[@]}" -eq 0 ]]; then
  echo "No release-note labels are configured in $POLICY." >&2
  exit 2
fi
recognized_filter="$(printf '"%s",' "${recognized_labels[@]}")"
recognized_filter="[${recognized_filter%,}]"
unlabeled_count="$(
  jq --argjson labels "$recognized_filter" '
    map(select([.labels[].name] | any(. as $name | $labels | index($name)) | not))
    | length
  ' "$prs_json"
)"
if [[ "$unlabeled_count" -gt 0 ]]; then
  echo "${unlabeled_count} merged PR(s) lack a controlled release label." >&2
  echo "Add one controlled release label to every included PR before preparing a release." >&2
  exit 1
fi

latest_version="${latest_tag#v}"
IFS=. read -r major minor patch <<< "${latest_version:-0.0.0}"
case "$DEFAULT_BUMP" in
  major) major=$((major + 1)); minor=0; patch=0 ;;
  minor) minor=$((minor + 1)); patch=0 ;;
  patch) patch=$((patch + 1)) ;;
  *) echo "Unsupported default bump: $DEFAULT_BUMP" >&2; exit 2 ;;
esac
version="${REQUESTED_VERSION:-v${major}.${minor}.${patch}}"
[[ "$version" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]] || {
  echo "Release version must match vMAJOR.MINOR.PATCH: $version" >&2
  exit 2
}

branch="${BRANCH_PREFIX}${version}"
if git ls-remote --exit-code --heads origin "$branch" >/dev/null 2>&1; then
  git checkout -B "$branch" "origin/$branch"
  git merge --no-edit "origin/$INTEGRATION_BRANCH"
else
  git checkout -B "$branch" "origin/$INTEGRATION_BRANCH"
fi

notes_file=".github/release-notes.md"
generated_notes="$(mktemp)"
trap 'rm -f "$prs_json" "$generated_notes"' EXIT
{
  echo "# ${version}"
  echo
  echo "Included pull requests:"
  echo
  for category in Added Changed Fixed Removed Scientific Documentation Maintenance; do
    label="$(sed -n "s/^  ${category}: *//p" "$POLICY")"
    entries="$(jq -r --arg label "$label" '
      .[]
      | select(any(.labels[]?; .name == $label))
      | "- [#\(.number)](\(.url)) \(.title)"
    ' "$prs_json")"
    if [[ -n "$entries" ]]; then
      echo "## ${category}"
      echo
      echo "$entries"
      echo
    fi
  done
} > "$generated_notes"

if [[ -f "$notes_file" ]] && grep -q '<!-- GENERATED_RELEASE_NOTES_START -->' "$notes_file"; then
  python3 - "$notes_file" "$generated_notes" <<'PY'
import pathlib
import sys

notes_path = pathlib.Path(sys.argv[1])
generated = pathlib.Path(sys.argv[2]).read_text()
current = notes_path.read_text()
start = "<!-- GENERATED_RELEASE_NOTES_START -->"
end = "<!-- GENERATED_RELEASE_NOTES_END -->"
before, remainder = current.split(start, 1)
_, after = remainder.split(end, 1)
notes_path.write_text(before + start + "\n" + generated + end + after)
PY
else
  {
    echo "<!-- Maintainer notes outside the generated block are preserved. -->"
    echo "<!-- GENERATED_RELEASE_NOTES_START -->"
    cat "$generated_notes"
    echo "<!-- GENERATED_RELEASE_NOTES_END -->"
  } > "$notes_file"
fi

source_commit="$(git rev-parse "origin/$INTEGRATION_BRANCH")"
release_date="$(date -u +%Y-%m-%d)"
cat > .github/release-manifest.yml <<EOF
version: ${version}
date: ${release_date}
release_type: ${DEFAULT_BUMP}
source_commit: ${source_commit}
release_notes: ${notes_file}
EOF

sed -i -E "s/^release = 'v[0-9]+\.[0-9]+\.[0-9]+'/release = '${version}'/" \
  docs_src/sphinx/source/conf.py
sed -i -E "s#(releases/tag/)v[0-9]+\.[0-9]+\.[0-9]+#\\1${version}#" \
  CITATION.cff

git add .github/release-manifest.yml "$notes_file" \
  docs_src/sphinx/source/conf.py CITATION.cff
if ! git diff --cached --quiet; then
  git commit -m "Prepare ${version} release"
  git push --set-upstream origin "$branch"
fi

body_file="$(mktemp)"
trap 'rm -f "$prs_json" "$generated_notes" "$body_file"' EXIT
{
  echo "## Release candidate: ${version}"
  echo
  echo "This PR was prepared from \`${INTEGRATION_BRANCH}\`."
  echo
  echo "Review the generated notes, version metadata, and scientific changes."
  echo "The finalization workflow will tag this merge commit and publish artifacts."
  echo
  cat "$notes_file"
} > "$body_file"

existing_pr="$(gh pr list --repo "$GITHUB_REPOSITORY" --base "$PRODUCTION_BRANCH" \
  --head "$branch" --state open --json number --jq '.[0].number // empty')"
if [[ -n "$existing_pr" ]]; then
  gh pr edit "$existing_pr" --body-file "$body_file"
  echo "Updated release PR #${existing_pr}: ${version}"
else
  gh pr create --repo "$GITHUB_REPOSITORY" --base "$PRODUCTION_BRANCH" \
    --head "$branch" --title "Prepare ${version} release" --body-file "$body_file"
  echo "Created release PR for ${version}."
fi
