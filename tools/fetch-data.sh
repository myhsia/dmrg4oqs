#!/usr/bin/env bash
# Download and unpack the newest data-* release of a repository.
#
#   bash tools/fetch-data.sh [--repo OWNER/REPO] [--tag TAG] [--dest DIR] [--scenario NAME]...
#
# Scenarios unpack into <dest>/data/<scenario>/; the scan JSONs released beside
# them (pade_scan_results.json, bary_scan.json) land in <dest>/.  The release is
# selected by the newest data-* tag, never GitHub's "latest" (a bin-* release
# may be newer).  Checksums are verified against SHA256SUMS first.
set -euo pipefail

root="$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel 2>/dev/null || pwd)"
repo=""
tag=""
dest=""
scenarios=()
while [ $# -gt 0 ]; do
  case "$1" in
    --repo) repo="${2:?--repo needs OWNER/REPO}"; shift 2 ;;
    --tag) tag="${2:?--tag needs a tag}"; shift 2 ;;
    --dest) dest="${2:?--dest needs a directory}"; shift 2 ;;
    --scenario) scenarios+=("${2:?--scenario needs a name}"); shift 2 ;;
    -h|--help) sed -n '2,12p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done
if [ -z "$repo" ]; then
  url="$(git -C "$root" remote get-url origin 2>/dev/null || true)"
  if [[ "$url" =~ github\.com[:/]([^/]+/[^/.]+)(\.git)?$ ]]; then
    repo="${BASH_REMATCH[1]}"
  fi
fi
[ -n "$repo" ] || { echo "cannot determine repository (pass --repo OWNER/REPO)" >&2; exit 1; }
if [ -z "$dest" ]; then
  if [ -d "$root/source" ]; then dest="$root/source/output"; else dest="$root/plot/output"; fi
fi
if [ -r "$HOME/.config/opencode/proxy" ]; then
  proxy="$(cat "$HOME/.config/opencode/proxy")"
  export https_proxy="$proxy" http_proxy="$proxy"
fi
if [ -z "$tag" ]; then
  tag="$(gh release list -R "$repo" --limit 100 --json tagName,publishedAt \
        --jq '[.[] | select(.tagName | startswith("data-"))]
              | sort_by(.publishedAt) | last | .tagName')"
fi
[ -n "$tag" ] && [ "$tag" != "null" ] \
  || { echo "no data-* release in $repo (publish one with tools/release-data.sh)" >&2; exit 1; }
echo "== fetch $repo $tag -> $dest"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
gh release download "$tag" -R "$repo" -D "$tmp" --clobber
if [ -f "$tmp/SHA256SUMS" ]; then
  if command -v shasum >/dev/null 2>&1; then
    ( cd "$tmp" && shasum -a 256 -c SHA256SUMS )
  else
    ( cd "$tmp" && sha256sum -c SHA256SUMS )
  fi
fi
mkdir -p "$dest/data"
zips=("$tmp"/*.zip)
if [ ${#scenarios[@]} -gt 0 ]; then
  selected=()
  for s in "${scenarios[@]}"; do
    [ -f "$tmp/$s.zip" ] || { echo "scenario $s not in release $tag" >&2; exit 1; }
    selected+=("$tmp/$s.zip")
  done
  zips=("${selected[@]}")
fi
for z in "${zips[@]}"; do
  [ -f "$z" ] || continue
  unzip -q -o "$z" -d "$dest/data"
  echo "   unpacked $(basename "$z")"
done
for f in pade_scan_results.json bary_scan.json; do
  if [ -f "$tmp/$f" ]; then
    cp "$tmp/$f" "$dest/$f"
    echo "   copied $f"
  fi
done
