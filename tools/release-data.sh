#!/usr/bin/env bash
# Package the production scenario data of this checkout into a release parallel
# to the frozen-binary `bin-*` releases.
#
#   bash tools/release-data.sh --plan     # validate and print what would be packed
#   bash tools/release-data.sh --pack     # build dist/<tag>/ (zips, SHA256SUMS)
#   bash tools/release-data.sh --release  # build and publish the GitHub release
#   ... [--tag data-YYYYMMDD]
#
# Only the seven production scenarios A-base_line ... G-linear_quad are packed.
# Test prefixes (e.g. A_base_line_n46, CF-verification) and labelled experiment
# archives are excluded.  Run --release only when the user explicitly asks for
# a new data release after a verified HPC run.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mode="plan"
tag=""
tag_given=false
while [ $# -gt 0 ]; do
  case "$1" in
    --plan)    mode="plan"; shift ;;
    --pack)    mode="pack"; shift ;;
    --release) mode="release"; shift ;;
    --tag)     tag="${2:?--tag needs a name}"; tag_given=true; shift 2 ;;
    -h|--help) sed -n '2,15p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

scenarios=(A-base_line B-no_bias C-fast_bath D-slow_bath E-lowT F-highT G-linear_quad)
out="$root/source/output"
data="$out/data"

repo=""
url="$(git -C "$root" remote get-url origin 2>/dev/null || true)"
if [[ "$url" =~ github\.com[:/]([^/]+/[^/.]+)(\.git)?$ ]]; then
  repo="${BASH_REMATCH[1]}"
fi
[ -n "$repo" ] || { echo "cannot determine the GitHub repository from origin" >&2; exit 1; }

if [ -r "$HOME/.config/opencode/proxy" ]; then
  proxy="$(cat "$HOME/.config/opencode/proxy")"
  export https_proxy="$proxy" http_proxy="$proxy"
fi

is_canonical() {
  local n="$1"
  case "$n" in
    moments.*.npz|bathker.npz|corrmat_heom.npz|corrmat_pade.npz|corrmat_pade_orders.npz|corrmat_bary.npz|corrmat_bary_orders.npz|corrmat_dmrg.npz|corrmat_fssh.npz|corrmat_mash.npz)
      return 0 ;;
    corrmat_pade_qhm.npz|corrmat_pade_qah.npz|corrmat_pade_chm.npz|corrmat_pade_cah.npz|\
    corrmat_bary_qhm.npz|corrmat_bary_qah.npz|corrmat_bary_chm.npz|corrmat_bary_cah.npz|\
    corrmat_dmrg_qhm.npz|corrmat_dmrg_qah.npz|corrmat_dmrg_chm.npz|corrmat_dmrg_cah.npz|\
    corrmat_fssh_qhm.npz|corrmat_fssh_qah.npz|corrmat_fssh_chm.npz|corrmat_fssh_cah.npz|\
    corrmat_mash_qhm.npz|corrmat_mash_qah.npz|corrmat_mash_chm.npz|corrmat_mash_cah.npz)
      return 0 ;;
  esac
  return 1
}

missing=()
declare -a file_lists=()
for s in "${scenarios[@]}"; do
  if [ ! -d "$data/$s" ]; then
    missing+=("$s")
    file_lists+=("")
    continue
  fi
  files=()
  while IFS= read -r f; do
    [ -e "$f" ] || continue
    if is_canonical "$(basename "$f")"; then
      files+=("$f")
    fi
  done < <(find -L "$data/$s" -maxdepth 1 -type f 2>/dev/null | sort)
  if [ ${#files[@]} -eq 0 ]; then
    missing+=("$s (no canonical files)")
  fi
  file_lists+=("$(printf '%s\n' "${files[@]}")")
done
if [ ${#missing[@]} -gt 0 ]; then
  echo "missing production scenarios/data: ${missing[*]}" >&2
  exit 1
fi

scan_assets=()
for f in pade_scan_results.json bary_scan.json; do
  [ -f "$out/$f" ] && scan_assets+=("$out/$f")
done

if [ -z "$tag" ]; then
  tag="data-$(date +%Y%m%d)"
fi
if [ "$mode" != "plan" ]; then
  if gh release view "$tag" -R "$repo" >/dev/null 2>&1; then
    if $tag_given; then
      echo "release $tag already exists in $repo" >&2; exit 1
    fi
    base="$tag"; n=2
    while gh release view "$tag" -R "$repo" >/dev/null 2>&1; do
      tag="$base-$n"; n=$((n + 1))
    done
  fi
fi

echo "== data release $tag ($repo)"
total=0
for i in "${!scenarios[@]}"; do
  s="${scenarios[$i]}"
  count=0
  if [ -n "${file_lists[$i]}" ]; then
    count="$(printf '%s\n' "${file_lists[$i]}" | grep -c . || true)"
  fi
  bytes=0
  if [ -n "${file_lists[$i]}" ]; then
    while IFS= read -r f; do
      [ -n "$f" ] || continue
      sz="$(wc -c < "$f" | tr -d ' ')"
      bytes=$((bytes + sz))
    done <<< "${file_lists[$i]}"
    fi
  total=$((total + bytes))
  printf '   %-16s %2d files  %6.1f MB\n' "$s" "$count" "$(awk -v b="$bytes" 'BEGIN{print b/1048576}')"
done
if [ ${#scan_assets[@]} -gt 0 ]; then
  for f in "${scan_assets[@]}"; do
    printf '   + %s\n' "$(basename "$f")"
  done
fi
printf '   total %.1f MB source data\n' "$(awk -v b="$total" 'BEGIN{print b/1048576}')"
if [ "$mode" = "plan" ]; then exit 0; fi

stage="$root/dist/$tag"
rm -rf "$stage"
mkdir -p "$stage"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for i in "${!scenarios[@]}"; do
  s="${scenarios[$i]}"
  [ -n "${file_lists[$i]}" ] || continue
  mkdir -p "$tmp/$s"
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    cp -L "$f" "$tmp/$s/"
  done <<< "${file_lists[$i]}"
  ( cd "$tmp" && zip -q -r -X "$stage/$s.zip" "$s" )
done
if [ ${#scan_assets[@]} -gt 0 ]; then
  for f in "${scan_assets[@]}"; do
    cp -L "$f" "$stage/"
  done
fi
if command -v shasum >/dev/null 2>&1; then
  ( cd "$stage"; : > SHA256SUMS; for f in *.zip *.json; do
      if [ -f "$f" ]; then shasum -a 256 "$f" >> SHA256SUMS; fi
    done )
else
  ( cd "$stage"; : > SHA256SUMS; for f in *.zip *.json; do
      if [ -f "$f" ]; then sha256sum "$f" >> SHA256SUMS; fi
    done )
fi
echo "== packed into $stage"
ls -lh "$stage"
if [ "$mode" = "pack" ]; then exit 0; fi

if ! command -v gh >/dev/null 2>&1; then
  echo "gh is required for --release" >&2; exit 1
fi
sha="$(git -C "$root" rev-parse HEAD)"
notes="Production scenario data (${scenarios[*]}) for \`$sha\`."
gh release create "$tag" -R "$repo" --target "$sha" --title "data $tag" --notes "$notes"
gh release upload "$tag" -R "$repo" "$stage"/* --clobber
gh release view "$tag" -R "$repo" --json url,assets --jq '.url, (.assets[].name)' || true
