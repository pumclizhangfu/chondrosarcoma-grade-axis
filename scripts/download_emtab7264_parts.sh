#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
target_dir="${project_root}/data/raw/E-MTAB-7264"
base_url="https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/MTAB/E-MTAB-7264"

mkdir -p "${target_dir}"

download_part() {
  local part="$1"
  local filename="E-MTAB-7264.raw.${part}.zip"
  local expected_bytes
  local observed_bytes
  case "${part}" in
    2) expected_bytes=186502451 ;;
    3) expected_bytes=189394009 ;;
    4) expected_bytes=189398558 ;;
    5) expected_bytes=186702959 ;;
    6) expected_bytes=189757437 ;;
    7) expected_bytes=192129687 ;;
    8) expected_bytes=163787548 ;;
    *) echo "Unsupported archive part: ${part}" >&2; return 2 ;;
  esac
  if [[ -f "${target_dir}/${filename}" ]]; then
    observed_bytes="$(wc -c < "${target_dir}/${filename}" | tr -d ' ')"
    if [[ "${observed_bytes}" == "${expected_bytes}" ]]; then
      return 0
    fi
  fi
  curl \
    --fail \
    --location \
    --silent \
    --show-error \
    --retry 8 \
    --retry-delay 2 \
    --retry-all-errors \
    --continue-at - \
    --output "${target_dir}/${filename}" \
    "${base_url}/${filename}"
}

# Four concurrent transfers reduce wall-clock time while remaining gentle on the
# public repository. Existing partial files are resumed rather than overwritten.
download_part 2 &
pid_2=$!
download_part 3 &
pid_3=$!
download_part 4 &
pid_4=$!
download_part 5 &
pid_5=$!
wait "${pid_2}"
wait "${pid_3}"
wait "${pid_4}"
wait "${pid_5}"

download_part 6 &
pid_6=$!
download_part 7 &
pid_7=$!
download_part 8 &
pid_8=$!
wait "${pid_6}"
wait "${pid_7}"
wait "${pid_8}"
