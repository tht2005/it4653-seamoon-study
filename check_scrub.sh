#!/bin/bash
# The release must carry no absolute path from the machines it ran on, no host name, no job
# tag and no credential. The patterns here are structural on purpose: naming the people and
# the accounts we want kept out would put them in the repository. The private build script
# that assembles this tree runs this scan AND a second one with the explicit names.
#
#   bash check_scrub.sh [dir]        exit 0 = clean, 1 = something leaked
cd "${1:-$(dirname "$0")}" || exit 2
# any absolute path under a machine's data, home or scratch root - the release uses $ROOT
# A path that follows a shell expansion ("${root}/data/...") is fine; a bare one is not.
PAT='(^|[[:space:]"'"'"'=(:])/(data|home|remote|ephemeral|scratch|mnt|srv)/[A-Za-z0-9_.-]+'
PAT="$PAT"'|LC_TMSB_JOB|JOB_TAG=[A-Za-z0-9_-]+'          # the operator's job tag
PAT="$PAT"'|brev-[a-z0-9]{6,}|mv-mi250|\bgpu0[0-9]\b'    # host names
PAT="$PAT"'|\.claude|~/\.ssh|id_[a-z0-9_]*h100'          # the operator's config and keys
PAT="$PAT"'|BEGIN [A-Z ]*PRIVATE KEY|ssh-(rsa|ed25519) AAAA'
PAT="$PAT"'|(api|secret|token|password)[_-]?key?[\"'"'"']?\s*[:=]\s*[\"'"'"'][A-Za-z0-9/+_-]{16,}'
hits=$(grep -rEnI --exclude-dir=.git --exclude='check_scrub.sh' "$PAT" . || true)
if [ -n "$hits" ]; then
  echo "$hits" | head -40
  echo
  echo "SCRUB FAILED: $(echo "$hits" | wc -l) line(s) match the forbidden list"
  exit 1
fi
echo "SCRUB CLEAN: no absolute server path, host name, job tag or credential"
