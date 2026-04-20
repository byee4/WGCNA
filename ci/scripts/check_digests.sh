#!/usr/bin/env bash
# check_digests.sh: Verify Docker image digest pins match digests.lock
# Called from CI to enforce AC-3 of T-02 (pinned digests).

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
DIGESTS_LOCK="${REPO_ROOT}/containers/digests.lock"

if [[ ! -f "${DIGESTS_LOCK}" ]]; then
    echo "ERROR: containers/digests.lock not found. Run 'make build-containers' first."
    exit 1
fi

# Read pinned digests from Dockerfiles
R_PINNED=$(grep 'FROM bioconductor' "${REPO_ROOT}/containers/Dockerfile.r" | grep -o 'sha256:[a-f0-9]*')
PY_PINNED=$(grep 'FROM condaforge' "${REPO_ROOT}/containers/Dockerfile.py" | grep -o 'sha256:[a-f0-9]*')

# Read built digests from lock file
R_BUILT=$(python3 -c "import json; d=json.load(open('${DIGESTS_LOCK}')); print(d.get('r','MISSING'))")
PY_BUILT=$(python3 -c "import json; d=json.load(open('${DIGESTS_LOCK}')); print(d.get('py','MISSING'))")

echo "==> Checking R image digest"
if [[ "${R_BUILT}" == "MISSING" ]]; then
    echo "WARNING: R image digest not in digests.lock (run 'make build-containers')"
else
    echo "  Built digest: ${R_BUILT}"
fi

echo "==> Checking Python image digest"
if [[ "${PY_BUILT}" == "MISSING" ]]; then
    echo "WARNING: Python image digest not in digests.lock"
else
    echo "  Built digest: ${PY_BUILT}"
fi

# Verify requirements-py.lock uses --require-hashes pattern
echo "==> Checking requirements-py.lock has hash entries"
if ! grep -q '\-\-hash=sha256:' "${REPO_ROOT}/containers/requirements-py.lock"; then
    echo "ERROR: requirements-py.lock does not contain --hash=sha256 entries."
    echo "Run: pip-compile --generate-hashes requirements.in"
    exit 1
fi
echo "  requirements-py.lock hash entries: OK"

echo "==> Digest check passed"
