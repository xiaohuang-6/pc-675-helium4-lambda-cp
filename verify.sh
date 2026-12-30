#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1

# 1. Refuse -O / -OO / PYTHONOPTIMIZE with literal exit 2
set +e
python3 -O "$REPO/scripts/prove_theorem_1.py" >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 "$REPO/scripts/prove_theorem_1.py" >/dev/null 2>&1
RC_ENV=$?
set -e
if [ "$RC_O" -ne 2 ] || [ "$RC_ENV" -ne 2 ]; then
  echo "FAIL: optimization guard returned rc_O=$RC_O rc_ENV=$RC_ENV (expected 2, 2)" >&2
  exit 1
fi
echo "GUARD PASS: -O exit $RC_O, PYTHONOPTIMIZE=1 exit $RC_ENV"

# 2. Verify EPAPS data availability (not redistributed in repo)
if [ -z "${PC675_DATA_DIR:-}" ]; then
  if [ -f "$REPO/epaps_raw/LPE_Cp_040803.TXT" ]; then
    export PC675_DATA_DIR="$REPO/epaps_raw"
  else
    echo "ERROR: Set PC675_DATA_DIR to the directory with LPE_Cp_040803.TXT and bin_Cp_040803.TXT (Zenodo 24050416)." >&2
    exit 1
  fi
fi

# 3. Run theorem proofs, dynamic primary-source audit, and adversarial tamper suite
python3 -B "$REPO/scripts/prove_theorem_1.py"
python3 -B "$REPO/scripts/prove_theorem_2.py"
python3 -B "$REPO/scripts/prove_theorem_3.py"
python3 -B "$REPO/scripts/prove_theorem_4.py"
python3 -B "$REPO/scripts/prove_theorem_5.py"
python3 -B "$REPO/scripts/audit_literature.py"

# 4. Zero-warning ISO C++17 independent cross-check
TMPBIN="$(mktemp "${TMPDIR:-/tmp}/pc675_cpp_XXXXXX")"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror "$REPO/src/cpp_crosscheck.cpp" -o "$TMPBIN"
"$TMPBIN" "$PC675_DATA_DIR/LPE_Cp_040803.TXT" > "$REPO/data/cpp_crosscheck.json"
echo "CPP17 PASS: zero warnings, cross-check written"

# 5. Tamper suite (37 checks)
python3 -B "$REPO/scripts/tamper_tests.py"

# 6. Markdown math/header/leak hygiene check
if [ "$#" -gt 0 ]; then
  python3 -B "$REPO/scripts/check_md_hygiene.py" "$@"
else
  python3 -B "$REPO/scripts/check_md_hygiene.py"
fi

# 7. PYC_COUNT=0 and LEAK_HITS=0 check
PYC_COUNT="$(find "$REPO" -path "$REPO/.git" -prune -o \( -name '*.pyc' -o -name '__pycache__' \) -print | wc -l)"
echo "PYC_COUNT=$PYC_COUNT"
if [ "$PYC_COUNT" -ne 0 ]; then
  echo "FAIL: found bytecode artifacts" >&2
  exit 1
fi
LEAK_HITS="$(grep -rnE '/pscratch/|/global/homes/|INC0268777|answer_keys|ghp_' "$REPO" --exclude-dir=.git --exclude='verify.sh' --exclude='check_md_hygiene.py' --exclude='common.py' --exclude='tamper_tests.py' | wc -l || true)"
echo "LEAK_HITS=$LEAK_HITS"
if [ "$LEAK_HITS" -ne 0 ]; then
  echo "FAIL: leak hits detected" >&2
  exit 1
fi

# 8. Manifest SHA-256 verification (if manifest.json exists)
if [ -f "$REPO/manifest.json" ]; then
  python3 -B - "$REPO" <<'PY'
import hashlib, json, os, sys
repo = sys.argv[1]
man = json.load(open(os.path.join(repo, "manifest.json")))
bad = []
for rel, exp in man["files"].items():
    p = os.path.join(repo, rel)
    if not os.path.isfile(p):
        bad.append((rel, "MISSING"))
        continue
    got = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if got != exp:
        bad.append((rel, f"MISMATCH {got[:12]}!={exp[:12]}"))
if bad:
    print("MANIFEST FAIL:", bad, file=sys.stderr)
    sys.exit(1)
print(f"MANIFEST PASS: {len(man['files'])} files verified")
PY
fi

echo "VERIFY_ALL=PASS"
