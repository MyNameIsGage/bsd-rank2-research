"""Top-level verifier for the Equation (*) independent audit across all 3 curves.

Usage:
  python -B verified_data/equation_star_audit/verify.py
"""

import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
AUDIT_SCRIPT = HERE / "audit_all_curves.py"
RECEIPT_FILE = HERE / "audit_receipt.json"


def main():
    print("=" * 70)
    print("Independent Cross-Audit of Equation (*) and Kato Specialization")
    print("=" * 70)

    # 1. Run audit_all_curves.py
    print("\n[Step 1] Running full 3-curve audit across 201 cases in PARI/GP...")
    res = subprocess.run([sys.executable, "-B", str(AUDIT_SCRIPT)], text=True, capture_output=True)
    print(res.stdout)
    if res.returncode != 0:
        print("STDERR:", res.stderr)
        raise RuntimeError(f"audit_all_curves.py failed with exit code {res.returncode}")

    # 2. Verify audit receipt
    print("[Step 2] Verifying generated receipt structure and invariants...")
    assert RECEIPT_FILE.exists(), f"Missing receipt: {RECEIPT_FILE}"
    data = json.loads(RECEIPT_FILE.read_text(encoding="utf-8"))
    assert data["total_rows_audited"] == 201
    assert set(data["curves_audited"]) == {"389a1", "194040.cu1", "53295337.a1"}

    # Check summary statistics
    for s in data["summary_by_curve_and_q"]:
        curve = s["curve"]
        q = s["q"]
        assert s["norm_matches"] == s["total"], f"Normalized prediction mismatch on {curve} at q={q}"
        if curve == "53295337.a1":
            assert s["bare_matches"] == s["zero_control"], f"Bare prediction should only match zero controls on 53295337.a1"
            assert s["unit_observed"] == (-9) % q, f"Observed unit on 53295337.a1 must be -9 mod {q}"
        elif curve == "194040.cu1":
            assert s["unit_observed"] == (-8) % q, f"Observed unit on 194040.cu1 must be -8 mod {q}"
        elif curve == "389a1":
            assert s["unit_observed"] == (-2) % q, f"Observed unit on 389a1 must be -2 mod {q}"

    # Check individual row assertions
    for r in data["rows"]:
        assert r["equation_star_verified"] is True
        if r["w"] != 0:
            assert r["vq_J"] == 0, f"J not prime to q at r={r['r']}"
            assert r["vq_d"] == r["vq_card"], f"valuation of d mismatch at r={r['r']}"
            assert (r["J"] * r["detH"] - r["w"]**2) % r["q"] == 0, f"J * det(H) != w^2 mod q at r={r['r']}"

    print("[Step 3] All 201 rows and algebraic invariants successfully verified!")
    print("\nSummary per dataset:")
    for s in data["summary_by_curve_and_q"]:
        print(f"  - {s['curve']:12s} q={s['q']:2d}: {s['independent']} independent + {s['zero_control']} controls "
              f"-> Unit = {s['unit_observed']} (Normalized match: 100%)")
    print("\nVERIFICATION COMPLETE: ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
