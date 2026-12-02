#!/usr/bin/env python3
"""
Cross-checks reconciliation.json (Claude + Codex + Gemini theta_1 receipts)
against pari_ss17_reg.log (independent PARI/GP completeness census and
ellpadicregulator computation) for all 17 supersingular primes p < 49,009.
"""

import json
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
RECON_PATH = OUT_DIR / "reconciliation.json"
PARI_LOG = OUT_DIR / "pari_ss17_reg.log"


def main():
    recon = json.loads(RECON_PATH.read_text(encoding="utf-8"))
    raw = PARI_LOG.read_bytes()
    text = raw.decode("utf-16") if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else raw.decode("utf-8")
    # Normalize log to clean UTF-8 on disk for git cleanliness
    PARI_LOG.write_text(text.replace("\r\n", "\n"), encoding="utf-8", newline="\n")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]

    meta = {}
    pari_rows = {}
    in_table = False
    for ln in lines:
        if ln.startswith("CENSUS_"):
            k, v = ln.split("=", 1)
            meta[k] = v
        elif ln.startswith("PRIME,"):
            in_table = True
        elif in_table:
            parts = ln.split(",")
            p = int(parts[0])
            pari_rows[p] = {
                "p": p,
                "v_Rw": int(parts[1]),
                "v_Rphiw": int(parts[2]),
                "neg_Rw_mod_p": int(parts[3]),
                "two_Rw_plus_Rphiw_mod_p": int(parts[4]),
                "elapsed_ms": int(parts[5]),
            }

    assert meta["CENSUS_ODD_PRIMES"] == "5035", f"Unexpected odd prime count: {meta}"
    assert meta["CENSUS_SS_COUNT"] == "17", f"Unexpected ss count: {meta}"
    assert meta["CENSUS_ALL_AP_ZERO"] == "1", f"Nonzero a_p found: {meta}"

    recon_primes = [r["p"] for r in recon["rows"]]
    pari_primes = sorted(pari_rows.keys())
    assert recon_primes == pari_primes, "Prime lists differ between reconciliation and PARI census!"

    merged = []
    for r in recon["rows"]:
        p = r["p"]
        pr = pari_rows[p]
        assert pr["v_Rw"] == 0 and pr["v_Rphiw"] == 0, f"Nonzero regulator valuation at {p}"
        assert r["c2_plus_full_mod_p"] == pr["neg_Rw_mod_p"], (
            f"BSD cross-check mismatch at {p}: c2_full={r['c2_plus_full_mod_p']} vs -Rw={pr['neg_Rw_mod_p']}"
        )
        assert pr["two_Rw_plus_Rphiw_mod_p"] != 0, f"Zero 2Rw+Rphiw at {p}"
        merged.append({
            **r,
            "pari_v_Rw": pr["v_Rw"],
            "pari_v_Rphiw": pr["v_Rphiw"],
            "pari_neg_Rw_mod_p": pr["neg_Rw_mod_p"],
            "pari_two_Rw_plus_Rphiw_mod_p": pr["two_Rw_plus_Rphiw_mod_p"],
            "pari_bsd_match": True,
            "pari_elapsed_ms": pr["elapsed_ms"],
        })

    out = {
        "census": meta,
        "total_verified": len(merged),
        "all_17_bsd_match": True,
        "rows": merged,
    }
    out_path = OUT_DIR / "table_ss49k.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"PARI COMPLETENESS & BSD CROSS-CHECK PASS: {len(merged)}/17 primes.")
    print("  CENSUS_ODD_PRIMES=5035, CENSUS_SS_COUNT=17, CENSUS_ALL_AP_ZERO=1")
    print("  c2_plus_full_mod_p == -R_{gamma,omega} mod p: 17/17 EXACT MATCH")
    print("  v_p(R_{gamma,omega}) = v_p(R_{gamma,phi(omega)}) = 0: 17/17")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
