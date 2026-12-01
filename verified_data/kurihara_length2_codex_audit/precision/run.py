"""Run one preregistered composite-modulus Manin calculation with an 80 s deadline."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
GP_SOURCE = HERE / "eligibility.gp"
KERNEL = ROOT / "verified_data/equal_slope_determinant/primary/manin.ps1"
CASES = {"transverse": (5351, 10651), "same-line": (10651, 13151)}


def rows(raw, key):
    return [json.loads(line[len(key)+1:]) for line in raw.splitlines() if line.startswith(key+" ")]


def run(case, gp):
    l, t = CASES[case]
    started = time.monotonic()
    temp = HERE / "temp" / case
    temp.mkdir(exist_ok=True, parents=True)
    env = {**os.environ, "AUDIT_L": str(l), "AUDIT_T": str(t), "TEMP": str(temp), "TMP": str(temp)}
    log = []
    receipt = {"pair": [l,t], "curve": "389a1", "q": 5, "log_modulus": 25, "deadline_seconds": 80,
               "case": case, "source_sha256": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
               for p in (HERE/"plan.md", Path(__file__).resolve(), GP_SOURCE, KERNEL)}}

    def command(argv, payload=None):
        result = subprocess.run(argv, input=payload, capture_output=True, text=True, cwd=ROOT,
                                env=env, timeout=80-(time.monotonic()-started))
        log.extend((result.stdout, result.stderr))
        if result.returncode or "***" in result.stderr:
            raise ValueError(f"command failed ({result.returncode}): {(result.stdout+result.stderr)[-350:]}")
        return result.stdout

    try:
        raw = command([gp, "-fq", "-s", "128M", str(GP_SOURCE)])
        A, B = rows(raw, "local")
        control, = rows(raw, "control")
        table, = rows(raw, "table")
        det = (A[6]*B[7]-A[7]*B[6])%5
        if not raw.rstrip().endswith("done") or len(table)!=390 or [A[0],B[0]]!=[l,t]:
            raise ValueError("GP coverage error")
        if (det==0) != (case=="same-line"):
            raise ValueError("local data disagree with D1")
        receipt.update(gp_version=rows(raw,"version")[0], local=[A,B],
                       local_columns=["ell","card","a_ell","v5(ell-1)","v5(card)","primitive_root",
                                      "P5","Q5","P25","Q25"], det_mod5=det,det_mod25=(A[8]*B[9]-A[9]*B[8])%25,
                       direct_control=control)
        jobs=[table,[25,2],control[:4]+[25],[l,t,A[5],B[5],25]]
        packed="".join(",".join(map(str,row))+"\n" for row in jobs)
        evaluated = command(["pwsh", "-NoProfile", "-NonInteractive", "-File", str(KERNEL)], packed)
        ctrl, actual = rows(evaluated,"pair")
        if ctrl != [control[0],control[1],control[4],control[5]]:
            raise ValueError("mod-25 direct GP integer control failed")
        if actual[:2]!=[l,t] or actual[3]!=actual[2]%25:
            raise ValueError("Manin output inconsistency")
        digit=actual[3]
        # A violation of the predictions is a valid empirical result, not a run failure.
        receipt.update(status="complete", mixed_integer=actual[2], D_mod25=digit, D_mod5=digit%5,
                       pair_modulus_5_exponent=min(A[3],A[4],B[3],B[4]),
                       valuation_class="at least 2" if digit==0 else ("exactly 1" if digit%5==0 else "exactly 0"),
                       satisfies_mod5_prediction=(digit%5!=0)==(det!=0))
    except subprocess.TimeoutExpired as exc:
        log.extend([v.decode(errors="replace") if isinstance(v,bytes) else v for v in (exc.stdout or "",exc.stderr or "")])
        receipt.update(status="timeout")
    except Exception as exc:
        receipt.update(status="failure",error=str(exc))
    receipt["elapsed_seconds"]=round(time.monotonic()-started,3)
    (HERE/(case+"-raw.txt")).write_text("\n".join(log),encoding="utf-8")
    (HERE/(case+"-receipt.json")).write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt))
    return receipt["status"]=="complete"


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=tuple(CASES))
    parser.add_argument("--gp",required=True)
    options=parser.parse_args()
    raise SystemExit(not run(options.case,options.gp))
