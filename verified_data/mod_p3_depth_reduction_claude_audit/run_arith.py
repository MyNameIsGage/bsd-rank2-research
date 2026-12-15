"""Claude audit Exp 7: PARI arithmetic + a_n export for 389a1, 709a1, 571b1, 433a1 (own template; points from ellrank+saturation)."""
import math, subprocess, sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
GP = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
SP = pathlib.Path("C:/Users/BanyAI/AppData/Local/Temp/claude/s/790733743853/scratchpad")
CURVES = {  # id: (ainvs, N, max p, depth needed = 5 for r in [p, p^2) tests)
 "389a1": ([0,1,1,-2,0], 389), "709a1": ([0,-1,1,-2,0], 709),
 "571b1": ([0,1,1,-4,2], 571), "433a1": ([1,0,0,0,1], 433)}
PRIMES = {"389a1": [3,5,7,11], "709a1": [3,5,7], "571b1": [5], "433a1": [5]}
def main(ids):
    tpl = (HERE / "arith_template.gp").read_text()
    for cid in ids:
        ainvs, N = CURVES[cid]
        for p in PRIMES[cid]:
            depth = 6 if p == 3 else 5 if p <= 7 else 4
            nmax = math.ceil(4.2 * p ** depth * math.sqrt(N)) + 100
            tag = f"{cid}_p{p}"; an = SP / f"an7_{tag}.txt"
            if an.exists(): an.unlink()
            code = (tpl.replace("AINVS", str(ainvs)).replace("PRIME", str(p)).replace("TWIST_D", "0").replace("PREC", "10")
                    .replace("AN_PATH", '"' + str(an).replace("\\", "/") + '"').replace("NMAX", str(nmax)))
            g = SP / f"arith7_{tag}.gp"; g.write_text(code)
            r = subprocess.run([GP, "-q", "-f", "-s", "512M", str(g)], capture_output=True, text=True)
            (HERE / "receipts" / f"arith_{tag}.txt").write_text(r.stdout + ("\nSTDERR:\n" + r.stderr if "***" in r.stderr else ""))
            print(tag, "rc", r.returncode, "stderr_err" if "***" in r.stderr.replace("Warning", "") else "ok")
if __name__ == "__main__": main(sys.argv[1:] or list(CURVES))
