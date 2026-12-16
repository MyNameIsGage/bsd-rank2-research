"""
Moonshot Probe 2D: Testing the Tamagawa Cancellation Dichotomy across small-conductor
rank-2 curves with q | Tam_E (q in {5, 7, 11, 13}) and #Sha_an = 1.
Checks whether E(Q) -> Phi_ell[q] being surjective vs. trivial dictates whether
Bullach-Honnor's depth-one non-split h_r(q) survives q | Tam_E or vanishes identically!
"""
import json
import os
import subprocess
import time
from pathlib import Path

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)
OUT_DIR = Path(__file__).resolve().parent
CAND_PATH = OUT_DIR.parents[1] / "experiments" / "anomalous_prime_census" / "candidates.json"


def run_gp(code: str, timeout: int = 85) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "1G"],
        input="default(parisizemax, 2G);\n" + code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err_lines = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err_lines:
        raise RuntimeError("\n".join(err_lines))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def main():
    t0 = time.time()
    data = json.loads(CAND_PATH.read_text(encoding="utf-8"))
    seen = set()
    targets = []
    for c in data["candidates"]:
        if c["rank"] != 2 or c["conductor"] >= 3500:
            continue
        for q in (5, 7, 11, 13):
            if c["tam"] % q == 0:
                key = (c["label"], q)
                if key not in seen:
                    seen.add(key)
                    targets.append((c["label"], c["conductor"], c["tam"], q, c["ainvs"], c["gens"]))
    targets.sort(key=lambda x: x[1])
    print(f"Found {len(targets)} small-conductor (N<3500) rank-2 (curve, q|Tam) pairs:")
    for t in targets:
        print(" ", t[:4])

    # Build GP script
    calls = []
    for lbl, N, tam, q, ainvs, gens in targets[:8]:
        a_str = "[" + ",".join(map(str, ainvs)) + "]"
        P_str = "[" + ",".join(gens[0]) + "]"
        Q_str = "[" + ",".join(gens[1]) + "]"
        calls.append(f'test_tam("{lbl}", {a_str}, {P_str}, {Q_str}, {q});')

    gp_code = r"""
check_E0(E, pt, ell) = {
  my(x = pt[1], y = pt[2]);
  if(valuation(denominator(x), ell) > 0, return(1));
  my(a1=E.a1, a2=E.a2, a3=E.a3, a4=E.a4, a6=E.a6);
  my(fx = (3*x^2 + 2*a2*x + a4 - a1*y) % ell);
  my(fy = (2*y + a1*x + a3) % ell);
  return(!(fx == 0 && fy == 0));
};

test_tam(lbl, ainvs, P, Q, q) = {
  my(E = ellinit(ainvs), g = ellglobalred(E), N = g[1], tam = g[3], iso = #ellisomat(E)[1]);
  my(fN = factor(N), badq = 0);
  for(i = 1, matsize(fN)[1],
    my(ell = fN[i,1], lr = elllocalred(E, ell));
    if(lr[4] % q == 0, badq = ell);
  );
  my(p0 = check_E0(E, P, badq), q0 = check_E0(E, Q, badq));
  my(surj_phi = !(p0 && q0));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(invD = lift(Mod(Dden, q)^(-1)));
  my(cnt = 0, nz = 0, r = 2, hlist = List());
  while(cnt < 10,
    r = nextprime(r + 1);
    if(N % r == 0 || r == q || (r - 1) % q != 0, next);
    my(groot = lift(znprimroot(r)), u = Mod(1, r), V = vector(q));
    for(i = 0, r - 2,
      V[1 + ((-i) % q)] += Dden * mseval(M, s, [oo, lift(u)/r]);
      u *= groot;
    );
    my(c2 = (sum(j = 1, q, binomial(j - 1, 2) * V[j]) * invD) % q);
    cnt++;
    if(c2 != 0, nz++);
    listput(hlist, [r, c2]);
  );
  printf("TAMQ|%s|q=%d|N=%d|tam=%d|iso=%d|bad_ell=%d|P_in_E0=%d|Q_in_E0=%d|hits_Phi=%d|nz=%d/%d|first5=%s\n",
         lbl, q, N, tam, iso, badq, p0, q0, surj_phi, nz, cnt, Str(Vec(hlist)[1..5]));
};
""" + "\n".join(calls)

    lines = run_gp(gp_code)
    for line in lines:
        print(line)
    print(f"Elapsed: {time.time() - t0:.2f}s")
    (OUT_DIR / "probe2d_tamagawa_dichotomy.log").write_text(
        "\n".join(lines) + f"\nElapsed: {time.time() - t0:.2f}s\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
