"""Replay fixed-prime spot checks. The peer's Python and GP sources are never imported."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = "7084db8"
PRIMES = {139: 611181424853, 149: 1042156455871}


def archive(name):
    blob = subprocess.check_output(
        ["git", "show", f"{SOURCE}:verified_data/kurihara_length2/{name}"], cwd=ROOT)
    return json.loads(blob), hashlib.sha256(blob).hexdigest()


def check(test, label):
    if not test:
        raise ValueError(label)


def readback(q, r, data):
    lines = {}
    for line in data.splitlines():
        if not line.strip():
            continue
        tag, vals = line.split(" ", 1)
        lines.setdefault(tag, []).append(json.loads(vals))
    check(lines["end"] == [[q, r]], "GP completion")
    prefix = f"witness_q{q}_r{r}"
    witness, digest = archive(prefix + ".json")
    partial, partial_digest = archive(prefix + ".partial.json")
    (p, ell, trace, card, fr_trace, group, g, log_389, progression), = lines["local"]
    expect = witness["eligibility"]
    check([p, ell, trace, card, fr_trace, group, g, log_389, progression] == [
        q, r, expect["a_q"], expect["card_E_Fq"], expect["a_r"], expect["group"],
        witness["g"], witness["log_g_389"], expect["r_minus_1_mod_2q2"]],
          "independent local arithmetic versus archive")
    check(trace % q != 0 and card % q != 0, "ordinary nonanomalous")
    samples = lines["sample"]
    check(len({row[0] for row in samples}) == 4*q, "distinct samples")
    check(Counter(row[3] for row in samples) == {j: 4 for j in range(q)}, "all bins sampled")
    for k, a, t, j, jp, direct, farey, reflected, negative in samples:
        check(a == pow(g,k,r) and t == (-pow(389*a,-1,r))%r, "Fricke pairing")
        check(direct == farey == reflected == negative, "direct and Farey symbols")
    m = (r-1)//2
    c = -log_389 % m
    fixed = [(k, a, symbol) for k, a, symbol in lines.get("fixed", [])]
    check(sorted(k for k,a,s in fixed) == sorted(witness["fricke"]["fixed"]),
          "fixed exponents versus archive")
    check(all(2*k % m == c and a == pow(g,k,r) for k,a,s in fixed), "fixed cusps")
    blocks = [partial["done"][str(i)] for i in range(64)]
    check(len(partial["done"]) == 64, "archive block count")
    check(all(len(b["bins"]) == q and b["lo"] < b["hi"] for b in blocks),
          "archive superblock dimensions")
    check(all(a["hi"] == b["lo"] for a, b in zip(blocks, blocks[1:])), "contiguous superblocks")
    check(2*(blocks[-1]["hi"] - blocks[0]["lo"]) + len(fixed) == m, "orbit coverage")
    bins = [sum(block["bins"][j] for block in blocks) for j in range(q)]
    for k, a, y in fixed:
        bins[-k % q] += y
    bins = [2*s for s in bins]
    check(bins == witness["bins"], "independently assembled bins")
    check(all(bins[j] == bins[(-c-j) % q] for j in range(q)), "Fricke bin reflection")
    moments = [sum(bins), sum(j*s for j,s in enumerate(bins)),
               sum(j*(j-1)//2*s for j,s in enumerate(bins))]
    check(moments[0] == witness["sum_bins"] == 0, "exact bin sum")
    digits = [x % q for x in moments]
    check(digits == [witness["moment_const"],witness["moment_lin"],witness["h_r"]],
          "archived moments")
    pt1,pt2,e,a,b,w2,pred = lines["pair"][0]
    check((pow(e,-1,q)*(a[0]*b[1]-a[1]*b[0]))**2 % q == w2, "Tate determinant")
    return dict(coefficient_prime=q, auxiliary_prime=r, a_q=trace, card_E_Fq=card,
                reduction_type="ordinary, nonanomalous", a_r=fr_trace, group=group,
                least_primitive_root=g, log_g_389=log_389, fricke_fixed=fixed,
                samples=len(samples), nonzero_samples=sum(row[5]!=0 for row in samples),
                independent_farey_matches=len(samples), fricke_matches=len(samples),
                archived_superblocks_checked=len(blocks), archived_bins_reassembled=q,
                integer_moments=moments, modular_moments=digits,
                finite_field_check=dict(torsion_basis=[pt1,pt2],weil_log=e,
                    tate_logs=[a,b],w_squared=w2,predicted_h=pred,agrees=(pred==digits[2])),
                source_commit=SOURCE, archive_sha256=digest, partial_sha256=partial_digest)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("q", type=int, choices=PRIMES)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp.exe"))
    args = parser.parse_args()
    q = args.q
    r = PRIMES[q]
    env = dict(os.environ, KURI_Q=str(q), KURI_R=str(r))
    start = time.monotonic()
    proc = subprocess.run([args.gp, "-fq", "-s", "128M", "probe.gp"], cwd=HERE,
                          env=env, timeout=75, capture_output=True, text=True)
    elapsed = round(time.monotonic()-start, 3)
    (HERE/f"W{q}-stdout.txt").write_text(proc.stdout, encoding="utf-8", newline="\n")
    result = dict(timeout_seconds=75, gp_seconds=elapsed, exit_code=proc.returncode,
                  stderr=proc.stderr, all_checks_passed=False)
    try:
        check(not proc.stderr and proc.returncode == 0, "GP process failed")
        result.update(readback(q, r, proc.stdout))
        result["all_checks_passed"] = True
    finally:
        (HERE/f"W{q}-result.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
