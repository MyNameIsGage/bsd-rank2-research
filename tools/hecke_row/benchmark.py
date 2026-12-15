"""Fresh process comparison. The direct arm uses PARI msfromell and mseval."""
import argparse
import json
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
CASES = ["389a1","446d1","709a1","1873a1","5077a1","8699a1"]


def run(label, arm, gp):
    cmd = [sys.executable, "-B", "hecke_row.py", label, "-p", "7", "--mod", "p2",
           "--stack-mb", "1536", "--profile", "--timeout", "70"]
    if gp:
        cmd += ["--gp", gp]
    cmd += ["--engine","fricke"] if arm=="rows" else ["--baseline"]
    t = perf_counter()
    r = subprocess.run(cmd,cwd=HERE,capture_output=True,text=True,timeout=80)
    elapsed = perf_counter()-t
    if r.returncode:
        raise ValueError(r.stderr or r.stdout)
    data = json.loads(r.stdout)
    data["wall_seconds"] = round(elapsed,6)
    value = data.pop("result")
    if arm=="rows":
        data["coefficients"] = value["integral"]["coefficients"]
        data["pari"] = value["pari"]
    else:
        data["coefficients"] = value
    return data


def summarize(rows):
    return dict(wall_ms=round(1000*median(x["wall_seconds"] for x in rows),2),
                peak_python_kib=max(x["python_peak_kib"] for x in rows),
                peak_gp_kib=max(x["gp_peak_kib"] for x in rows),
                peak_process_kib=max(max(x["python_peak_kib"],x["gp_peak_kib"]) for x in rows))


def render(receipt):
    text = [
        "# Fresh-process benchmark", "",
        "At p = 7 modulo 49, the CLI uses the batched Fricke rows. "
        "The control builds the full PARI plus space with `msfromell` and performs unpaired "
        "direct `mseval` sums at frozen depth, including the old symbol. Both runs include "
        "startup, rank and height work. Every coefficient through the rank must agree.", "",
        f"{receipt['platform']}, Python {receipt['python']}, GP {receipt['pari']}. "
        f"Median wall time over {receipt['repetitions']} launches per arm in alternating order. "
        "Memory is the highest peak resident set of either single process across the launches, "
        "in MiB. It is not a simultaneous process-tree measurement. "
        "The [measurements](benchmark.json) also give separate GP and Python peaks. "
        "Ratios above one favor the CLI.", "",
        "| Curve | Rank | c_r | CLI ms | Direct ms | Direct/CLI | CLI MiB | Direct MiB |",
        "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for label, item in receipt["cases"].items():
        a,b = item["rows_summary"],item["direct_summary"]
        ratio = b["wall_ms"]/a["wall_ms"]
        text.append(f'| {label} | {len(item["coefficients"])-1} | {item["coefficients"][-1]} '
                    f'| {a["wall_ms"]:.2f} | {b["wall_ms"]:.2f} | {ratio:.2f}× '
                    f'| {a["peak_process_kib"]/1024:.1f} | {b["peak_process_kib"]/1024:.1f} |')
    text.extend(["", "These figures concern the complete commands, including Python overhead. "
                 "At low level GP can win. The Fricke path trades the level space for a grid "
                 "quadratic in the final denominator. Do not extrapolate this small-prime "
                 "comparison to large primes, p³, or the general non-squarefree backend."])
    return "\n".join(text)+"\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp")
    ap.add_argument("--write",action="store_true")
    ap.add_argument("--repetitions",type=int,default=3)
    args = ap.parse_args()
    if args.repetitions<1:
        ap.error("positive repetition count required")
    record = dict(platform=f"{platform.system()} {platform.machine()}",
                  python=platform.python_version(),p=7,mod="p2",repetitions=args.repetitions,cases={})
    for label in CASES:
        case = {"rows":[],"direct":[]}
        for i in range(args.repetitions):
            for arm in (["rows","direct"] if i%2==0 else ["direct","rows"]):
                data = run(label,arm,args.gp)
                case[arm].append(data)
                if case.setdefault("coefficients",data["coefficients"])!=data["coefficients"]:
                    raise ValueError(f"coefficient mismatch on {label}")
        for arm in ("rows","direct"):
            case[arm+"_summary"] = summarize(case[arm])
        record["pari"] = ".".join(map(str,case["rows"][0]["pari"]))
        record["cases"][label] = case
    table = render(record)
    print(table)
    if args.write:
        (HERE/"benchmark.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf8",newline="\n")
        (HERE/"BENCHMARK.md").write_text(table,encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
