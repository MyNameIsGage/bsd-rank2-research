"""Direct point counts, higher-precision heights and supersingular companion."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes
import hashlib
import json
import os
import sys
import tempfile
from scan import BASIS, DATA, HERE, MODEL, UPPER, run_gp

sys.path.insert(0, str(DATA / "prime16231"))
from finite_layer import compile_native


def count_all(rows, workers):
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        path, _, version = compile_native(directory, str(HERE / "traces.c"))
        lib = ctypes.CDLL(str(path))
        integer = ctypes.c_int32
        ptr = ctypes.POINTER(integer)
        lib.count_traces.argtypes = [ptr, integer, ptr, ptr]
        lib.count_traces.restype = None
        def one(batch):
            qs = [int(r["p"]) for r in batch]
            buf = (integer * len(qs))()
            tags = (integer * (UPPER+1))()
            lib.count_traces((integer*len(qs))(*qs), len(qs), tags, buf)
            if list(buf) != [int(r["ap"]) for r in batch]:
                raise ValueError(f"independent trace mismatch in {qs[0]}..{qs[-1]}")
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(one, [rows[i::workers] for i in range(workers)]))
    return version


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    with (HERE / "regulators.csv").open(encoding="ascii",newline="") as f:
        rows = list(csv.DictReader(f))
    compiler = count_all(rows,args.workers)
    qs = [int(r["p"]) for r in rows if r["method"]=="supersingular"]
    ordinary = {int(r["p"]):r for r in rows if r["valuation"]!=""}
    special = {p for p,r in ordinary.items() if int(r["valuation"])!=0}
    for bound in (5,13,50000,100000,150000,199990):
        special.add(next(p for p in ordinary if p>=bound))
    controls = (HERE/"controls.gp").read_text(encoding="ascii")
    frame = f"E=ellinit({MODEL});P={BASIS};\n"
    def one(item):
        op, primes = item
        commands = [controls,frame]
        commands.extend(f"iferr({op}(E,P,{p}),e,print(e);quit(1));" for p in primes)
        commands.append("quit(0)")
        numbers = [json.loads(s) for s in run_gp(args.gp,"\n".join(commands)+"\n")]
        if [x[0] for x in numbers] != primes:
            raise ValueError(f"bad or missing {op} output")
        return numbers
    groups = [("supersingular", qs)] + [("ordinary", sorted(special)[i::3]) for i in range(3)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        ss, *batches = list(pool.map(one,groups))
    checked = []
    for p,(v,u,k),precision in sorted(row for batch in batches for row in batch):
        expect = ordinary[p]
        if v!=int(expect["valuation"]) or u%p!=int(expect["leading_digit"]):
            raise ValueError(f"canonical regulator mismatch at {p}")
        checked.append(dict(q=p,v_reg_gamma=v,unit_mod_q_to_k=u,k=k,absolute_working_precision=precision))
    gp_version = json.loads(run_gp(args.gp,"print(version());\nquit(0)\n")[0])
    report = dict(pari_version=gp_version, compiler=compiler,
                  census_sha256_lf=hashlib.sha256((HERE/"regulators.csv").read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
                  independent_exact_point_count_primes=len(rows), ordinary_canonical_regulator_controls=checked,
                  supersingular_integral_basis_regulator=[
                      dict(q=p, omega=dict(v=a[0],unit=a[1],k=a[2]),x_omega=dict(v=b[0],unit=b[1],k=b[2]),
                           pari_frobenius_basis_control=bool(flag)) for p,a,b,flag in ss])
    (HERE/"checks.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")
    print(f"{len(rows)} independent point counts, {len(checked)} canonical regulators, {len(ss)} vector regulators")


if __name__ == "__main__":
    main()
