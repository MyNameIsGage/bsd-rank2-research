"""Check both Teichmuller cosets of the last row at the largest census prime.

Does every native bin match direct GP evaluation at +/-omega*(1+p)^j?
The GP subrun is bounded at 85 seconds. Pass the GP executable as an argument.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

from run import HERE, INT, build


REFERENCE_GP = """
check() = {
  my(E=ellinit([0,1,1,-2,0]), M, xp, p=45161, m=p^2, r=(p-1)/2);
  my(omega=Mod(r,m)^p, unit=omega, a, pos, neg);
  if(ellap(E,p) != 0 || omega^(p-1) != 1, error("curve or lift"));
  [M,xp]=msfromell(E,1);
  for(j=0,p-1,
    a=lift(unit);
    pos=mseval(M,xp,[oo,a/m]);
    neg=mseval(M,xp,[oo,(m-a)/m]);
    if(pos != neg, error("evenness at ",j));
    print(pos+neg);
    unit *= 1+p;
  );
  if(unit != omega, error("orbit closure"));
};
iferr(check(),e,print(e);quit(1));
quit;
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gp", help="PARI/GP executable")
    args = parser.parse_args()
    p = 45161
    row = (p - 1) // 2
    gp = subprocess.run([args.gp, "-fq"], input=REFERENCE_GP, text=True,
                        capture_output=True, timeout=85, check=True)
    if gp.stderr.strip():
        raise ValueError(gp.stderr)
    direct = list(map(int, gp.stdout.splitlines()))
    if len(direct) != p:
        raise ValueError(f"expected {p} GP bins, got {len(direct)}")
    values = list(map(int, (HERE / "manin_connected.txt").read_text().split()))
    if len(values) != 390:
        raise ValueError("expected 390 Manin symbols")
    table = (INT * len(values))(*values)
    bins = (INT * p)()
    with tempfile.TemporaryDirectory() as temporary:
        native = build(Path(temporary))
        try:
            if native.evaluate(p, row, row, table, bins):
                raise ValueError("native row failed")
        finally:
            if os.name == "nt":
                import _ctypes
                _ctypes.FreeLibrary(native._handle)
    for j, (actual, expected) in enumerate(zip(bins, direct)):
        if actual != expected:
            raise ValueError(f"j={j}: native {actual}, GP {expected}")
    payload = (",".join(map(str, direct)) + "\n").encode("ascii")
    print(json.dumps(dict(p=p, residue=row, units_checked=2*p, matched_bins=p,
                          connected_row_sha256=hashlib.sha256(payload).hexdigest()),
                     indent=2))


if __name__ == "__main__":
    main()
