"""Reconstruct the complete integer log histogram with the numerator-ordered kernel."""
from array import array
from concurrent.futures import ThreadPoolExecutor
import ctypes
import hashlib
import json
from math import comb
import os
from pathlib import Path
import sys
import tempfile
import time
import zlib

from run import HERE, ROOT, fields, gp_run, moment, save

ARCHIVE = ROOT / "verified_data/prime16231"


def compute(q):
    start = time.monotonic()
    selection = json.loads((HERE / f"symbols-{q}.json").read_text())
    a = fields(selection)["meta"][1]
    fixed = json.loads((ARCHIVE / "manin_table.json").read_text())
    table = fixed["numerators"]
    assert table == fields(selection)["table"] and len(table) == 390
    assert fixed["common_denominator"] == 1 and max(map(abs,table)) <= 2
    level = 389
    inv = [0] + [pow(t,-1,level) for t in range(1,level)]
    edges = (ctypes.c_int8*(level**2))(*[
        table[b*inv[c]%level] if c else table[level]
        for c in range(level) for b in range(level)])
    p_inverse = (ctypes.c_int32*q)(0, *[pow(t,-1,q) for t in range(1,q)])
    lifts = (ctypes.c_int32*q)(0, *[(pow(t,q,q*q)-t)//q for t in range(1,q)])
    half = (q*q-1)//2
    # The archived C kernel multiplies digit+p−teich[a] by inv[a] in uint32_t.
    assert ((half//q)+q)*(q-1) < 2**32 and q*q < 2**32
    bounds = [(s,min(s+20_000_000,half+1)) for s in range(1,half+1,20_000_000)]
    bins = [0]*q
    max_seconds = 0
    with tempfile.TemporaryDirectory(dir=HERE,prefix=".hist-build-") as folder:
        os.environ.update(TEMP=folder,TMP=folder,TMPDIR=folder)
        dll,_,compiler = moment.compile_native(folder,str(ARCHIVE/"finite_layer.c"))
        lib = ctypes.CDLL(str(dll))
        kernel = lib.accumulate_layer
        kernel.argtypes = [ctypes.c_uint32]*3 + [ctypes.POINTER(ctypes.c_int8),
            ctypes.POINTER(ctypes.c_int32),ctypes.POINTER(ctypes.c_int32),ctypes.POINTER(ctypes.c_int64)]
        kernel.restype = None
        def block(pair):
            tick = time.monotonic()
            data = (ctypes.c_int64*q)()
            kernel(pair[0],pair[1],q,edges,p_inverse,lifts,data)
            return data,time.monotonic()-tick
        with ThreadPoolExecutor(max_workers=4) as pool:
            for data,elapsed in pool.map(block,bounds):
                bins = [x+y for x,y in zip(bins,data)]
                max_seconds = max(max_seconds,elapsed)
        if os.name == "nt":
            from _ctypes import FreeLibrary
            FreeLibrary(lib._handle)
    # Each parent has one child in every log bin. Their total symbol is zero.
    checked = json.loads((HERE / f"moments-{q}.json").read_text())
    assert checked["moments"][3] == 0
    sums = [sum(comb(j,k)*v for j,v in enumerate(bins)) for k in range(4)]
    factor = pow(2*a*a,-1,q)
    coeff = [value*factor%q for value in sums]
    assert coeff[:3] == checked["coefficients_mod_q"]
    expected_binom_sum = (sums[2] if q == 139 else sum(comb(j,2)%q*v for j,v in enumerate(bins)))
    assert [sums[0],sums[1],expected_binom_sum] == checked["moments"][:3]
    J = (-(pow(level,q-1,q*q)-1)//q)%q
    pred = (-1-J*pow(2,-1,q))*coeff[2]%q
    failures = sum(v != bins[(-J-j)%q] for j,v in enumerate(bins))
    if q == 139:
        direct = fields(gp_run.gp_run(HERE/"cubic_control.gp", "cubic-direct-139"))
        assert bins == direct["fine"] and all(v==0 for v in direct["parent"])
        assert direct["result"] == [q,J,coeff,failures,pred]
    raw = array("i",bins)
    assert raw.itemsize == 4
    if sys.byteorder != "little": raw.byteswap()
    payload = raw.tobytes()
    name = f"histogram-{q}.i32le.zlib"
    (HERE/name).write_bytes(zlib.compress(payload,9))
    record = dict(q=q,trace=a,J=J,coefficients_mod_q=coeff,cubic_prediction=pred,
                  exact_reflection_failures=failures,checked_integer_bins=q,
                  finesum_integer_0_through_3=sums,all_integer_quadratic_controls_matched=True,
                  count_unit_residue_classes=q*(q-1),file=name,encoding="zlib compressed signed little-endian int32",
                  uncompressed_sha256=hashlib.sha256(payload).hexdigest(),compiler=compiler,
                  max_block_seconds=round(max_seconds,3),elapsed_seconds=round(time.monotonic()-start,3))
    save(f"cubic-{q}.json",record)
    print(json.dumps(record))
    assert failures == 0 and coeff[3] == pred


if __name__ == "__main__":
    compute(int(sys.argv[1]))
