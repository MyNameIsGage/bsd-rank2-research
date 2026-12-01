"""Evaluate a preregistered finite list of length-two Kurihara digits."""
import concurrent.futures
import ctypes as C
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import time
import zlib

here = Path(__file__).resolve().parent
upstream = here.parents[1] / "refined_mt" / "194040"
spec = importlib.util.spec_from_file_location("cochain", upstream / "sum.py")
cochain = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cochain)
p8 = C.POINTER(C.c_uint8)
p16 = C.POINTER(C.c_int16)
u = C.c_uint32

def logs(l, q, g):
    values = bytearray(l)
    a = 1
    for j in range(l-1):
        values[a] = j % q
        a = a*g % l
        assert a != 1 or j == l-2
    return (C.c_uint8 * l).from_buffer_copy(values)

def emit(record):
    print(json.dumps(record, separators=(",",":")), flush=True)

def main():
    q = int(sys.argv[1])
    pairs = [list(map(int, token.split(","))) for token in sys.argv[2:]]
    rows = {r["l"]: r for r in json.loads((here / "S1-result.json").read_text())["rows"] if r["q"] == q}
    extra = here / "S4-stdout.txt"
    if extra.is_file():
        for line in extra.read_text().splitlines():
            candidate = json.loads(line)
            if candidate["q"] == q and "l" in candidate:
                rows[candidate["l"]] = candidate
    archive = json.loads((upstream / "bins.json").read_text())
    raw = zlib.decompress((upstream / "edges.i16.zlib").read_bytes())
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == archive["edge_sha256"] and sys.byteorder == "little" and len(raw)==580608*2
    edges = (C.c_int16*580608).from_buffer_copy(raw)
    lut = cochain.lookup()
    table = (C.c_uint8 * len(lut)).from_buffer_copy(lut)
    with tempfile.TemporaryDirectory() as build:
        path, _, version = cochain.compile_native(build, str(here / "mixed.c"))
        lib = C.CDLL(str(path))
        lib.twice_symbol.argtypes = [p8,p16,u,u]
        controls = {str(d): [lib.twice_symbol(table,edges,a,d) for a in range(1,d)] for d in (13,17,19)}
        assert controls == archive["control_twice_symbols"]
        emit({"control_twice_symbols_matched":sum(map(len,controls.values())), "edge_sha256":digest,
              "compiler":version, "python":sys.version.split()[0], "q":q})
        lib.mixed_slice.argtypes = [p8,p16,u,u,p8,p8,u,u]
        lib.mixed_slice.restype = C.c_int64
        for l,m in pairs:
            assert l != m and l*m < 2**31
            start = time.monotonic()
            v,w = rows[l],rows[m]
            log_l, log_m = logs(l,q,v["g"]), logs(m,q,w["g"])
            half = (l*m-1)//2
            cut = [1+half*i//4 for i in range(5)]
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                futures = [pool.submit(lib.mixed_slice,table,edges,l,m,log_l,log_m,a,b)
                           for a,b in zip(cut,cut[1:])]
                integer = sum(f.result() for f in futures)
            det = (v["x"]*w["y"] - v["y"]*w["x"]) % q
            tau_product = None if v["tau"] is None or w["tau"] is None else v["tau"]*w["tau"] % q
            assert not det or tau_product is not None
            weight = tau_product*det**2 % q if det else 0
            emit(dict(q=q,l=l,m=m,n=l*m,det=det,tau_product=tau_product,
                      weight=weight,mixed_component_integer=integer,component=integer%q,
                      full=integer*pow(2,-1,q)%q,
                      component_ratio=integer*pow(weight,-1,q)%q if weight else None,
                      seconds=round(time.monotonic()-start,3)))
        # Windows locks a loaded DLL; release it before the temporary directory closes.
        if sys.platform == "win32":
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)

if __name__ == "__main__":
    main()
