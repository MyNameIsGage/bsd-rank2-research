"""PARI/GP subprocess boundary, curve resolution, and arithmetic inputs."""
import json
from fractions import Fraction
from math import lcm
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
LABEL = re.compile(r"([1-9][0-9]{0,9})(\.?)([a-z]{1,8})([1-9][0-9]{0,4})")
# Mirrored public examples. The dotted names are actual crosswalk entries.
# Model and optional rank-search hints, never expected answers.
SAMPLES = {
    "11a1": ("11.a2", [0,-1,1,-10,-20]),
    "11a2": ("11.a1", [0,-1,1,-7820,-263580]),
    "37a1": ("37.a1", [0,0,1,-1,0]),
    "389a1": ("389.a1", [0,1,1,-2,0]),
    "433a1": ("433.a1", [1,0,0,0,1]),
    "446d1": ("446.a1", [1,-1,0,-4,4]),
    "571b1": ("571.a1", [0,1,1,-4,2]),
    "664a1": ("664.a1", [0,0,0,-7,10]),
    "709a1": ("709.a1", [0,-1,1,-2,0]),
    "997c1": ("997.a1", [0,-1,1,-24,54]),
    "1141a1": ("1141.a1", [1,0,0,-27,94]),
    "1873a1": ("1873.a1", [1,-1,1,-1,2]),
    "5077a1": ("5077.a1", [0,0,1,-7,6]),
    "8699a1": ("8699.a1", [0,1,1,-31,57]),
    "16811a1": ("16811.a1", [0,0,1,-1,6]),
    "18562c1": ("18562.a1", [1,0,1,-20,30]),
    "18745a1": ("18745.a1", [0,1,1,-146,636]),
    "234446a1": ("234446.a1", [1,-1,0,-79,289]),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def peak_kib(proc=None):
    """Peak resident memory of a single process, where supplied by the OS."""
    if sys.platform == "win32":
        import ctypes as ct
        kernel, psapi = ct.windll.kernel32, ct.windll.psapi
        kernel.GetCurrentProcess.restype = ct.c_void_p
        handle = kernel.GetCurrentProcess() if proc is None else int(proc._handle)
        # PROCESS_MEMORY_COUNTERS has two DWORDs, then eight SIZE_Ts.
        class Counters(ct.Structure):
            _fields_ = [("size", ct.c_uint32), ("faults", ct.c_uint32),
                        ("values", ct.c_size_t * 8)]
        c = Counters()
        c.size = ct.sizeof(c)
        if not psapi.GetProcessMemoryInfo(ct.c_void_p(handle), ct.byref(c), c.size):
            raise OSError("GetProcessMemoryInfo")
        return c.values[0] // 1024
    import resource
    who = resource.RUSAGE_SELF if proc is None else resource.RUSAGE_CHILDREN
    return resource.getrusage(who).ru_maxrss // (1024 if sys.platform == "darwin" else 1)


class Pari:
    def __init__(self, gp=None, stack=512, timeout=80, profile=False):
        self.exe = shutil.which(gp or os.getenv("BSD_GP") or "gp")
        require(self.exe, "Set BSD_GP or pass --gp with the path to PARI/GP")
        self.exe = str(Path(self.exe).resolve())
        self.stack, self.timeout, self.profile = stack, timeout, profile
        self.peak = 0

    def run(self, commands):
        # All mathematical inputs are generated from typed integers.
        program = 'read("backend.gp");\nsetrand(1);\n'+commands+'\nprint("DONE");\nquit;\n'
        with subprocess.Popen([self.exe, "-q", "-f", "-s", f"{self.stack}M"],
                              cwd=HERE, text=True, stdin=subprocess.PIPE,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE) as proc:
            try:
                out, err = proc.communicate(program, timeout=self.timeout)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.communicate()
                raise ValueError(f"GP exceeded {self.timeout} seconds") from None
            if self.profile:
                self.peak = max(self.peak, peak_kib(proc))
        lines = out.splitlines()
        require(not proc.returncode and not err.strip() and lines[-1:] == ["DONE"],
                "PARI/GP: "+(err or out or str(proc.returncode))[:1200].strip())
        return lines[:-1]


def model_vector(a):
    require(type(a) is list and len(a)==5 and all(type(i) is int for i in a),
            "Expected five integer Weierstrass coefficients")
    return a


def ecdata_files(base, table, n):
    start = n//10000*10000
    filename = f"{table}.{start:05d}-{start+9999:05d}"
    for path in (base/table/filename, base/filename):
        if path.is_file():
            with path.open(encoding="ascii") as f:
                for line in f:
                    if line.startswith(f"{n} "):
                        yield line.split()
            return


def remote_rows(table,n):
    # Opt-in only. Fetch numeric data at an immutable public revision.
    from urllib.request import urlopen
    start = n//10000*10000
    require(start<500000, "outside the pinned data range, supply a model")
    shard = f"{start:05d}-{start+9999:05d}"
    url = ("https://raw.githubusercontent.com/JohnCremona/ecdata/"
           f"6fedd3ab463a70e52061ebc0b04832ad19fd2e01/{table}/{table}.{shard}")
    with urlopen(url, timeout=20) as response:
        blob = response.read(32*1024**2+1)
    require(len(blob)<=32*1024**2, "oversized catalogue shard")
    for line in blob.decode("ascii").splitlines():
        if line.startswith(f"{n} "):
            yield line.split()


def resolve(curve, gp, ecdata=None, fetch=False):
    if curve.startswith("["):
        items = curve.strip()
        require(items.endswith("]"),"missing closing bracket")
        terms = [x.strip() for x in items[1:-1].split(",")]
        require(len(terms)==5 and all(re.fullmatch(r"[+-]?[0-9]+(?:/[1-9][0-9]*)?",x)
                                      for x in terms),"expected five integer or rational coefficients")
        values = [Fraction(x) for x in terms]
        scale = lcm(*(x.denominator for x in values))
        return [int(x*scale**i) for i,x in zip((1,2,3,4,6),values)], None
    match = LABEL.fullmatch(curve)
    require(match, "Use a Cremona/LMFDB label or a JSON list of five integers")
    n = int(match[1])
    for cremona, (lmfdb, a) in SAMPLES.items():
        if curve in (cremona, lmfdb):
            return a, n
    def table(name):
        if ecdata:
            yield from ecdata_files(ecdata,name,n)
        elif fetch:
            yield from remote_rows(name,n)

    if match[2]:
        labels = table("alllabels")
        names = ["".join(row[:3]) for row in labels
                 if len(row)==6 and f"{row[3]}.{row[4]}{row[5]}"==curve]
        require(len(names)==1 and LABEL.fullmatch(names[0]) and "." not in names[0],
                "LMFDB label absent. Supply --ecdata, --fetch-label, or the model")
        curve = names[0]
    if ecdata or fetch:
        for row in table("allgens"):
            if "".join(row[:3])==curve:
                return model_vector(json.loads(row[3])), n
    try:
        value, = gp.run(f'print(ellsearch("{curve}")[2]);')
    except ValueError as exc:
        raise ValueError("Cremona lookup failed. Supply PARI elldata, --ecdata, --fetch-label or coefficients") from exc
    return model_vector(json.loads(value)), n


def facts(gp, model, p, k, rank):
    hints = [[6,-1],[4,3],[5,-2],[8,7]] if model==SAMPLES["234446a1"][1] else []
    lines = gp.run(f"arithmetic({model},{p},{k},{rank},{hints});")
    values = {}
    for line in lines:
        field, payload = line.split(" ", 1)
        values[field] = payload if field=="quotient" else json.loads(payload)
    a,N,disc,ci,tor,tam,ap,sign,primes,exps = values["curve"]
    good = bool(N%p)
    curve = dict(model=a, conductor=N, discriminant=disc, components=ci,
                 torsion=tor, finite_tamagawa=tam, trace=ap, root_number=sign,
                 factors=list(map(list, zip(primes,exps))),
                 isogeny_lcm=values.get("isogeny_lcm"))
    image = values.get("image", [])
    checks = dict(good=good, ordinary=good and bool(ap%p),
                  nonanomalous=good and bool((p+1-ap)%p),
                  tamagawa_unit=bool(tam%p), torsion_unit=bool(tor%p),
                  p_at_least_five=p>=5, residual_surjectivity_witness=bool(image))
    return values, curve, checks
