"""Optional OpenCL 1.2 accelerator for the exact tame quadratic moment.

Run with Python 3.10+ and --gp pointing at a PARI/GP executable. No Python
packages are required. The CPU evaluator implements the forward Manin path.
"""

import argparse
from array import array
import ctypes as C
import ctypes.util
import json
from pathlib import Path
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
SIZE = C.c_size_t
PTR = C.c_void_p
INT = C.c_int
UINT = C.c_uint32
ULONG = C.c_uint64


def checked(code):
    if code:
        raise RuntimeError(f"OpenCL error {code}")


class OpenCL:
    def __init__(self, source_path=None):
        dll = C.WinDLL("OpenCL.dll") if sys.platform == "win32" else C.CDLL(ctypes.util.find_library("OpenCL"))

        def bind(name, result, *args):
            fn = getattr(dll, "cl" + name)
            fn.argtypes, fn.restype = args, result
            return fn

        get_platforms = bind("GetPlatformIDs", INT, UINT, PTR, PTR)
        get_devices = bind("GetDeviceIDs", INT, PTR, ULONG, UINT, PTR, PTR)
        device_info = bind("GetDeviceInfo", INT, PTR, UINT, SIZE, PTR, PTR)
        create_context = bind("CreateContext", PTR, PTR, UINT, PTR, PTR, PTR, PTR)
        create_queue = bind("CreateCommandQueue", PTR, PTR, PTR, ULONG, PTR)
        create_program = bind("CreateProgramWithSource", PTR, PTR, UINT, PTR, PTR, PTR)
        build = bind("BuildProgram", INT, PTR, UINT, PTR, C.c_char_p, PTR, PTR)
        build_info = bind("GetProgramBuildInfo", INT, PTR, PTR, UINT, SIZE, PTR, PTR)
        make_kernel = bind("CreateKernel", PTR, PTR, C.c_char_p, PTR)
        self.create_buffer = bind("CreateBuffer", PTR, PTR, ULONG, SIZE, PTR, PTR)
        self.set_arg = bind("SetKernelArg", INT, PTR, UINT, SIZE, PTR)
        self.enqueue = bind("EnqueueNDRangeKernel", INT, PTR, PTR, UINT, PTR, PTR, PTR, UINT, PTR, PTR)
        self.finish = bind("Finish", INT, PTR)
        self.read = bind("EnqueueReadBuffer", INT, PTR, PTR, UINT, SIZE, SIZE, PTR, UINT, PTR, PTR)
        self.release = bind("ReleaseMemObject", INT, PTR)
        count = UINT()
        checked(get_platforms(0, None, C.byref(count)))
        platforms = (PTR*count.value)()
        checked(get_platforms(count, platforms, None))
        self.device = PTR()
        for platform in platforms:
            if get_devices(platform, 4, 1, C.byref(self.device), None) == 0:
                break
        else:
            raise RuntimeError("An OpenCL GPU is required for this evaluator")
        name = C.create_string_buffer(256)
        checked(device_info(self.device, 0x102B, len(name), name, None))
        self.name = name.value.decode()
        err = INT()
        self.context = create_context(None, 1, C.byref(self.device), None, None, C.byref(err))
        checked(err.value)
        self.queue = create_queue(self.context, self.device, 0, C.byref(err))
        checked(err.value)
        source = C.c_char_p(Path(source_path or HERE/"gpu_moment.cl").read_bytes())
        program = create_program(self.context, 1, C.byref(source), None, C.byref(err))
        checked(err.value)
        if build(program, 1, C.byref(self.device), b"-cl-std=CL1.2", None, None):
            log = C.create_string_buffer(16000)
            build_info(program, self.device, 0x1183, len(log), log, None)
            raise RuntimeError(log.value.decode())
        self.kernel = make_kernel(program, b"moments", C.byref(err))
        checked(err.value)

    def buffer(self, data, readonly=False):
        err = INT()
        buffer = self.create_buffer(self.context, 32 | (4 if readonly else 1), len(data), data, C.byref(err))
        checked(err.value)
        return PTR(buffer)

    def arguments(self, args):
        for i, arg in enumerate(args):
            checked(self.set_arg(self.kernel,i,C.sizeof(arg),C.byref(arg)))


def ray_inputs(gp, q, r):
    code = (f"r={r};q={q};if(!isprime(r)||!isprime(q)||(r-1)%q^2,error(\"ray\"));"
            "g=znprimroot(r);print([lift(g),znlog(Mod(389,r),g)%((r-1)/2)]);quit\n")
    out = subprocess.run([gp, "-fq"], input=code, capture_output=True, text=True, check=True)
    if out.stderr.strip():
        raise ValueError(out.stderr)
    g,t = json.loads(out.stdout)
    if pow(g, t, r) not in (389 % r, -389 % r):
        raise ArithmeticError("Fricke exponent")
    return g,t


def table():
    data = json.loads((HERE.parent/"prime16231/manin_table.json").read_bytes())
    values = data["numerators"]
    assert data["common_denominator"] == 1 and data["plus_component_period"]
    assert data["model"] == [0,1,1,-2,0] and data["level"] == 389
    assert values[-1] == 0 and all(values[i] == values[-i%389] for i in range(389))
    inv = [0]+[pow(i,-1,389) for i in range(1,389)]
    return bytes((values[i*inv[k]%389] if k else values[-1]) % 256 for i in range(389) for k in range(389))


def compute(cl, pairs, q, r, g, t, lanes=32768, batch=32, pilot=None):
    n = (r-1)//2
    first, end = (t+1)//2, (t+n)//2+1
    if r >= 2**48 or g > 1024 or q > 107 or lanes < 64 or lanes%64 or not 1 <= batch <= 512:
        raise ValueError("Unsupported integer bound, launch shape or batch size")
    if pilot:
        end = min(end, first+pilot)
    fixed = int(t%2==0) + int((t+n)%2==0)
    if not pilot and 2*(2*(end-first)-fixed) != r-1:
        raise ArithmeticError("Incomplete Fricke orbit coverage")
    stride = (end-first+lanes-1)//lanes
    start, step = pow(g,first,r), pow(g,stride,r)
    seeds = array("Q")
    for _ in range(lanes):
        seeds.append(start)
        start = start*step%r
    seeds_buf = cl.buffer(seeds.tobytes())
    totals_buf = cl.buffer(bytes(24*(lanes//64)))
    total_bytes = C.create_string_buffer(24*(lanes//64))
    before = time.monotonic()
    for index,offset in enumerate(range(0,stride,batch)):
        take = min(batch,stride-offset)
        cl.arguments([ULONG(r),UINT(q),UINT(g),ULONG(t),ULONG(first),ULONG(end),
                      ULONG(stride),ULONG(offset),UINT(take),seeds_buf,pairs,totals_buf])
        checked(cl.enqueue(cl.queue,cl.kernel,1,None,C.byref(SIZE(lanes)),C.byref(SIZE(64)),0,None,None))
        if index%32 == 31:
            checked(cl.finish(cl.queue))
    checked(cl.read(cl.queue,totals_buf,1,0,len(total_bytes),total_bytes,0,None,None))
    totals = array("q", total_bytes.raw)
    sums = [sum(totals[k::3]) for k in range(3)]
    for buf in (totals_buf,seeds_buf):
        checked(cl.release(buf))
    return dict(q=q,r=r,g=g,fricke_log=t,orbits=end-first,integer_sums=sums,
                moments=[s%q for s in sums],device=cl.name,complete=(not pilot or end==(t+n)//2+1),
                seconds=round(time.monotonic()-before,3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--pair",type=int,nargs=2,action="append",required=True,metavar=("Q","R"))
    parser.add_argument("--pilot",type=int)
    parser.add_argument("--batch",type=int,default=32)
    parser.add_argument("--lanes",type=int,default=32768)
    parser.add_argument("--out",type=Path)
    args = parser.parse_args()
    if not __debug__ or (args.pilot is not None and args.pilot < 1):
        parser.error("enable assertions and use a positive pilot size")
    cl = OpenCL()
    pairs=cl.buffer(table(),readonly=True)
    for q,r in args.pair:
        g,t=ray_inputs(args.gp,q,r)
        result=compute(cl,pairs,q,r,g,t,args.lanes,args.batch,args.pilot)
        if result["complete"] and result["moments"][:2]!=[0,0]:
            raise ArithmeticError(result)
        line=json.dumps(result)
        print(line,flush=True)
        if args.out:
            with args.out.open("a",encoding="utf8") as f:
                f.write(line+"\n")
    checked(cl.release(pairs))


if __name__=="__main__":
    main()
