"""Recompute local Tate weights and the paired integral Manin cochain."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
MODELS = {
    "2834c1": [1,0,0,-607,5721],
    "2834d1": [1,-1,1,-8109,-279017],
    "196794cd1": [1,-1,0,-672055191,-6705708066275],
    "389a1": [0,1,1,-2,0],
    "53295337.a1": [1,-1,0,94,9],
    "1141a1": [1,0,0,-27,94],
}

def run(name, program, gp):
    start = time.monotonic()
    p = subprocess.run([gp, "-fq", "-s", "700M"], input=program+"\nquit\n", cwd=HERE,
                       text=True, capture_output=True, timeout=80, check=True)
    if p.stderr:
        raise ValueError(p.stderr)
    result = {label: json.loads(value) for label, value in (line.split(" ",1) for line in p.stdout.splitlines())}
    if not result:
        raise ValueError("GP returned no data")
    result.update(seconds=round(time.monotonic()-start,3), deadline_seconds=80)
    (HERE/(name+".json")).write_text(json.dumps(result,separators=(",",":"))+"\n", encoding="utf8")
    print(name, tuple(result), result["seconds"])
    return result

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", choices=["cochain", "visible_cochain", "visibility", "controls", *MODELS])
    parser.add_argument("--q", type=int, default=5)
    parser.add_argument("--places", type=int, nargs="+")
    parser.add_argument("--gp", default=os.environ.get("BSD_GP","gp"))
    args = parser.parse_args()
    if args.probe in ("cochain","visible_cochain"):
        model = MODELS["2834d1" if args.probe == "cochain" else "2834c1"]
        run(args.probe, (HERE/"cochain.gp").read_text()+f"\nbuild({model});", args.gp)
    elif args.probe == "controls":
        code = (HERE / "weights.gp").read_text() + (HERE / "rank_one_control.gp").read_text()
        for name, model in [("odd-controls",[0,0,1,-1,0]), ("odd-43",[0,1,1,0,0])]:
            call = f'\nprint("controls ",apply(q->single({model},[0,0],q),[5,7,11,13]));'
            run(name, code+call, args.gp)
        run("zero-controls", (HERE / "rank_zero.gp").read_text(), args.gp)
    elif args.probe == "visibility":
        places=json.loads((HERE/"cochain.json").read_text())["places"]
        src=(HERE/"weights.gp").read_text()+(HERE/"visibility.gp").read_text()
        run("visibility",src+f"\nvisible({places});",args.gp)
    else:
        if not args.places:
            parser.error("--places is required for the local computation")
        program=(HERE/"weights.gp").read_text()+f"\nreport({MODELS[args.probe]}, {args.q}, {args.places});"
        out=run("weights-"+args.probe, program, args.gp)
        print(out["weights"])
