"""Evaluate the complete prime interval using the two independently implemented layer sums."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
PREVIOUS = DATA / "length4_and_sw_extension/large_q"
BASE = DATA / "kurihara_length2_codex_audit/large_q"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# The archived runner resolves output files and --chunk dispatch from HERE.
prior = load("prime_driver", PREVIOUS / "run.py")
prior.HERE = prior.gp_run.HERE = prior.moment.HERE = HERE
gp = prior.gp_run.gp_run


def geometry(p):
    for stem, source in (("curve", BASE/"curve.gp"), ("height4", PREVIOUS/"height4.gp"),
                         ("saturation", PREVIOUS/"saturation.gp"), ("symbols", BASE/"symbols.gp")):
        gp(source, f"{stem}-{p}", p)


def histogram(p):
    # The archived histogram driver imports these shared arithmetic bindings.
    sys.modules["run"] = prior
    hist = load("histogram_driver", PREVIOUS/"cubic.py")
    hist.compute(p)


def main():
    if len(sys.argv) > 1 and sys.argv[1] in {"--chunk", "--prime"}:
        prior.main()
        return
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--select", action="store_true")
    group.add_argument("--geometry", type=int)
    group.add_argument("--histogram", type=int)
    args = parser.parse_args()
    if args.select:
        transcript = gp(HERE/"selection.gp","selection")
        for line in transcript["stdout"]:
            print(line)
    elif args.geometry:
        geometry(args.geometry)
    else:
        histogram(args.histogram)


if __name__=="__main__":
    main()
