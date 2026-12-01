"""Independent primary-data replay of the existing parent-ordered evaluator."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "kurihara_length2_codex_audit" / "large_q"
sys.path.insert(0, str(BASE))
import gp_run

spec = importlib.util.spec_from_file_location("parent_moments", BASE/"run.py")
moment = importlib.util.module_from_spec(spec)
spec.loader.exec_module(moment)
gp_run.HERE = moment.HERE = HERE


def main():
    if len(sys.argv) == 6 and sys.argv[1] == "--chunk":
        q, dll, left, right = sys.argv[2:]
        print(json.dumps(moment.part(int(q), dll, int(left), int(right))))
        return
    small, target = 139, 48859
    direct = gp_run.gp_run(BASE.parent / "discovery/H139.gp", "direct-139")
    for prime in (small, target):
        gp_run.gp_run(BASE / "symbols.gp", f"symbols-{prime}", prime)
    with tempfile.TemporaryDirectory(dir=HERE, prefix=".build-") as folder:
        os.environ.update(TEMP=folder, TMP=folder, TMPDIR=folder)
        dll, _, compiler = moment.compile_native(folder, str(BASE / "moments.c"))
        control = moment.run(small, dll, direct)
        assert control["coefficients_mod_q"] == [0,0,50]
        result = moment.run(target, dll)
    assert result["coefficients_mod_q"] == [0,0,48157]
    assert result["ap"] == 96 and result["moments"][6:] == [target*(target-1),0]
    checks = {"curve": "389a1", "prime": target, "c0_through_c2_mod_q": result["coefficients_mod_q"],
              "trace": result["ap"], "unit_disks": result["moments"][6],
              "paired_parents": result["parents_checked_up_to_sign"], "direct_cusp_controls": result["sample_checks"],
              "maximum_seconds_per_chunk": max(row["elapsed"] for row in result["chunks"]),
              "elapsed_seconds": result["elapsed"], "compiler": compiler,
              "source_sha256": {name: hashlib.sha256((BASE/name).read_bytes()).hexdigest()
                                for name in ("moments.c", "run.py","symbols.gp", "gp_run.py")}}
    (HERE/"result.json").write_text(json.dumps(checks,indent=2)+"\n",encoding="utf8")
    print(json.dumps(checks))


if __name__ == "__main__":
    main()
