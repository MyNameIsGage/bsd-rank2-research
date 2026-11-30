"""Rebuild the RankTwoBSD package, then inspect the transitive axioms of its new theorems."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess


HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[1] / "RankTwoBSD"
FOUNDATIONS = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = {
    "TameWitness.selmer_finrank_le_two",
    "TameWitness.kummer_surjective",
    "TameWitness.sha_primary_eq_bot",
    "SplitHeight.kummerWedge_eq_det",
    "SplitHeight.mixedPairing_det",
    "SplitHeight.LatticePresentation.index_mul_det",
    "SplitHeight.LatticePresentation.height_det",
    "SplitHeight.ReductionImage.dvd_index_of_dependent",
    "SplitHeight.splitPrime_height_det",
}


def run(args, receipt):
    print("$ " + " ".join(args), flush=True)
    receipt.write("$ " + " ".join(args) + "\n")
    result = subprocess.run(args, cwd=PACKAGE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            encoding="utf-8", env={**os.environ, "NO_COLOR": "1"})
    receipt.write(result.stdout)
    receipt.write(f"[exit {result.returncode}]\n\n")
    receipt.flush()
    if result.returncode:
        raise SystemExit(f"Command failed. See {receipt.name}")
    return result.stdout


def main():
    lake = shutil.which("lake")
    if lake is None:
        raise SystemExit("Put the pinned Lean toolchain's bin directory on PATH.")
    with (HERE / "build.log").open("w", encoding="utf-8", newline="\n") as log:
        log.write(f"Package: {PACKAGE}\nToolchain pin: {(PACKAGE / 'lean-toolchain').read_text().strip()}\n")
        run([lake, "--version"], log)
        run([lake, "env", "lean", "--version"], log)
        manifest = json.loads((PACKAGE / "lake-manifest.json").read_bytes())
        for dep in manifest["packages"]:
            checkout = PACKAGE / manifest["packagesDir"] / dep["name"]
            head = run(["git", "-C", str(checkout), "rev-parse", "HEAD"], log).strip()
            if head != dep["rev"]:
                raise SystemExit(f"{dep['name']} is at {head}, expected {dep['rev']}")
        # Restrict Lake's clean to this project's local outputs. Retain dependency caches.
        build_dir = PACKAGE / ".lake" / "build"
        if build_dir.resolve() != PACKAGE.resolve() / ".lake" / "build":
            raise SystemExit(f"Unexpected build directory: {build_dir.resolve()}")
        run([lake, "clean", "RankTwoBSD"], log)
        run([lake, "build"], log)
        run([lake, "build", "RankTwoBSD.Examples"], log)
        log.write("Default library target and examples module built successfully.\n")

    with (HERE / "audit.log").open("w", encoding="utf-8", newline="\n") as log:
        audit = run([lake, "env", "lean", "-DwarningAsError=true", "Audit.lean"], log)
        matches = re.findall(r"'RankTwoBSD\.([^']+)' depends on axioms:\s*\[([^\]]*)\]", audit)
        used = {name: {item.strip() for item in axioms.split(",")} for name, axioms in matches}
        for name in sorted(THEOREMS):
            if name not in used or not used[name] <= FOUNDATIONS:
                raise SystemExit(f"Axiom audit failed for {name}: {used.get(name)}")
        log.write(f"Checked the transitive axiom lists of {len(THEOREMS)} new theorems.\n")
    print("Build, examples, and axiom audit passed.")


if __name__ == "__main__":
    main()
