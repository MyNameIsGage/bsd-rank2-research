"""Clean-build the local Lean package and audit the released theorem dependencies."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[1] / "RankTwoBSD"
FOUNDATIONS = {"propext", "Classical.choice", "Quot.sound"}
NEW = "RankTwoBSD.SelmerDeterminant."
REQUIRED = {NEW + name for name in (
    "minimal_length_law", "minimal_length_law_of_mordell_weil",
    "calibrated_det_nonvanishing", "calibrated_selmer_localization",
    "no_unit_digit_of_tamagawa_defect",
)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lake", default=shutil.which("lake"))
    args = parser.parse_args()
    if not args.lake:
        parser.error("supply --lake or put the pinned toolchain on PATH")
    env = {**os.environ, "NO_COLOR": "1"}
    manifest = json.loads((PACKAGE / "lake-manifest.json").read_bytes())
    for dep in manifest["packages"]:
        checkout = PACKAGE / manifest["packagesDir"] / dep["name"]
        head = subprocess.check_output(["git", "-C", checkout, "rev-parse", "HEAD"], text=True).strip()
        if head != dep["rev"]:
            raise ValueError(f"Checkout differs from manifest for {dep['name']}: {head}")
    files = sorted(PACKAGE.glob("*.lean")) + sorted((PACKAGE / "RankTwoBSD").rglob("*.lean"))
    for src in files:
        if re.search(r"\b(sorry|admit|sorryAx)\b|^\s*(?:private\s+)?axiom\s", src.read_text(encoding="utf-8"), re.M):
            raise ValueError(f"Proof placeholder or axiom declaration in {src}")
    source = (PACKAGE / "Audit.lean").read_text(encoding="utf-8")
    expected = set(re.findall(r"^#print axioms (\S+)$", source, re.M))
    if not REQUIRED <= expected:
        raise ValueError("Audit.lean is missing an expected release theorem")
    with (HERE / "lean.log").open("w", encoding="utf-8", newline="\n") as log:
        def lake(*flags):
            command = "lake " + " ".join(flags)
            print(command, flush=True)
            log.write("$ " + command + "\n")
            result = subprocess.run([args.lake, *flags], cwd=PACKAGE, env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    encoding="utf-8", errors="strict")
            log.write(result.stdout + f"[exit {result.returncode}]\n\n")
            log.flush()
            if result.returncode or re.search(r"(?im)^\s*(?:⚠|warning:|error:)|:\d+:\d+: (?:warning|error):", result.stdout):
                raise RuntimeError(f"Build or diagnostic check failed, see {log.name}")
            return result.stdout

        log.write(f"Verified {len(manifest['packages'])} manifest checkouts and scanned {len(files)} Lean sources.\n")
        version = lake("env", "lean", "--version")
        pin = (PACKAGE / "lean-toolchain").read_text().strip().split(":v")[1]
        if f"version {pin}," not in version:
            raise ValueError(f"Expected the pinned Lean version {pin}")
        lake("clean", "RankTwoBSD")
        lake("build")
        lake("build", "RankTwoBSD.Examples")
        audit = lake("env", "lean", "-DwarningAsError=true", "Audit.lean")
        results = {}
        for name, axioms in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", audit):
            results[name] = {a.strip() for a in axioms.split(",") if a.strip()}
        for name in re.findall(r"'([^']+)' does not depend on any axioms", audit):
            results[name] = set()
        for name in sorted(expected):
            if name not in results or not results[name] <= FOUNDATIONS:
                raise ValueError(f"Axiom audit failed for {name}: {results.get(name)}")
        log.write(f"Verified transitive axiom lists for {len(expected)} audited theorems.\n")
        print(f"Clean library, examples and all {len(expected)} axiom audits passed.")


if __name__ == "__main__":
    main()
