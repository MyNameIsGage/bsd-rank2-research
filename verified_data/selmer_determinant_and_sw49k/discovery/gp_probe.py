"""Run a registered GP probe and save its labeled results and elapsed time."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile
from time import monotonic

HERE = Path(__file__).resolve().parent
DEADLINE_SECONDS = 75


def parse_gp_output(output):
    lines = output.strip().splitlines()
    if not lines or lines[-1] != "PASS":
        raise ValueError("GP did not emit its final PASS marker.")

    fields = {}
    for line in lines[:-1]:
        label, separator, value = line.partition(" ")
        if not separator or label in fields or label in {"seconds", "deadline_seconds"}:
            raise ValueError(f"Unexpected or duplicate GP output label in {line!r}")
        fields[label] = json.loads(value)
    if not fields:
        raise ValueError("GP finished without returning arithmetic data.")
    return fields


def run_probe(label, executable):
    if not label.isidentifier() or not (HERE / "plans.md").is_file():
        raise ValueError("A named GP probe and its registered plan are required.")
    script = HERE / f"{label}.gp"
    if not script.is_file():
        raise FileNotFoundError(script)

    start = monotonic()
    process = subprocess.run(
        [executable, "-fq", "-s", "300M", str(script)],
        cwd=HERE, text=True, capture_output=True, timeout=DEADLINE_SECONDS,
    )
    if process.returncode or process.stderr:
        raise RuntimeError(process.stderr + process.stdout)
    result = parse_gp_output(process.stdout)
    elapsed = monotonic() - start
    if elapsed >= DEADLINE_SECONDS:
        raise TimeoutError(f"{label} exceeded its {DEADLINE_SECONDS}-second deadline.")
    result.update(deadline_seconds=DEADLINE_SECONDS, seconds=round(elapsed, 3))

    # Publish a complete JSON document even when interrupted during writing.
    encoded = json.dumps(result, indent=2) + "\n"
    output = NamedTemporaryFile(mode="w", encoding="utf8", dir=HERE, delete=False)
    temporary = Path(output.name)
    try:
        with output:
            output.write(encoded)
        temporary.replace(HERE / f"{label}.json")
    finally:
        temporary.unlink(missing_ok=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    options = parser.parse_args()
    print(json.dumps(run_probe(options.label, options.gp)))
