"""Replay fixed-prime ordinary twist bounds and supporting local coordinates."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
PAIRS = ((-11, 7), (-19, 7), (-19, 5), (-19, 13))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    exe = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
    if not exe:
        parser.error("set BSD_GP to a PARI/GP executable")
    definitions = "\n".join((HERE / name).read_text(encoding="utf-8")
                            for name in ("fields.gp", "extension.gp"))
    transcripts = []
    for d, q in PAIRS:
        program = f"{definitions}\niferr(testField({d},{q}),e,print(e);quit(1));\nquit()\n"
        result = subprocess.run([exe, "-fq", "-s", "200000000"], input=program, text=True,
                                capture_output=True, cwd=HERE, timeout=55)
        if result.returncode or "***" in result.stderr + result.stdout:
            raise ValueError(result.stdout + result.stderr)
        lines = result.stdout.strip().splitlines()
        if not any(line.startswith("lambda_mu ") for line in lines):
            raise ValueError(result.stdout)
        transcripts.append("\n".join(lines))
    answer = "\n\n".join(transcripts)+"\n"
    path = HERE / "extension.txt"
    if args.verify:
        if answer != path.read_text(encoding="utf-8"):
            raise SystemExit("Extension replay mismatch")
    else:
        path.write_text(answer, encoding="utf-8", newline="\n")
    print(answer, end="")


if __name__ == "__main__":
    main()
