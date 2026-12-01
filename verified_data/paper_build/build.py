"""Build the single-file manuscript; preserve the final TeX log and file digests."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SOURCE = Path("paper/rank2_bsd_389a1.tex")


def capture(args):
    return subprocess.run(args, cwd=ROOT, capture_output=True, text=True,
                          encoding="utf-8", errors="replace")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("tectonic", "pdflatex"), help="select the TeX engine explicitly")
    parser.add_argument("--only-cached", action="store_true",
                        help="use Tectonic's local resource bundle cache")
    options = parser.parse_args()
    engine = shutil.which(options.engine) if options.engine else (shutil.which("pdflatex") or shutil.which("tectonic"))
    if engine is None:
        raise SystemExit("Install or select a TeX engine, then rerun this script.")
    kind = Path(engine).stem.lower()
    source = ROOT / SOURCE
    version = capture([engine, "--version"]).stdout.splitlines()[0]
    check = capture([sys.executable, "-B", str(HERE / "verify_evidence.py"),
                     "--manuscript", str(source)])
    if check.returncode:
        raise SystemExit(check.stdout + check.stderr)
    commands, transcript = [], [check.stdout.rstrip()]
    with tempfile.TemporaryDirectory(prefix="rank2-paper-") as directory:
        out = Path(directory)
        if kind == "pdflatex":
            cmd = [engine, "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode",
                   "-output-directory", directory, SOURCE.as_posix()]
            passes = 2
        else:
            cmd = [engine, "--untrusted", "--keep-logs", "--outdir", directory]
            if options.only_cached:
                cmd.append("--only-cached")
            cmd.append(SOURCE.as_posix())
            passes = 1  # Tectonic reruns TeX until references settle.
        for _ in range(passes):
            run = capture(cmd)
            commands.append([Path(cmd[0]).name, *["<build-dir>" if arg == directory else arg for arg in cmd[1:]]])
            transcript.append((run.stdout + run.stderr).replace(directory, "<build-dir>").strip())
            if run.returncode:
                raise SystemExit(transcript[-1])
        log = out / (source.stem + ".log")
        content = log.read_text(encoding="utf-8", errors="replace")
        problems = re.findall(r"(?im)^.*(?:undefined references|undefined citations|"
                              r"(?:Citation|Reference) .+ undefined|multiply defined|"
                              r"Overfull \\[hv]box|^! ).*$", content)
        if problems:
            raise SystemExit("\n".join(problems))
        built = out / source.with_suffix(".pdf").name
        if not built.read_bytes().startswith(b"%PDF-"):
            raise SystemExit("Missing PDF header")
        pdfinfo = shutil.which("pdfinfo")
        pages = None
        if pdfinfo:
            info = capture([pdfinfo, str(built)])
            info.check_returncode()
            pages = int(re.search(r"^Pages:\s*(\d+)", info.stdout, re.M).group(1))
        shutil.copyfile(built, source.with_suffix(".pdf"))
        (HERE / log.name).write_text("\n".join(line.rstrip() for line in content.splitlines()) + "\n",
                                    encoding="utf-8", newline="\n")
    receipt = {
        "source": SOURCE.as_posix(), "source_sha256_lf": digest(source.read_bytes().replace(b"\r\n", b"\n")),
        "pdf": SOURCE.with_suffix(".pdf").as_posix(), "pdf_sha256": digest(source.with_suffix(".pdf").read_bytes()),
        "engine": version, "pdflatex_on_path": bool(shutil.which("pdflatex")), "commands": commands,
        "exit_code": 0, "pages_by_pdfinfo": pages, "unresolved_citations_or_references": False,
        "overfull_boxes": False, "evidence": check.stdout.strip(),
        "scope": "Typesetting and the original 16 ledger evidence checks. The final release arithmetic and Lean replays are in verified_data/final_release_audit/."
    }
    (HERE / "compiler.txt").write_text("\n\n".join(transcript) + "\n", encoding="utf-8", newline="\n")
    (HERE / "build.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
