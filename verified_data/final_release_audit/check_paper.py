"""Check the manuscript's integral models against GP and bind the release to its PDF."""
from hashlib import sha256
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BUILD = HERE.parent / "paper_build"


def main():
    metadata = json.loads((BUILD / "build.json").read_bytes())
    rendered = json.loads((BUILD / "pdf_check.json").read_bytes())
    arithmetic = json.loads((HERE / "arithmetic.json").read_bytes())
    source = (ROOT / metadata["source"]).read_text(encoding="utf-8")
    assert sha256(source.encode()).hexdigest() == metadata["source_sha256_lf"]
    digest = sha256((ROOT / metadata["pdf"]).read_bytes()).hexdigest()
    assert metadata["pdf_sha256"] == rendered["pdf_sha256"] == digest
    assert metadata["engine"].startswith("Tectonic") and metadata["exit_code"] == 0
    assert not metadata["unresolved_citations_or_references"] and not metadata["overfull_boxes"]
    assert rendered["pages"] == len(rendered["page_checks"]) == metadata["pages_by_pdfinfo"]
    table = source.split(r"\label{tab:sha2}", 1)[1].split(r"\end{tabular}", 1)[0]
    rows = re.findall(r"([\d,]+)\s*&\s*\\\(\(([-\d,]+)\)\\\)", table.replace(r"\,", ","))
    printed = sorted((int(n.replace(",", "")), [int(a) for a in model.split(",")]) for n, model in rows)
    recomputed = sorted((r["conductor"], r["ainvs"]) for r in arithmetic["sha2"])
    assert printed == recomputed and len(printed) == 17
    labels = re.findall(r"\\label\{([^}]+)\}", source)
    refs = re.findall(r"\\(?:eqref|ref)\{([^}]+)\}", source)
    assert len(labels) == len(set(labels)) and set(refs) <= set(labels)
    keys = set(re.findall(r"\\bibitem\{([^}]+)\}", source))
    cited = {k.strip() for group in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", source)
             for k in group.split(",")}
    assert cited <= keys
    print(f"Verified {len(printed)} printed conductor/model pairs, {len(labels)} labels, "
          f"{len(cited)} cited sources and {rendered['pages']} rendered pages.")
    print(f"PDF SHA-256 {digest}")


if __name__ == "__main__":
    main()
