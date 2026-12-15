"""Verify this package's saved Lean outputs and source-level inventory. Run with Python 3.10+."""
from collections import Counter
from pathlib import Path
import re
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[1]
package = Path("formal/lean4/anomalous_e2_invariance")
lib = "AnomalousE2Invariance"
project = root / package


def read(path):
    return path.read_text(encoding="utf-8")


def selected(text):
    return re.findall(r"^#print axioms (\S+)", text, re.M)


def check():
    prior = subprocess.check_output(
        ["git", "show", f"dc9eda4:{package.as_posix()}/Audit.lean"], cwd=root
    ).decode("utf-8")
    audit = read(project / "Audit.lean")
    names = selected(audit)
    assert len(names) == len(set(names)) == 66
    assert len(selected(prior)) == 37 and set(selected(prior)) < set(names)
    assert set(names) <= set(re.findall(r"^#check (\S+)", audit, re.M))
    build = read(here / "build.log")
    assert "Build completed successfully" in build
    for file in ("build", "audit", "Inventory", "Generation"):
        assert not re.search(r"warning:|error[:(]|sorryAx", read(here / (file + ".log")))
    assert "CHECKED 391 project declarations" in read(here / "Inventory.log")
    compiled = {n: (m, set(filter(None, ax.split(", ")))) for m, n, ax in re.findall(
        r"^THM (\S+) (\S+) #\[(.*)\]$", read(here / "Inventory.log"), re.M)}
    rows = re.findall(r"^'(\S+)' depends on axioms:\s*\[([^\]]*)\]", read(here / "audit.log"), re.M)
    assert [n for n, _ in rows] == names
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for n, deps in rows:
        assert set(re.split(r",\s*", deps)) == compiled[n][1] <= allowed
    # The pinned sources use unindented namespace, theorem and lemma commands.
    # Match each explicit public result to its compiled name and owning module.
    public = {}
    counts = Counter()
    for path in sorted((project / lib).glob("*.lean")):
        module = lib + "." + path.stem
        assert "Built " + module + " " in build
        stack = []
        for line in read(path).splitlines():
            if line.startswith("namespace "):
                stack.append(line.split()[1])
            elif stack and line == "end " + stack[-1]:
                stack.pop()
            match = re.match(r"^((?:private )?(?:theorem|lemma)) (\w+)", line)
            if not match:
                continue
            kind, short = match.groups()
            counts[kind] += 1
            if kind.startswith("private"):
                continue
            name = ".".join(stack + [short])
            assert compiled[name][0] == module and name not in public
            public[name] = kind
        assert not stack
    for path in [*project.glob("*.lean"), *(project / lib).glob("*.lean")]:
        assert not re.search(r"\b(sorry|admit|sorryAx)\b|^\s*(?:private |public )?axiom\s",
                             read(path), re.M)
    assert counts == {"theorem": 81, "lemma": 30, "private lemma": 11}
    assert all(public[n] == "theorem" for n in names)
    print("Source declarations:", dict(counts))
    print("Selected by Audit.lean:", len(names), "of which new:", len(set(names) - set(selected(prior))))
    print("By module:", dict(Counter(compiled[n][0].split(".")[-1] for n in names)))
    print("New by namespace:", dict(Counter(n.rsplit(".", 1)[0] for n in names if n not in selected(prior))))
    print("Axiom sets:", dict(Counter(tuple(sorted(compiled[n][1])) for n in names)))
    print("Other public theorem commands:", sorted(n for n in public if public[n] == "theorem" and n not in names))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification")
    check()
