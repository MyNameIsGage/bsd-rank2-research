"""Independent programmatic verification of fresh build, Audit.lean axioms, forbidden tokens,
and path separation against commit ee861f0 (pre-4956957) and commit 4956957.
"""
import re
import subprocess
from pathlib import Path

AUDIT_DIR = Path(__file__).resolve().parent
SCRATCH_PKG = Path(
    r"C:\Users\BanyAI\.gemini\antigravity\brain\2e4325b8-e00f-490b-bb2a-da3d21f137f3\scratch\audit_4956957\RankTwoBSD"
)
CODEX_REPO = Path(r"C:\Users\BanyAI\Documents\BSD_Codex")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = [
    "sorry",
    "admit",
    "axiom",
    "native_decide",
    "implemented_by",
    "extern",
    "unsafe",
    "opaque",
    "set_option",
]


def strip_comments(text: str) -> str:
    # Remove Lean /- ... -/ block comments (non-nested approximation + line comments --)
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    text = re.sub(r"--[^\n]*", "", text)
    return text


def main() -> None:
    build_log = (AUDIT_DIR / "fresh_build.log").read_text(encoding="utf-8")
    audit_log = (AUDIT_DIR / "fresh_audit.log").read_text(encoding="utf-8")

    # 1. Build & strict audit cleanliness
    assert build_log.count("Build completed successfully") == 2, "Expected 2 successful lake builds"
    assert "4.36.0" in build_log, "Expected Lean 4.36.0"
    assert not re.search(r"(?im)^(error:|warning:)|\berror:|sorryAx", build_log + "\n" + audit_log), (
        "Found warning/error/sorryAx in logs!"
    )

    # 2. All 43 #print axioms checks
    audit_lean = (SCRATCH_PKG / "Audit.lean").read_text(encoding="utf-8")
    requested = re.findall(r"^#print axioms (\S+)", audit_lean, re.M)
    found = re.findall(
        r"^'(\S+)' depends on axioms:\s*\[([^\]]*)\]", audit_log, re.M
    )
    assert len(requested) == 43, f"Expected 43 #print axioms, got {len(requested)}"
    assert len(set(requested)) == 43, "Duplicate #print axioms entries"
    assert [n for n, _ in found] == requested, "Mismatch between requested and printed axioms"
    for name, raw in found:
        axs = {a.strip() for a in raw.split(",") if a.strip()}
        assert axs <= ALLOWED_AXIOMS, f"{name} uses disallowed axioms: {axs - ALLOWED_AXIOMS}"

    # 3. Prior 29 #print axioms preserved in exact order (comparing parent 4956957~1 vs 4956957)
    parent_audit = subprocess.check_output(
        ["git", "-C", str(CODEX_REPO), "show", "4956957~1:RankTwoBSD/Audit.lean"]
    ).decode("utf-8")
    parent_requested = re.findall(r"^#print axioms (\S+)", parent_audit, re.M)
    assert len(parent_requested) == 29, f"Expected 29 prior checks, got {len(parent_requested)}"
    assert requested[:29] == parent_requested, "Prior 29 #print axioms checks changed!"

    # 4. Forbidden-token scan across ALL .lean files in RankTwoBSD (excluding Audit.lean's #print axioms)
    lean_files = sorted(SCRATCH_PKG.rglob("*.lean"))
    lean_files = [p for p in lean_files if ".lake" not in p.parts]
    token_hits = {}
    for lf in lean_files:
        rel = lf.relative_to(SCRATCH_PKG).as_posix()
        code = strip_comments(lf.read_text(encoding="utf-8"))
        # For Audit.lean, strip "#print axioms ..." lines before checking "axiom"
        if rel == "Audit.lean":
            code_chk = re.sub(r"^#print axioms .*$", "", code, flags=re.M)
        else:
            code_chk = code
        for tok in FORBIDDEN:
            matches = re.findall(rf"\b{tok}\b", code_chk)
            if matches:
                token_hits.setdefault(rel, []).append((tok, len(matches)))
    assert not token_hits, f"Forbidden tokens found in Lean code: {token_hits}"

    # 5. Path separation & regression check on TameWitness.lean and SplitHeight.lean
    old_tw = subprocess.check_output(
        ["git", "-C", str(CODEX_REPO), "show", "4956957~1:RankTwoBSD/RankTwoBSD/TameWitness.lean"]
    ).decode("utf-8")
    new_tw = (SCRATCH_PKG / "RankTwoBSD/TameWitness.lean").read_text(encoding="utf-8")
    # SplitPrime, quadraticMoment, atPrime, Comparisons, selmer_finrank_le_two byte-identical
    marker = "/-- The rational Kummer image exhausts the residual Selmer group. -/"
    assert old_tw.split(marker, 1)[0] == new_tw.split(marker, 1)[0], (
        "Pre-factorization portion of TameWitness.lean changed!"
    )
    assert "ray : q ^ 2 ∣ prime.val - 1" in new_tw
    old_sh = subprocess.check_output(
        ["git", "-C", str(CODEX_REPO), "show", "4956957~1:RankTwoBSD/RankTwoBSD/SplitHeight.lean"]
    ).decode("utf-8")
    new_sh = (SCRATCH_PKG / "RankTwoBSD/SplitHeight.lean").read_text(encoding="utf-8")
    assert old_sh == new_sh, "SplitHeight.lean changed unexpectedly!"

    # Check BullachHonnor.lean isolation
    bh = (SCRATCH_PKG / "RankTwoBSD/BullachHonnor.lean").read_text(encoding="utf-8")
    assert "ray : q ∣ prime.val - 1" in bh
    assert "q ^ 2 ∣" not in bh
    assert "Comparisons" not in bh
    assert "finiteLine" not in bh
    assert "mixedComparison" not in bh

    print(f"[PROVED] Fresh build + strict Audit.lean passed: {len(requested)}/43 axiom reports standard-only (29 prior + 14 new).")
    print(f"[PROVED] Forbidden-token scan across {len(lean_files)} Lean files: 0 hits.")
    print("[PROVED] TameWitness.lean (pre-factorization + Ota-Rubin headers) and SplitHeight.lean unchanged; BullachHonnor.lean cleanly isolated.")


if __name__ == "__main__":
    main()
