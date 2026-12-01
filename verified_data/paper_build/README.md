# Reproduce the preprint and its evidence checks

Run these commands from the repository root with Python 3.10 or newer. The first command checks the receipt against the original ledger prefix and arithmetic files. The second typesets the source and updates the PDF, engine log, compiler transcript and SHA-256 receipt.

~~~sh
python -B verified_data/paper_build/verify_evidence.py --manuscript paper/rank2_bsd_389a1.tex
python -B verified_data/paper_build/build.py
~~~

The build uses pdfLaTeX when it is on PATH, running twice to resolve references. Otherwise it uses Tectonic, whose driver reruns TeX automatically. On the assembly machine, Tectonic 0.17.0 produced the PDF. After an initial bundle warmup, the final build ran with the additional flag --only-cached. Poppler's pdfinfo supplies the page count when available. The log checker rejects undefined citations, unresolved references, duplicate cross-references and overfull boxes. The PDF is in paper/ alongside the standalone LaTeX source.

The evidence receipt maps the 16 original ledger IDs to manuscript sections. The verifier recalculates finite quantities from saved bins, height entries, coefficient blocks and finite-field rows. The Lean results refer to the original pinned build and axiom transcripts. The independent GP audit has its own source, run logs, and verifier in the sibling uniformity_codex_crossaudit directory.

The assembly also reran the full 16,231 Hecke integral from the pinned row cache. With the C compiler described in the repository's REPRODUCE.md available through BSD_CC, this command writes a new run record. Compare the numerical fields and input digest to hecke_replay.json. Timings and temporary compiler paths vary by machine.

~~~sh
python -B verified_data/prime16231/quadrature.py 16231 --workers 6 --output verified_data/paper_build/hecke_replay.json
~~~
