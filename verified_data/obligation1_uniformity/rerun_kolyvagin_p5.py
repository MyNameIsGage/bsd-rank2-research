# Replay of the repo's Kolyvagin-class computation for 389a1, K = Q(sqrt(-7)), l = 19, p = 5
# (code: verified_data/frontier_heegner_and_twists/kolyvagin/, Claude 2026-12-01). Run from the repo root:
#   python3 -I verified_data/obligation1_uniformity/rerun_kolyvagin_p5.py
import os, cypari2
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "frontier_heegner_and_twists", "kolyvagin"))
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
pari('read("run_389_p5.gp")')
