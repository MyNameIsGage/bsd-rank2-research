"""Stage 1 (Claude audit, Exp 6): run MY PARI/GP arithmetic script on each curve and export a_n.
Curve specifications (ainvs, points, p, twist D) are the TARGETS UNDER AUDIT, copied from the task
statement / experiment README; every derived invariant is recomputed by arith_template.gp.
"""
import json, math, subprocess, sys, os, pathlib
HERE = pathlib.Path(__file__).resolve().parent
GP = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
SP = pathlib.Path("C:/Users/BanyAI/AppData/Local/Temp/claude/s/790733743853/scratchpad")
CURVES = {
 "389a1_p5":  dict(ainvs=[0,1,1,-2,0], pts=[[0,0],[1,0]], p=5, D=0, depth=4, N_hint=389),
 "563a1_p3":  dict(ainvs=[1,1,1,-15,16], pts=[[2,-2],[4,4]], p=3, D=0, depth=5, N_hint=563),
 "10906l_D77_p5": dict(ainvs=[1,0,1,-133593502859,-18794309558221760],
    pts=[["-197075903294692295/933867111424","97394237325776485297533/902459292732588032"],["223970380/169","3206297018595/2197"]], p=5, D=77, depth=4, N_hint=9237382),
 "10906l_D57_p5": dict(ainvs=[1,-1,1,-73207166603,-7623904850095795],
    pts=[["-10524498535872551115671/67374396223534656","1430064618944630752410574267159/17488087977288412235810304"],["2532283/4","-3578019243/8"]], p=5, D=57, depth=4, N_hint=1864926),
 "8778x_Dm143_p5": dict(ainvs=[1,0,0,-3389277380486,2401644557095018104],
    pts=[["1062852","-619272"],["4177780/9","26008828436/27"]], p=5, D=-143, depth=4, N_hint=16318302),
 "2590c_D44_p3": dict(ainvs=[0,-1,0,-147818480,-1115224720960],
    pts=[["5645962/361","-4328334318/6859"],["27243496/81","142103019520/729"]], p=3, D=44, depth=5, N_hint=2507120),
 "53295337a1_p3": dict(ainvs=[1,-1,0,94,9], pts=[[0,3],[8,31]], p=3, D=0, depth=5, N_hint=53295337),
 "N1531_p3": dict(ainvs=[0,0,1,-14,20], pts=[[2,0],["9/4","-1/8"]], p=3, D=0, depth=5, N_hint=1531),
}
def gp_pts(pts): return "[" + ",".join(f"[{x},{y}]" for x, y in pts) + "]"
def main(ids):
    tpl = (HERE / "arith_template.gp").read_text()
    out = {}
    for cid in ids:
        c = CURVES[cid]
        nmax = math.ceil(4.2 * c["p"] ** c["depth"] * math.sqrt(c["N_hint"])) + 100
        an_path = SP / f"an_{cid}.txt"
        if an_path.exists(): an_path.unlink()
        code = (tpl.replace("AINVS", str(c["ainvs"])).replace("PTS", gp_pts(c["pts"])).replace("PRIME", str(c["p"]))
                .replace("TWIST_D", str(c["D"])).replace("PREC", "10").replace("AN_PATH", '"' + str(an_path).replace("\\", "/") + '"')
                .replace("NMAX", str(nmax)))
        gp_file = SP / f"arith_{cid}.gp"; gp_file.write_text(code)
        r = subprocess.run([GP, "-q", "-f", "-s", "512M", str(gp_file)], capture_output=True, text=True)
        log = r.stdout + ("\nSTDERR:\n" + r.stderr if r.stderr else "")
        (HERE / "receipts").mkdir(exist_ok=True)
        (HERE / "receipts" / f"arith_{cid}.txt").write_text(log)
        print("=====", cid, "rc", r.returncode); print(log[-6000:])
if __name__ == "__main__":
    main(sys.argv[1:] or list(CURVES))
