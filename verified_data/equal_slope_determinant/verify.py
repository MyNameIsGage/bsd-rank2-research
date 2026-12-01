"""Verify mixed digits, calibrations and process bounds from archived raw output."""
from collections import Counter
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "primary"
SECONDARY = ROOT / "secondary"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def lines(path):
    return path.read_text(encoding="utf-8").splitlines()


def require(condition, context):
    if not condition:
        raise ValueError(f"failed verification: {context}")


def check_process(folder, tag, receipt, times):
    elapsed = receipt.get("wall_seconds", receipt.get("elapsed_seconds"))
    limit = receipt["timeout_seconds"]
    require((folder / f"{tag}-plan.md").stat().st_size > 0, tag)
    require(0 <= elapsed < limit < 90, (tag, elapsed, limit))
    require(receipt.get("exit_code", 0) == 0 and receipt.get("status", "complete") == "complete"
            and receipt.get("outcome", "completed") == "completed", (tag, "process outcome"))
    times[tag] = {"seconds": elapsed, "limit_seconds": limit}


def check_primary_sources(receipt):
    for name, digest in receipt["sha256"].items():
        raw = (PRIMARY / name).read_bytes()
        lf = raw.replace(b"\r\n", b"\n")
        # The Windows writer used LF in its here-string and CRLF at EOF.
        windows_source = lf.removesuffix(b"\n") + b"\r\n"
        require(any(hashlib.sha256(data).hexdigest() == digest
                    for data in (raw, lf, windows_source)), (name, "executed source digest"))


def check_pair(q, local, left, right, integer, digit, factor):
    x, y, s = local[left]
    z, w, t = local[right]
    determinant = (x*w-y*z) % q
    has_zero = (x,y) == (0,0) or (z,w) == (0,0)
    if has_zero:
        kind, weight = "zero_row", 0
    else:
        require(0 < s < q and 0 < t < q, (q, left, right, "Tate scalars"))
        kind = "transverse" if determinant else "equal_nonzero_lines"
        weight = s*t*determinant**2 % q
    require(integer % q == digit == factor*weight % q, (q, left, right, "mixed congruence"))
    return dict(integer=integer, component=digit, full=digit*pow(2,-1,q)%q,
                determinant=determinant, weight=weight, kind=kind)


def primary(times):
    records, all_local = {}, {}
    for i in range(1,9):
        tag = f"P{i}"
        r = read_json(PRIMARY / f"{tag}-receipt.json")
        check_process(PRIMARY, tag, r, times)
        check_primary_sources(r)
        q = r["q"]
        raw = lines(PRIMARY / (f"{tag}-gp.txt" if i <= 2 else f"{tag}-raw.txt"))
        loc = [json.loads(s[6:]) for s in raw if s.startswith("local ")]
        pairs = [json.loads(s[5:]) for s in raw if s.startswith("pair ")]
        require(loc == r["local"], (tag, "raw local rows"))
        if i >= 3:
            require(pairs[:2] == [[41,61,-6,4], [113,673,1668,2]], (tag, "direct GP controls"))
            pairs = pairs[2:]
        local = {}
        for l, n, g, x, y, tau, reduced_pairing in loc:
            require((l-1)%q == n%q == 0 and pow(g, ((l-1)//q)*tau, l) == reduced_pairing,
                    (q, l, "reduced Tate logarithm"))
            local[l] = (x,y,tau)
            require(all_local.setdefault((q,l), local[l]) == local[l], (q,l,"repeated local row"))
        summaries = r.get("pairs", [r])
        require(len(pairs) == len(summaries), (tag, "row count"))
        for raw_pair, summary in zip(pairs, summaries):
            left, right, integer, component = raw_pair
            require(raw_pair == [summary[k] for k in ("l","t","mixed_integer","delta")], (tag, raw_pair))
            obs = check_pair(q, local, left, right, integer, component, 2)
            require(obs["determinant"] == summary["det"], (tag, raw_pair, "determinant"))
            key = (q, *sorted((left,right)))
            require(records.setdefault(key, obs) == obs, (tag, key, "duplicate disagreement"))
    refs = {}
    for item in read_json(ROOT / "R1-result.json")["rows"][1:]:
        q, _, left, row_l, right, row_r = json.loads(item)
        require(tuple(row_l) == all_local[q,left][:2] and tuple(row_r) == all_local[q,right][:2],
                (q, left, right, "R1 reference rows"))
        refs[q] = (left,right)
    return records, refs


def secondary(times):
    for i in range(1,6):
        tag = f"S{i}"
        check_process(SECONDARY, tag, read_json(SECONDARY / f"{tag}-result.json"), times)
    local = {}
    for line in lines(SECONDARY / "S1-stdout.txt"):
        q,l,a,n,g,x,y,t = map(int, line.split())
        require((l-1)%q == n%q == 0 and n == l+1-a, (q,l,"order"))
        local.setdefault(q,{})[l] = (x,y,t)
    for line in lines(SECONDARY / "S4-stdout.txt"):
        row = json.loads(line)
        if "l" in row:
            q, l = row["q"], row["l"]
            require(row["n"] == l+1-row["a"] and (l-1)%q == row["n"]%q == 0 and
                    (len(row["group"]) == 1 or row["group"][1]%q != 0), (q,l,"cyclic q-part"))
            local[q][l] = (row["x"], row["y"], row["tau"])
    records = {}
    for i in (2,3,5):
        raw = [json.loads(s) for s in lines(SECONDARY / f"S{i}-stdout.txt")]
        require(raw[0]["control_twice_symbols_matched"] == 46, (i,"edge controls"))
        for row in raw[1:]:
            q, left, right = row["q"], row["l"], row["m"]
            key = (q, *sorted((left,right)))
            obs = check_pair(q,local[q],left,right,row["mixed_component_integer"],row["component"],8)
            require((obs["determinant"],obs["weight"],obs["full"]) ==
                    (row["det"],row["weight"],row["full"]), key)
            require(records.setdefault(key, obs) == obs, (key,"duplicate disagreement"))
    return records, {13:(3407,5903),17:(647,4999)}


def summarize(records, refs):
    require(set(refs) == {q for q, _, _ in records}, "one reference per coefficient prime")
    calibrations = []
    for q, (left, right) in sorted(refs.items()):
        ref = records[q,left,right]
        require(ref["weight"] != 0 and ref["full"] != 0, (q,"reference has zero weight or digit"))
        observations = [obs for (p, _, _), obs in records.items() if p==q]
        require(all((obs["full"]*ref["weight"]-ref["full"]*obs["weight"])%q == 0
                    for obs in observations), (q,"relative formula"))
        calibrations.append(dict(q=q, left=left, right=right, weight=ref["weight"],
                                 full_digit=ref["full"], component_digit=ref["component"],
                                 distinct_pairs=len(observations)))
    return dict(distinct_pairs=len(records), kinds=dict(Counter(v["kind"] for v in records.values())),
                reference_calibrations=calibrations)


def main():
    times = {}
    for tag in ("R1","R2"):
        check_process(ROOT, tag, read_json(ROOT / f"{tag}-result.json"), times)
    first = summarize(*primary(times))
    second = summarize(*secondary(times))
    require(first["distinct_pairs"] == 44 and first["kinds"] == {"transverse":40,"equal_nonzero_lines":4}, first)
    require(second["distinct_pairs"] == 13 and second["kinds"] ==
            {"transverse":10,"equal_nonzero_lines":2,"zero_row":1}, second)
    result = dict(status="pass", scope="offline consistency of saved raw arithmetic and mixed sums",
                  primary_389a1=first, secondary_194040cu1=second, recorded_processes=times)
    (ROOT / "check.json").write_text(json.dumps(result,indent=2)+"\n",encoding="ascii")
    print("57 distinct pairs, 9 reference calibrations, 15 bounded processes verified.")


if __name__ == "__main__":
    main()
