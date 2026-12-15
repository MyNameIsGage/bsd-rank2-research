"""Re-evaluate the entire selection, then compare with frozen peer data."""
import csv
import io
import json
import re
from collections import Counter
from fractions import Fraction

from common import HERE, TIP, EIGHT, blob, gp, save

FIELDS = """iota local_tor v_c6 c alternate_iota v_R v_K R_u2 K_u2 v_s2 v_estar
            v_A v_w v_d v_w1 v_A11 v_fc v_chi v_err smith rank_A_mod_p rank_p2G_mod_p fq""".split()


def matrix(B):
    return "[" + ",".join(f"[{Fraction(x)},{Fraction(y)}]" for x, y in B) + "]"


def compute(inputs):
    rows = []
    commands = ['read("independent.gp");']
    for groups, label, p, m, tag in inputs["pairs"]:
        a, t, tam, sha, B = inputs["classes"][tag][label]
        N = int(re.match(r"\d+", label)[0])
        commands.append(f"print(audit({a},{matrix(B)},{p},{m},{N},{tam},{t}))")
        rows.append(dict(label=label, p=p, rank=len(B), N=N, m=m, ap=p+1-m, tors=t,
                         tam=tam, sha_an=sha, groups=" ".join(map(str, groups)),
                         curve_num=int(label[len(tag):]), iso_size=len(inputs["classes"][tag])))
    values = gp("\n".join(commands)+"\n").splitlines()
    for row, data in zip(rows, values, strict=True):
        row.update(zip(FIELDS, json.loads(data), strict=True))
        row["smith"] = " ".join(map(str, row["smith"]))
        classify(row)
    return rows


def classify(row):
    reg, split = row["v_R"] >= -1, bool(row["local_tor"])
    bucket = ("neither", "pure_local_torsion", "pure_regulator", "both")[2*reg+split]
    row.update(bucket=bucket, criterion_lhs=row["v_K"] >= 1, criterion_rhs=reg or split,
               criterion_holds=(row["v_K"] >= 1) == (reg or split))
    row["tor_log_agree"] = int(not row["iota"] or (row["v_w1"] >= 1) == split)
    assert row["criterion_holds"] and row["tor_log_agree"]
    driver = "n/a"
    if row["v_K"] >= 2:
        if not row["iota"]:
            driver = "iota_eq_0"
        elif reg and split:
            driver = "both_mechanisms" if row["v_R"] == -1 else "both_and_deep_reg"
        elif reg:
            driver = "pure_reg_vR_ge_0"
        else:
            driver = "pure_tor_deep_chi"
    row["vK_ge2_driver"] = driver
    row["cancellation"] = int(row["v_K"] > min(row["v_d"]+row["v_chi"], row["v_err"])) if row["iota"] else -1


def table(rows):
    dest = io.StringIO()
    out = csv.DictWriter(dest, fieldnames=rows[0], lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    (HERE / "pairs.csv").write_text(dest.getvalue(), encoding="ascii", newline="\n")


def edges(inputs, rows):
    targets = [r for r in rows if not r["iota"] and r["tors"] == 1]
    commands = ['read("independent.gp");']
    options = []
    for row in targets:
        label, p = row["label"], row["p"]
        models = inputs["classes"][label[:-1]]
        b, _, tam1, sha1, V = models[label]
        for name, (a, t, tam0, sha0, B) in models.items():
            if t == p:
                options.append((name, label, p, tam0//tam1, sha1//sha0))
                commands.append(f"print(edge({a},{matrix(B)},{b},{matrix(V)},{p}))")
    output = gp("\n".join(commands)+"\n").splitlines()
    checks = {}
    for (source, label, p, tam_ratio, sha_ratio), line in zip(options, output, strict=True):
        data = json.loads(line)
        if data:
            T, image, columns, index, ratio = data
            assert label not in checks and ratio == tam_ratio
            checks[label] = dict(source=source, p=p, kernel=T, image_size_Fp=image,
                                 columns=columns, index=index, tam_ratio=ratio, sha_an_ratio=sha_ratio)
    assert len(checks) == len(targets) == 11
    return checks


def hist(rows, key):
    return dict(Counter(str(x[key]) for x in rows))


def check_rows(source, pool):
    """The probes publish only summaries and subsets of fields on selected rows."""
    for entry in source:
        row, = [x for x in pool if x["label"] == entry["label"] and x["p"] == entry.get("p", 3)]
        for key, value in entry.items():
            assert row[key] == value, (row["label"], key, value, row[key])


def verify_stats(rows, expected):
    one = [x for x in rows if x["iota"]]
    deep = [x for x in rows if x["v_K"] >= 2]
    metrics = dict(total=len(rows), iota_1=len(one), iota_0=len(rows)-len(one),
                   criterion_pass=sum(x["criterion_holds"] for x in rows),
                   buckets=hist(rows, "bucket"), buckets_all=hist(rows, "bucket"),
                   buckets_iota1=hist(one, "bucket"), tor_log_disagree=0,
                   vK_ge2=len(deep), vK_ge2_drivers=hist(deep, "vK_ge2_driver"),
                   v_s2_dist=hist(rows, "v_s2"), v_fc_dist=hist(one, "v_fc"),
                   vK_dist=hist(rows, "v_K"), vR_dist=hist(rows, "v_R"))
    for key, val in expected.items():
        assert metrics[key] == val, (key, metrics[key], val)


def boundaries(inputs, candidates):
    tests, records = [], []
    for label, p, tam in inputs["excluded"]:
        a, _, _, _, B = inputs["classes"][label[:-1]][label]
        tests.append(f"E=ellinit({a});g=ellglobalred(E);print([g[1],g[3],ellap(E,{p})])")
        records.append((label, p, tam, len(B)))
    output = gp("\n".join(tests)+"\n").splitlines()
    results = []
    for line, (label, p, tam, rank) in zip(output, records, strict=True):
        N, product, ap = json.loads(line)
        assert N % p and ap % p == 1 and product == tam and tam % p == 0
        results.append(dict(label=label, conductor=N, rank=rank, p=p, m=p+1-ap,
                            ap=ap, tam=product, reason="p_divides_tam"))
    assert results == candidates["excluded_tam"] and len(results) == 13
    return results


def validate(inputs, groups):
    main = groups[0]
    candidates = json.loads(blob(EIGHT+"candidates.json"))
    excluded = boundaries(inputs, candidates)
    lookup = {(x["label"], x["p"]): x for x in main}
    assert len(main) == len(lookup) == candidates["total_candidates"] == 225
    expected_gp = set()
    for x in candidates["candidates"]:
        row = lookup[x["label"], x["p"]]
        a, t, tam, sha, B = inputs["classes"][x["label"][:-1]][x["label"]]
        assert x == dict(label=row["label"], conductor=row["N"], rank=row["rank"],
                         tors=t, tam=tam, sha_an=sha, ainvs=a, gens=B, p=row["p"],
                         m=row["m"], ap=row["ap"])
        head = json.dumps([row[k] for k in "label N rank p m tam tors sha_an".split()]+[a])
        expected_gp.add((head[:-1]+","+matrix(B)+"]").replace(" ", ""))
    assert len(expected_gp) == 225
    assert expected_gp == set(blob(EIGHT+"candidates_gp.txt").decode().splitlines())
    published = json.loads(blob(EIGHT+"census_results.json"))
    table_rows = list(csv.DictReader(io.StringIO(blob(EIGHT+"census_table.csv").decode())))
    assert len(table_rows) == len(published["rows"]) == 225
    seen = set()
    for x, y in zip(published["rows"], table_rows, strict=True):
        key = x["label"], x["p"]
        seen.add(key)
        assert all(lookup[key][k] == v for k, v in x.items()), key
        assert all(str(lookup[key][k]) == v for k, v in y.items()), key
    assert seen == set(lookup)
    summary = json.loads(blob(EIGHT+"census_summary.json"))
    assert published["summary"] == summary and summary["criterion_holds_all"]
    assert summary["total_rows"] == len(main) and all(x["iota"] for x in main)
    assert not any(summary[k] for k in ("errors", "criterion_failures", "tor_log_disagreements", "iota_zero_rows"))
    for rank in (2, 3):
        group = [x for x in main if x["rank"] == rank]
        verify_stats(group, summary["by_rank"][f"rank_{rank}"])
        for p in candidates["primes"]:
            key = f"r{rank}_p{p}"
            subset = [x for x in group if x["p"] == p]
            assert len(subset) == candidates["counts"][key] == (30 if rank == 2 else 15)
            verify_stats(subset, summary["by_rank_and_prime"][key])
    for p in candidates["primes"]:
        verify_stats([x for x in main if x["p"] == p], summary["by_prime"][str(p)])
    deep = [x for x in main if x["v_K"] >= 2]
    assert hist(deep, "vK_ge2_driver") == summary["vK_ge_2_drivers"]
    assert len(deep) == len(summary["vK_ge_2_rows"]) == summary["vK_ge_2_count"]
    check_rows(summary["vK_ge_2_rows"], deep)

    probes = json.loads(blob(EIGHT+"exploratory_probes.json"))
    for i in range(1, 5):
        rec, = [v for k, v in probes.items() if k.startswith(f"probe{i}_")]
        group = groups[i]
        assert len(group) == rec.get("total", rec.get("total_p3_10k_20k"))
        assert not rec.get("errors") and rec["criterion_pass_all"]
        for v in rec.values():
            if isinstance(v, list):
                check_rows(v, group)
        if i != 3:
            assert len(rec["iota0_rows"]) == sum(not x["iota"] for x in group)
        both = [x for x in group if x["bucket"] == "both" and x["iota"]]
        if i == 1:
            for key, stats in rec["strata"].items():
                verify_stats([x for x in group if f"p{x['p']}_m{x['m']}" == key], stats)
            assert len(both) == len(rec["rank2_both_iota1_rows"])
        if i == 3:
            assert len(rec["intrinsic_sha_rows"])+len(rec["isogeny_sha_rows"]) == len(group)
        if i == 4:
            assert len(both) == rec["both_iota1_count"]
            assert hist(both, "v_R") == rec["both_iota1_vR_dist"]
            assert rec["iota0_count"] == len(rec["iota0_rows"])
    return excluded


def translations(inputs, rows):
    commands = ['read("independent.gp");']
    targets = [x for x in rows if x["tors"] % x["p"] == 0]
    for x in targets:
        label, p = x["label"], x["p"]
        a, _, tam, _, B = inputs["classes"][label[:-1]][label]
        assert p == 3 and len(B) == 2
        commands.append(f"print(translates({a},{matrix(B)},{p},{x['m']},{x['N']},{tam}))")
    output = gp("\n".join(commands)+"\n").splitlines()
    result = {}
    for x, line in zip(targets, output, strict=True):
        grid, values = json.loads(line)
        assert grid[0][0] == x["iota"] and sum(map(sum, grid)) == 8
        assert values == [x[k] for k in ("v_R", "v_K", "R_u2", "K_u2")]
        result[x["label"]] = dict(iota_grid=grid, vR_vK_Ru2_Ku2=values)
    assert len(result) == 3
    return result


def main():
    inputs = json.loads((HERE / "inputs.json").read_bytes())
    rows = compute(inputs)
    groups = [[x for x in rows if str(i) in x["groups"].split()] for i in range(5)]
    assert len(rows) == len({(x["label"], x["p"]) for x in rows}) == 1178
    excluded = validate(inputs, groups)
    checked_edges = edges(inputs, rows)
    assert all(val["index"] == 1 for val in checked_edges.values())
    deep = [x for x in rows if x["v_K"] >= 2]
    split = [x for x in rows if x["fq"] >= 0]
    assert all((x["fq"] == 0) == (x["v_K"] >= 2) for x in split)
    assert all((x["v_c6"] >= 3) == (x["v_K"] >= 2) for x in split if x["p"] == 5 and x["m"] == 10)
    by_rank = {}
    for r in (2, 3):
        sub = [x for x in groups[0] if x["rank"] == r]
        by_rank[r] = dict(buckets=hist(sub, "bucket"), deep=hist([x for x in sub if x["v_K"] >= 2], "bucket"))
    results = dict(peer=TIP, pari=gp("print(version())\n").decode().strip(), precisions=[19, 29],
                   groups=list(map(len, groups)), by_p=hist(rows, "p"), distinct_pairs=len(rows),
                   primary=by_rank, exclusions=len(inputs["excluded"]), first_column=sum(x["iota"] for x in rows),
                   criterion_pass=sum(x["criterion_holds"] for x in rows),
                   deep=len(deep), drivers=hist(deep, "vK_ge2_driver"),
                   cancellations=hist([x for x in deep if x["cancellation"] == 1], "vK_ge2_driver"),
                   fermat_checks=len(split), fermat_zeros=sum(x["fq"] == 0 for x in split),
                   isogenies=checked_edges, tam_exclusions=excluded, translations=translations(inputs, rows))
    table(rows)
    save("summary.json", results)
    print({k: v for k, v in results.items() if k not in ("isogenies", "tam_exclusions")})


if __name__ == "__main__":
    main()
