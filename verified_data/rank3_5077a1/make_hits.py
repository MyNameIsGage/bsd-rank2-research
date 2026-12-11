"""Select exceptional (v_R >= 1) and anomalous primes from census.csv; write hits_list.gp and census_summary.json."""
import csv, json
rows = list(csv.DictReader(open("census.csv", newline="")))
hits = [r for r in rows if r["class"] == "anomalous" or (r["v_R"] not in ("", None) and int(r["v_R"]) >= 1)]
with open("hits_list.gp", "w") as f:
    f.write("HITS = [" + ", ".join(f'[{r["q"]}, {r["v_R"]}, {r["digit"]}, 0, "{r["class"]}"]' for r in hits) + "];\n")
cls = {}
for r in rows:
    cls[r["class"]] = cls.get(r["class"], 0) + 1
val = {}
for r in rows:
    if r["class"] == "ordinary":
        val[r["v_R"]] = val.get(r["v_R"], 0) + 1
summary = {
    "curve": "5077a1", "model": [0, 0, 1, -7, 6], "basis": [[-2, 3], [-1, 3], [0, 2]],
    "range": [5, max(int(r["q"]) for r in rows)], "excluded": [5077],
    "counts": cls, "ordinary_non_anomalous_valuations": val,
    "anomalous": [{k: r[k] for k in ("q", "a_q", "m", "v_R", "digit", "method")} for r in rows if r["class"] == "anomalous"],
    "exceptional_v_ge_1": [{k: r[k] for k in ("q", "a_q", "m", "class", "v_R", "digit", "method")} for r in rows if r["v_R"] not in ("", None) and int(r["v_R"]) >= 1],
    "pari_fallbacks": [int(r["q"]) for r in rows if r["method"] == "pari"],
}
json.dump(summary, open("census_summary.json", "w"), indent=1)
print(json.dumps({k: summary[k] for k in ("counts", "ordinary_non_anomalous_valuations", "anomalous", "exceptional_v_ge_1", "pari_fallbacks")}, indent=1))
