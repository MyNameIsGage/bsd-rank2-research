"""Compute prefix averages from the exact arithmetic and tame-symbol receipts."""
import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "389"
KNOWN = {(7, 38711): 6, (7, 1655123): 5, (11, 2678941): 9,
         (11, 4080847): 9, (13, 6016063): 6, (13, 8089693): 5}


def quadratic(indices, bins):
    return sum(a * k * (k - 1) // 2 for k, a in zip(indices, bins, strict=True))


def variants(case, row):
    q, r, w = case["q"], case["r"], case["w"]
    assert all(case[k] == row[k] for k in ("q", "r", "g"))
    assert (r - 1) % q**2 == 0 and all(n % q == 0 for n in case["group"])
    bins = row["bins"]
    assert len(bins) == q and sum(bins) == 0
    indices = [(-i) % q for i in range(q)]
    assert sum(a*k for k, a in zip(indices, bins)) % q == 0
    centered = [k if k <= q//2 else k-q for k in indices]
    # The generator g^2 is used only in the order-q quotient, where 2 is a unit.
    generator_square = [(k * pow(2, -1, q)) % q for k in indices]
    moments = {"order_q": quadratic(indices, bins), "order_q_centered": quadratic(centered, bins),
               "order_q_inverse_generator": quadratic(range(q), bins),
               "order_q_square_generator": quadratic(generator_square, bins),
               "full": row["full_quadratic"], "full_inverse_generator": row["full_quadratic_inverse_root"],
               "even": row["even_quadratic"], "even_inverse_generator": row["even_quadratic_inverse_root"]}
    assert moments["order_q"] == row["lift_order_q"]
    for name, moment in moments.items():
        expected = 4 * moment if name == "order_q_square_generator" else moment
        assert expected % q == row["h"] == -2*w*w % q
    assert KNOWN.get((q,r), row["h"]) == row["h"]
    full_size = r - 1
    even_size = full_size // 2
    for name in ("full", "full_inverse_generator"):
        moments[name + "_over_size_squared"] = Fraction(moments[name], full_size**2)
    for name in ("even", "even_inverse_generator"):
        moments[name + "_over_size_squared"] = Fraction(moments[name], even_size**2)
    return moments


def bounds12(value, regulator):
    quotients = [value / x for x in regulator]
    unit = 10**12
    lo = min(quotients) * unit
    hi = max(quotients) * unit
    low_int = lo.numerator // lo.denominator
    high_int = -(-hi.numerator // hi.denominator)
    with localcontext() as context:
        context.prec = max(50, len(str(abs(low_int))) + 15)
        return [format(Decimal(x).scaleb(-12), "f") for x in (low_int, high_int)]


def read_rows(path):
    return [json.loads(line) for line in path.read_bytes().splitlines()]


def text_sha256(path):
    normalized = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(normalized).hexdigest()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    arch = json.loads((HERE / "archimedean-389.json").read_text(encoding="utf-8-sig"))
    reg = [Fraction(x) for x in arch["regulator"]]
    receipt = {"curve":"389a1", "components":2, "source_sha256":{}, "prefixes":[]}
    found = set()
    for q in [5, 7, 11, 13]:
        a_path = SOURCE / f"arithmetic-{q}.jsonl"
        m_path = SOURCE / f"moments-{q}.jsonl"
        for path in (a_path, m_path):
            receipt["source_sha256"][path.name] = text_sha256(path)
        samples = []
        for case, row in zip(read_rows(a_path), read_rows(m_path), strict=True):
            if (q, case["r"]) in KNOWN:
                found.add((q, case["r"]))
            samples.append((case, variants(case, row)))
        assert all(a[0]["r"] < b[0]["r"] for a, b in zip(samples, samples[1:]))
        for label, sample in [("all", samples), ("nonzero_w", [pair for pair in samples if pair[0]["w"]])]:
            for n in sorted({1, 5, 10, 20, len(sample)}):
                sums = {k:sum(row[k] for _, row in sample[:n]) for k in sample[0][1]}
                means = {k:Fraction(total, n) for k, total in sums.items()}
                scales = {k:bounds12(value/2, reg) for k, value in means.items()}
                entry = {
                    "q":q, "population":label, "count":n, "last_r":sample[n-1][0]["r"],
                    "component_period_means":{k:str(v) for k,v in means.items()},
                    "full_period_means":{k:str(v/2) for k,v in means.items()},
                    "full_period_means_divided_by_real_regulator":scales,
                }
                if label == "nonzero_w":
                    tame = {}
                    for case, row in sample[:n]:
                        residue = case["w"]**2 % q
                        assert residue
                        choices = {"least":residue, "centered":residue if residue <= q//2 else residue-q,
                                   "shifted":residue+q}
                        for orient in ("full", "full_inverse_generator"):
                            numerator = row[orient + "_over_size_squared"] / 2
                            for name, denominator in choices.items():
                                key = orient + "_" + name
                                tame[key] = tame.get(key, Fraction(0)) + numerator / denominator
                    entry["full_period_over_ray_size_squared_and_lift_of_w_squared"] = {
                        key:str(value/n) for key, value in tame.items()
                    }
                receipt["prefixes"].append(entry)
    assert found == set(KNOWN)
    (HERE / "prefixes.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
