"""Find all rank-two positive entries in Cremona's published nontrivial-Sha index."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from benchmark import BASE, REV


def read_block(start):
    name = f"allbigsha.{start:05}-{start+9999:05}"
    with urlopen(f"{BASE}/allbigsha/{name}", timeout=90) as response:
        data = response.read()
    rows = [line.split() for line in data.decode("ascii").splitlines()]
    rank_two = []
    for n, cls, num, _, rank, _, sha in rows:
        assert start <= int(n) <= start+9999 and int(sha) > 1
        if rank == "2":
            rank_two.append([int(n), f"{n}{cls}{num}", int(sha)])
    return [name, hashlib.sha256(data).hexdigest(), len(rows)], rank_two


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=4) as pool:
        blocks = list(pool.map(read_block, range(0, 500000, 10000)))
    curves = sorted(curve for _, rows in blocks for curve in rows)
    result = {
        "ecdata_revision": REV, "conductor_upper_exclusive": 500000,
        "smallest_rank2_nontrivial_conductor": curves[0][0],
        "rank2_curves_with_catalogued_nontrivial_sha": curves,
        "files_name_sha256_rows": [entry for entry, _ in blocks],
    }
    assert len(curves) == 42 and {c[2] for c in curves} == {4}
    assert curves[0] == [194040, "194040co6", 4]
    Path(__file__).with_name("catalogue_minima.json").write_bytes(
        (json.dumps(result, indent=2)+"\n").encode("ascii"))
    print(len(curves), curves[0])
