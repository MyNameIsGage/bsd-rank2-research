"""Extract the complete rank-two catalog, including non-optimal curves, from allgens."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import urllib.request

HERE = Path(__file__).resolve().parent
URL = ('https://raw.githubusercontent.com/JohnCremona/ecdata/'
       '6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allgens/allgens.00000-09999')
SHA256 = 'd4200efe89ce8cb7874040711878fa11f04468e3181e9b8e43fd0f84ae0f1175'


def affine(point):
    x, y, z = map(int, point.strip('[]').split(':'))
    pair = (Fraction(x, z), Fraction(y, z))
    return [int(t) if t.denominator == 1 else str(t) for t in pair]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--allgens', type=Path, help='use a local copy of the pinned source')
    args = parser.parse_args()
    if args.allgens:
        data = args.allgens.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=60) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError('allgens source digest mismatch')
    curves = {}
    for line in data.decode('ascii').splitlines():
        n, iso, number, model, rank, torsion, *points = line.split()
        if int(n) > 1000 or int(rank) != 2:
            continue
        if torsion != '[]' or len(points) != 2:
            raise ValueError(f'unexpected generators in {line}')
        label = n + iso + number
        curves[label] = dict(conductor=int(n), model=json.loads(model),
                             basis=[affine(point) for point in points])
    (HERE / 'curves.json').write_text(json.dumps(curves, indent=2) + '\n', encoding='ascii')
    print(f'{len(curves)} rank-two curves at conductor at most 1000')


if __name__ == '__main__':
    main()
