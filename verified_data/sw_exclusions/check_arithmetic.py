"""Check arithmetic hypotheses and directly integrate the small-prime controls."""
import argparse
import csv
import json
import os
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent


def gp_vector(data):
    if isinstance(data, list):
        return '[' + ','.join(gp_vector(x) for x in data) + ']'
    return str(Fraction(data))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp', default=os.environ.get('BSD_GP', 'gp'))
    parser.add_argument('--jobs', type=int, default=3)
    args = parser.parse_args()
    curves = json.loads((HERE / 'curves.json').read_bytes())
    program = (HERE / 'arithmetic.gp').read_text(encoding='ascii')
    with (HERE / 'scan' / 'regulators.csv').open(encoding='ascii', newline='') as source:
        targets = [r for r in csv.DictReader(source) if r['valuation'] and int(r['valuation']) > 0]

    def one(r):
        label, p, v = r['curve'], int(r['p']), int(r['valuation'])
        curve = curves[label]
        model, basis = gp_vector(curve['model']), gp_vector(curve['basis'])
        inputs = f"{model},{basis},{curve['conductor']},{p}"
        commands = [f'print(localdata({inputs}))']
        k = v + 1
        if p <= 101:
            commands.append(f'print(uncompressed({model},{p},{k}))')
        code = program + '\n' + '\n'.join(f'iferr({s},e,print(e);quit(1));' for s in commands)
        result = subprocess.run([args.gp, '-fq', '-s', '100000000'], input=code+'\nquit(0)\n',
                                text=True, capture_output=True)
        if result.returncode or result.stderr.strip():
            raise RuntimeError(f'{label} {p}: {result.stderr} {result.stdout[-500:]}')
        local, *controls = [json.loads(s) for s in result.stdout.splitlines()]
        (version, disc, nreal, rank, torsion, tamagawa, ap, alpha, ve, vt, ue, inertia, frob) = local
        if ap != int(r['ap']):
            raise ArithmeticError('inconsistent trace')
        record = dict(curve=label, p=p, pari_version=version, discriminant=disc,
                      real_components=nreal, rank_bounds=rank, torsion_order=torsion,
                      tamagawa_product=tamagawa, a_p=ap, alpha_mod_p3=alpha,
                      euler_factor_valuation=ve, tamagawa_valuation=vt,
                      euler_factor_unit_mod_p=ue, inertia_prime_delta_valuation_kodaira=inertia,
                      frobenius_prime_trace_discriminant=frob)
        if controls:
            h, units, moments = controls[0]
            if moments[:2] != [0, 0] or not (0 < moments[2] < p**k):
                raise ArithmeticError(f'{label}/{p} unresolved direct leading coefficient: {moments}')
            record['direct_integral'] = dict(precision=k, disc_modulus=h, unit_discs=units,
                                             coefficients_mod_p_to_precision=moments)
        return record

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(one, targets))
    (HERE / 'arithmetic.json').write_text(json.dumps(rows, indent=2) + '\n', encoding='ascii')
    print(f'{len(rows)} local certificates, {sum("direct_integral" in r for r in rows)} direct integrals')


if __name__ == '__main__':
    main()
