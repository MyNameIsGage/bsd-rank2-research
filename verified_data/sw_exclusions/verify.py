"""Reconcile the height scan, every integration block, direct controls and the Sha bounds."""
from collections import Counter
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent


def read_json(path):
    return json.loads(path.read_bytes())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def vp(value, p):
    if value <= 0:
        raise ValueError('a nonzero digit at the stated precision is required')
    v = 0
    while value % p == 0:
        v += 1
        value //= p
    return v


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the compact certificate')
    args = parser.parse_args()
    curves = read_json(HERE / 'curves.json')
    with (HERE / 'scan' / 'regulators.csv').open(encoding='ascii', newline='') as src:
        scan = list(csv.DictReader(src))
    primes = [p for p in range(2, 50000) if all(p % d for d in range(2, int(p**0.5) + 1))]
    require([(r['curve'], int(r['p'])) for r in scan] ==
            [(label, p) for label in curves for p in primes], 'incomplete census')
    targets = {(r['curve'], int(r['p'])): r for r in scan
               if r['valuation'] and int(r['valuation']) >= 1}
    local = {(r['curve'], r['p']): r for r in read_json(HERE / 'arithmetic.json')}
    require(targets.keys() == local.keys(), 'arithmetic checks missing')
    require({(r['curve'], int(r['p'])) for r in scan if r['method'] == 'ordinary_two_adic'}
            == {('433a1', 2), ('563a1', 2), ('643a1', 2)}, 'unexpected good ordinary 2')
    checks = read_json(HERE / 'scan' / 'checks.json')
    data = (HERE / 'scan' / 'regulators.csv').read_bytes().replace(b'\r\n', b'\n')
    require(hashlib.sha256(data).hexdigest() == checks['regulator_csv_sha256_lf'], 'scan digest')
    checked = {(r['curve'], r['p']): r for r in checks['direct_checks']}
    for pair, row in targets.items():
        check = checked[pair]
        require(check['valuation'] == int(row['valuation']) and check['relative_digits'] >= 1
                and check['unit_residue'] % pair[1] == int(row['leading_digit']), 'regulator replay')
    two_log = (HERE / 'two' / 'check.log').read_text(encoding='ascii')
    require(two_log.splitlines()[-1] == 'PASS', 'incomplete two-adic run')
    two = {}
    for section in two_log.split('\nN=')[1:]:
        label = section.split(' ', 1)[0] + 'a1'
        value = int(re.search(r'log\(5\)-normalized valuation=(-?\d+)', section)[1])
        require(value <= 0, 'positive two-adic valuation requires a certificate row')
        two[label] = value
    require(two == {'433a1': -4, '563a1': -3, '643a1': -2}, 'two-adic coverage')
    output = []
    for key, row in targets.items():
        label, p = key
        q, h = p**2, local[key]
        y = read_json(HERE / 'evaluator' / f'{label}_{p}.json')
        v, u = int(row['valuation']), int(row['leading_digit'])
        require(y['p'] == p and y['model'] == curves[label]['model'] and
                y['level'] == curves[label]['conductor'] and y['a_p'] == h['a_p'] == int(row['ap']) and
                h['rank_bounds'] == [2, 2] and y['alpha_mod_p2'] == h['alpha_mod_p3'] % q and
                y['absolute_modulus'] == q and y['generator'] == p+1 and
                y['component_count'] == h['real_components'], f'{key}: wrong inputs')
        d = y['classical_symbol_denominator'] * y['component_count']
        scale = 2 * pow(d, -1, q) % q
        coarse, correction, start, count = 0, 0, 1, 0
        for a, b, mass, shift, units in y['blocks_first_end_coarse_correction_units']:
            require(a == start and b > a and units == b-a-((b-1)//p-(a-1)//p),
                    f'{key}: invalid block range or unit count')
            require(0 <= mass < q and 0 <= shift < p, 'invalid modular block')
            coarse += mass
            correction += shift
            count += units
            start = b
        require(start == 1+q//2 and count == y['half_unit_discs'] == p*(p-1)//2, 'disc coverage')
        require(scale == y['half_sum_scale_mod_p2'] and scale * coarse % q == y['coarse_full_period_mod_p2']
                and scale * correction % p == y['correction_full_period_mod_p'], 'coefficient terms')
        c2 = scale * (coarse + p*correction) % q
        require(c2 == y['c2_mod_p2'], 'coefficient sum')
        k, residue = 2, c2
        if 'direct_integral' in h:
            control = h['direct_integral']
            k = control['precision']
            residue = control['coefficients_mod_p_to_precision'][2]
            require(control['disc_modulus'] == p**(k+1) and control['unit_discs'] == p**k*(p-1)
                    and residue % q == c2 and 0 <= residue < p**k, 'direct integral')
        order = vp(residue, p)
        require(order < k and h['torsion_order'] == 1, 'precision or torsion failure')
        require(h['euler_factor_valuation'] == h['tamagawa_valuation'] == 0 and
                h['tamagawa_product'] % p and (y['a_p']-1) % p, 'nonunit factor')
        ell, a, delta = h['frobenius_prime_trace_discriminant']
        m, delta_val, kod = h['inertia_prime_delta_valuation_kodaira']
        require(ell != p and y['level'] % ell and delta == a*a-4*ell and
                pow(delta % p, (p-1)//2, p) == p-1 and kod > 4 and m != p and
                vp(abs(h['discriminant']),m) == delta_val and delta_val % p, 'image witnesses')
        bound = order-v-h['euler_factor_valuation']-h['tamagawa_valuation']
        require(bound == 0, f'{key}: inconclusive leading-term bound')
        predicted_digit = u*h['euler_factor_unit_mod_p']*h['tamagawa_product'] % p
        require(residue//(p**order) % p == predicted_digit, 'arithmetic comparison digit')
        output.append(dict(curve=label,p=p,v_reg_gamma=v,c2_mod_p2=c2,precision=k,
                           c2_mod_p_to_precision=residue,v_c2=order,sha_order_v_upper_bound=bound))
    summary = dict(conductor_max=1000, prime_bound_exclusive=50000, curves=len(curves),
                   primes_per_curve=len(primes), enumerated_pairs=len(scan),
                   good_ordinary_pairs=sum(r['method'] not in ('supersingular', 'bad') for r in scan),
                   ordinary_two_adic_valuations=two, qualified_pairs=output)
    release = HERE / 'certificate.json'
    if args.write:
        release.write_text(json.dumps(summary, indent=2) + '\n', encoding='ascii')
    else:
        require(read_json(release) == summary, 'published certificate differs from receipts')
    print(f'{len(curves)} curves, {len(scan)} pairs, {len(output)} positive, '
          f'valuation counts {dict(Counter(r["v_reg_gamma"] for r in output))}')


if __name__ == '__main__':
    main()
