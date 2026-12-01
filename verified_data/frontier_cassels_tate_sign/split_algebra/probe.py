"""Replay exact signed descent and lattice probes under separate GP timeouts."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "cyclic_fields"
DIV = HERE.parent / "divisor_descent"
def read(path):
    return json.loads(path.read_text())

pts = read(SRC / "2834-points.json")
F = [pts["first"]["field"], pts["second"]["field"], pts["quartic"],
     read(SRC / "2834-first-chord.json")["jacobian_difference_xy"],
     read(SRC / "2834-cocycle.json")["cocycle_xy"],
     [pts["generator_denominator"], pts["generator_numerators"]]]
gp = os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp") or str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
cli = argparse.ArgumentParser()
cli.add_argument("mode",choices=["involution","local","lattice","counter","normExact","normLocal","reflected","reverseSieve"])
args = cli.parse_args()
script = "\n".join(path.read_text() for path in (DIV/"chord.gp", HERE/"unitary.gp", HERE/"lattice.gp", HERE/"phase.gp", HERE/"reflection.gp"))
arguments = [F]
if args.mode.startswith("norm") or args.mode == "reflected":
    orbit = read(SRC / "2834-first-orbit.json")
    scalar = read(SRC / "2834-norm.json")
    arguments.append([orbit["field"], orbit["curve_function_coefficients"], orbit["sqrt13"], [scalar["denominator"], scalar["numerators"]]])
if args.mode == "reverseSieve":
    arguments.append([read(SRC / "2834-cocycle.json")["jacobian_orbit_function"], [r["prime"] for r in read(DIV / "fibers.json")]])
expr = {"local": "starTests"}.get(args.mode, args.mode) + "(" + ",".join(map(repr, arguments)) + ")"
script += "\niferr(print(" + expr + "),e,print(e);quit(1));quit(0)\n"
r = subprocess.run([gp, "-fq", "-s", "100M"], text=True, input=script,
                   capture_output=True, timeout=70)
if r.returncode or r.stderr.strip():
    raise RuntimeError((r.stdout, r.stderr))
values = json.loads(r.stdout)
if args.mode == "reverseSieve":
    offsets = ["0", "1", "-1", "S", "P", "X", "X/d", "d", "1/d"]
    directions = ["1", "S", "P", "X", "d", "1/d", "S^2", "P^2", "Y", "Y/d"]
    places, witnesses = values
    values = dict(places_per_prime=Counter(str(record[0]) for record in places),
                  families=[dict(offset=offsets[i//10], direction=directions[i%10],
                                 rootless_quintic=dict(zip(["prime", "quartic_root", "second_root_u", "second_root_v", "monic_coefficients_descending"], w))) for i, w in enumerate(witnesses)])
elif args.mode == "lattice":
    values = [dict(precision=row[0], codimension=row[1], pivot_columns=row[2],
                   reduced_basis_samples=[dict(global_coefficients=w[0], determinant_mod_39439=w[1]) for w in row[3]]) for row in values]
elif args.mode == "local":
    values = [dict(zip(["prime", "test_point", "hermitian_diagonal", "edge_pairs", "anti_multiplication_checks", "gram_checks"], row)) for row in values]
elif args.mode == "involution":
    values = dict(zip(["quartic_involution_denominator_and_numerators", "abscissa_orbit", "point_orbit", "exact_negation"], values))
elif args.mode == "counter":
    values = dict(zip(["real_quintic_ascending", "irreducible_mod_five_ascending", "gaussian_parameter_valuations", "matrix_prime", "matrix_precision", "matrix_determinant_valuation"], values))
elif args.mode == "normLocal":
    values = dict(local_checks=[dict(zip(["prime", "u", "conjugate_u", "norm_kappa", "free_first_component_z", "recovered_lambda_components", "surviving_geometric_candidates"], row)) for row in values[0]], surviving_candidates=values[1], base_only_obstruction=values[2])
elif args.mode == "reflected":
    values = [dict(zip(["prime", "u", "reflected_u", "zeta_times_V", "xi_squared", "local_first_component_z", "recovered_norm"], row)) for row in values]
elif args.mode == "normExact":
    values = dict(zip(["archived_scalar_times_F", "nonfixed_scalar", "nonzero_scalar_trace", "exact_quadratic_product"], values[:4]))
print(json.dumps(values, indent=2))
