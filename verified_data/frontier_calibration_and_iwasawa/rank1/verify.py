"""Replay all bin moments, Fricke symmetries and Hecke marginals without PARI or NumPy."""
import json
from itertools import product
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 196794
CARD = {11:10,31:35,131:120}


def read(name):
    return json.loads((HERE/name).read_bytes())



def verify_ordinary():
    ordinary = read("ordinary.json")
    levels = {}
    for n_text,values in ordinary["paired_symbols"].items():
        n = int(n_text)
        units = [a for a in range(1,(n+1)//2) if a%5]
        assert len(units)==len(values)
        levels[n] = dict(zip(units,values))
    def val(a,n):
        if n==1: return 0
        a%=n
        return levels[n][min(a,n-a)]
    for n in (5,25,125):
        for a,v in levels[n].items():
            assert sum(val(a+j*n,5*n) for j in range(5)) == 2*v-val(a,n//5)
    assert [r["c1"] for r in ordinary["rows"]]==[0,0,25]
    for h,r in enumerate(ordinary["rows"],1):
        M,n,alpha = r["modulus"],r["denominator"],r["unit_root"]
        assert M == 5**h and n == 5*M and alpha%5==2 and (alpha*alpha-2*alpha+5)%M==0
        log = {pow(6,4*j,n):j for j in range(M)}
        arr=[0]*M
        for a,v in levels[n].items():
            j=log[pow(a,4,n)]
            arr[j] += pow(alpha,-h-1,M)*v-pow(alpha,-h-2,M)*val(a,M)
        arr=[v%M for v in arr]
        assert arr==r["full_measure_residues_by_log"] and sum(j*v for j,v in enumerate(arr))%M==r["c1"]
    assert ordinary["regulator_mod3125"]==1126 and ordinary["tamagawa_product"]==4
    height = (HERE/"height.txt").read_text(encoding="utf8").splitlines()
    assert height==["regulator [7, 0, 1126]","regulator [10, 0, 1126]","PASS"]


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions for the verification.")
    verify_ordinary()
    fourier = read("fourier.json")
    twist = read("twisted.json")
    controls = read("controls.json")
    assert fourier["coefficient_prefix_sha256"] == controls["prefix_sha256"]
    primes = tuple(CARD)
    grids = {(): {():0}}
    logs = {p:{pow(g,k,p):k%5 for k in range(p-1)}
            for p,g in zip(primes,[2,3,2])}
    fricke = marginals = 0
    for row in fourier["rows"]:
        I = tuple(row["primes"])
        assert I not in grids and row["conductor"] == prod(I)
        assert row["paired_symbols"] == prod(p-1 for p in I)//2
        assert row["max_normalized_width_upper_millionths"]*81 < 10**6
        assert row["absolute_weight_l1_upper"] < 10000
        grid = {}
        for j in product(range(5),repeat=len(I)):
            value = row["grid"]
            for index in j:
                value = value[index]
            grid[j] = value
        signed = sum(v*prod(j) for j,v in grid.items())
        assert signed == row["signed_full_integer"]
        assert signed%5 == row["full_digit_mod5"]
        assert 2*signed%5 == row["component_digit_mod5"]
        for j,v in grid.items():
            opposite = tuple((-logs[l][N%l]-a)%5 for l,a in zip(I,j))
            assert grid[opposite] == -v
            fricke += 1
        for i,l in enumerate(I):
            J = I[:i]+I[i+1:]
            low = grids[J]
            shift = tuple(logs[p][l%p] for p in J)
            for j,v in low.items():
                plus = tuple((a+b)%5 for a,b in zip(j,shift))
                minus = tuple((a-b)%5 for a,b in zip(j,shift))
                actual = sum(grid[j[:i]+(k,)+j[i:]] for k in range(5))
                assert actual == (l+1-CARD[l])*v-low[plus]-low[minus]
                marginals += 1
        grids[I] = grid
    assert len(grids)==8
    for n,L,signed,first in controls["direct"]:
        row = next(r for r in fourier["rows"] if r["primes"] == [n])
        assert signed==row["signed_full_integer"] and first==row["first_cusp_controls"]
    triple = fourier["rows"][-1]
    assert triple["primes"] == list(primes) and triple["signed_full_integer"] == 44452
    assert all(r["full_digit_mod5"]==0 for r in fourier["rows"][:-1])
    polynomial = [0]*5
    for j,v in grids[primes].items():
        polynomial[-sum(j)%5] += v
    assert [a-polynomial[-1] for a in polynomial[:-1]] == twist["gauss_normalized_full_period_power_basis"]
    assert twist["absolute_difference"]<1e-6
    files = read("sources.json")["files"]
    assert files["alldegphi/alldegphi"]["rows"][0].endswith(" 29030400")
    assert files["allcurves/allcurves"]["rows"] == ["196794 cd 1 [1,-1,0,-672055191,-6705708066275] 1 1"]
    assert controls["point_on_curve"]==1 and controls["point"][0]==[11,[5,0]]
    runs = read("trace-runs.json")
    assert all(row["seconds"]<70 for row in runs)
    assert [r["start_exclusive"] for r in runs] == [0]+[r["stop"] for r in runs[:-1]]
    assert runs[-1]["stop"] == 120000000
    print(f"Seven supports, {fricke} exact Fricke symmetries, {marginals} exact Hecke marginals, "
          "three GP singleton controls, the ordinary leading term, and a primitive twisted value passed.")


if __name__=="__main__":
    main()
