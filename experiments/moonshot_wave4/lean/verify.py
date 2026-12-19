"""Check the saved Lean 4 audit. To produce fresh logs, from RankTwoBSD run:

    lake --version
    git -C .lake/packages/mathlib rev-parse HEAD
    lake build RankTwoBSD RankTwoBSD.Examples
    lake env lean -DwarningAsError=true Audit.lean

Expect exits 0. Capture the first three commands as UTF-8 build.txt, the last
as audit.txt in this directory. This script only inspects receipts and source.
"""
from pathlib import Path
import re

here = Path(__file__).resolve().parent
package = here.parents[2] / 'RankTwoBSD'


def read(path):
    return path.read_text(encoding='utf-8')


build, audit = (read(here / f'{name}.txt') for name in ('build', 'audit'))
assert '4.36.0' in build and 'fc4f59e577feb1a4956671bc04ac18aaaf8cd842' in build
assert 'Build completed successfully' in build
assert not re.search(r'warning:|error[:(]|sorryAx', build + audit)
for path in [*package.glob('*.lean'), *(package / 'RankTwoBSD').glob('*.lean')]:
    assert not re.search(r'\b(sorry|admit|axiom|native_decide)\b', read(path)), path

names = re.findall(r'^#print axioms (\S+)', read(package / 'Audit.lean'), re.M)
printed = re.findall(r"^'(\S+)' depends on axioms:\s*\[([^\]]*)\]", audit, re.M)
assert len(names) == len(set(names)) == 43
assert [name for name, _ in printed] == names
for name, axioms in printed:
    assert set(map(str.strip, axioms.split(','))) <= {'propext', 'Classical.choice', 'Quot.sound'}, name
assert 'RankTwoBSD.TameWitness.BullachHonnor.sha_primary_eq_bot' in names
fields = re.findall(r'^  RankTwoBSD\.TameWitness\.RayPrime\.(\w+) : ', audit, re.M)
assert fields == ['prime', 'large', 'away', 'goodQ', 'goodR', 'ray']
assert 'RayPrime.ray : q ∣ ↑self.prime - 1' in audit
assert 'SplitPrime.ray : q ^ 2 ∣ ↑self.prime - 1' in audit
assert 'SplitPrime.split :' in audit
print('[VERIFIED NUMERICALLY] Audit receipts match all 43 selected declaration names,')
print('only standard axioms, six RayPrime fields, strong SplitPrime fields preserved.')
