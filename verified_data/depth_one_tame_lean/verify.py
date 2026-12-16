"""Check the saved strict audit against the current Lean sources and the old public API."""
import re
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
repo = here.parents[1]
package = repo / 'RankTwoBSD'


def read(path):
    return path.read_text(encoding='utf-8')


def old(name):
    return subprocess.check_output(['git', 'show', 'ee861f0:RankTwoBSD/'+name], cwd=repo).decode()


build = read(here/'build.log')
audit = read(here/'audit.log')
assert build.count('Build completed successfully') == 2
assert '4.36.0' in build and 'fc4f59e577feb1a4956671bc04ac18aaaf8cd842' in build
assert not re.search(r'warning:|error[:(]|sorryAx', build + audit)
wanted = re.findall(r'^#print axioms (\S+)', read(package/'Audit.lean'), re.M)
before = re.findall(r'^#print axioms (\S+)', old('Audit.lean'), re.M)
assert wanted[:len(before)] == before
found = re.findall(r"^'(\S+)' depends on axioms:\s*\[([^\]]*)\]", audit, re.M)
assert [name for name, _ in found] == wanted
assert len(set(wanted)) == len(wanted) == 43
for name, listed in found:
    assert {x.strip() for x in listed.split(',')} <= {'propext', 'Classical.choice', 'Quot.sound'}, name

ota = 'RankTwoBSD/TameWitness.lean'
initial, now = old(ota), read(package/ota)
assert initial.split('/-- The rational Kummer image')[0] == now.split('/-- The rational Kummer image')[0]
for name in ['kummer_surjective', 'sha_primary_eq_bot']:
    def header(src):
        return src.split('theorem '+name+' ',1)[1].split(':= by',1)[0]
    assert header(initial) == header(now)
bh = read(package/'RankTwoBSD/BullachHonnor.lean')
assert not re.search(r'\b(sorry|admit|native_decide|axiom)\b', bh)
assert 'q ^ 2 ∣' not in bh and 'q ∣ prime.val - 1' in bh
assert 'Comparisons' not in bh and 'finiteLine' not in bh
print('[PROVED] Lean audit passed for', len(wanted), 'selected declarations, including',
      len(before), 'prior declarations. Only propext, Classical.choice and Quot.sound allowed.')
print('[VERIFIED NUMERICALLY] Original strong ray, comparison data and Ota theorem headers preserved.')
