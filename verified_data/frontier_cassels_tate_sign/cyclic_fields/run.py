"""Search and replay finite families of hyperplane sections using PARI/GP."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from math import gcd
from pathlib import Path
from time import monotonic
import json
import os
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
MODELS = HERE.parent / 'models196'
GP = os.environ.get('BSD_GP') or shutil.which('gp.exe') or shutil.which('gp') or str(
    Path.home() / 'Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe')
SOURCE = (MODELS / 'geometry.gp').read_text() + '\n' + (HERE / 'search.gp').read_text()


def gp(expr):
    script = SOURCE + '\niferr(print(' + expr + '),e,print(e);quit(1));quit(0)\n'
    result = subprocess.run([GP, '-fq', '-s', '120M'], input=script, text=True,
                            capture_output=True, timeout=75)
    if result.returncode or result.stderr.strip():
        raise RuntimeError(str((result.stdout[-1500:], result.stderr[-1300:])))
    return json.loads(result.stdout)


def planes(height):
    for h in product(range(-height, height+1), repeat=5):
        if max(map(abs,h)) != height or gcd(*h) != 1:
            continue
        if next(x for x in h if x) > 0:
            yield list(h)


def reduced(rec):
    disc, h, coeffs, slot, group = rec
    nf = gp(f'my(f=Polrev({coeffs}),g=polredabs(f));[Vecrev(g),nfdisc(g),polgalois(g)[1]]')
    assert nf[2] == group
    return dict(h=h,coordinate=slot,section=coeffs,reduced=nf[0],disc=nf[1],group=group)


def classify(task):
    curve, index, row, height, hyperplanes, tag, target_square = task
    totals = Counter()
    hits, fallback = [], []
    start = monotonic()
    for offset in range(0,len(hyperplanes),100):
        batch = hyperplanes[offset:offset+100]
        counts, new, short = gp(f'classify({row},{batch},{target_square})')
        assert sum(counts) == len(batch)
        totals.update(dict(zip(['C5','D5','F20','A5','S5','degenerate'],counts)))
        hits += new
        fallback += short
    reduced_hits = [reduced(r) for r in hits]
    best = [reduced(r) for r in sorted(fallback)[:4]]
    result = dict(curve=curve,row=index,height=height,mode=tag,target_square=target_square,sample_size=len(hyperplanes),
                  counts=dict(totals),candidates=reduced_hits,small_sections=best)
    print(curve,index,tag,height,round(monotonic()-start,2),dict(totals),flush=True)
    return result


if __name__ == '__main__':
    args = ArgumentParser()
    args.add_argument('--height',type=int,default=1)
    args.add_argument('--curve',choices=['2834','196794','both'],default='both')
    args.add_argument('--rows',nargs='+',type=int,default=list(range(1,13)))
    args.add_argument('--workers',type=int,default=2)
    args.add_argument('--square',type=int)
    config = args.parse_args()
    hh = list(planes(config.height))
    tasks = []
    for curve, filename in [('2834',MODELS/'fisher2834.json'),('196794',MODELS/'fisher.json')]:
        if config.curve not in (curve,'both'):
            continue
        rows = json.loads(filename.read_text())['rows']
        square = config.square if config.square is not None else (13 if curve=='2834' else 0)
        tasks += [(curve,i,rows[i-1],config.height,hh,'all',square) for i in config.rows]
    with ThreadPoolExecutor(config.workers) as pool:
        results = list(pool.map(classify,tasks))
    for curve in {r['curve'] for r in results}:
        path = HERE / f'{curve}-height-{config.height}.json'
        original = json.loads(path.read_text()) if path.exists() else []
        entries = {r['row']:r for r in original}
        entries.update({r['row']:r for r in results if r['curve']==curve})
        path.write_text(json.dumps([entries[r] for r in sorted(entries)],separators=(',',':'))+'\n')
