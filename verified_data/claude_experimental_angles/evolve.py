"""Direction 1: evolutionary symbolic search (FunSearch/AlphaEvolve-style, numpy only).

Expression trees over named features; ops + - * / and unary log|.|, sqrt|.|, sq.
Fitness on the TRAIN split only:
  - 'spearman': |Spearman rho| between formula and target (log Sha)
  - 'auc'     : max(AUC, 1-AUC) for a binary target (Sha > 1)
minus a complexity penalty LAMBDA * size.
Guards (built in, not in the write-up):
  * frozen split supplied by the caller (never re-chosen after looking at results)
  * permutation null: identical search with shuffled train labels
  * held-out evaluation of the single best train formula only
"""
import numpy as np, json, sys, time, math

BIN = ['+', '-', '*', '/']
UN = ['log', 'sqrt', 'sq']
LAMBDA = 0.004


def rankdata(a):
    o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    # average ties
    s = a[o]; i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and s[j + 1] == s[i]: j += 1
        if j > i: r[o[i:j + 1]] = (i + j) / 2
        i = j + 1
    return r


def spearman(x, y):
    if not np.all(np.isfinite(x)) or np.std(x) == 0: return 0.0
    rx, ry = rankdata(x), rankdata(y)
    if np.std(rx) < 1e-9: return 0.0
    v = float(np.corrcoef(rx, ry)[0, 1])
    return 0.0 if not math.isfinite(v) else v


def auc(x, y):
    if not np.all(np.isfinite(x)) or np.std(x) == 0: return 0.5
    r = rankdata(x)
    if np.std(r) < 1e-9: return 0.5
    pos = y > 0; n1 = pos.sum(); n0 = len(y) - n1
    if n1 == 0 or n0 == 0: return 0.5
    return float((r[pos].sum() - n1 * (n1 - 1) / 2) / (n1 * n0))


class Expr:
    pass


def rand_tree(rng, nf, depth):
    if depth == 0 or rng.random() < 0.3:
        if rng.random() < 0.8: return ('f', int(rng.integers(nf)))
        return ('c', float(rng.choice([0.5, 1, 2, 3, -1, 0.25])))
    if rng.random() < 0.25:
        return ('u', str(rng.choice(UN)), rand_tree(rng, nf, depth - 1))
    return ('b', str(rng.choice(BIN)), rand_tree(rng, nf, depth - 1), rand_tree(rng, nf, depth - 1))


def ev(t, X):
    k = t[0]
    if k == 'f': return X[:, t[1]]
    if k == 'c': return np.full(X.shape[0], t[1])
    if k == 'u':
        a = ev(t[2], X)
        with np.errstate(all='ignore'):
            if t[1] == 'log': return np.log(np.abs(a) + 1e-12)
            if t[1] == 'sqrt': return np.sqrt(np.abs(a))
            return a * a
    a, b = ev(t[2], X), ev(t[3], X)
    with np.errstate(all='ignore'):
        if t[1] == '+': return a + b
        if t[1] == '-': return a - b
        if t[1] == '*': return a * b
        return np.where(np.abs(b) > 1e-12, a / np.where(b == 0, 1, b), np.nan)


def size(t):
    if t[0] in 'fc': return 1
    if t[0] == 'u': return 1 + size(t[2])
    return 1 + size(t[2]) + size(t[3])


def show(t, names):
    if t[0] == 'f': return names[t[1]]
    if t[0] == 'c': return repr(t[1])
    if t[0] == 'u': return f"{t[1]}({show(t[2], names)})"
    return f"({show(t[2], names)} {t[1]} {show(t[3], names)})"


def subtrees(t, path=()):
    yield path, t
    if t[0] == 'u': yield from subtrees(t[2], path + (2,))
    if t[0] == 'b':
        yield from subtrees(t[2], path + (2,)); yield from subtrees(t[3], path + (3,))


def replace(t, path, new):
    if not path: return new
    l = list(t); l[path[0]] = replace(t[path[0]], path[1:], new); return tuple(l)


def mutate(rng, t, nf):
    subs = list(subtrees(t)); p, s = subs[int(rng.integers(len(subs)))]
    r = rng.random()
    if r < 0.5: return replace(t, p, rand_tree(rng, nf, 2))
    if r < 0.75 and s[0] == 'f': return replace(t, p, ('f', int(rng.integers(nf))))
    if r < 0.9: return replace(t, p, ('u', str(rng.choice(UN)), s))
    return replace(t, p, ('b', str(rng.choice(BIN)), s, rand_tree(rng, nf, 1)))


def crossover(rng, a, b):
    sa = list(subtrees(a)); sb = list(subtrees(b))
    pa, _ = sa[int(rng.integers(len(sa)))]; _, tb = sb[int(rng.integers(len(sb)))]
    return replace(a, pa, tb)


def score(t, X, y, mode):
    if size(t) > 25: return -1.0
    v = ev(t, X)
    if mode == 'spearman': f = abs(spearman(v, y))
    else: a = auc(v, y); f = max(a, 1 - a)
    f = f - LAMBDA * size(t)
    return f if math.isfinite(f) else -1.0


def raw(t, X, y, mode):
    v = ev(t, X)
    if mode == 'spearman': return spearman(v, y)
    return auc(v, y)


def evolve(X, y, names, mode, seed, pop=300, gens=40, tlimit=80):
    rng = np.random.default_rng(seed); nf = X.shape[1]
    P = [rand_tree(rng, nf, 3) for _ in range(pop)]
    F = [score(t, X, y, mode) for t in P]
    t0 = time.time()
    for g in range(gens):
        if time.time() - t0 > tlimit: break
        newP = []
        order = np.argsort(F)[::-1]
        elite = [P[i] for i in order[:10]]
        newP += elite
        while len(newP) < pop:
            i, j = rng.integers(pop, size=2); a = P[i] if F[i] > F[j] else P[j]
            if rng.random() < 0.3:
                k, l = rng.integers(pop, size=2); b = P[k] if F[k] > F[l] else P[l]
                c = crossover(rng, a, b)
            else:
                c = mutate(rng, a, nf)
            newP.append(c)
        P = newP; F = [score(t, X, y, mode) for t in P]
    i = int(np.argmax(F))
    return P[i], F[i]
