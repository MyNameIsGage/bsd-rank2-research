import cypari2
pari = cypari2.Pari()
E = pari('ellinit([0,1,1,-2,0])')
for p in [5, 11, 13, 17, 19, 23, 29, 31]:
    if pari.ellap(E, p) % p == 0: print(p, "supersingular, skip"); continue
    found = []
    for l in pari.primes(200000):
        l = int(l)
        if l in (7, 389, p) or pari.kronecker(-7, l) != -1: continue
        if (l + 1) % p == 0 and int(pari.ellap(E, l)) % p == 0:
            found.append(l)
            if len(found) == 3: break
    print(f"p={p}: first Kolyvagin primes over Q(sqrt-7): {found}; conjugates per class = l+1 = {[l+1 for l in found]}")
