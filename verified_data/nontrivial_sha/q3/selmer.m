E := EllipticCurve([Rationals()|1,-1,0,94,9]);
SetVerbose("Selmer",2);
S,phi := ThreeSelmerGroup(E);
print Invariants(S);
for j in [1..Ngens(S)] do print phi(S.j); end for;
