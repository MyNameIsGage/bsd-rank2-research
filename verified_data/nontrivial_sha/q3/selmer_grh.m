SetClassGroupBounds("GRH");
E := EllipticCurve([Rationals()|1,-1,0,94,9]);
T := ThreeTorsionPoints(E); print T; print DefiningPolynomial(Parent(T[1][1]));
S,phi := ThreeSelmerGroup(E : ThreeTorsPts:=T); print Invariants(S);
for j in [1..Ngens(S)] do print Eltseq(phi(S.j)[1]); end for;
