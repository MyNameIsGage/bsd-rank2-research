E = ellinit([0,1,1,-2,0]); N = 389;
print("class-number-one Heegner discriminants for 389: ", select(D -> kronecker(D, N) == 1, [-3,-4,-7,-8,-11,-19,-43,-67,-163]));
{
foreach([-7, -11, -19, -43, -67, -163], D, if (kronecker(D, N) != 1, next);
  foreach([3, 5, 7, 11], p, if (D % p == 0, next);
    my(L = List()); forprime(l = 2, 400, if (l == N || kronecker(D, l) != -1 || (l + 1) % p || ellap(E, l) % p, next); listput(L, l));
    print("D=", D, " p=", p, " Kolyvagin primes <= 400: ", L)));
}
