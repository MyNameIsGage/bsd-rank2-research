\\ Print the good supersingular primes 5 <= p < 49009 on 389a1.
\\ In this range the Hasse bound makes supersingularity equivalent to a_p = 0.
{
  my(E = ellinit([0,1,1,-2,0]));
  if (ellglobalred(E)[1] != 389, error("wrong conductor"));
  forprime(p = 5, 49008,
    if (p != 389 && ellap(E,p) == 0, print(p))
  );
}
quit
