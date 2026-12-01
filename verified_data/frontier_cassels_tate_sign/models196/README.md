# Signed markings of Fisher's degree-five covering models

For the printed order of Fisher's twelve matrices, the chosen multiplier-two map and the displayed minimal Weierstrass differentials, the following are the classes in the ordered visibility coordinates. Each pair gives the coefficients of \(V_1,V_2\) modulo five. At conductor 196794 the coefficient of \(V_3\) vanishes in all twelve rows. The search included all three dimensions.

| Fisher row | 2834d1 | 196794cd1 |
|---:|---|---|
| 1 | (0,2) | (0,2) |
| 2 | (0,4) | (0,4) |
| 3 | (3,0) | (3,0) |
| 4 | (2,2) | (2,3) |
| 5 | (3,1) | (2,1) |
| 6 | (3,4) | (2,4) |
| 7 | (3,2) | (2,2) |
| 8 | (4,0) | (1,0) |
| 9 | (1,3) | (1,2) |
| 10 | (1,1) | (1,4) |
| 11 | (4,1) | (1,1) |
| 12 | (1,2) | (4,2) |

Fisher's separate printed matrix in Example 6.7 gives **\(+2V_1\)** on 2834d1 with these choices. Simultaneously negating the torsion map negates every visibility label and preserves the ordered pairing. For the literal pair of table rows (8,2), bilinearity gives the marked CT value on 2834d1 and its negative on 196794cd1. [Table data at 2834](fisher2834.json) · [Table data at 196794](fisher.json) · [Fisher's data and encoding](https://www.dpmms.cam.ac.uk/~taf1000/g1data/) · [Example 6.7 check](signed-example67.txt)

## Identifying the hyperplane class

Let \(H\) be the degree-five hyperplane class on the smooth quintic \(C\). At a point \(P\) over a residue field let \(h\) cut \(4P+S\). Giving \(C\) origin \(P\), the residual point represents \(H-5P\). The geometric flexes satisfy \(5X\sim H\), so their cocycle \(\sigma X-X\) represents the Kummer class of \(H-5P\). Changing the origin changes this point by a multiple of five. A flex gives the zero class.

Obtain \(P\) from multiplication matrices of a hyperplane section. Divide two linear forms through \(S\), of orders two and one at \(P\), by \(h\). Their only poles have orders two and three at \(P\). Normalize their leading coefficients to one. Cancelling their poles determines the pointed Weierstrass equation \(W\), since the error is regular and vanishes at \(P\). At \(S\) the two derivative ratios give its coordinates. Write \(q_\ell=\#E(\mathbf F_\ell)\). At the cyclic residue quotients in the transcripts, the discrete log of the reduced Tate value on \(([q_\ell/5]S,S)\) is an intrinsic quadratic weight. A candidate \(v\) on the partner predicts \(2b_\ell(v\cdot r_\ell)^2\) by functoriality and the verified Weil multiplier. Eliminating candidates from the full visibility bases leaves one vector up to inversion for each row. Uniqueness first holds at 631 on 2834 and at 241 on 196794. Further nonzero residue rows test these identifications. [Geometry](geometry.gp) · [Unsigned 2834](unsigned-2834.txt) · [Unsigned 196794](unsigned-196794.txt) · [Visibility and saturation on 196794](../../frontier_calibration_and_iwasawa/visibility_rank1/README.md)

## Fixing the Jacobian isomorphism

Use Fisher–Sadek's invariant differential \(\omega_\Phi\) on the **displayed alternating matrix**, with its signed Pfaffian row and even index permutation in their equation (3). Choose the pointed map pulling \(dx/(2y+a_1x+a_3)\) back to \(\omega_\Phi\). In the chosen local parameter \(t\), the expansions \(x_W\sim t^{-2}\) and \(y_W\sim t^{-3}\) give \(\omega_W(\partial_t)=-1\) at \(P\). In short Weierstrass coordinates the required map scales by \(u^2,u^3\) with \(u=-1/\omega_\Phi(\partial_t)\). Over a quintic number field for each printed model, GP checked \(u^4c_4(W)=c_4(E)\), \(u^6c_6(W)=c_6(E)\) and the target equation on the residual image. [Fisher–Sadek, equation (3)](https://arxiv.org/pdf/1406.6953#page=4) · [2834 exact fields](global-2834.txt) · [196794 exact fields](global-196794.txt) · [Separate printed model](global-example67.txt)

At a prime splitting \(E[5]\), compare all 24 reduced Tate values on \((\phi T,S_E)\) with the squares of those on \((T,\sum v_iP_i)\) and the reciprocals of those squares. Both curves use the same argument order. At 4931 and 6451 every row has twenty nonidentity values. Two further split primes on each curve confirm every sign where its local class survives. Zero in a transcript means both signs pass at that place. [Signed map and tests](marking.gp) · [2834 values](signed-2834.txt) · [196794 values](signed-196794.txt) · [Global torsion maps](../pairing/README.md)

## Signed global cocycles of the underlying torsors

Let \(P(u)\) be the section point with separable quintic polynomial \(f(u)=0\). The pointed map at \(P(u)\) takes \(P(v)\) to \(D(u,v)=P(v)-P(u)\). Thus \(\sigma\mapsto D(u,\sigma u)\) represents the torsor. The transcripts give the coordinates of \(P(u)\) and \(D(u,v)\) in the basis \(u^iv^j\), \(0\le i<5,\ 0\le j<4\), where \(f(v)/(v-u)=0\). Adjoining \(w\) with polynomial \(f(w)/((w-u)(w-v))\) checks \(D(u,v)+D(v,w)=D(u,w)\) on every distinct ordered triple in characteristic zero. Pair reversal was checked separately. Repeated indices extend by \(D(u,u)=O\). [Rank-one first class](cocycle-196794-8.txt) · [Rank-one inverse second class](cocycle-196794-2.txt) · [Rank-zero first](cocycle-2834-8.txt) · [Rank-zero second](cocycle-2834-2.txt) · [Degree-48 route first](cocycle-2834-11.txt) · [Degree-48 route second](cocycle-2834-5.txt)

## Replay

Set the environment variable BSD_GP to a PARI/GP executable. Run from this directory. Each invocation has a 75-second subprocess timeout. All inputs below are included as numeric data.

~~~powershell
python -B run.py --curve 2834 71 211 431 631 701 751 941
python -B run.py --curve 196794 11 31 131 181 241 331 431 571
python -B mark.py 2834 4931 5531 6971
python -B mark.py 196794 6451 10301 12491
python -B mark.py 2834 4931 5531 6971 --example67
python -B mark.py 2834 --global-check
python -B mark.py 196794 --global-check
python -B mark.py 2834 --global-check --example67
python -B mark.py 196794 --cocycle --first-row 2 --last-row 2
python -B mark.py 196794 --cocycle --first-row 8 --last-row 8
python -B mark.py 2834 --cocycle --first-row 2 --last-row 2
python -B mark.py 2834 --cocycle --first-row 8 --last-row 8
python -B mark.py 2834 --cocycle --first-row 11 --last-row 11 --section 1 1 2 1 2
python -B mark.py 2834 --cocycle --first-row 5 --last-row 5 --section 0 1 1 1 1
~~~
