# Exact unary SVP on a dyadic graph with a two-tap multiplier

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, with Euclidean coefficient squared norm \(q_0\). Every unary marked lattice with a rational positive invariant Gram reduces in deterministic polynomial bit time to an ordinary two-track graph
\[
              (x,y)\in R^2,\qquad y=(h_0+h_1X)x\bmod QR
\]
at a dyadic modulus \(Q\). One can make the linear coefficient a unit modulo \(Q\), or prescribe \(H=1+2X\bmod4R\) with unit constant coefficient. In either case \(H\) is a unit and every graph minimizer decodes to a source minimizer. The reduction uses one graph call, preserves the cyclotomic degree, and handles nonprincipal sources. It also applies when a degree-one relation \(BH=A\) with \(B(1)\) odd is required: take \(B=1\) for this literal multiplier.

## The reciprocal ideal

Apply the [same-rank coefficient reduction](../../COEFFICIENT_REDUCTION.md) and the deterministic [same-rank cyclic cube reduction](SAME_RANK_CYCLIC_CUBE.md) in rank one. The latter produces an explicit fractional ideal \(C\supset R\) with \(C/R\) additively cyclic of odd order \(q>1\). It supplies a decoder from each coefficient minimizer of \(C\) to a source minimizer and from its grade \(\mu_C\) to the original grade. Its prime divisors are \(1\bmod 2n\); the proof below only requires odd \(q\), except for the stated low-prefix choice. Since \(qC\subset R\) and \(1\in C\), all grades lie in \(q^{-2}\mathbb Z\) and \(\mu_C\le1\).

The annihilator of \(C/R\) is \(J=(R:C)=C^{-1}\). On an additive generator of the quotient, \(X\) acts as an integer \(\omega\bmod q\), computable by integer normal forms. The integers already induce every endomorphism of the cyclic additive group, giving
\[
              J=(q,X-\omega),\qquad \omega^n=-1\bmod q .
\]
In particular \(\omega\) is a unit. There is no requirement to factor \(q\).

## The two tracks

Pick an even integer \(t>8q^2\) with \(t=\omega\bmod q\), and put \(b=t-X\). Thus \((q,b)=J\). Write \(L=t^2+q^2+1\) and take a power of two \(Q>L\). The slope is \(H=q^{-1}b\bmod QR\), with odd linear coefficient. The word \((q,b)\) gives an incumbent of squared cost \(L\). For any graph word of cost at most \(L\), the coefficients of \(qy-bx\) are multiples of \(Q\). Cauchy–Schwarz, using the signed shifts in a convolution coefficient, bounds each by
\[
       \sqrt{q^2+q_0(b)}\sqrt{q_0(x)+q_0(y)}\le L<Q .
\]
Thus \(qy=bx\) as a field equality throughout the cap, including ties. All integral words on the line have the form \((qv,bv)\) with \(v\in(q,b)^{-1}=C\); conversely each belongs to the graph.

At every embedding, the squared spectral weight on \(v\) is \(q^2+|b|^2\in[L-2t,L+2t]\). Since \((L-2t)/q^2>4t\) and \(\mu_C\le1\), the upper bound \((L+2t)\mu_C\) is strictly less than \((L-2t)(\mu_C+q^{-2})\). Every global graph winner therefore gives \(v=x/q\) at grade \(\mu_C\). From its squared value \(\nu\) alone, \(\operatorname{round}(q^2\nu/L)=q^2\mu_C\), because the absolute error is at most \(2tq^2/L<1/2\). The previous reduction finishes either decoder. Source ties can split under the two changes of metric.

For the second slope put \(b=1-tX\) instead. Take \(t=\omega^{-1}\bmod q\), \(t=2\bmod4\), \(t>8q^2\). Modulo \(q\), this \(b\) is a unit multiple of \(X-\omega\). The field-line, spectral and rounding calculations remain identical. Since \(q=1\bmod4\), the literal multiplier is \(1+2X\bmod4R\). Taking \(t=0\bmod2^k\) instead gives \(H=1\bmod2^kR\) whenever \(q=1\bmod2^k\), in particular for \(2^k\mid2n\). CRT finds the least admissible \(t\) above the bound in polynomial bit time; \(\log Q=O(\log t+\log q)\). Both \(H\)'s are units by their odd evaluation at \(X=1\) modulo two.

Degree zero is elementary. A constant odd \(B\) with \(BH=A\bmod Q\) for constant \(A\) makes \(H\) constant, and the graph splits orthogonally into \(n\) copies of a planar integer lattice. Gauss reduction finds the minimum and all its signed planar vectors; put any one of them at one coordinate site to obtain all graph minima. Both multipliers constructed above have nonzero linear coefficient, so their least admissible relation degree is exactly one. The first construction guarantees an odd, invertible coefficient \(-q^{-1}\bmod Q\), whose least absolute representative can have large magnitude. A short signed integer or a short rational representation of a tap gives a separate exact interval algorithm. [One-delay search with a measured tap](ONE_DELAY_DYADIC_FIRST_MINIMUM.md)

The two-track dyadic compiler already places the affordable words of an arbitrary unary source on one saturated field line. Rational carry methods also provide exact searches when both a measured carry budget and the unary completion cost are small. The present reduction makes the row and the field slope degree one on every output. Thus small polynomial degree by itself retains the unrestricted unary selection problem, even after exact line recovery. [Earlier dyadic graph compiler](../../DYADIC_GRAPH_LIFT.md) · [Measured rational carry search](RATIONAL_GRAPH_CARRY_ELLIPSOIDS.md) · [Earlier rank-two bandwidth-one cycle metric](../../HIDDEN_BAND_METRIC_RECOVERY.md)
