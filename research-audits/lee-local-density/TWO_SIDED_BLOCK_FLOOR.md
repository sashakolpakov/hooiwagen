# A larger prime window for exact dyadic SVP

Let a graph on \(s\) vertices and an independent-set threshold be the source. Fix \(0<\epsilon<1/10\), put \(\gamma=\epsilon/1000\), and let \(d\) be the least power of two at least \(\max(8,s/\gamma)\). Suppose every sufficiently large source size admits a dyadic degree and a prime with

\[
 d^{1/\gamma}\le n\le s^{C_\epsilon},\qquad p\equiv\pm1\pmod {2n},
 \qquad p\le n^{\sqrt 2-\epsilon}.
\]

**Theorem.** Under this hypothesis, Independent Set has a polynomial-time randomized many-one reduction with two-sided error to exact squared-minimum decision on the ordinary coefficient lattice

\[
 \{(x,y)\in R_N^2:y=Hx\bmod Q R_N\},\qquad
 R_N=\mathbb Z[X]/(X^N+1),\quad H=1\bmod 2R_N,\quad Q=N.
\]

Before the final optional degree padding, the degree is \(n\) and \(Q\) is a power of two of polynomial numerical size. For either answer to the source instance, the probability of an incorrect target decision is \(n^{-\Omega_\epsilon(d)}\) on sufficiently large inputs. Thus a bounded-error quantum quasipolynomial algorithm for the unrestricted fixed-rank problem would, under this prime hypothesis, place NP in bounded-error quantum quasipolynomial time. The previous exponent was \(4/3\) with one-sided error. The new exponent is about 1.41421. Existence of a suitable prime throughout the size range is still an external hypothesis. [Previous reduction](BLOCK_FLOOR_FIRST_MINIMUM.md) · [Prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)

## Sparse tags vanish at few of the chosen checks

Take \(\omega\) of order \(2n\) in \(\mathbb F_p\) or \(\mathbb F_{p^2}\). For every fixed integer \(W\) and fixed \(\tau>0\), as \(n,p,k\to\infty\), every nonzero \(y\in R_n\) of coefficient one-norm at most \(W\) satisfies

\[
 \#\{0\le j<k:y(\omega^{2j+1})=0\}<\tau k.
\]

Here the coefficient representative has degree below \(n\). The bounds on the sufficiently large parameters depend only on \(W,\tau\). The following argument uses finite fields and integer norms, with effective constants.

Write \(y=\sum_b c_b X^b\) over its distinct occupied positions. Define \(\tau_0=\min(\tau,1)\), \(\tau_{i+1}=\tau_i^2/32\), and choose a power of two \(P>16/\tau_W\). Among the \(\binom W2+1\) disjoint intervals \((P^j,P^{j+1}]\), starting at \(j=0\), one contains none of the orders of the nonidentity ratios \(\omega^{2(b-b')}\). Write \(D=P^j\) for its lower endpoint. All possible \(D\) are bounded in terms of \(W,\tau\) and divide dyadic \(n\) for large \(n\).

If the zero density were at least \(\tau_0\), fix a class \(j=u\bmod D\) with at least this density. Group exponents \(b\) that agree modulo \(n/D\), so their exponential bases agree on this progression. Each grouped initial amplitude, after removing a monomial, is an integer polynomial of degree less than \(D\) evaluated at \(\omega^{(2u+1)n/D}\), a primitive \(2D\)-th root. The polynomial is nonzero and has one-norm at most \(W\). Its value at a complex primitive \(2D\)-th root is nonzero by irreducibility of \(X^D+1\) and has absolute field norm at most \(W^D\). Vanishing in characteristic \(p\) would make this integer norm divisible by \(p\), impossible when \(p>W^D\). Distinct remaining bases have ratio order greater than \(P\), by the empty interval and the fact that all orders are powers of two.

On any interval of length \(J\) with at least \(\delta J\) zeros, at least \(\delta J/2\) consecutive pairs of zeros have gap at most \(4/\delta\) once \(J\) is large. This follows by summing the gaps. Some integer \(1\le h\le4/\delta+1\) therefore occurs at least \(\delta^2J/16\) times. For an exponential sum \(F\) on that interval with one base \(\lambda\), replace it by \(F(v+h)-\lambda^hF(v)\) on the shortened interval. When \(h<P\), this kills exactly that term, since every other base has ratio order greater than \(P\). The new sum retains zero density at least \(\delta^2/32\). Iterate fewer than \(W\) times. The initial class interval has length at least \(\lfloor k/D\rfloor\), so all interval bounds hold uniformly for large \(k\). A single nonzero exponential cannot have any zero. This proves the claim, also for the reciprocal residue field.

## Choosing the tag cost

Write \(A=\log_n p\), so \(1\le A\le\sqrt2-\epsilon\). Choose \(c\) within \(\gamma\) of the midpoint of

\[
 L=(2-A)/(2+A),\qquad U=3-2A .
\]

The construction can choose \(c\) rational using a fixed grid and integer power comparisons for \(A\). We have \(U-L=2(2-A^2)/(2+A)>1.5\epsilon\), and \(1/6<c<0.68\) for sufficiently fine rounding. Set \(a=\lceil cd\rceil\), \(h=d+a\), and let \(l\) be the least multiple of \(e\) at least \(h/2\), with \(e=1\) in the split case and \(e=2\) in the reciprocal case. Use \(k=l/e\) odd evaluations. Use the same Sidon positions, parity equation and uniform syndrome multiplier \(b\) as in the earlier construction. Output the instance without running its old rejection test for nonroot tags. Bounded rejection sampling of the uniform field tuple contributes at most the earlier exponentially small sampling failure.

The homogeneous zero-tag minimum exceeds \(h\) by the original Lee-distance bound. Odd-parity tags through \(h\) must be signed monomials because the parity constraint already forces the first track to cost at least \(d\). A nonzero even-parity tag through \(h\) has even squared coefficient norm \(j\) with \(2\le j\le6\), since \(h/a<7\). Its coefficient one-norm is at most six. There are at most \((2n+1)^6\) such choices. For fixed \(x,y\) with this tag, the equations in the nonzero evaluations of \(y\) have probability at most \(p^{-(1-\gamma)l}\) under the uniform multiplier. The other evaluations can only reduce that probability. An affordable \(x\) has coefficient one-norm at most \(h-aj\le d-a\). There are at most \((2n+1)^{d-a}\) such words. Thus the probability that *any* nonroot tag survives is at most

\[
 (2n+1)^{6+d-a}p^{-(1-\gamma)l}.
\]

The base-\(n\) logarithm divided by \(d\) is at most \(1-c-A(1+c)/2+\gamma A(1+c)/2+o(1)\). The main term is \(-(2+A)(c-L)/2\), giving a negative margin of order \(\epsilon\). This charges all possible spurious tags, including on NO instances.

## Retaining the assignment and compiling the graph

There are \(f=d-s\ge(1-\gamma)d\) filler blocks. The earlier second-moment bound for any one prescribed assignment is

\[
 (p/H_0)^l\, B^{2(f-l)},\qquad H_0=2n/Q_{\rm block},\qquad B\le C k\sqrt p/H_0 .
\]

It applies because \(f\ge l\) and any \(l\) fixed filler blocks inject under the Lee checks. From \(Q_{\rm block}=O(d^2)\), \(k\le d\), and the degree padding, its base-\(n\) logarithm is at most \((A-2)f+l+10\gamma d\) for large \(n\). Dividing by \(d\) gives at most \(-(U-c)/2+(2-A)\gamma+10\gamma+o(1)\), again negative by a fixed multiple of \(\epsilon\). A union bound over all \(2^s\) assignments preserves the claimed error order. The tag and assignment events use the same multiplier. Their two failure bounds add without an independence assumption.

On their common good event all nonzero base words through \(h\) are precisely the old scored, normalized floor words and their rotations, with completions for all assignments. The deterministic score separation, the two-column free construction and the determinant-one scalar graph compiler therefore apply. For fractional tags use the updated sufficient degree guard \(n>32(Q_{\rm block}+l\lceil\log_2p\rceil)\). The denominator bound then gives squared coefficient norm greater than eight, while \(h+1\le8a\) for the present choice of \(a\). This guard holds throughout the stated asymptotic range. All other score and precision choices in the graph compiler are already scaled by \(h,a\). The prime search, output coefficients, optional padding to \(Q=N\), and decoding complexity retain their earlier polynomial bounds. Small exceptional source sizes can be handled by exhaustive search at fixed cost. [Free construction](FREE_CANONICAL_BLOCK_FLOOR.md) · [Scalar graph and degree padding](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md)

The exponent \(\sqrt2\) comes from meeting the two strict inequalities \(c>(2-A)/(2+A)\) for spurious tags and \(c<3-2A\) for assignment coverage. These inequalities describe this proof. They do not establish a complexity threshold for the lattices. In particular, the known general prime bounds still do not give a uniform reduction at this exponent.
