# Exact cyclotomic SVP on a single cycle of integer variables

For a fixed row of integers \(w=(1,w_2,\ldots,w_s)\), let \(\phi_w(v)\) be the least sum of squares of an integer tuple with scalar product \(v\) against \(w\). At two entries, \(w=(1,h)\), the local price is
\[
 \phi_h(v)=\big(v^2+\operatorname{center}_{1+h^2}(hv)^2\big)/(1+h^2).
\]
Take a power of two \(n\ge2\) and an integer \(t\ge2\). For a string \(u\in\mathbb Z^n\) put \(u_{-1}=-u_{n-1}\). The objective is
\[
                F(u)=\sum_{j=0}^{n-1}\phi_w(tu_j-u_{j-1}).                \tag{1}
\]

**Theorem.** Exact shortest-vector search on any dyadic module of fixed ring rank \(r\) with a positive integral invariant Gram matrix and scalar action reduces in deterministic polynomial bit time to minimizing (1) over nonzero integer strings. It uses \(s=2r\) local weights and preserves the field degree. At rank one the two binary integers \(t,h\) specify every interaction. Every minimizing string gives an original shortest vector.

## Proof

The power-digit graph already uses geometric progressions, and the associated decoder parametrizes a binomial evaluation kernel by signed carries. The single-place construction packs the rows into one evaluation. Here the native ideal itself is principal binomial, and elimination of the tracks leaves one scalar integer per site with an identical nonquadratic local cost. [Power-digit graph](../manuscripts/dyadic-decoding/digit-graph.tex) · [Earlier carry parametrization](../manuscripts/dyadic-decoding/digit-pair-decoder.tex) · [Single evaluation proof](SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Local prices and inverses](NATIVE_PRIME_PERIODIC_COST.md)

In the single-evaluation proof the source is a coefficient module \(L=\{x\in R^r:Ux\in R^r\}\), with \(R=\mathbb Z[\zeta_{2n}]\) and \(dU\) integral. From \(d,n,r\) and the source cutoff that proof computes a scale \(a_*\), a target cutoff \(T\) and a bound \(V\) on the coefficient length of its packed integral residual. All are chosen before the evaluation modulus.

Choose \(t\ge4\) a multiple of \(d\) strictly exceeding \(V\). Put \(Q=t^n+1\) and use \(H=a_*I+\operatorname{round}(QU)\) in the earlier proof. Evaluate the parity weights at \(t\bmod Q\). The quotient \(R/(t-\zeta)\simeq\mathbb Z/Q\) shows that a nonzero element of \((t-\zeta)R\) has absolute norm at least \(Q\). The residual lies in this ideal, and Parseval and arithmetic–geometric mean bound its absolute norm by \(V^n<Q\). Hence it vanishes exactly. The separated row digits force each component residual to vanish. Moreover \(\gcd(Q,d)=1\), so integrality of \(QUx\) and \(dUx\) forces integrality of \(Ux\). These are the only uses of the prime in the earlier bounded-ball proof. The same ordered energy intervals and recovery maps apply. Choosing the least admissible multiple of \(d\) gives polynomial bit length, with \(\log Q=O(n\log t)\). No prime search is needed.

Reorder the tracks so the first weight equals one. Choose positive representatives of the remaining weights modulo \(Q\) satisfying \(w_i>2\lfloor\sqrt T\rfloor\sum_{k<i}|w_k|\). Then \(z=\sum_i w_i x_i\) bijects the low track ball with the low ball in \((t-\zeta)R\) for \(\sum_j\phi_w(z_j)\): distinct lifts through the cap contradict digit separation, and nonzero low words cannot map to zero. These weights have polynomial bit length at fixed \(r\). Each \(z\) in the ideal has one \(u\in R\) with \(z=(t-\zeta)u\), whose coefficients are exactly the signed differences in (1). Minimizing local lifts followed by the earlier projections recovers an original vector. Ties may split within an original grade; the entire ball at its corresponding cutoff is preserved. For search choose a master cutoff containing a basis vector. Any smaller requested grade can still be queried at its own scaled cutoff. [Coefficient metric conversion](COEFFICIENT_REDUCTION.md)

Conversely on the separated instances, use the module \(\{(x_i)\in R^s:\sum w_i x_i\in(t-\zeta)R\}\) with its ordinary coefficient norm. Through the chosen cap its track words recover the full cycle ball. A uniform quasipolynomial cycle decision procedure therefore suffices for fixed-rank exact vector search through the repository's value reductions. The fixed-field quantum reduction stays at rank one for rank-one inputs, so two-parameter cycle decisions alone suffice there. [Numerical-to-search theorem](INVARIANT_SEARCH_TO_VALUE.md)

## A deterministic solver from an input bound on the states

Put \(M=\sum_i w_i^2\). A signed unit string gives \(C_0=\phi_w(t)+1\), since \(\phi_w(1)=1\). Cauchy–Schwarz gives \(\phi_w(v)\ge v^2/M\), and the shift is an isometry. Hence
\[
                  F(u)\ \ge\ (t-1)^2\|u\|_2^2/M .
\]
Every minimizer has states in \([-D,D]\), where \(D=\lfloor\sqrt{M C_0}/(t-1)\rfloor\). For each seam state run the ordinary path minimum recursion and close at its negative. One bit records whether any state is nonzero. This uses \(O(n(2D+1)^3)\) transitions, with local prices and a witness computed in polynomial bit time at fixed \(s\). It gives deterministic quasipolynomial time when \(D\le n^{(\log n)^{O(1)}}\), even if \(t,w_i,t^n+1\) have much larger numerical values.

More coarsely \(D=O_s(1+M/t)\): approximate the real least-norm preimage of \(t\) in its integer affine lattice by rounding the coordinates in the basis \(e_i-w_i e_1\), \(i>1\), of the integral kernel. The error is at most \(\tfrac12\sum_{i>1}\|e_i-w_i e_1\|\le(s-1)\sqrt M/2\) and orthogonal to the least-norm preimage. Hence \(\phi_w(t)\le t^2/M+(s-1)^2 M/4\). If \(M C_0<2(t-1)^2\), all minimizing strings satisfy \(\|u\|^2=1\): the minimum is \(C_0\) and its complete cycle shell consists of the \(2n\) signed unit strings.

## Reverse reduction for every two-weight cycle

The restriction to separated weights in the reverse direction can be removed when \(w=(1,h)\). For arbitrary binary integers \(t\ge2\) and \(h\), finding a minimum nonzero string for (1) reduces in deterministic polynomial bit time to at most one ordinary rank-two module SVP call. The same holds for the value and threshold versions, using the corresponding SVP oracle.

Put \(M=1+h^2\) and form the coefficient lattice
\[
 \Gamma=\{(x,y)\in R^2:x+h y\in (t-\zeta)R\}.
\]
The vectors \((t-\zeta,0)\) and \((-h,1)\) are an explicit free \(R\)-basis. A nonzero word with \(x+hy=0\) has squared length at least \(M\), attained by \((-h,1)\). Over a fixed nonzero cycle string \(u\), the shortest lift has squared length exactly \(F(u)\), by choosing a cheapest lift at each site of \((t-\zeta)u\).

If the unit-string cost \(C_0=\phi_h(t)+1\) satisfies \(C_0<M\), every shortest word of \(\Gamma\) gives a minimizing nonzero string by exact division of \(x+hy\) by \(t-\zeta\). In particular the two minima are equal, so threshold queries transfer without changing their bound. If \(C_0\ge M\), the centered-square formula gives
\[
 t^2\ \ge\ 3M^2/4-M,
\]
since \(|\operatorname{center}_M(ht)|\le M/2\). For \(M\ge2\) this yields \(t\ge M/2\), and \(M=1\) already has \(M/t\le1\). The state bound just proved is therefore absolute, and the cycle dynamic program finds an optimum directly in polynomial bit time. This also handles ties at \(C_0=M\), when the module oracle could return a word with zero cycle string.

## A growing family of ordinary rank-two modules

Choose any integer \(k\ge2\), put \(h=2k,\ t=2k^2+1,\ Q=t^n+1\), and give the following two-stream power gadget its ordinary coefficient metric:
\[
       \Gamma=\{(x,y)\in R^2:(x+h y)(t)\equiv0\bmod Q\}.
\]
A nonzero word with \(x+h y=0\) costs at least \(M=4k^2+1\). At a unit cycle state the two nonzero site values are \(t\) and \(-1\). Their unique local lifts are \((1,k)\) and \((-1,0)\), with centered residuals \(h-k=k\) and \(-h\). Thus \(C_0=k^2+2\), and
\[
    M C_0=4k^4+9k^2+2<8k^4=2(t-1)^2.
\]
The complete ordinary shortest shell of \(\Gamma\) consists of the \(2n\) signed shifts of \((1-X,k)\). Consecutive shifts have inner product \(-1\) when \(n\ge4\). Both \(k\) and the squared minimum can grow exponentially in \(n\), while producing a shortest vector takes polynomial bit time.

The earlier two-stream decoder uses the smallest \(|a|+|b|\) for a primitive pair with \(b\equiv h t^j a\bmod Q\), trying all \(0\le j<n\) and allowing signs. That parameter lies between \(k\) and \(2k+1\) on this family. If \(|a|+|b|<k\), then \(|h t^j a-b|\le2k(k-1)t^{n-1}+k<Q\); literal equality \(b=h t^j a\) gives \(|b|\ge2k\) for \(a\ne0\), while \(a=0\) cannot give a primitive pair. The choice \((1,2k)\) at \(j=0\) gives the upper bound. Thus the state bound covers instances beyond that particular height guarantee. [Earlier slope parameter](../manuscripts/dyadic-decoding/digit-pair-decoder.tex)

## Exact finite checks

Two actual reductions match the complete signed source and physical balls including zero (25 and 9 words) and recover each integral cycle state with its correct local price. The composite moduli have 98 and 112 bits. Both target minima recover the source squared minimum five. These runs extract cycle states of up to 73 and 67 bits from the enumerated physical words. On three smaller inputs independent full integer-state dynamic programming gives minima 6, 3 and 6. Replacing the negative seam with ordinary periodic boundary conditions gives 4, 2 and 6. The large fixtures verify the reduction; full state enumeration was confined to the small fixtures. [Exact PARI/GP replay](../code/experiments/homogeneous_integer_cycle.gp)

## Exact closest vectors for arbitrary public two-stream slopes

Let \(Q=t^n+1\). Give the public graph \(x(t)+A y(t)\equiv s_0\bmod Q\) the standard Euclidean coefficient metric, and supply arbitrary rational targets in both tracks. Define
\[
 M_*=\min\{a^2+b^2:\ \gcd(a,b)=1,\ b\equiv a A t^j\bmod Q,\ 0\le j<n\}.
\]
**Theorem.** Exact CVP has a deterministic algorithm taking \((1+M_*/t)^{O(1)}\operatorname{poly}(\beta)\) bit operations for written input length \(\beta\). When \(M_*<Q\) its dynamic program uses \(O(n(1+M_*/t)^3)\) transitions. The same bound gives ordinary SVP on the homogeneous lattice. The algorithm finds the rotation and pair from the input. In particular the time is quasipolynomial in \(n\), with polynomial dependence on written bit length, whenever \(M_*/t\le n^{(\log n)^{O(1)}}\).

**Finding the pair.** For each rotation form the determinant-\(Q\) binary lattice of pairs satisfying the displayed congruence and use Gauss reduction for one Euclidean shortest vector. If a primitive pair has squared length \(M<Q\), any vector no longer than it is collinear with it: independent pairs have determinant at least \(Q\) in absolute value. The shortest one must therefore be that primitive pair up to sign. Keep the smallest primitive answer of squared length below \(Q\). If none exists, \(M_*\ge Q\); solve the original \(2n\)-dimensional CVP or SVP in \(2^{O(n)}\operatorname{poly}(\beta)\), which is within the stated bound since \(Q/t\ge2^{n-1}\). [Exact exponential-time CVP](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

**Pricing the states.** Apply the chosen isometric rotation to the second stream and its target. Put \(M=a^2+b^2\). Since the pair is primitive, \(a\) is invertible modulo \(Q\): a common prime divisor of \(a,Q\) would divide \(b\). Writing \(B=tI-J\) for the signed shift \(J\), the coefficient relation becomes
\[
                 a x+b y=s+B u,\qquad u\in\mathbb Z^n,
\]
where \(s\) is the constant coefficient vector representing \(a s_0\bmod Q\). If the rotated targets are \(X,Y\), put \(u_*=B^{-1}(aX+bY-s)\). In each fiber the distance to the closest integer pair on its line is computable by Bézout's identity and one nearest-integer operation. The depth along the perpendicular direction is fixed by the line equation; its integer points on the line have spacing \(\sqrt M\). Thus the minimum squared distance at state \(u\) equals
\[
     \|B(u-u_*)\|^2/M+\sum_i e_i,\qquad 0\le e_i\le M/4.
\]
Each \(e_i\) depends only on the two adjacent states and the local target. This bound is uniform over all targets.

Let \(C=B^\top B\), \(\delta=u-u_*\), and \(\ell=\lceil M/(t+1)\rceil\). At an optimum compare both perturbations \(u\pm\ell e_j^{\rm std}\), where \(e_j^{\rm std}\) is a coordinate unit. Only two local errors can change, by at most \(M/2\) in total. Since \(C_{jj}=t^2+1\), the comparison gives
\[
          2\ell |(C\delta)_j|\le\ell^2(t^2+1)+M^2/2 .
\]
The sum of the absolute off-diagonal entries in a row of \(C\) is at most \(2t\), including at the signed seam. In a coordinate with largest \(|\delta_j|\) this gives \(\|C\delta\|_\infty\ge(t-1)^2\|\delta\|_\infty\). Consequently every optimal state lies in the componentwise windows about \(u_*\) of radius
\[
        \frac{\ell(t^2+1)/2+M^2/(4\ell)}{(t-1)^2}
                      = O(1+M/t).
\]
The larger trial displacement \(\ell\) is important when the row length grows. Exact rational endpoints and a dynamic program over the signed seam give the claimed bound. For homogeneous SVP compare the zero-state kernel word of squared length \(M\) with the least nonzero state path. Every potentially better nonzero path satisfies \(\|u\|_2\le M/(t-1)\); this also avoids using the unconstrained CVP local move at the excluded origin.

On \(t=2k^2+1,\ A=2k\) the earlier slope bound from the manuscript scales with a parameter of order \(k\), while \(M_*/t\le(1+4k^2)/(2k^2+1)<2\). The new arbitrary-target bound is polynomial at every bit length of \(k\). The complete physical shell was independently enumerated at \(n=4,k=2\) and \(n=8,k=5\). At \(n=128,k=2^{256}\) the three-state cycle computation returned \(k^2+2\), a 513-bit minimum. [Growing-parameter replay](../code/experiments/homogeneous_integer_cycle.gp)

## The remaining scalar computation

For a binary cutoff \(T\) take integer states \(|a|,|b|\le D(T)=\lfloor\sqrt{M T}/(t-1)\rfloor\), and use the same matrix \(K_{a,b}=Z^{\phi_w(tb-a)}\) at every site. The sum of coefficients through \(T\) in \(\sum_a(K^n)_{a,-a}\) counts the cycle ball including zero; the state bound holds for every word through the cap. The orbit-parity reduction only asks for the parity of the number of nonzero signed rotation orbits: this count minus one, divided by \(2n\), modulo two. The deterministic whole-ball bijection above commutes with the signed shift and can be used as the final packing stage in that randomized reduction. Computing this one aggregate quantity for the implicitly specified cycle in quasipolynomial time would suffice for arbitrary fixed-rank SVP. The state interval and degree \(T\) can each be exponentially larger than their bit lengths. [One-bit reduction](ONE_PLACE_ORBIT_PARITY.md) · [Independent cycle and contraction checks](research-audits/original-target-2026-12-05/continuation/HOMOGENEOUS_CYCLE_AUDIT.md)

For the two-weight minimum calculation there is a cheaper single transfer step even where the ordered transition matrix fails the Monge inequality. With cap \(T\) and \(M=1+h^2\), take \(D=\lfloor\sqrt{M T}/(t-1)\rfloor\). For fixed next state \(j\), the locally optimal second digit in a transition from \(i\) is a nearest integer to \(h(tj-i)/M\). Over all \(-D\le i\le D\), at most \(2+2\sqrt T/(t-1)\) integers are needed, including ties. Given previous costs \(f(i)\), form the lower envelope \(H(c)=\min_i\{f(i)+(c-i)^2\}\) once by subtracting \(c^2\) and sorting the already ordered slopes. For each candidate digit \(b\) query \(H(tj-hb)+b^2\). Minimizing these answers is exact: some optimal lift is present, and even a non-nearest digit gives a valid lift for the minimizing predecessor. The same argument uses \(tj+i\) in a sign-crossing transition. At cap \(T=O(nt)\) and \(t\ge n\), each column takes a bounded number of envelope queries, each logarithmic in the number of stored breakpoints. This reduces min-plus updating work at an enumerated state interval; it leaves the size of that interval in the complexity and does not evaluate a theta sum by taking a minimum.

The small-field extension handles some genuinely balanced integer slopes. It recovers a projective row from the public multiplier and solves arbitrary affine fibers over the lower field. A Gaussian example has every rotated integer row of squared height at least \((Q-1)/16\), yet has a growing exactly computable first shell. The same example gives an exponential relative-variance bound for plain Fourier sampling of that actual first coefficient. [Small-field CVP proof and balanced examples](SUBFIELD_HEIGHT_CYCLE_CVP.md)
