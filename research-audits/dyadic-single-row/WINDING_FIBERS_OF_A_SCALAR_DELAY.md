# Exact completion of integer windings for a scalar delay

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, and write \(q_0\) for squared coefficient length. Given \(Q\ge2\) and the scalar slope \(H=a+bX\bmod Q\), take centered integral lifts of \(a,b\). The objective is the least positive value \(\mu\) of \(q_0(x)+q_0(y)\) for \(y=Hx\bmod QR\). There is a deterministic exact algorithm with a witness and bit cost
\[
 (2n+1)^{O(1+k)}\operatorname{poly}(n,\log Q),\qquad
 k=\frac{\mu[1+(|a|+|b|)^2]}{Q^2}.
\]
In particular \(k=O(\log n)\) suffices for strict quasipolynomial time. The generic rational-carry search charges a second integer ball for completion in a named fiber. The single scalar delay permits polynomial-time completion at every integer winding, including windings with large coefficients. The general bounded-band theorem already implies polynomial-time affine CVP for the completed Gram below. The direct proof gives a coordinate interval independent of coefficient heights. [Rational carry ellipsoids](RATIONAL_GRAPH_CARRY_ELLIPSOIDS.md) · [Hidden band metric recovery](../../HIDDEN_BAND_METRIC_RECOVERY.md)

## The complete winding

Name \(w=(y-Hx)/Q\in R\) on the whole signed cycle. Then \(y=Hx+Qw\), and every integral \(x\) is feasible. With the ordinary transpose \(H^*\) and \(G=I+H^*H\), the \(x\)-dependent part of the energy is \(G[x-z]\), where \(z=-QG^{-1}H^*w\). This is an exact rational center computable with polynomial bit length. At each edge use \(v_{-1}=-v_{n-1}\). With \(c=1+(|a|-|b|)^2\) one has
\[
 G[v]=c\sum_i v_i^2+|ab|\sum_i(v_i+\operatorname{sgn}(ab)v_{i-1})^2.
\]

Every closest integer \(x\) has \(\|x-z\|_\infty\le n/2\). Otherwise sort the \(n\) absolute errors after adjoining zero. Some consecutive gap exceeds \(1/2\). Move all coordinates above that gap one integral unit toward the center. Each changed ground term strictly decreases, even if its error changes sign. On an edge with both ends moved, the signed linear form either stays fixed or its absolute value changes from \(s\) to \(|s-2|\) for a sum \(s>1\) of absolute errors. At a crossing edge the larger error determines the sign of the form, its initial absolute value exceeds \(1/2\), and its magnitude changes from \(s\) to \(|s-1|\). The signed seam obeys the same calculation. This would strictly decrease \(G[x-z]\).

Each interval \([z_i-n/2,z_i+n/2]\) has at most \(n+1\) integer labels. Fix the first label, use ordinary path dynamic programming with local squared costs and retain the closing edge with its sign. At most \(O(n(n+1)^3)\) transitions suffice, and backtracking gives one exact optimum including at ties. For \(w\ne0\) every feasible pair is physically nonzero. For \(w=0\) an axis \(x=X^j\) attains the nonzero minimum \(B_0=1+a^2+b^2\). For \(ab\ne0\), the signed difference or sum of any nonzero \(x\) has positive even squared norm. Multiplication by \(1\pm X\) is injective and the sum of coefficients is even modulo two. Thus the two terms of the display are at least \(c\) and \(2|ab|\). For \(ab=0\) the result follows directly.

At squared cap \(B\),
\[
 q_0(w)\le B[1+(|a|+|b|)^2]/Q^2 .
\]
Enumerate all integer windings through its integer floor, including zero, optimize each fiber and compare its physical grade with \(B\). A word in the winding ball is a sum of at most that floor of signed units. This charges failed fibers and duplicate proposals as well as the winning one. Double \(B\) from one to the first success, so the last cap is at most \(2\mu\). The axis bound gives \(O(1+\log B_0)\) stages. This procedure conditions on all the integer windings. A block with prescribed endpoints but unnamed interior windings still involves a minimization across fibers. [Raw block prices](RAW_ONE_DELAY_BLOCK_PRICES.md)

## A scalar denominator and its residual classes

For a supplied integer \(d>0\), suppose \(E=dH-QP=u+vX\). Set \(z=(Hx-y)/Q\) and \(w=dz-Px\). HNF tests \(Px+w\in dR\) and finds one first coordinate \(x_0\) in the fiber. Put \(J=\{x:Px\in dR\}\). Enumerate representatives of \(J/dR\) by Smith normal form. For each representative \(j\), substitute \(x=x_0+j+d z'\), \(y=(Ex-Qw)/d\). The free variable \(z'\in R\) has Gram \(d^2 I+E^*E\). Its strictly positive ground coefficient is \(d^2+(|u|-|v|)^2\). The proximity proof and cycle computation apply to each resulting translate, however large \(d\) is. In the homogeneous zero coset above zero winding, exclude the pair zero by taking its signed-axis minimum \(d^2+u^2+v^2\). Other cosets above zero winding already exclude zero.

At cap \(B\) the winding bound becomes \(q_0(w)\le B[d^2+(|u|+|v|)^2]/Q^2\), by \(Qw=Ex-dy\). The extra per-fiber cost is \(|J/dR|\operatorname{poly}(\mathrm{bits})\), including explicit representatives. In particular \((d,P)=R\) gives \(J=dR\) and one unrestricted scalar cycle per winding.

## A separation at the actual minimum

For sufficiently large dyadic \(n\), set \(b=2^n\), \(t=b/n^2\), \(a=b-t\), \(Q=2b^2\). These integers have \(O(n)\) bits. At the supplied line incumbent \(B_0=1+a^2+b^2\), the winding radius satisfies
\[
 1< B_0[1+(a+b)^2]/Q^2<2 .
\]
Indeed, for large \(n\), \(0.9b<a<b-1\), and the ratios \(B_0/b^2\) and \([1+(a+b)^2]/b^2\) are strictly below 2 and 4. Thus the full search at \(B_0\) tests only zero and the \(2n\) signed unit windings. Each unit winding has real Schur lower bound \(Q^2\operatorname{av}_\sigma(1/G_\sigma)\), with \(G_\sigma=1+|a+b\sigma X|^2\). One embedding at angle \(\pi-\pi/n\) has \(G_\sigma\le 1+t^2+ab\pi^2/n^2\). Its contribution alone exceeds \(B_0\) for sufficiently large \(n\). Consequently \(\mu=B_0\). The denominator-one spherical completion budget \(4\mu/\min_\sigma G_\sigma\) is \(\Omega(n^2)\).

The tap fraction \((1,b)\) is shortest because the determinant of any independent pair in the tap lattice has magnitude at least \(Q>1+b^2\). Its additive order is \(2b\). At every proper phase \(\alpha\) in the folded coefficient ring, an endpoint row satisfies \(f=(a+b\alpha^{-1})\ell\bmod Q\). If both coefficient lengths are less than \(t\), this is literal equality because each residual coefficient has magnitude below \((1+a+b)t<Q\). At every embedding \(|a+b\alpha^{-1}|\ge t\), which would give \(\|f\|_2\ge t\|\ell\|_2\ge t\) for \(\ell\ne0\). These measured transfer parameters are exponential even on the rank-one graph above. [Tap and proper-phase transfer](SINGLE_DELAY_INTEGRATED_TRAJECTORIES.md)

## Conformal indecomposability and circuits

Any lattice word of grade strictly below \(2\mu\) is conformally indecomposable, since two nonzero sign-compatible summands have nonnegative inner product and total grade at least \(2\mu\). Adding the uniquely determined integer winding coordinates preserves this conclusion for integral conformal decompositions.

There are polynomial-bit one-delay graphs with exponentially many such words already through \(1.8\mu\). Start with a canonical unary unitary ideal whose coefficient ball through \(7\mu(I)/4\) has exponentially many nonzero words. Clear a common denominator. Apply the near-scalar cyclic overcube map and then the two-tap unary graph lift. On the field line the resulting maps are injective and can be made to have product of squared condition numbers below \(1.02\) by increasing the written scales, with polynomial bit lengths. The graph minimum belongs to this line. The images of the supplied ball therefore have grade at most \(1.02(7/4)\mu<1.8\mu\). This bounds the cost of explicit Graver listing at that cap. The number of words at the exact minimum remains open. [Near-first population](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md) · [Cyclic map and distortion](SAME_RANK_CYCLIC_CUBE.md) · [Two-tap graph and exact line](UNARY_DEGREE_ONE_DYADIC_GRAPH.md)

On the first two-tap lift of that construction the line is \((x,y)=(qv,(T-X)v)\), \(T>8q^2\). Every minimizing \(v\) has squared coefficient length below one in a nonzero cyclic label, and all its coefficients are nonzero modulo the integers because each geometric tap is a unit. In particular each has magnitude at least \(1/q\) and less than one. Hence every input and output coordinate of every graph winner is nonzero. In the real equality presentation \(y-Hx=Qw\), a single input coordinate together with its at most two affected outputs already gives a nonzero real dependency on a proper subset of that support. No winner is a real circuit or an extreme ray of its signed orthant section. A real dependency need not give an integral conformal decomposition.

The winding algorithm depends on the scalar tridiagonal Gram after the winding is fixed. Its bound can grow on general inputs. Adding a second freely varying input track changes this Gram and the completion problem.
