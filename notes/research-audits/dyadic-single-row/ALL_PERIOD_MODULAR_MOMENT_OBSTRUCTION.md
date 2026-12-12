# Physical moments at every dyadic precision can miss the first minimum

Alexander Kolpakov

There are actual dyadic scalar graphs with different first minima whose modular-grade counts and low-order **ordinary physical energy moments agree at every dyadic register precision**. Consequently signed differences, extrapolation, and any other operation on these tables alone do not recover the first minimum. This strengthens the existing single-register observation theorem. It does not exclude using the full multiplier to choose dense mixed affine constraints or to minimize conditional means.

The construction is the one in [Identical observations inside every dyadic parent](IDENTICAL_OBSERVATIONS_INSIDE_EVERY_DYADIC_PARENT.md). The new step below extends its coordinate distributions to all higher registers. A simpler independent argument already extends first moments using two different rational isometries. The one-window count and deterministic below-mean search remain valid; see [Physical intervals on a modular grade](PHYSICAL_INTERVALS_ON_A_MODULAR_GRADE.md).

## The register represents the original lattice

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\ge2\) dyadic. Throughout, \(Q\ge8\) is a power of two. Let
\[
 L_H(Q)=\{(x,y)\in R^2:y\equiv Hx\pmod Q\}.
\]
For any dyadic register size \(P\ge2\), its finite image is
\[
 C_H(P)=\{(x,y)\bmod P:y\equiv Hx\pmod {\gcd(P,Q)}\}.
\]
For \(P\ge Q\), this is \(L_H(Q)/P R^2\): the original modulus remains \(Q\). Replacing it by a new congruence modulo \(P\) changes the input and is not the operation studied here.

Let \(E_P(x,y)\) be the sum of the squares of the \(2n\) centered integer coefficients, in \([-P/2,P/2)\). Its residue modulo \(2P\) is independent of representatives. Write \(D=2n\). When \(P\ge Q/2\), a named parent is a compatible residue \(c\bmod Q/2\). We consider the exact raw moments
\[
 M_j(P,g,c)=
 \sum_{\substack{z\in C_H(P),\ z=c\bmod Q/2\\E_P(z)=g\bmod2P}}
 E_P(z)^j,
 \qquad j\ge0.
\]
For \(j=0\) the summand is one, including at the zero word. Omitting \(c\) means summing over parents. A zero-word exclusion is applied explicitly and identically to both inputs.

## First moments: two arm-preserving bijections

Take \(Q\ge8\), put \(i=X^{n/2}\), \(t=Q/4\), and set
\[
 U=1+(Q/2)i,\qquad
 V=\frac{1+ti}{1-ti}=\frac{1-t^2+2ti}{1+t^2}.
\]
The denominator is odd, \(V\bar V=1\), and
\[
 V\equiv U\pmod Q,\qquad V\equiv1\pmod {Q/2}.
\]
Let \(H'=HU\bmod Q\). For every \(P\ge Q\), the maps
\[
 (x,y)\longmapsto(x,Vy),\qquad
 (x,y)\longmapsto(V^{-1}x,y)
\]
are two bijections from \(C_H(P)\) to \(C_{H'}(P)\). Multiplication and inverses are taken modulo the indicated dyadic precision. The first map leaves the entire input arm fixed; the second leaves the entire output arm fixed. Both fix every named parent modulo \(Q/2\).

Computing the maps modulo \(2P\) shows that both preserve the total grade modulo \(2P\), since \(V\bar V=1\). Reducing afterward modulo \(P\) does not change a coefficient square modulo \(2P\). Thus at each grade and parent, the two graphs have identical marginal distributions of the entire centered input arm and, separately, of the entire centered output arm. In particular,
\[
 M_0(P,g,c;H)=M_0(P,g,c;H'),\qquad
 M_1(P,g,c;H)=M_1(P,g,c;H').
\]
The same holds for the sum of any function of the input alone and any function of the output alone. One does not assert that either bijection preserves the ordinary total energy pointwise. For \(P\le Q/2\), the two finite images are identical, so agreement at those precisions is immediate.

Already \(H=1\) has first squared minimum \(2\), whereas \(H'=U\) has first squared minimum \(8\). To check the latter directly, any odd input coefficient forces its Gaussian partner coordinate of \(y-x\) to be \(Q/2\bmod Q\). That coordinate pair costs at least \(Q^2/8\); the original odd coefficient pair costs at least two. Thus an odd-input word costs at least ten. On an even input the twist vanishes modulo \(Q\). The nonzero even word \((2,2)\) costs eight, and no nonzero even word costs less. A nonzero zero-input word costs at least \(Q^2\).

This explicit pair therefore defeats any signed or extrapolated statistic using only these counts and physical first moments, at any number of register precisions. Input-dependent coefficients chosen using additional information about \(H\) are not covered by that observation-only statement.

## All higher registers preserve the bounded coordinate observations

Use the stronger paired construction from the linked parent theorem. For dyadic \(n\ge64\), take \(Q=n^3\), a binary unitary multiplier \(h\) whose binary graph has minimum distance greater than \(n/32\), its coefficientwise zero-one lift \(H\), and \(H'=H(1+(Q/2)i)\bmod Q\). Put
\[
 k=\lfloor n/32\rfloor.
\]
The earlier proof supplies these facts:

* Such \(h\) is sampled in polynomial bit time with success probability greater than \(0.95\); success is not asserted to be certified by the sampler.
* The two ordinary graphs have first squared minima \(\mu_0\) and \(4\mu_0\), with \(n/32<\mu_0\le n+1\).
* At register \(Q\), inside every named \(Q/2\)-parent, the joint distribution of any at most \(k\) physical coordinates and the modular grade is identical for the two graphs.

Fix a set \(A\) of at most \(k\) physical coordinate positions and \(P=mQ\ge Q\). For \(m=1\) the preceding theorem applies. Assume \(m>1\). A coarse word \(z\bmod Q\) has fine lifts
\[
 z+Qv\bmod P,\qquad v\in(\mathbb Z/m)^D.
\]
All \(D\) increments are independent: the defining congruence still has modulus \(Q\).

If the coarse input is even coefficientwise, the two coarse graph words coincide pointwise, because the top twist vanishes. Their fine lifts coincide as sets. It remains to compare the odd-input words.

For an odd input the parity vector of the full coarse word is a nonzero word of the binary graph of \(h\), of weight greater than \(k\). Therefore there is an odd coordinate \(z_j\) outside \(A\). Fix any proposed fine values on \(A\) compatible with the coarse values there, and fix all unobserved increments except \(v_j\). The refined grade increment is
\[
 \frac{q(z+Qv)-q(z)}{2Q}
 =\langle z,v\rangle+\frac Q2\|v\|^2\pmod m.
\]
As a function of \(v_j\), the difference at two arguments is their difference times
\[
 z_j+(Q/2)(v_j+v'_j),
\]
an odd integer. Hence this function permutes \(\mathbb Z/m\). For each compatible fine grade and fixed fine tuple on \(A\), there are exactly
\[
 m^{D-|A|-1}
\]
fine lifts of this coarse word. The number does not depend on its unobserved coordinates.

At register \(Q\), the counts of coarse tuples on \(A\), with their coarse grade and named parent, agree. The even-input contribution agrees pointwise, so subtracting it also gives equality for the odd-input contribution. Multiplying by the common fine-lift count proves agreement of the full joint law of the fine \(A\)-tuple and fine modular grade at \(P\).

Thus the bounded-coordinate observation theorem holds at **every** higher register, in the same named \(Q/2\)-parents. Lower registers are identical because \(H'=H\bmod Q/2\). There is no limit exchange or approximation in this argument.

## Consequence for moment extrapolation

Expanding \(E_P^j=(\sum_i[z_i]_P^2)^j\) gives products depending on at most \(j\) distinct coordinates. Consequently
\[
 M_j(P,g,c;H)=M_j(P,g,c;H')
 \qquad(0\le j\le k)
\]
at every register \(P\ge Q\), every grade, and every named \(Q/2\)-parent. The analogous unconditioned statement holds at every dyadic \(P\ge2\). More generally, a moment of order \(j\) multiplied by an arbitrary function of \(b\) specified physical coordinates agrees when \(b+j\le k\). Zero deletion preserves the equalities.

For \(n\ge64\) this includes the count and, on nonempty fibers, the mean and variance. The entire infinite collection of these tables is the same for inputs with different first minima. Any fixed signed combination, nonlinear reconstruction, or adaptive querying procedure whose sole input about the graph is this collection therefore has identical observations. This covers Richardson-style or other period extrapolation without imposing a bound on its number of terms.

It does not cover dense mixed affine constraints, parents at finer precision than the shared \(Q/2\)-parents, or arbitrary processing of the written multiplier. In particular, the deterministic low-bit conditional-mean algorithm can use finer pins not present in these tables. Nor is this a hardness claim for the paired inputs: a shortest word of their common parent identifies a shortest word of either graph as described in the original construction.

## Exact alias cancellation leaves a named binary problem

For completeness, fix a parent modulo \(P/2\), with centered coordinates \(r_i\in[-P/4,P/4)\), and suppose \(P\ge2Q\) and \(8\mid P\). Let \(k_0\) be the rank over \(\mathbb F_2\) of the added finite additive congruence pins on top-bit translations. The graph condition imposes no further top-bit restriction. The grade adds at most one equation, since
\[
 q(r+(P/2)\epsilon)-q(r)
 \equiv P(r\bmod2)\cdot\epsilon\pmod{2P}.
\]
Each nonempty joint fiber is therefore an affine binary code of dimension at least \(D-k_0-1\). In ordinary centered energy it has the exact objective
\[
 E_P=\|r\|^2+\sum_i\delta_i\epsilon_i,
 \qquad \delta_i=P^2/4-P|r_i|\ge0.
\]
Every moving coordinate is fair, and its mean squared cost is
\[
 r_i^2+\delta_i/2=(|r_i|-P/4)^2+P^2/16\ge P^2/16.
\]
The number of moving coordinates is at least the code dimension. Hence the conditional mean is at least \((D-k_0-1)_+P^2/16\). Deleting zero can only raise it, if the remaining fiber is nonempty.

Signed top-bit differences cancel the common term exactly, but leave minimization of the nonnegative weighted affine-code objective. A syndrome dynamic program solves a **supplied** such fiber in \(2^{k_0+1}\operatorname{poly}(\text{input bits})\) time; a nonzero flag handles zero exclusion. General exact integer-reading equalities are not automatically finite additive congruences and need separate treatment. At a cap \(B<P^2/16\), an affordable word must instead be the unique coordinatewise centered representative of its parent, which can be checked directly in polynomial time. Neither operation acquires a minimum-bearing parent.

## Validation and scope

This note was checked algebraically through independent reviews of the arm-preserving isometries, fine-lift permutation count, and top-bit code. It introduces no new numerical experiment or empirical coverage claim. The sampled good-code event and its quantitative probability are those proved in the cited parent construction. No assertion of a uniform SVP selector, unconditional hardness of homogeneous SVP, or a lower bound against all full-Gram algorithms follows.
