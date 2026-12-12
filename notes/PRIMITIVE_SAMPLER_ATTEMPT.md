This is a mathematical investigation of how to implement the promised decoder
in [PRIMITIVE_COSET.md](PRIMITIVE_COSET.md). It does not prove the requested
quasipolynomial algorithm. The constructions below test two possible ways to
obtain its samples. Their costs identify operations that a successful proof
must replace. The final construction gives an exact implicit closest-point
algorithm for the signed-prefix test family, whose generalization is open.
No new Lean formalization is being undertaken at this stage.

The decoder receives a cyclotomic lattice \(L\), the sublattice
\(K=(1-J)L\), a nonzero coset \(C=\delta+K\), and an energy bound \(B\).
Its promise is \(\lambda_1(K)^2>B\); on a yes instance it must return a
point of \(C\) of squared length at most \(B\). The last-layer argument in
the linked draft reduces full exact SVP to polynomially many such calls.

**First attempt: a coherent collision sampler.** Consider balls of radius
\(\rho<\lambda_1(K)/2\), centered at the points of \(K\), and their
translates centered at \(C\). Within either family the balls are disjoint.
One can therefore attempt to superpose the two families, compute the physical
point, and measure it. At a point lying in both families there are two
preimages; after removing the error register these give a dihedral-type
two-branch state. Its difference is some \(s\in C\), with
\(\|s\|<2\rho\).

This description does not grant an oracle identifying the two-preimage
outcomes. Even granting such a flag and ideal ball preparation, the fraction
of useful outcomes is governed by overlaps

\[
\frac{\operatorname{vol}(B_\rho\cap(s+B_\rho))}
     {\operatorname{vol}(B_\rho)}.
\tag{1}
\]

There is an explicit promised family on which their total is exponentially
small. Take the standard coefficient lattice
\(L=\mathbb Z[\zeta_{2n}]\cong\mathbb Z^n\), with its Euclidean coefficient
metric, and \(n\ge2\) a power of two. Then \(K\) is the even coefficient-sum
sublattice, \(\lambda_1(K)^2=2\), and \(C=1+K\) has shortest vectors exactly
\(\{\pm e_i\}_{i=1}^n\), of squared length one. Thus \(B=1\) satisfies
the decoder promise. A collision radius must have \(2\rho<\sqrt2\), and
the only possible nonzero differences are these \(2n\) unit vectors.

For two radius-\(\rho\) balls with centers at distance one, split their
intersection at the perpendicular bisector. When \(\rho\le1/2\), its volume
is zero. Otherwise each piece lies in a cylinder
whose cross section has radius \(\sqrt{\rho^2-1/4}\) and whose length is
at most \(\rho\). If \(v_d\) is the volume of the unit \(d\)-ball, this gives

\[
\frac{\operatorname{vol}(B_\rho\cap(e_i+B_\rho))}
     {v_n\rho^n}
\le 2\frac{v_{n-1}}{v_n}
     \left(1-\frac1{4\rho^2}\right)^{(n-1)/2}
\le 2n\,2^{-(n-1)/2}.
\tag{2}
\]

Here \(v_{n-1}/v_n\le n\). For completeness, integrate the cross sections
of the unit ball over \(|t|\le1/n\): their normalized height is at least
\((1-1/n^2)^{(n-1)/2}\ge(1-1/n^2)^n\ge1-1/n\ge1/2\), so
\(v_n\ge v_{n-1}/n\). Summing (2) over all \(2n\) possible differences,
the useful-outcome probability is at most

\[
4n^2\,2^{-(n-1)/2}\le8n^2\,2^{-n/2}.
\tag{3}
\]

This bound concerns this ball-collision construction. It remains exponential
even before accounting for a collision flag, consistency of the hidden
secret across samples, finite precision, or a downstream coset solver.
The promised separation alone therefore does not justify a quasipolynomial
sample bound for this construction. Scalar phase-state fusion after a
successful collision does not change (3).

**Second attempt: construct a symmetric Voronoi cell.** Adapting the error
region to the lattice could avoid the spherical overlap loss. A complete
explicit Voronoi description, however, can itself be exponentially large
within the exact target class. The following elementary family shows this
without any complexity assumption.

Let \(n\ge4\) be a power of two and let \(J\) be the standard negacyclic
shift on \(\mathbb Z^n\). Put

\[
c_n=2n+1,\qquad
G_n=c_n I-\sum_{d=1}^{n/2-1}\bigl(J^d+(J^d)^{\mathsf T}\bigr).
\tag{4}
\]

This is an integral symmetric \(J\)-invariant matrix. Every row has diagonal
entry \(c_n\) and exactly \(n-2\) off-diagonal entries of absolute value
one, so

\[
q_n(x):=x^{\mathsf T}G_nx\ge(n+3)\|x\|_2^2>0\quad(x\ne0).
\tag{5}
\]

Consequently the shortest vectors are exactly the coordinate units, of energy
\(c_n\). The even coefficient-sum sublattice has minimum \(2c_n-2=4n\):
at coefficient norm squared two this value is attained by \(e_0+e_1\);
every other nonzero even-sum vector has coefficient norm squared at least
four and hence energy at least \(4(n+3)>4n\). Thus the primitive coset
with \(B=c_n\) is a promised yes instance, solved by any coordinate unit.

Nevertheless the Voronoi cell of the kernel \(K=(1-J)L\) has at least
\(2(2^{n/2-1}-1)\) facets. Its ambient lattice has at least
\(2(2^{n/2}-1)\). To prove these assertions, for each nonempty
\(S\subseteq\{0,\ldots,n/2-1\}\), set \(v_S=\sum_{i\in S}e_i\).
We first show that the only shortest vectors in \(v_S+2\mathbb Z^n\)
are \(\pm v_S\).

Any minimizer in a parity coset has all coordinates in \(\{-1,0,1\}\).
Indeed, if \(|x_i|=M=\max_j|x_j|\ge2\), replace \(x_i\) by
\(x_i-2\operatorname{sgn}(x_i)\). This preserves the parity coset and
changes its energy by at most

\[
-4\bigl((c_n-(n-2))M-c_n\bigr)<0,
\tag{6}
\]

because already at \(M=2\) the expression in parentheses is five.
Thus a minimizing vector is supported exactly on \(S\), with entries
\(\pm1\). All off-diagonal entries of \(G_n\) on this half-interval are
\(-1\). Writing \(s=|S|\), its energy is therefore

\[
(c_n+1)s-\left(\sum_{i\in S}x_i\right)^2.
\tag{7}
\]

The minimum is \(s(c_n-s+1)\), attained only when all signs agree.
This proves the claimed uniqueness up to sign.

Now \(v_S/2\) is strictly closer to \(0\) and \(v_S\) than to any other
lattice point. Indeed for \(w\in\mathbb Z^n\),

\[
q_n(w-v_S/2)-q_n(v_S/2)
=\frac{q_n(v_S-2w)-q_n(v_S)}4,
\tag{8}
\]

which is zero only for \(w=0,v_S\), and positive otherwise by (7).
Discreteness gives an open neighborhood inside the bisector on which these
remain the two closest points. Thus the bisector defines a Voronoi facet.
The distinct \(S\) give distinct opposite facet pairs, proving the exponential
count for the ambient lattice. If \(|S|\) is even, then \(v_S\in K\) and
\(\pm v_S\) belong to the same class modulo \(2K\). That class is contained
in \(v_S+2\mathbb Z^n\), where the minimizing pair is already unique.
The same midpoint argument, now with \(w\in K\), therefore proves a
facet of the kernel's Voronoi cell. There are
\(2^{n/2-1}-1\) nonempty even subsets of the half-interval, giving the
claimed kernel count. The matrix input has only \(O(n^2\log n)\) bits.

This family separates the costs relevant to the proof attempt: explicit full
Voronoi enumeration is superquasipolynomial here, while the promised
primitive-coset answer is immediately available. A successful construction
must access the bounded coset without enumerating that full geometric object.

**A constructive implicit decoder for the same family.** The exponential
facet count does not prevent a polynomial-time closest-point algorithm for
\(K\) in this family. We can give one explicitly, rather than assume a
Voronoi oracle. This is a test of the proposed implicit approach, not an
algorithm for arbitrary invariant input metrics.

Write \(n=2m\) and a vector as \(x=(u_0,\ldots,u_{m-1},v_0,\ldots,v_{m-1})\).
These are contiguous coefficient halves. They are not the even and odd
coefficient projections in the quadratic field tower, so this particular
dynamic program does not by itself give rank-preserving scalar descent.
The two diagonal blocks of \(G_n\) equal \((c_n+1)I-\mathbf1\mathbf1^{\mathsf T}\).
Its upper-right block has entry \(\operatorname{sgn}(j-i)\) in position
\((i,j)\). Hence

\[
q_n(u,v)=(c_n+1)\sum_i(u_i^2+v_i^2)
-\left(\sum_i u_i\right)^2-\left(\sum_i v_i\right)^2
+2\sum_{i<j}(u_i v_j-u_j v_i).
\tag{9}
\]

Given a rational closest-point target \(t\), round its coordinates to an
integer vector. If the sum is odd, change its first coordinate by one to
obtain \(k_0\in K\). The residual \(r=t-k_0\) has absolute coordinates
at most \(1/2\), except possibly the first, which is at most \(3/2\).
Let \(k_*\in K\) be closest to \(r\). The row-sum bound also gives
\(q_n(x)\le(3n-1)\|x\|_2^2\); consequently

\[
\|k_*-r\|_2^2\le\frac{q_n(r)}{n+3}
\le\frac{3n-1}{n+3}\left(\frac n4+2\right)
<\frac{3n}4+6.
\tag{10}
\]

In particular every coordinate of \(k_*\) is at most \(M=n+3\) in absolute
value. This bound depends on \(n\), not on the magnitude of the original
rational target. Thus it suffices to minimize
\(q_n(x)-2(G_nr)^{\mathsf T}x\) over \(x\in\{-M,\ldots,M\}^n\) whose
coordinate sum is even.

Put \(a=G_nr\). After processing pairs with index less than \(i\), retain
only the two prefix sums

\[
U_i=\sum_{j<i}u_j,\qquad V_i=\sum_{j<i}v_j,
\]

and the least accumulated cost for each pair \((U_i,V_i)\). Appending
\((u_i,v_i)=(u,v)\) adds exactly

\[
(c_n+1)(u^2+v^2)+2(U_i v-V_i u)-2(a_i u+a_{m+i}v).
\tag{11}
\]

At the final state subtract \(U_m^2+V_m^2\) and retain only states with
\(U_m+V_m\) even. Equations (9) and (11) prove by induction that each
stored value is the exact minimum for its prefix sums. Equation (10) proves
that the final search includes a global closest point. Backtracking and
adding \(k_0\) returns it.

There are \(m\) stages, \(O(n^4)\) possible prefix-sum pairs at each stage,
and \(O(n^2)\) possible next pairs. This is \(O(n^7)\) arithmetic operations;
their rational bit lengths are polynomial in the input. No facet list,
shortest-vector oracle, or Gaussian-state oracle occurs in this algorithm.

**Current constructive direction.** This calculation gives a concrete
model for an implicit value function: retain a small state sufficient to
combine the two coefficient halves, instead of listing the geometric boundary.
For a general invariant Gram matrix the cross-half coefficients do not have
the special signed-prefix form in (9), so the two-prefix recurrence cannot
be asserted. What remains is a rank-sensitive quantum transfer construction
for those general cross terms, with a quasipolynomial cost bound and exact
integral compatibility. Neither that construction nor a universal decoder
is proved in this note.

[primitive_geometry.py](../code/experiments/primitive_geometry.py) checks the facet
minima and the implicit decoder with exact rational arithmetic. In dimensions
4, 8, and 16, including rational targets with 160-bit integer parts, the dynamic
program agrees with independent shifted rational-LDL enumeration. The
[retained data](../code/experiments/primitive_geometry.json) records all six
closest-point checks. These checks corroborate the formulas; the all-dimension
argument is (9)--(11). No claim about arbitrary invariant metrics follows from
these finite checks.
