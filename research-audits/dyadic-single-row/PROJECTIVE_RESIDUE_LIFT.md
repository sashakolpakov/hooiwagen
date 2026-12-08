# Residue lifting directly from a dyadic marking

Alexander Kolpakov

This note implements established residue lifting in the input model of the
[fixed-orbit formulation](FIXED_BEZOUT_ORBIT.md). A prescribed
determinant-one automorphism modulo three lifts in deterministic
polynomial bit time, directly from the integer marking, including
on a nonfree module. A supplied residue-primitive vector consequently
has a polynomial-size exact affine transporter from a fixed public base.

Surjectivity and polynomial-time lifting are already known. The point
here is a short deterministic construction in the written coordinates,
with no Steinitz decomposition or ideal-class operation. It does not
choose a short vector, a useful residue, or a decreasing move.

## Prior and scope

Bhatwadekar and Roy proved lifting of residue transvections to
unipotent automorphisms of projective modules. The correction used
below is the one in Das and Zinna's proof of Proposition 2.7.
[Bhatwadekar–Roy, Proposition 4.1](https://doi.org/10.1016/0021-8693(84)90061-9)
· [Das–Zinna, Proposition 2.7](https://www.isical.ac.in/~mrinal/Das_Zinna1.pdf#page=5)

Bley, Hofmann and Johnston give a probabilistic polynomial-time
algorithm lifting a prescribed reduced-norm-one residue unit of
a maximal order, given the ideal factorization. Apply their result
to the maximal order \(\operatorname{End}_R(L)\) in
\(\operatorname{End}_K(L\otimes K)\). Projectivity identifies its
reduction with \(\operatorname{End}_{R/3R}(L/3L)\).
Thus neither surjectivity nor the first polynomial algorithm is new.
[Bley–Hofmann–Johnston, Theorem 7.9](https://epub.ub.uni-muenchen.de/94856/1/computation-of-lattice-isomorphisms-and-the-integral-matrix-similarity-problem.pdf#page=20)

The implementation below combines the old correction with
coefficient duality for \(\mathbb Z[X]/(X^n+1)\). It uses only
finite-field linear algebra and integer matrix arithmetic.

## Input and operation

Let \(n\ge2\) be a power of two,
\[
 R=\mathbb Z[X]/(X^n+1),\qquad K=R\otimes\mathbb Q.
\]
The projective \(R\)-module \(L\) has rank \(r\ge2\). It is supplied
as \(\mathbb Z^D\), \(D=nr\), with the integer matrix \(J\) for
multiplication by \(X\). A metric is unnecessary for this operation.
Determinants of module maps are taken over \(K\).

**Constructive statement.** Given
\(\bar U\in\operatorname{SL}_{R/3R}(L/3L)\), compute
\[
 U\in\operatorname{Aut}_R(L),\qquad
 \det_K U=1,\qquad U\bmod3=\bar U.                              \tag{1}
\]
There is a deterministic algorithm polynomial in the written input
length. Both \(U\) and its inverse in the original integer coordinates
have polynomial bit length. No free basis of \(L\) is required.

Define
\[
 L^{(3)}=\{v\in L:v\notin\mathfrak P L
                          \text{ for every }\mathfrak P\mid3\}.
\]
A fixed \(a\in L^{(3)}\) can be constructed from \(J\). For every
supplied \(b\in L^{(3)}\), compute \(U\) as in (1) and
\(\ell\in L\) such that
\[
                         b=Ua+3\ell.                          \tag{2}
\]
The cost includes the written length of \(b\). In particular,
\[
             L^{(3)}=\operatorname{Aut}_R^1(L)\,a+3L.           \tag{3}
\]
This is an affine orbit, not a linear orbit of globally unimodular
vectors.

## Explicit residue coordinates

For \(n\ge4\), put \(s=X^{n/4}+X^{3n/4}\). Since \(s^2=-2\),
\[
                         E_\pm=(I\pm s(J))/2
\]
are complementary idempotents modulo three. The polynomials
\[
                    g_\pm=\gcd(X^n+1,s\mp1)\pmod3
\]
are irreducible of degree \(n/2\): three has order \(n/2\)
modulo \(2n\), and \(s\) separates the two factors. Thus
\[
 R/3R\simeq\mathbb F_{3^{n/2}}\times\mathbb F_{3^{n/2}}.
\]
At \(n=2\) it is the single field
\(\mathbb F_3[X]/(X^2+1)=\mathbb F_9\).

Greedy Krylov bases for \(J\) in each projector image give \(r\)
copies of the corresponding field. Choose a vector, append its
first \(n/2\) powers under \(J\), then choose a vector outside
their span, and continue. Irreducibility makes every nonzero
cyclic summand have dimension \(n/2\). This is linear algebra
over \(\mathbb F_3\), in dimension \(D\).

Combine the two bases to obtain an \(R/3R\)-basis
\(\bar e_1,\ldots,\bar e_r\) of \(L/3L\). Each \(\bar e_i\)
is nonzero in both field components. At \(n=2\) use an
\(\mathbb F_9\)-basis instead. A centered coordinate lift
of \(\bar e_1\) gives the public \(a\) in (2).

Gaussian elimination factors a determinant-one matrix over each
field into \(O(r^2)\) elementary transvections. Row exchanges and
determinant-one diagonal pairs each need a constant number of
elementary factors. Embedded into the product ring, these have form
\[
 I+\bar v\bar f,\qquad
 \bar v=\bar e_i,\quad \bar f=\lambda\bar e_j^*,\quad i\ne j.    \tag{4}
\]
The coefficient \(\lambda\) may vanish in one component.
The vector \(\bar v\) remains nonzero in every component.
Take \(\bar g=\bar e_i^*\); then
\(\bar f(\bar v)=0\) and \(\bar g(\bar v)=1\).

## Lift a functional by coefficient duality

Write \(\operatorname{ct}\) for the constant coefficient in \(R\).
For every ordinary integer row \(\ell:L\to\mathbb Z\), set
\[
 f_\ell(x)=\sum_{j=0}^{n-1}\ell(J^{-j}x)X^j.                    \tag{5}
\]
This is an integral \(R\)-linear functional. Indeed the coefficients
of \(f_\ell(Jx)\) and \(Xf_\ell(x)\) agree; for the constant
coefficient use \(J^{-(n-1)}=-J\). Also
\(\operatorname{ct} f_\ell=\ell\).

Conversely, if \(f:L\to R\) is \(R\)-linear, its coefficient
of \(X^j\) at \(x\) is
\(\operatorname{ct} f(J^{-j}x)\). Hence (5) recovers \(f\)
from its ordinary constant-coefficient row. It gives an integral
identification
\[
 \operatorname{Hom}_R(L,R)\simeq
                   \operatorname{Hom}_{\mathbb Z}(L,\mathbb Z).
\]
The same identities hold after reduction modulo three.

To lift a given residue functional \(\bar f\), compute its
constant-coefficient row in the original \(\mathbb F_3\)
coordinates, lift that row to \(\{-1,0,1\}^D\), and use (5).
All other coefficients then reduce correctly by the same identity.
This needs no projective decomposition or integer-kernel computation.

## Correct the lift exactly

For a factor (4), lift \(\bar v\) coordinatewise to
\(v\in\{-1,0,1\}^D\), and lift \(\bar f,\bar g\) by (5).
Call the resulting integral functionals \(f,g\).
They satisfy
\[
                 f(v)=0\pmod{3R},\qquad g(v)=1\pmod{3R}.
\]
Use the Das–Zinna correction
\[
                       h=g(v)f-f(v)g.                        \tag{6}
\]
Then \(h(v)=0\) exactly and \(h\bmod3=\bar f\).
Consequently
\[
             U(x)=x+v h(x),\qquad U^{-1}(x)=x-v h(x)           \tag{7}
\]
are integral mutually inverse \(R\)-linear maps. Their determinant
over \(K\) is one by the rank-one determinant identity.
Reduction gives (4).

For a certificate in the original integer coordinates write
\[
 V=[v,Jv,\ldots,J^{n-1}v],\qquad
 F=\text{the integer coefficient matrix of }h.
\]
Every column of \(FV\) is a power of \(X\) times \(h(v)\), so
\[
             FV=0,\qquad U=I_D+VF,\quad U^{-1}=I_D-VF.         \tag{8}
\]
These identities and commutation with \(J\) can be verified
by integer matrix multiplication.

The lift is a rank-one square-zero unipotent. It need not be
a projective transvection under definitions requiring \(v\)
or \(h\) to be globally unimodular. Only the residue vector
was required to be unimodular. No elementary-generation
assertion about the full integral automorphism group is used.

Lift the \(O(r^2)\) residue factors independently and multiply
their lifts in order. Multiply their inverses in reverse order.
This proves (1).

## Explicit height bound

Let \(b_J=\lceil\log_2(2+\|J\|_\infty)\rceil\), with
\(\|\cdot\|_\infty\) denoting maximum absolute entry.
For \(1\le j<n\),
\[
             J^{-j}=-J^{n-j},\qquad
 \log_2(2+\|J^{\pm j}\|_\infty)=O(n(b_J+\log D)).
\]
The matrices of the lifted \(f,g\) in (5) have this same
bit bound, because their constant-coefficient rows are centered.
Evaluating them on \(v\), multiplying in \(R\) for (6),
and forming (8) retain
\(O(n(b_J+\log D))\) entry bits up to an absolute constant.
Negacyclic multiplication adds only a factor \(n\) in the
numerical bounds.

Each factor and its inverse thus have polynomial written size.
The product of \(O(r^2)\) factors has entry bit length
\[
                       O(r^2 n(b_J+\log D)).                 \tag{9}
\]
Finite-field operations, construction of the factors, and
integer matrix products also use polynomially many bit operations.
In particular no numerical dependence on \(3^{n/2}\) is hidden
in the cost. The procedure is polynomial for variable \(r\)
as well as fixed \(r\).

## Affine transport and the original metric

For \(a,b\in L^{(3)}\), their reductions are nonzero vectors
in each field component. When \(r\ge2\), complete each vector
to a basis and adjust a complementary vector to obtain a
determinant-one map from the first to the second. This computes
the prescribed \(\bar U\). Apply (1) and divide \(b-Ua\)
by three in the written integer basis to obtain \(\ell\).
This proves (2) and (3) constructively.

Suppose now that \(G\) is any positive rational invariant
metric on \(L\). For \(n\ge4\), the two primes over three
are generated by \(1+s\) and \(1-s\), whose absolute squares
are three at every embedding. A nonzero shortest word in
either prime times \(L\) could be divided by its generator,
reducing its squared length by three. For \(n=2\), division
by three excludes membership in \(3L\). Therefore every
shortest word belongs to \(L^{(3)}\), while zero does not.

Minimizing the unchanged metric over (3) consequently preserves
the value and the entire first shell for every projective input
of rank at least two. This extends the repository's free-module
affine formulation and prices transport to each supplied target.
At rank one, \(\operatorname{Aut}_R^1(L)\) is trivial, so (3)
fails in general; its right side is just one residue class.

The number of allowed residue classes remains
\[
 \begin{cases}
 (3^{nr/2}-1)^2,&n\ge4,\\
 9^r-1,&n=2.
 \end{cases}
\]
A residue containing a shortest vector has a unique closest
lift through the original minimum: two such vectors would
differ by a nonzero word of \(3L\) of length at most
\(2\lambda_1(L)<\lambda_1(3L)\).

Neither uniqueness nor (9) identifies that residue or computes
its closest lift. The target \(b\) is already supplied to (2);
its unknown information can remain entirely in the translation.
The polynomial-bit integral automorphism may have exponentially
large numerical entries and need not improve the metric.
This note therefore establishes a priced implementation of
known algebra, not an unrestricted SVP algorithm.

## Verification record

The annihilating correction, the public matrix certificate, the
polynomial-height argument, and the affine-orbit scope received
independent proof checks. The lifting and correction statements
were compared with the primary literature. No numerical claim
is made and no earlier replay was duplicated. Published manuscripts
are unchanged.
