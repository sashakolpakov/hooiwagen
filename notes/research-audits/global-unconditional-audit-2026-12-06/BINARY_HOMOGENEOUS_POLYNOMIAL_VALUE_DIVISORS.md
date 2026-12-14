# Exact value divisors of binary homogeneous polynomials

This continuation of the
[projective product trie](PROJECTIVE_TRIE_PRODUCT_VALUE_DIVISORS.md)
allows an arbitrary written binary homogeneous polynomial, including
sums with new factor directions. Numerical degree K is charged. The
algorithm computes a value divisor, not a favorable metric bound or a
universally successful SVP certificate. No experiment is proposed here.

## Local polynomial theorem

Let B be an acquired DVR, with uniformizer pi, residue field F_q, and
effective exact finite-precision arithmetic. Give a nonzero homogeneous
polynomial f(X,Y) of degree K>=1 over its fraction field. Subtract the
coefficient content c=min_j v_pi([X^j Y^(K-j)]f), replacing f by pi^-c f.
The resulting polynomial is integral and coefficient-primitive.

There is a deterministic polynomial-in-K local algorithm for

    delta(f)=min_(x,y in B, primitive) v_pi(f(x,y)),

and an attaining primitive word. It uses O(K) tree nodes and source
prefix depth at most K, independently of original coefficient height.
Add back c afterward. For the original integral source module B^2,
nonprimitive inputs multiply a homogeneous value by pi^(K r), so the
same minimum is the minimum over all nonzero source words. The zero
polynomial and K=0 are handled separately.

The key subroutine is affine univariate. Let g(T) be integral and
coefficient-primitive, with actual degree at most K and nonzero residue
polynomial of degree d. If bar(g) has a nonroot a in F_q, then an
arbitrary integral lift of a gives a unit value. The minimum is zero;
all root branches may be discarded.

Otherwise every residue is a root. For each a let m_a be its residual
multiplicity and write the exact Taylor substitution

    g(a+pi*T)=sum_j b_j pi^j T^j=pi^kappa_a g_a(T),
    kappa_a=min_j (v_pi(b_j)+j).

Here a denotes a fixed residue lift. Residual multiplicity gives
v_pi(b_j)>=1 for j<m_a and v_pi(b_(m_a))=0. Therefore

    1<=kappa_a<=m_a,
    0<=deg(bar(g_a))<=kappa_a<=m_a.                       (1)

The second bound holds because every coefficient with j>kappa_a is
divisible by pi after division. It concerns RESIDUAL degree; the actual
polynomial degree can remain K. Recursion returns

    delta(g)=min_(a in F_q) [kappa_a+delta(g_a)].          (2)

Every branch in (2) is necessary only when all q residues are roots.
Then sum_a m_a<=d and every m_a<d, since q>=2 and every m_a>=1.

At the first homogeneous level use the q finite directions (a:1) and
the direction (1:0). A nonroot direction gives minimum zero. Otherwise
use f(a+pi*T,1) in the finite chart and f(1,pi*T) in the infinity chart.
The multiplicities of all these projective roots sum to at most K,
and the same Taylor argument applies to each. In particular positive
extra content is possible only when q+1<=K, equivalently q<K.

## Size, precision, and witnesses

Attach budget K to the root and budget m_a to a child. At every expanded
node, at least two positive child budgets have sum at most the parent
budget; the residual degree never exceeds its budget. Consequently
there are at most K leaves and 2K-1 total nodes (or one immediate
nonroot leaf), and depth at most K. These bounds do not rely on root
separation: a long common root prefix is never followed if another
residue already gives a unit value.

No factorization of g is required. If q<=d, enumerate its at most d
residues and obtain multiplicities by division by T-a over F_q. If
q>d, probe d+1 explicitly distinct residues, one of which is a nonroot.
At the initial projective level the analogous cost is O(K), including
infinity. Field construction and arithmetic are charged in log q and
the local extension degree, rather than by enumerating a large field.

Each content offset in (1) is at most K. A conservative initial
precision K^2+1 after removing c therefore suffices for the entire
tree. Coefficient arrays have length K+1; substitutions, contents, and
residual multiplicities cost polynomially many local operations.
Exact number-field coefficients also stay of polynomial written height
through K substitutions and at most K^2 uniformizer divisions. Initial
content acquisition is charged to the original coefficient bits.

Choose a minimizing branch, then a nonroot digit at its terminal node,
and set further digits to zero. Reversing the substitutions supplies
an actual primitive pair. Its exact polynomial value verifies the
reported valuation. Different primes may use different witnesses.

The same affine subroutine computes the fixed divisor of any written
univariate polynomial on B, with cutoff q>degree(bar(g)). This is not
a theorem for an arbitrary nonhomogeneous polynomial in TWO variables:
homogenizing that problem introduces a third source variable.

## Sharp coefficient-primitive content bound

Put w_q(d)=sum_(j>=1) floor(d/q^j). A primitive affine polynomial
whose nonzero residue has degree d satisfies

    delta(g)<=w_q(d).                                    (3a)

If there is a nonroot this is immediate. Otherwise choose a root of
multiplicity m<=floor(d/q). Its child has kappa<=m and residual degree
at most kappa. Induction in residual degree gives

    delta(g)<=kappa+w_q(kappa)
             <=floor(d/q)+w_q(floor(d/q))=w_q(d).

For a primitive binary homogeneous polynomial of degree K, choose a
projective root of minimum multiplicity at most b=floor(K/(q+1)). The
same argument at the first level gives

    delta(f)<=b+w_q(b).                                  (3b)

When some projective direction is not a root, delta(f)=0 instead.
For q=2 the right side is 2b-popcount(b).

The bounds are attained by products of primitive linear factors with
balanced projective root digits. Distribute K factors over the q+1
first directions with counts differing by at most one; inside each
direction recursively distribute its factors over q next digits in
the same way. Continue until an empty next digit exists. Every source
then meets at least b roots at its first digit, at least floor(b/q)
at its next digit, and so on. There is a path choosing a minimum-count
child at every step, attaining their sum. The corresponding finite
root prefixes have integral lifts and define an actual polynomial.
For the affine bound start with q directions rather than q+1.

Thus arbitrary polynomial sums cannot exceed the best binary product's
universal coefficient-primitive content ceiling at fixed degree. They
can still change the polynomial's geometric norm and its factor/readout
structure; the algorithm does not limit those improvements.

These are bounds for the MINIMUM, not for every explored leaf. A
nonminimal branch of an unbalanced tree can accumulate a larger sum
of offsets. The full-tree precision above remains the conservative
K^2+1; it is not silently replaced by (3a) or (3b).

## Global free binary modules

For the global algorithm take the dyadic cyclotomic field
E=Q(zeta_(2n)), where n>=2 is a power of two, with its known maximal
order O_E=Z[zeta_(2n)] and the acquired module interface used below.
The local DVR theorem is more general; the global algorithmic claim
does not silently assume the same preprocessing for arbitrary number
fields. First take L=O_E^2 in its written coordinates. The coefficient
fractional ideal C of f is acquired by
ideal/HNF operations without factoring its large coefficients. At a
prime P, divide by a local generator of C and run the local theorem.
Write its extra minimum as delta_P. Then the ideal generated by all
E-valued polynomial evaluations is exactly

    J_f=C * product_(N(P)<K) P^delta_P.                   (3)

Only primes of residue size less than K can contribute an extra
factor. They can be acquired by enumerating the underlying small
rational primes and factoring the defining polynomial/local algebra;
the degree, ramification, and small-field work are charged. Formula
(3) retains the coefficient ideal itself and does not factor that
possibly large ideal merely to discover its extra fixed divisor.

For a relative norm to A=Z[i], the ideal generated by the Gaussian
values N_(E/Q(i))(f(v)) is exactly N_(E/Q(i))(J_f). Indeed at a Gaussian
prime p its minimum possible valuation is at least

    sum_(P above p) f_(P/p) v_P(J_f).

Local attaining source words can be combined simultaneously over the
primes above p by coordinate CRT, proving equality. Only sufficient
finite precision for the attained values is needed; the source
precision K^2+1 in the locally normalized calculation suffices.
This CRT argument is essential: merely taking the norm of a value
ideal would not establish simultaneous minima without it.

## Nonfree modules without large-prime factorization

The same small-prime formula applies to a nonfree module once its
already-priced pseudo-basis has been acquired. The interface is the
one used in
[GLOBAL_ODD_NORM_VALUE_SATURATION](GLOBAL_ODD_NORM_VALUE_SATURATION.md),
with its credited pseudo-HNF preprocessing. Write

    L=I_1 v_1 direct_sum I_2 v_2,
    f(X v_1+Y v_2)=sum_(j=0)^K a_j X^j Y^(K-j).

Acquire the explicit fractional ideal

    C_L=sum_(j=0)^K a_j I_1^j I_2^(K-j).                (4)

At every prime P choose local ideal generators u_1,u_2. Then
u_1 v_1,u_2 v_2 is a free local basis of L, and the local coefficient
content is exactly

    min_j[v_P(a_j)+j v_P(I_1)+(K-j)v_P(I_2)]=v_P(C_L).

Thus the proof of (3) gives, without a principality assumption,

    J_f=C_L * product_(N(P)<K) P^delta_P.                 (5)

Computing (4) needs K+1 ideal terms and polynomially many ideal/HNF
operations with polynomial bit growth in numerical K and input height.
Only the small-prime corrections require decomposition. The ideal C_L
itself need not be factored, and its relative norm is a Gaussian
principal fractional ideal with an acquired generator. Module CRT
again proves equality for the Gaussian norm-value ideal. Consequently
the existing pseudo-HNF interface removes large-value factorization
even for nonfree rank two. All its preprocessing remains charged.

## Alternative actual-value prime supplier

For an arbitrary acquired rank-two O_E-module L over this same dyadic
field, express f in an E-coordinate chart. Choose a common nonzero
Gaussian integer d clearing the TWO chart coordinates of every
original supplied module generator, and a nonzero Gaussian integer c
clearing the K+1 coefficients of f. If a word has chart coordinates
(x,y), then dx,dy are integral and

    c*d^K*f(x,y)=sum_j (c*a_j)*(dx)^j*(dy)^(K-j)

is integral. This acquires the required scalar by reading the written
generator coordinates and the binary coefficient array; it does not
expand a polynomial in all original-generator variables. Its bit cost
is polynomial in numerical K and input height, and it is not an
integer-valued-polynomial oracle. Undo the relative norm of c*d^K at
the end. Denote the cleared polynomial again by f.

Acquire two E-independent actual words v_1,v_2 in L. The univariate
polynomial f(v_1+T v_2) is nonzero of degree at most K, so one of the
K+1 actual words v_1+j v_2, 0<=j<=K, has nonzero value alpha. Hence
the integral value ideal J_f contains (alpha), and only primes dividing
alpha can divide J_f. This supplies ALL potentially relevant primes.

Factor the nonzero rational integer |N_(E/Q(i))(alpha)|^2, using the
charged quantum factoring supplier if needed, and verify its prime
factors and product. Decompose the corresponding primes in E with
verified finite-field/local arithmetic. At each prime, acquire a free
local basis of L from actual global word lifts by Nakayama and express
f in that basis. The initial local coefficient content and the tree
then give v_P(J_f) exactly. Large residue fields immediately use the
nonroot test instead of residue enumeration. Combine the resulting
prime ideals and take the relative ideal norm as above. Module CRT
gives attaining global words for each Gaussian prime separately.

All scalar denominators, local basis changes, number-field arithmetic,
and the factored actual-value supplier are charged. The actual value
has polynomial bit length in numerical K and the original input bits.
The number of relevant primes, their logarithmic sizes, the local
trees, and their coefficient heights are therefore polynomially
bounded in K, field degree and input bits. Verified factoring can fail
to return a complete supplier under a resource cap, but an incomplete
factorization cannot be accepted as a complete divisor certificate.

Consequently either branch gives QP(conductor) times a fixed polynomial
in original written bits when K is quasipolynomial and the number-field
module acquisition has the existing charged polynomial-bit interface.
It makes no polynomial-in-log(K) claim for a high-degree circuit. A
homogeneous binary circuit of numerical degree K may be expanded into
its K+1 coefficient array, with both the numerical degree and the
expanded coefficient/output bit lengths explicitly charged. There is
no polynomial cost claim in circuit size alone: even a low-degree
circuit can encode very large constants.

## Certificate and readout scope

The algorithm computes the full value ideal of a written binary
homogeneous form and its relative ideal norm. If the strict cap test passes,
factor \(f(T,1)\) over \(E\) and check \(f(1,0)\). The resulting at most
\(\deg f\) field lines cover the nonzero through-cap words. Intersect each line with
the original module and price its minimum search. [Binary divisor audit](BINARY_POLYNOMIAL_VALUE_DIVISOR_INDEPENDENT_AUDIT.md)

In fixed native rank \(r\ge2\) over the dyadic field \(E\) of degree \(n\), let
\(F\) be a nonzero homogeneous form of positive degree on \(M\) and
\(I=(F(x):x\in M)\). Write \(a\) for the last squared canonical slope.
The strict whole-ball test
\(\sup_{q(x)\le B}\prod_\sigma |F^\sigma(x_\sigma)|^{2/n}<(NI)^{2/n}\),
with \(x\) ranging over the continuous physical space, requires
\[
B<a\exp(2H_{r-1}+\Delta(P))
\]
when the last block has rank at least two. For a last line with preceding
slope \(b\), the bound is \(B<a+b\exp(2H_{r-2}+\Delta(P))\).
Here \(H_j\) is the harmonic number, \(H_0=0\), and
\(\Delta(P)=(2/n)\sum_{N\mathfrak p\le P}\log(N\mathfrak p)/(N\mathfrak p-1)\).
Set \(Q=F\), removing from it the full power of the equation of the
preceding prefix in the last-line case. Take \(P=\deg\operatorname{rad}(Q)\).
A pure power of the prefix equation requires \(B<a\).

Ballaÿ's essential-minimum bound supplies an algebraic line outside the zero
locus and gives the archimedean factor \(\exp(2H_{r-1})\). For a last line,
apply it on the preceding prefix, keeping the top coordinate fixed at
squared cost \(a\). Cauchy's coefficient inequality retains the leading
prefix term. At a residue field of size \(u\), averaging Taylor multiplicities
bounds the valuation above coefficient content by \(\deg(Q)/(u-1)\).
For \(u>P\) the normalized distinct factors have a common nonroot. [Ballaÿ, Theorem 1.8 and §9.1](https://fballay.perso.math.cnrs.fr/EssminNF_final.pdf#page=8)

The dyadic prime sum is \(O((\log^2(2n)+\log(2+P))/n)\). Above \((2n)^4\),
Brun–Titchmarsh and partial summation bound the degree-one primes
\(p\equiv1\bmod 2n\), and the higher-degree tail converges. Thus
\(P\le2^{O(\log^2 n)}\operatorname{poly}(\beta)\) gives bounded \(\Delta(P)\)
when the input bit length satisfies \(\log\beta\le n\). The canonical affine
lists then construct a proper-section cover directly from \(M\) at a fixed
multiple of \(a\), or at \(a+Cb\) for fixed \(C\) in the last-line case.
This bounded-error quasipolynomial reduction requires neither the form nor
its multivariate value ideal. For \(\log\beta>n\), ordinary exact SVP costs
polynomial time in \(\beta\) at fixed rank. [Canonical affine lists](../dyadic-single-row/COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md)

