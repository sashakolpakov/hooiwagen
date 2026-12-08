# Primitive value normalization depends on distinct factors, not tensor degree

For t distinct linear forms with large positive multiplicities, complete
mixed-product value normalization has a search cost independent of total
degree. A fixed finite valuation catalog works for ALL positive weights.
This strengthens [mixed-product normalization](MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md)
and supplies a concrete arithmetic step for sparse high-degree tensors.
It does not assert universal successful SVP certificate acquisition.

## Bounded-depth weighted affine hyperplanes

Let O be a DVR with uniformizer pi and residue field of size q. Let
f_i(z)=alpha_i dot z+beta_i, i=1,...,t, be integral affine forms on O^R,
each with primitive coefficient row alpha_i. For positive integer weights
s_i put W=sum_i s_i. Then

    min_z sum_i s_i v(f_i(z)) < W/(q-1) <= W.         (1)

For a finite proof, take T>W/min_i s_i and sample uniformly modulo pi^T.
Primitive affine surjectivity gives Pr[v(f_i)>=a]=q^(-a) for a<=T.
The expected truncated cost is W sum_(a=1)^T q^(-a)<W/(q-1).
Some residue has smaller cost. If any valuation were truncated, that
term alone would exceed W, a contradiction. Thus its valuations are exact
and unchanged by lifting. The large T proves existence; the algorithm
below NEVER enumerates this modulus.

Partition z by r modulo pi and let S(r) be the vanishing forms. The branch
cost is

    sum_(i in S(r)) s_i
       + min_w sum_(i in S(r)) s_i v(f_i(r+pi*w)/pi). (2)

The new forms retain the SAME primitive derivative rows alpha_i. A branch
where all current forms vanish costs at least W, so (1) proves it cannot
attain the optimum. Discard it. Every retained branch drops at least one
distinct form. Recursion consequently has depth at most t, regardless of
weights or near-coincidence of coefficients. It visits q^O(Rt) nodes.
An empty active set ends a branch, whose accumulated cost is exact.

If its successive residues are r_0,...,r_(d-1), the representative
r_0+pi*r_1+...+pi^(d-1)*r_(d-1), padded to precision t, realizes the result.
Each original form becomes a unit after at most t residue decisions, so
its original valuation is at most t-1. This explicitly reconstructs a
witness residue modulo pi^t.

## One catalog for every multiplicity vector

Equivalently enumerate O^R/pi^t O^R and retain only residues for which all
valuations are less than t. Keep their distinct valuation vectors

    V_p subset {0,...,t-1}^t,

and one representative per vector. The proof above gives, for EVERY
positive weight vector s,

    delta_p(s)=min_(v in V_p) s dot v.                (3)

Thus the exact minimum is an acquired concave piecewise-linear function
of multiplicities, with at most t^t catalog entries. Its evaluation has
polynomial bit cost in log(max s_i). Catalog acquisition costs q^O(Rt),
not the stronger unproved t^O(R) bound.

For HOMOGENEOUS initial forms, delta_p=0 when q>=t. All t proper residue
hyperplanes share zero, and their union has size at most
t(q^(R-1)-1)+1<q^R when t<=q. Hence one residue makes every form a unit,
independently of multiplicities. The one-form case is immediate.

## Arbitrary nonfree marked modules

Let L be a full O_E-module of E-rank R with written nonzero E-linear forms
ell_1,...,ell_t. Write I_i=ell_i(L) and

    f_s(x)=product_i ell_i(x)^(s_i).

At a prime p, L_p is free of rank R. A residue basis of L/pL, lifted to
L, is a local basis by Nakayama. Choose an image generator attaining the
local valuation of I_i and divide ell_i by it locally. The normalized
rows are primitive. A uniformizer is any element of p outside p^2.
These data can be obtained by exact ideal membership, residue linear
algebra and integer normal forms, with polynomial written bit cost.
The recursion above then applies; its affine constants grow through at
most t divisions, not a precision depending on numerical multiplicities.

A simpler direct global implementation avoids choosing those generators:
enumerate L/p^t L, which has q^(Rt) elements, and test ell_i(x) in p^a I_i
for a=1,...,t. Keep exactly the residues with all relative valuations <t.
This acquires V_p with no global principalization. Representatives are
actual lattice words; a local optimum is attained by such a representative
because all recorded valuations are strictly below t.

Only primes with norm q<t are needed. The exact value ideal is

    J_s=(product_i I_i^(s_i)) product_(N(p)<t) p^(delta_p(s)).

Local valuation minima and module CRT show that the Gaussian value ideal
of Norm_(E/Q(i))(f_s(x)) is exactly Norm_(E/Q(i))(J_s). A Gaussian module
determinant acquires its generator g_s, up to a unit. Division by g_s is
FULL primitive normalization of the polynomial ray, not coefficient
content or an assumed multicolumn saturation.

Small residue-prime enumeration and finite-field factorization have
polynomial cost in t and the field degree. Representatives and membership
arithmetic have polynomial bit height in the original input and t. The
valuation-search cost is therefore

    t^O(tR) poly([E:Q], original written size, log(max s_i)). (4)

Explicit ideal powers, determinant generators and contracted kernels can
have bit length proportional to numerical K=sum_i s_i. That output cost
is charged separately: (4) does not print an exponentially long divisor
in time polynomial in log K. Binary power representations and the
catalog exponents can be retained until explicit output is needed.

For dyadic cyclotomic E of degree n, an odd residue-prime norm is 1 modulo
2n and therefore at least 2n+1. When t<=2n+1, only the unique dyadic
prime, of norm two, can contribute extra content. Its catalog uses at
most 2^(Rt) residues. Increasing multiplicity introduces no new primes.

In this homogeneous dyadic regime, (1) gives delta_2<K=sum s_i.
The extra absolute ideal norm is 2^(delta_2), so its improvement to an
energy threshold of degree Km is less than 2^(1/m), where n=2m. This
bounds only EXTRA product content, not mixed geometric contraction or
individual image-ideal normalization. Even that factor can matter after
exact energy-grid rounding.

## Optional affine-factor extension

For f_i(x)=ell_i(x)+b_i, use the individual value ideal
A_i=ell_i(L)+(b_i). This is acquired by ideal addition. After local
normalization by a generator of A_i, either its linear part is primitive
or its constant is a unit and its linear coefficients all lie in p.
In the second case the factor is a unit on every local word and can be
removed from the active recursion. In the first case the same affine
lemma applies verbatim. Thus precision t and the weighted catalogs remain
valid for translated factors as well.

The prime cutoff is now q<=t, not q<t: affine residue hyperplanes need
not share zero, and exactly q of them can cover a residue space. For
q>t the union bound gives a word where every normalized factor is a unit.
The value-ideal formula and CRT argument use A_i instead of I_i and
include the primes of norm exactly t. This gives the same complexity
bound. Kernels for these nonhomogeneous products require the separately
priced shared-t contraction; their integer normalization alone does not
justify reusing an unshifted homogeneous Gram.

## High-degree sparse acquisition

Choose at most t distinct factors from a p-column dictionary and allow
multiplicities up to K_max. There are at most
(p+1)^t (K_max+1)^t support/multiplicity choices. The acquired catalogs
normalize each ray. Repeated-type contraction has its separately proved
numerical-degree cost, for example (K+1)^O(tR). For polylogarithmic t,R,
log p and log K_max, these structural costs are quasipolynomial, with all
explicit output bits charged. Tensor degree can therefore be polynomial
or quasipolynomial while the number of DISTINCT factors stays small.

This removes an arithmetic enumeration bottleneck. It does not prove
that a normalized product, sparse mixture or conditioned certificate must
succeed on every lattice threshold. No numerical experiment or frozen
artifact was changed.
