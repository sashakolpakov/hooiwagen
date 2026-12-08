# Finite norm-ray readout from few quadratic equations

The [previous finite-matrix theorem](NORM_MATRIX_RIGIDITY_AND_LINE_READOUT.md)
uses a small dimension h of the surviving Hermitian matrix space. A second
route instead uses a small number k of acquired equations, while allowing
the coefficient vector and surviving matrix space to be large. These are
different sufficient regimes. Neither assumes that the true minimum's
equations have already been acquired.

## The external algorithm used

[Grigoriev--Pasechnik, Theorem 1.2, printed page 3](https://arxiv.org/pdf/cs/0403008)
gives exact component sampling for real sets p(Q(x))=0: Q has k components
of degree at most two, x has N coordinates, and p has degree d. Arithmetic
cost and output degrees are (dN)^O(k). For integer input, intermediate and
output coefficient bits have the same structural factor times the input
bit size. The samples use joint real univariate representations. The PDF's
theorem numbering differs from the experimental HTML's 1.1.

Only this proved sampling theorem and its emptiness consequence are used
below. The paper's separately announced optimization theorem is unnecessary.

## Parameterize rank one before solving equations

Let b(v) in Q(i)^r be the coefficient vector of the relative norm
polynomial, with r=m+1, or of its same-variable power, with r=sm+1.
Suppose k acquired quadratic relations are written as

    b(v)^* C_l b(v)=0,  l=1,...,k,                    (1)

where C_l are Hermitian matrices over Q(i). These can come from the
absolute-norm bank or another sound arithmetic derivation. Change a
transpose/conjugation convention once when constructing C_l if required;
here b is a column and * denotes conjugate transpose.

Nonzero coefficient vectors are considered up to nonzero complex scalar.
Every projective ray lies in one of r charts. In chart j divide by b_j and
set that coordinate equal to 1, with zero imaginary part. The other
coordinates form x in R^N, N=2(r-1). Each equation in (1) becomes a rational
polynomial q_l(x) of degree at most two. Clear denominators and define

    X_j={x:q_1(x)=...=q_k(x)=0}.

Component sampling applies with Q=(q_1,...,q_k) and p(Y)=sum_l Y_l^2.
The charts need not be bounded. The normalization removes the continuous
complex scaling orbit, which would otherwise make every nonempty set
infinite. It also avoids writing r^4 rank-one minor equations.

For r=1, each chart has zero variables and is checked directly. For k=0
and r>1, the locus is the whole projective space and this finite-locus
procedure declines directly. Empty charts are recognized by empty samples.

The same construction permits Gaussian linear equations and holomorphic
quadratic equations in b, with BOTH their real and imaginary parts included.
Each such complex zero equation is preserved by nonzero complex scaling,
and gives at most two real quadratics in a chart. Count those real equations
in k. For example the mixed-product relation A_0*A_m=0 is available in this
form. An arbitrary single real part of a holomorphic equation is not
projectively invariant and cannot be normalized this way on its own.

## Exact finiteness decision using the same sampling primitive

Sampling one point per connected component does not by itself decide
finiteness. The following additional test does, with controlled complexity.
Fix a nonempty chart X_j and let S be its acquired component sample set.
For each real coordinate a, construct a nonzero polynomial H_a in Q[T]
vanishing at the a-th coordinate of every point of S.

One fully rational construction uses a sample representation

    (f,g_0,g_1,...,g_N),  x_a=g_a(theta)/g_0(theta),

with gcd(f,g_0)=1. The resultant

    Res_T(f(T), g_0(T)*Y-g_a(T))

is a nonzero polynomial in Y and vanishes at that sample coordinate.
Take the product over the sample representations, then remove repeated
factors and clear denominators. Extraneous conjugate roots are harmless.
The degree and coefficient bits of H_a are N^O(k) and N^O(k) times the
input bit size, respectively.

Decide whether the following real set is empty:

    q_l(x)=0 for every l,   t*H_a(x_a)=1.              (2)

This is another quadratic-map instance. Its map has k+2 components

    (q_1(x),...,q_k(x), x_a, t),

all of degree at most two in N+1 variables. Its outer polynomial is

    sum_l Y_l^2 + (Y_(k+2)*H_a(Y_(k+1))-1)^2,

of degree at most 2*deg(H_a)+2. Thus (2) is decided in
N^O((k+1)^2) bit operations times a fixed polynomial in the input bit
size. The N coordinates and r charts add only polynomial factors.

If X_j is finite, every point is a connected component, so S already
contains every point. Consequently all tests (2) are empty. Conversely,
if all tests are empty, every coordinate of every point of X_j belongs
to the finite root set of H_a. Their Cartesian product is finite, so X_j
is finite. A nonempty test therefore proves that X_j is infinite. No
complex-dimension proxy, unproved rational-point algorithm, or optimization
oracle is used.

## The acquired finite-ray theorem and exact lattice readout

Given the k rational Hermitian relations (1), one can decide whether their
complex-projective real locus is empty, finite or infinite, and acquire
all its points when finite. The bit cost is

    r^O((k+1)^2) * poly(written coefficient bits).     (3)

For finite charts their original component samples contain all points;
the number of points is r^O(k+1). Deduplicate overlapping chart samples
by exact projective comparison. Every physical ray has a representative
over Q(i) in these charts. Discard sampled rays with nonrational real or
imaginary coordinates; this is finite algebraic-number testing, not the
search for rational points on an infinite variety.

A retained vector gives p(Z) in Q(i)[Z]. For the basic norm bank a
nonconstant physical p has degree m and is proportional to
h_alpha^(m/deg(h_alpha)). For the power bank it has degree sm and the
power is sm/deg(h_alpha), with deg(h_alpha) dividing m. Apply the exact
factor, E-root and norm-pattern checks from
[gcd rigidity](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md).
The constant polynomial gives the infinity line. A physical polynomial
has at most m distinct E-roots, even in the power bank. Exact original
lattice intersection, metric transport and all-child height refresh are
still charged. A line is not itself a short word.

When k is polylogarithmic in conductor degree n and r is at most
quasipolynomial in n, (3) is quasipolynomial, with polynomial dependence
on the input bit size. This does not require h=dim(S) to be small; h can
be as large as r^2-k. If the locus is infinite, this readout declines.
It does not claim that the energy-bounded integral candidate set is
infinite or nonempty.

## Three equations can isolate two rays in arbitrarily many coefficients

Let m>=2 and r=m+1. Let p_0,p_1 be the coefficient columns of Z^m and
(1-Z)^m. They are independent rational vectors and are the norm rays
for the two physical slopes 0 and 1. Put

    B=[p_0,p_1],  L=(B^*B)^(-1) B^*,  C_0=I-BL,
    (u_0,u_1)^T=L b.

Use the following three real quadratic equations:

    b^*C_0 b=0,
    Re(u_0*conjugate(u_1))=0,
    Im(u_0*conjugate(u_1))=0.                          (4)

C_0 is an orthogonal projector. Its equation forces b in im(B).
The other two equations force u_0*conjugate(u_1)=0, hence u_0=0 or
u_1=0. Exactly the two projective rays p_0,p_1 remain. The three
Hermitian matrices are linearly independent: the last two restrict to
independent off-diagonal matrices on im(B), whereas C_0 is supported
on its nonzero orthogonal complement. Therefore their linear matrix
annihilator has dimension r^2-3, while k=3.

The small-h theorem does not give a quasipolynomial bound for that
uncompressed matrix space when m grows linearly with n. The few-equation
theorem does, and elementary projector algebra also solves this example.
There is no common finite slope root of Z^m and (1-Z)^m, so the single
slope-family and linear-coefficient gcd readouts decline. This example
demonstrates a strict difference between the sufficient readout criteria;
it does not assert that the three relations have been acquired universally.

## Scope

This theorem removes a readout restriction. It supplies another explicit
target for acquisition: a few quadratic relations whose projective real
locus is finite. It does not force those relations to satisfy the energy
certificate bound on arbitrary inputs. No benchmark or frozen source was
executed or changed for this derivation, and the general real-algebraic
sampler has not been implemented here.

The Socratic peer independently checked the primary theorem, nonzero
coordinate resultants, finite-set test, bit prices and three-equation
example. The proof uses acquired relations throughout.
