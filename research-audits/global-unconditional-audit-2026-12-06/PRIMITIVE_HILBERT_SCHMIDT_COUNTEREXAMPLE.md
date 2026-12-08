# Exact Hilbert--Schmidt minimization can miss a positive primitive class

This analytic counterexample concerns the ordinary symmetric integer-matrix
relaxation of the primitive-coset problem. For every dyadic degree n>=2 it
gives a FREE marked module of fixed ring rank 48 and a positive call satisfying
even the narrower nuclear promise. Every Hilbert--Schmidt minimizer in the
specified affine parity class is nonsquare. The example does not settle the
corresponding question in ring ranks one or two, nor obstruct preprocessing
that recognizes this particular coefficient construction.

**Review status: FINAL / FROZEN.** Author, root, proof auditor and Socratic
peer completed full saved reviews of this repository copy through (9),
including the original-projector readout in Section 6, all PASS.
No mathematical program, experiment, verifier, build or replay is used.

## 1. A published fixed-dimensional starting lattice

Choose an even unimodular lattice V of ordinary dimension 48, minimum six,
and a vector w in V with (w,w)=8. These inputs exist: Nebe's
[Theorem 3.2](https://arxiv.org/pdf/1312.3780#page=4) constructs the extremal
even unimodular lattice P48m. Her convention for the minimum is the squared
length (x,x), so extremality in dimension 48 means minimum six.
[Elkies's equation (8), page 7](https://people.math.harvard.edu/~elkies/M272.19/nov04.pdf#page=7)
gives the theta series of any such lattice, including a positive coefficient
39,007,332,000 for its norm-eight shell. We use these published mathematical
facts; no source construction or minimum calculation is rerun here.

The vector w is primitive: divisibility by an integer >=2 would give a
nonzero vector of V of norm at most two. Unimodularity therefore supplies
v0 in V with (v0,w) odd. Put

    V0={v in V : (v,w) is even},
    U=V0 union (w/2+v0+V0).                            (1)

This is an odd integral unimodular neighbor. Indeed V0 has index two in V;
the displayed coset has order two modulo V0 and pairs integrally with V0;
its elements have odd norm. Thus adjoining it divides the covolume two of
V0 by two.

For u=w/2+v in the odd coset, both v and v+w are nonzero members of V and

    (u,u)+2=((v,v)+(v+w,v+w))/2 >=6.

Its odd integral norm is consequently at least five. The other coset V0
has minimum at least six. Hence mu(U)>=5. Moreover w belongs to U and is
characteristic: (w,u) is congruent to (u,u) modulo two in both cosets of
(1). It is not in 2U, since w/2 is not in U. Its entire characteristic
class is w+2U, and every member has norm congruent to eight modulo eight:

    (w+2u,w+2u)=8+4((w,u)+(u,u)) =0 mod8.

No member is zero. Thus the characteristic-coset minimum is exactly eight.

## 2. An integral metric change makes the narrower promise hold

Write G0 for an integral unimodular Gram matrix of U, q_0(y)=y^T G0y,
and also w for its integer coordinate column. Define the new integral positive Gram

    H=64G0-(G0w)(G0w)^T,
    q_H(y)=64q_0(y)-(w,y)^2.                            (2)

Cauchy--Schwarz and q_0(w)=8 give H>=56G0. Every characteristic vector
therefore has q_H>=56*8=448, and w attains equality.

For a vector y of q_0(y)=5, characteristicity makes (w,y) odd. The minimum
bound mu(U)>=5 applied to y+w and y-w gives |(w,y)|<=4; these vectors are
nonzero because their norms differ from q_0(w). Thus the odd pairing has
absolute value at most three. In particular the excluded value +/-5 would
make one of y+/-w have norm three. It follows that

    q_0(y)=5  => q_H(y)>=320-9=311;
    q_0(y)>=6 => q_H(y)>=56*6=336.

Consequently

    mu(Z^48,H)>=311,
    min{q_H(y):y in w+2Z^48}=448.                       (3)

No exact value for the first minimum in (3) is needed.

## 3. Every dyadic degree, with fixed ring rank 48

Let n>=2 be a power of two, R=Z[zeta_(2n)], and take L=R^48 with its
coefficient metric: in the ordinary basis write

    x=sum_(j=0)^(n-1) zeta^j x_j,    x_j in Z^48,
    Q(x)=sum_j q_H(x_j).

The signed coefficient shift J is integral, isometric and satisfies
J^n=-I. Put Pi=I-J. Reduction modulo Pi is the coefficient-sum map

    A(x)=sum_j x_j mod2 in F2^48.                       (4)

Choose its nonzero target class a=w mod2. The original minimum is at least
311. A vector of energy at most B=448 has at most one nonzero coefficient
block, since two such blocks cost at least 622. Thus (3) proves that the
minimum in the specified class is exactly B, attained by w in any one
coefficient position.

A nonzero vector of Pi L with one occupied coefficient block has that
coefficient in 2Z^48 and costs at least four times the original minimum.
With at least two occupied blocks it costs at least twice that minimum.
The vector (1-zeta)y, for an original shortest coefficient vector y,
attains the latter bound. Therefore

    min(Pi L)=2mu(L)>=622>B=448,
    mu(L)>=311>2B/3.                                   (5)

This is a promised POSITIVE call even in the narrower nuclear reduction.
Its ring rank is 48 for every n; its ordinary dimension is D=48n.

## 4. A nonsquare matrix lies strictly below every signed square

For a symmetric integer matrix F in original coordinates define

    HS_G(F)=sqrt(tr((GF)^2)),
    N_G(F)=tr|G^(1/2) F G^(1/2)|,

where G is the coefficient-block Gram of Q. Impose the original affine
parity condition A diag(F)=a. Since G0 is unimodular, G0^-1 is integral.
Let F have G0^-1 in one coefficient diagonal block and zero elsewhere.
It is a positive semidefinite integer matrix of rank 48.

The vector diag(G0^-1) is congruent to w modulo two. For completeness,
the characteristic identity G0w=diag(G0) mod2 and the identity
G0 diag(G0^-1)=diag(G0) mod2 imply this statement. The latter follows by
substituting x=G0y into x^T G0^-1 x=diag(G0^-1)^T x mod2. Hence F has
exactly the target parity in (4).

The nonzero eigenvalues of GF, equivalently those of HG0^-1, are 64 with
multiplicity 47 and 56 with multiplicity one. Therefore

    HS_G(F)^2=47*64^2+56^2=195648<448^2=200704,
    N_G(F)=47*64+56=3064.                               (6)

For every signed square +/-xx^T in the same parity class,

    HS_G(+/-xx^T)=Q(x)>=448.                            (7)

The exact minimum of HS_G on the affine symmetric integer lattice exists,
and (6)--(7) show that EVERY minimizer is nonsquare. Thus exact Euclidean
minimization, followed only by signed-square verification, is not a
complete positive primitive decoder. This holds even for a PSD spurious
matrix and even under (5); the nuclear and PSD-TRACE capture theorems are
unaffected. The numerical problem here is easy after recognizing the
fixed coefficient construction, and no complexity lower bound is inferred.

## 5. Primitive parity requires every rational cyclic component

There is also an exact structural fact explaining why one cannot simply
keep a single rational cyclotomic component of the ordinary tensor.
It applies to any projective R-module L with an ordinary integral basis,
not only to the preceding example. On symmetric matrices put

    T(F)=JFJ^T.                                         (8)

This operator has T^n=I. For an integral symmetric F with nonzero primitive
diagonal class, its cyclic minimal polynomial P is a monic integral
divisor of X^n-1. Modulo two it is (X-1)^m, where m=deg P. The diagonal
map obeys diag(T^j F)=J^j diag(F) mod2, so P(T)F=0 gives

    (J-I)^m diag(F)=0 in L/2L.

The module L/2L is free over R/2R=F2[pi]/(pi^n). Nonzero primitive residue
means that at least one of the coordinates of diag(F) is a unit in this
local ring. It can be annihilated by pi^m only if m>=n. Thus

    P=X^n-1,
    dim_Q span{T^jF:0<=j<n}=n.                          (9)

Every rational C_n constituent occurs. In particular, an integral tensor
confined to one proper rational isotypic component has zero primitive
diagonal class. Integral gluing across components is essential here.

Equation (9) alone does not identify the orbit span with the supplied
pure-square span in the prior exact decoder. In (6), the orbit span is
the space of independent scalar multiples of G0^-1 in the n coefficient
blocks. Every nonzero member has rank at least 48, so it contains no
nonzero pure square at all. Its n-dimensional cyclic structure is therefore
insufficient for that decoder.

## 6. Relation to the existing routes

The prior
[nuclear note](PRIMITIVE_NUCLEAR_NORM_CAPTURE.md)
proves a sqrt(3) gap for nonsquares and prices a
positive-only supplier REDUCTION, not integer-point acquisition. The present
counterexample leaves that statement intact and disproves the proposed
replacement by exact HS minimization, even at fixed ring rank and in its
narrower positive band. It does not refute a method returning a sufficiently
rich list, changing the feature lattice or metric, recognizing special
sources, or using another positive-only proposal mechanism.

In fact this particular nonsquare certificate exposes useful original
structure. Put F_j=T^jF and F_star=sum_j F_j. The latter matrix is invertible,
and F_j F_star^-1 are exactly the n coefficient-block projectors. They are
integral, orthogonal for the original metric, and split the ORIGINAL lattice
as a direct sum of ordinary rank-48 pieces. Exact fixed-dimensional lattice
optimization in those pieces recovers an original minimum; at the present
cap, one affine rank-48 solve per relevant block also handles the specified
class. All these operations have polynomial written cost because 48 is fixed.
Thus signed-square-only acceptance is too restrictive even for this control.
A general short-tensor method may use a richer algebra/decomposition readout;
the example supplies no general bound on its projector denominators or glue.

The ring-rank-one and ring-rank-two exact-HS questions remain separate.
The existing
[polynomial decoder for a supplied original quadratic orbit span](PRIMITIVE_ORBIT_SPAN_AND_TENSOR_SEPARATOR.md)
also remains valid; (9) must not be substituted for its pure-square
span hypothesis. No source, theorem or global optimizer is claimed to have
been acquired from this counterexample.

All construction data above have fixed base dimension and are copied over
the n coefficient blocks. Their written sizes and all displayed ordinary
matrix data are polynomial in n. This is an analytic existence/control
family based on the cited published lattice, not a new executed instance.

**Final review record:** author, root, proof auditor and Socratic peer:
full saved repository-copy PASS through (9) and Section 6. Only factual
review status changed after those reviews; the mathematical body is frozen.
