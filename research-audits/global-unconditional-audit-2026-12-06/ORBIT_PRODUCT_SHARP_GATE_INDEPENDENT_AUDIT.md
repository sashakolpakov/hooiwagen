# Independent audit of the orbit-product sharp gate

The general dyadic block orbit-product construction passes independent
derivation, including its exact sharp constant, complete value-ideal
supplier and saturated child orbit. This is an analytic review: no
candidate, norm, field sign, power or experiment was evaluated. A
uniform successful covector selector or bounded-rank recursion theorem
has not been proved.

## Hypotheses and independent covectors

Let E=Q(zeta), F=Q(zeta^h), with h=[E:F] a power of two and F containing
Q(i). Put w=zeta^h and m=[F:Q(i)]. Let L be a full O_E-module of
E-rank r in E^r, supplied in a rational chart, with a positive
E-Hermitian metric H_E in the linear-first convention. The original
integer action J:z->zeta*z must be an acquired lattice automorphism
and isometry. Fractional and nonfree sources are allowed.

Every nonzero F-linear functional on E^r has a unique expression

    ell(z)=Tr_(E/F)(beta*z),

with a nonzero E-linear row beta. Define

    f_ell(z)=product_(j=0)^(h-1) ell(J^j z).

Then f_ell(Jz)=w*f_ell(z). Its h covectors are F-independent: a linear
relation gives Tr((sum_j c_j*zeta^j)*beta*z)=0 for every z. The
nondegenerate trace pairing and a nonzero component of beta imply
sum_j c_j*zeta^j=0; the relative power basis forces every c_j=0.
Thus their hyperplanes are distinct and form one J-orbit. This proof
does not assume that L is a free O_E-module.

## Exact sharp constant in the original real field

At a fixed F-embedding label the h relative embeddings by sigma and
write

    q_sigma=z_sigma^T H_sigma bar(z_sigma),
    h_F=(1/h)*sum_sigma q_sigma,
    a=beta*H_E^(-T)*bar(beta)^T in E^+.

Positivity and beta!=0 make a totally positive. The h relative zeta
values differ by h-th roots of unity. Fourier orthogonality, followed
by the metric dual inequality, gives

    sum_(j=0)^(h-1) |ell(J^j z)|^2
      =h*sum_sigma |beta_sigma*z_sigma|^2
      <=h^2*(max_sigma a_sigma)*h_F.

Arithmetic--geometric mean therefore gives

    |f_ell(z)|^2 <=(h*max_sigma a_sigma)^h*h_F^h.

This is sharp. Concentrate the local vector in a maximizing embedding
and choose its metric-dual direction. Every orbit factor then has the
same modulus, so both inequalities are equalities. The attaining vector
is an ambient geometric vector; no claim that it is a lattice word is
needed.

For each of the m F-places, choose the largest conjugate of a by exact
signs of differences. Let M be the product of the selected conjugates,
represented in the ORIGINAL field E^+. The product of local sharp
constants is h^(hm)*M^h. Exact coefficient zero tests handle ties.
Galois conjugations, polynomially many products and the numerical
exponent h have polynomial bit height in the supplied parameters.
Thus exact real-field signs, including the reviewed Sturm--Tarski
certificates, test this product without a margin promise or radical
compositum. This tests a supplied covector, not its guaranteed acquisition.

Let J_f=<f_ell(L)>_(O_F) be the full value ideal. Its relative ideal
norm to Z[i] has a generator gamma. Source CRT gives the exact
norm-ray divisor gamma, and |gamma|^2=Norm_(F/Q)(J_f). The exact
whole-ball score at cap B is consequently

    rho=B^(hm)*h^(hm)*M^h/Norm_(F/Q)(J_f).

If rho<1, the Gaussian integer-valued normalized outer norm vanishes
on every word of energy at most B, and hence f_ell itself vanishes.
The average of the m local energies is the original q; this accounts
for the displayed exponent by arithmetic--geometric mean. The FULL
product value ideal must not be replaced by a pure-trace value ideal.

## Exact single-ray ideal without a polynomial expansion

For this orbit family there is a stronger arithmetic shortcut. Set
M_beta=beta(L), a full fractional O_E-ideal, and
A_ell=Tr_(E/F)(M_beta)=<ell(L)>_(O_F). Since J permutes L, every
rotated linear form has image ideal A_ell. Local Gauss content gives
the coefficient ideal C_f=A_ell^h, including nonfree sources and
fractional coefficients.

At the dyadic prime write (M_beta)_P=P_E^(qh+r), 0<=r<h. The
relative different is (h), so A_ell=h*P_F^q locally. Define

    g_0=1+w^(-1)*sum_(a=1)^(h-1) zeta^a
       =zeta*(w-1)/(w*(zeta-1)).

Then v_(1-zeta)(g_0)=h-1 and

    Tr_(E/F)(g_0*zeta^j)=h,       0<=j<h.

For j=0 the constant term contributes; for j>0 exactly the term with
exponent a+j=h contributes. All other relative traces are zero.
Thus pi_F^q*g_0 lies in (M_beta)_P and simultaneously attains the
minimum valuation of every rotated linear image. A local preimage
under beta exists by the definition of M_beta. Local-to-global
approximation of source words preserves this valuation statement.
Consequently J_f=A_ell^h at the dyadic prime, at every precision.

There is also a simultaneous attainer at EVERY odd prime, including
small residues. Write conductor(E)=2^a and let q be the residue size
at an odd F-prime Q. Because F contains Q(i), t=v_2(q-1)>=2. The
elementary identity v_2(q^(2^s)-1)=t+s shows that every E-component
over the completed local field F_Q has residue degree

    f=2^max(a-t,0),       f<=h.

In a chosen component B, the element zeta^f has order dividing q-1
and therefore belongs to F_Q: prime-to-residue-characteristic roots
of unity lift uniquely from its residue field. The reduction of
X^f-zeta^f is the minimal polynomial of zeta over F_q. Its derivative
is a unit, so (1,zeta,...,zeta^(f-1)) is an integral basis of the
unramified component and its trace pairing is unimodular.

Work in the COMPLETED semilocal algebra, a product of these components;
the uncompleted localization of O_E itself must not be treated as a
product. Let k be the minimum component valuation of M_beta. Its
trace ideal A_ell is then pi_Q^k. Select a component attaining k and
use the unit trace pairing to choose y in pi_Q^k*O_B satisfying

    Tr_(B/F_Q)(y*zeta^r)=pi_Q^k,       0<=r<f.

Set all other components to zero. For j=r+sf the corresponding full
trace is (zeta^f)^s*pi_Q^k, a unit times pi_Q^k. Thus all h orbit
traces attain their image minimum simultaneously. The chosen element
lies in M_beta, hence has a preimage in the completed source. Source
approximation preserves these finitely many unit conditions and gives
the same value-ideal exponent for actual global words.

Combining the odd and dyadic attainers proves, for EVERY admissible
dyadic h with F containing Q(i), the exact global single-ray identity

    J_f=A_ell^h.

It requires only the linear image ideal and an ideal power. No
divided-power propagation, simplex or coefficient expansion is needed.
All source, covector and output heights remain charged. There is no
restriction h<=conductor(F) for this single ray; all h<=n/2 with
F containing Q(i) are allowed. With the exact sharp gate and implicit
product/readout, acquisition is polynomial in the stated input
parameters and numerical h. Joint mixtures do not inherit this
single-ray identity. The parent independently checked the odd-place
proof, including the completed-algebra qualification.

In this regime rho=[(h*B)^m*M/Norm_(F/Q)(A_ell)]^h. Since every
factor is positive, the sign gate compares the bracket with one; it
need not construct the ideal power or the final scalar power merely
to decide acceptance.

## Generic joint value acquisition and its cost

The restricted source has F-rank R=rh, and f_ell has degree D=h.
The previously reviewed original-generator divided-power supplier
acquires its coefficient ideal C_f, or the joint coefficient module
C of a supplied polynomial bank, retaining fractional denominators.
The total feature count through degree h is

    H=binomial((r+1)*h,h) <=(exp(1)*(r+1))^h.

The HNF ranks, original generator count, source-chart height and written
coefficient/output bits are charged. For fixed r and h=O(log n) this
feature count is polynomial in n; for polylogarithmic r,h it is
quasipolynomial. This is not a claim of cost polynomial in the size of
an arbitrary unexpanded circuit.

At the unique dyadic prime pi of F, select R global original words
forming a local source basis and acquire the degree-h lower Newton
simplex. Its H actual values span a module S with S_pi=V_pi. The
q-ordering denominator exponent is w_2(h)=h-1, because h is a power
of two. If h<=conductor(F), every odd residue size exceeds h. The
coefficient/value sandwich and localization then give the exact global
identity

    V=S+pi^(h-1)*C.

For one f this reads J_f=S_f+pi^(h-1)*C_f. It allows fractional and
nonfree sources and requires no numerical depth loop or prime
factorization. If h>conductor(F), the one-prime identity is not
asserted; additional small odd primes require the general supplier.

This arithmetic is credited to
[divided-power/q-ordering acquisition](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md).
For h=4,r=1, its homogeneous dimensions are 1,4,10,20,35 and its
ordinary lower simplex has 70 points. The exponent is three, not
three times the ramification degree.

## Index-four Fock check and the canonical positive example

For h=4, let A_j be the coefficient column of ell(J^j x) in a
four-variable chart with metric h=x^T H bar(x). Put

    C_ij=A_i^T H^(-T) bar(A_j).

The first Fock norm is perm(C)/24. For an integer s>=1, duplicated
rows and columns of the factor Gram matrix give

    ||f_ell^s||^2_Fock
       =(s!)^4/(4s)! * [Z_0^s Z_1^s Z_2^s Z_3^s]
                           product_i (sum_j C_ij*Z_j)^s.

The factor (s!)^4 counts the repeated column labels. Also
J_(f_ell^s)=J_f^s exactly, by local minimum valuations. Powers are
optional because the exact sharp gate above is already available.
A degree-4s homogeneous polynomial in four variables has O(s^3)
stored coefficients. Straightforward multiplication by the fixed
quartic through power s costs O(s^4) field operations; coefficient
bit growth is an additional charge.

On the canonical free source O_E=O_F^4 with h=sum_j |X_j|^2, take
ell=X_0. The action and product are

    J(X_0,X_1,X_2,X_3)=(wX_3,X_0,X_1,X_2),
    f_ell=w^3*X_0*X_1*X_2*X_3.

The value ideal is O_F and the exact sharp score is (B/4)^(4m).
More strongly, the first Fock norm is 1/24, so cap B=2 already has
the unpowered passing score (2/3)^m. This example requires neither
power amplification nor a sharp optimization oracle. It goes beyond
the index-two quadratic/full-positive-quartic threshold on the same
canonical source, while proving no uniform arbitrary-input selector.

## Saturated readout and the remaining constructive requirement

Whenever a sharp or Fock score passes, intersect the h known
hyperplanes with the original integer lattice using their rational
equations and integer kernel acquisition. Each intersection is saturated
and has F-rank rh-1. The original J transports these children by
integral isometries; one distinct child problem suffices, with explicit
transport and restricted-action certificates for the other children.

This is a rank cut, not a completed minimum computation. Already for
h=4,r=1 the child is an F-rank-three module, not a unary ideal. A
unary determinant/orbit bound cannot be applied to it. Its exact
readout and any further recursion must be acquired and charged.
Successive field restrictions can increase the module rank through
r->rh-1; the construction has not proved a bounded-rank progress
invariant. Covector selection, capture on arbitrary inputs, and useful
recursive readout remain distinct requirements. No experiment or
original-input minimum is claimed by this audit.

## Scoped unary determinant threshold

Assume r=1, write the source as I, and put n=[E:Q],
N_c=Norm_(E^+/Q)c, N_I=Norm_(E/Q)I and
Delta=det(G)^(1/n), so Delta^(n/2)=N_c*N_I.

At the dyadic prime, the relative different formula gives, for every
integer t including fractional ideal exponents,

    Tr_(E/F)(P_E^t)=P_F^(v_F(h)+floor(t/h)).

At odd primes the trace ideal has the minimum component valuation,
bounded above by the weighted average. Thus for A_ell=Tr(beta*I),

    Norm(A_ell)<=h^(n/h)*Norm_E(beta*I)^(1/h).

Using the proved J_f=A_ell^h for every admissible h,

    Norm(J_f)<=h^n*Norm_E(beta*I).

The maximum in each relative embedding group is at least its geometric
mean. Hence the sharp-constant product is at least
h^(n/2)*Norm_E(beta)/N_c. Combining these inequalities yields

    rho >=(B/(h*Delta))^(n/2).

A strict gate in this unary family therefore requires B<h*Delta.
This bound concerns one orbit product and its pure powers with a
whole-ball norm-ray certificate. It does not rule out joint mixtures,
conditioned domains, other observables or other uses of the acquired
child modules, and does not retract the canonical passing example.

The complete revised saved text of
[EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE](EXACT_FOUR_BLOCK_ORBIT_PRODUCT_GATE.md)
passes independent review, including the exact single-ray ideal,
simplified gate, polynomial cost, optional Fock costs, joint-bank
scope and rank-recursion qualification. The complete saved text of
[the small-trace-block comparison](SMALL_TRACE_BLOCK_FOLDING_AND_DETERMINANT_BOUND.md)
also passes review; its separate pure-trace inequalities do not apply
to arbitrary orbit-product mixtures.

Final full-text review of the subsequent ALL-h revision also passes.
In particular, the completed odd-local proof, f dividing h, integral
trace-pairing basis, polynomial implicit-product cost and all-h unary
inequality are verified. The separate joint-bank supplier correctly
retains its h<=conductor(F) restriction. No numerical evaluation was
performed for this final saved-text review.
