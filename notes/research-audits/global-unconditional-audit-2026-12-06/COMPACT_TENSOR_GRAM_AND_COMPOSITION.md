# Compact high-degree tensor certificates

Degree lower bounds do not bound circuit size. Certificate tensoring
remains a route within the existing hierarchy. The operations below have
exact compressed verification; uniform successful acquisition is not
proved. The starting symmetric tensor construction is already in
[TENSOR_CERTIFICATE_ROUTE](../../TENSOR_CERTIFICATE_ROUTE.md).

## Small dual Gram and signed corrections

Let q=x^T G x and let H_k be its symmetric tensor Gram. For products
P=prod_a ell_a and Q=prod_b f_b of k linear covectors,

    <P,Q>_* = c_P^T H_k^-1 c_Q
            = permanent([ell_a^T G^-1 f_b])/k!.

This follows by pairing averaged symmetric tensors. For G=I and P=xy
the answer is 1/2, not 1. With left/right distinct factor multiplicities
alpha,beta and pair Gram C_ij, equivalently

    <P,Q>_* = (prod_j beta_j!)/k!
       * [z^beta] prod_i (sum_j C_ij z_j)^alpha_i.

Truncation at beta uses prod_j(beta_j+1) states. Iterating k linear
factors costs O(k t prod_j(beta_j+1)) rational operations. Choose the
better orientation by symmetry. With pairing common-denominator height
h, output bits are O(k(h+log(k+t+1))). Polynomial degree k and polylog
factor-type count t therefore permit quasipolynomial verification.

For a portfolio with coefficient columns C, compute its small rational
Gram K=C^T H_k^-1 C=V D V^T, where D is positive diagonal on its rank.
For ANY rational symmetric R,

    H_k+C R C^T >=0 iff D^-1+V^T R V >=0.

Whiten H_k and factor H_k^-1/2 C=Q D^1/2 V^T with orthonormal Q to
prove this; the rational verifier needs no square roots. Empty rank is
immediate. For positive weights a_i this specializes to
diag(1/a_i)-K>=0 for H_k-sum_i a_i c_i c_i^T>=0; delete zero weights.
Oddness of every product on the SAME coset proves q^k>=sum_i a_i there.

A local Veronese-null matrix Z on monomials in t covectors is checked
by collecting m_k(u)^T Z m_k(u) in t formal variables. Its cost is
(2k+1)^{O(t)}. Such signed Z blocks can be included in R. Many local
blocks may collectively span all input directions. Charge their total
column count and coefficient bits, not only each local type count.
Weights and correction entries then enter a small rational LMI. A
search still needs separately priced accuracy, conditioning, and a
successful portfolio; no uniform acquisition theorem follows.

## Constant-size correction circuit

The [triangle audit](TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE.md) independently
checks a strict cone separation. Put q=(x+y+z)^2+x^2+y^2+z^2,
d=(x^2,y^2,z^2), o=(yz,xz,xy), sd=sum d and so=sum o. Then

    q^2-(10/3) sum_i o_i^2
      = (1/27) [
          32 sum_(i<j) ((d_i-d_j)-(5/8)(o_i-o_j))^2
          +(3/2) sum_(i<j) (o_i-o_j)^2
          +44(sd+2so)^2+6so^2 ].

On coordinate-odd inputs this gives q>=sqrt(10)>3, the coordinate
quadratic-floor optimum. Every fixed-H_k mixture of coordinate products
is capped at 3: the complex vector (1,omega,omega^2) has product moduli
one and Hermitian q-energy 3. Thus the correction freedom matters.
However q is 4 mod8, so the old bound already rounds to4. Full odd
covectors also include x+y+z and close it directly. This is an unrounded
cone separation, not new unrestricted lattice coverage. Its correction
is eight square gates, with no growing dense Gram.

## Compact same-variable composition

Supply nonnegative quadratic forms q_i and q_0=q-sum_i q_i, rational
a_i>0, integers k_i>=1, and verified certificates
A_i=q_i^(k_i)-a_i^(k_i)>=0 from the original constraints on x. Put

    R_i=sum_(j=0)^(k_i-1) q_i^(k_i-1-j) a_i^j,
    D=prod_i R_i, D0=prod_i a_i^(k_i-1), A=sum_i a_i.

The exact identity

    P=q_0 D+sum_i A_i prod_(j!=i) R_j=(q-A)D

has nonnegative certified right-hand constituents. Every R_i is SOS;
D-D0 is SOS by telescoping one factor at a time. For B<A,

    -1=[P+(B-q)D]/[(A-B)D0]+(D-D0)/D0.

This is a global refutation on the SAME x. Multiplication by the other
R_j preserves the local quadratic module or preordering. SOS products
remain product gates in a proof DAG; their expanded square lists are
not required. Prefix/suffix products share subexpressions.

Geometric sums have positive doubling recurrences

    R_(2k)(q,a)=(q^k+a^k)R_k(q,a),
    R_(2k+1)(q,a)=q R_(2k)(q,a)+a^(2k).

Repeated squaring uses O(log(k+1)) gates. If k is huge, retain the
normalization as the positive circuit
(A-B)^(-1) prod_i(a_i^(-1))^(k_i-1), using rational base inverses;
materializing it can require exponentially many coefficient bits.
The displayed identities give a local derivation verifier. Arbitrary
unstructured circuit identities would need a separately priced identity
test. This distinction separates circuit verification from large exact
rational evaluation.

Powering a known bound alone does not improve it. A useful local A_i,
correction or decomposition must add information. The input-derived
[global norm kernel](GLOBAL_NORM_TENSOR_KERNEL.md) supplies one concrete
family of high-degree arithmetic polynomials with priced contraction.

The [frozen implementation](compact-tensor-certificates/README.md) realizes
the repeated-factor kernel and positive-weight verifier. All 25 prescribed
controls passed, including independent ordered-tensor checks and a
degree 1024 calculation without materializing its symmetric space. These
are supplied-certificate verification controls; they do not demonstrate
uniform certificate acquisition or exact-SVP coverage.
