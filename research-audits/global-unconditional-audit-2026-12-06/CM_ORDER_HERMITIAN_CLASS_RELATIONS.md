# Supplied Hermitian relations over an arbitrary CM order

For every acquired CM order, supplied invertible norm-compatible
Hermitian ideals admit quantum-polynomial relation computation with a
fixed polynomial exponent in the written input. Actual cubic
codifferent-compatible models can be compared by a deterministic
prescribed-generator test. Their determinant-twisted projective ratios
have explicit order-two witnesses, giving a complete linear parity-mask
class operation for supplied charges and targets.

These operations do not acquire a short reference model, a conic point,
or a higher-cap square supplier. Unrestricted minimum optimization
remains open.

The author, root, proof auditor and Socratic peer completed full saved
working-proof and final repository-copy reviews through (8), including
the projective correction and parity-mask corollary: all PASS. The
mathematical body is frozen.
No mathematical program, experiment, verifier, build or import was run.

## 1. The positive operation and its scope

Let O be a supplied CM order of absolute rank N, with its positive
involution, and write E=Q O. Give
invertible fractional O-ideals J_i and supplied totally positive
w_i in E^+ with

    J_i bar(J_i)=w_i O.                                    (1)

There is a bounded-error quantum algorithm, polynomial in the written
input and log inverse failure probability, which computes the full
integer relation lattice of their Hermitian classes:

    {a in Z^h : tensor_i (J_i,w_i)^a_i is isometric to (O,1)}. (2)

The metric convention is Tr_(E/Q)(x bar(y)/w_i), with the unscaled
absolute trace. The output concerns supplied HERMITIAN classes, not
arbitrary ordinary ideal classes. In particular no unit-signature theorem,
ordinary class-group oracle, compact S-unit theorem, or principalization
of the different is assumed.

This extends the repository's [discrete Gram-state proof](../../DYADIC_WITTPIC_CLASS_STATES.md). The substantive
checks are uniform reduced height for general O, regular first tuple
entries, and a common root-of-unity register for a possibly disconnected
order. The Gaussian/coherent preparation and finite-abelian-group proof
are used exactly with these replacements; Section 3 records them.

The primary arithmetic is [Lenstra--Silverberg, Theorems 1.3, 1.6 and
13.1, Propositions 5.5 and 14.4, and Section 12](https://arxiv.org/pdf/1706.07373).
Their Proposition 5.5 explicitly bounds
all reduced presentations by a polynomial in the written order, uniformly
over its invertible Hermitian classes. This is stronger than merely a
polynomial bound in an expanded ideal power.

## 2. Exact comparison inside the codifferent torsor

The newly acquired cubic lattice has an invertible ideal I and a supplied
positive alpha with

    alpha I bar(I)=O^vee,                                  (3)

where O^vee is the RELATIVE E/K trace dual. This is not (1).
Gorensteinness makes O^vee invertible; it need not provide a global
principal generator or a preferred norm-compatible identity object.

Nevertheless two acquired compatible objects (I_1,alpha_1) and
(I_2,alpha_2) over the SAME actual O can be compared directly. Set

    J=I_1 I_2^(-1),       w=alpha_2/alpha_1.

Then cancellation of the same invertible codifferent gives

    J bar(J)=w O.                                         (4)

Lenstra--Silverberg therefore decides in deterministic polynomial written
time whether there is a scalar a with J=aO and a bar(a)=w. Such an a
is exactly an O-linear isometry I_2 -> I_1. Conversely an isometry is
scalar multiplication because both rational modules have E-rank one,
and nondegeneracy of the relative trace recovers the displayed norm.
The algorithm supplies the scalar when it exists and charges failures.

A supplied reference object thus turns any list of compatible objects
into norm-compatible ratios for (2). The original cubic I itself can be
used as this reference for comparing later supplied objects. This does
not furnish a known short reference model or generate candidate objects.

There is a stronger explicit correction for EVERY projective source in
the [published cubic normalization](CUBIC_SELFDUAL_INVERTIBLE_NORMALIZATION.md).
Here K is the dyadic base, R=O_K,
det_R L=D omega, and d=H_det(omega,omega)>0, with the convention

    d D bar(D)=R.

Let I=Ihat be its acquired cubic ideal. In its chart the determinant
pairing is Tr_(E/K)(delta xy), and the corrected Hermitian coefficient
is alpha=2 beta. Selfduality for both pairings, with the determinant
pairing valued in D^2, and invertibility give

    2 delta I^2=D^2 O^vee,     alpha I bar(I)=O^vee.

Set J=D^(-1)I and alpha_0=alpha/d. These are acquired by ordinary
fractional-ideal arithmetic; no generator of D is chosen. Then

    alpha_0 J bar(J)=O^vee,
    J^2=c O^vee,    c=1/(2 delta),
    c bar(c)=alpha_0^(-2).                                (5)

For the last identity, the projective real structure tau=Gamma^2 kappa
satisfies tau^2=d^(-2), tau I=bar(D)^2 I. Hence tau'=d tau is an
antiunitary involution preserving D^(-1)I, because
d bar(D)^(-1)bar(D)^2 I=d bar(D)I=D^(-1)I. In the E-chart write
tau'(x)=u bar(x). Then u bar(u)=1, u bar(J)=J, and c=u/alpha_0.
Equivalently delta=beta bar(u_0), u_0 bar(u_0)=d^(-2), for tau's
unscaled phase u_0; these equations give c=d^2 u_0/alpha directly.

Equation (5) supplies an explicit generator of the CORRECTED tensor
square J^2(O^vee)^(-1). It supplies neither a short element nor a
generator of O^vee. The determinant twist changes the original module;
no short original anchor or untwisted conic point follows automatically.
All scalar/ideal bit costs are polynomial in the acquired source.

Now take any two such twisted compatible models over the SAME actual O,
denoted (J_i,alpha_i,c_i), with J_i^2=c_i O^vee and
c_i bar(c_i)=alpha_i^(-2). Their Hermitian ratio satisfies

    V=J_1 J_2^(-1),    w=alpha_2/alpha_1,
    V bar(V)=wO,    V^2=aO,
    a=c_1/c_2,       a bar(a)=w^2.                       (5a)

Thus its Witt--Picard class has exponent at most TWO, with an explicit
identity witness for its square. This applies to determinant-twisted
projective sources, not only to free oriented inputs.

Consequently there is a complete quantum-polynomial PARITY-MASK class
operation for supplied charges of this kind. Include the similarly
equipped target as one further generator in (2). Since twice every
coordinate is a relation, reduction of the computed relation lattice
modulo two gives the exact kernel in F_2^(h+1). Impose target coordinate
one and any supplied F_2-linear parity constraints or fixed bits, and
solve the resulting linear system. This produces every allowed class
solution as an affine F_2-space, or certifies none. A chosen mask is
verified and its scalar isometry obtained by LS. The relation space is
a compact output; exponentially many masks are not explicitly listed.
All supplied charges, target, failures and verification costs are
included. Nonlinear constraints or general bounded integer windows are
not converted into this parity problem, and no candidate family or
cheap short-reference model is acquired by this operation.

## 3. Uniform reduced presentations and coordinates

Use LS's invertible O-lattices with the absolute trace convention.
For every reduced representative, Proposition 5.5 gives

    2^(1-i) <= ||b_i^*||^2 <= 2^(N-i)|disc O|,
    |<b_i,b_j>| <= 2^(N-1)|disc O|,
    |action coefficients| <= (3 sqrt(2))^(N-1)|disc O|.     (6)

Thus a common polynomial P_0 bounds the bit sizes of every reduced
representative and the inverse of its Gram, independently of the
controlled tensor exponent. LS Theorem 13.1 supplies multiplication
and binary powering with this reduction after every multiplication.
Negative exponents use the inverse Hermitian class. All intermediate
algorithms are made reversible by retaining and then erasing their
deterministic work.

An abstract representative can be put in an E-ideal chart in polynomial
time. A regular cyclic vector is found on the rational curve
b_1+t b_2+...+t^(N-1)b_N. In each field factor at least one coordinate
polynomial is nonzero, and its degree is at most N-1. At most
N(N-1) integer choices fail to be regular. Test a bounded grid using
the rank of the action map O_Q -> L_Q. The chosen vector and resulting
rational chart have polynomial written height. Recover its positive
metric coefficient by the inverse trace matrix. No short vector is used.

For any tuple x, recover its full O-valued Hermitian Gram

    H_ij=bar(x_i)x_j/w

from its ordinary pairings against a fixed basis of O, again using the
nondegenerate trace matrix. Using the full algebraic Gram retains the
marking; an ordinary trace Gram alone would not.

## 4. Compact phases and regular generating tuples

LS Proposition 14.4 gives deterministic polynomial-time generators and
defining relations for mu(O), for ANY supplied order O. Smith reduction
therefore supplies a fixed injective presentation

    product_(j=1)^r Z/m_j Z -> mu(O),
    (a_j) -> product epsilon_j^a_j.

There are polynomially many generators, their written coordinates and
the log m_j have polynomial total length. In particular this step does
not enumerate mu(O), which can have exponentially many elements when
the number of field factors grows. Every root has trace norm N; the
fixed reduced O-basis and its inverse Gram therefore bound every root's
coordinate height polynomially. Binary group multiplication, powers,
inversion and exact equality all have polynomial written cost, uniformly
over the entire group.

Given epsilon in mu(O), standard finite-abelian quantum discrete
logarithm recovers its UNIQUE Smith coordinate. Test the proposed
coordinate by exact multiplication, amplify to failure probability
delta uniformly for every input, and bound the number of attempts in
advance. All failed attempts and the rare no-success branch are charged.
Replace the bounded computation by a reversible unitary, copy its
unique verified coordinate to a fresh register, and uncompute. Keeping
epsilon and the class control throughout, this differs from clean
coordinate evaluation by O(sqrt(delta)) in vector norm. The bound is
uniform on superpositions: different retained inputs occupy orthogonal
subspaces. Exact group evaluation clears epsilon after its coordinate
is known. This is the ordinary generalized Shor discrete-log interface;
no unpriced continuous group or arbitrary-class oracle enters.

The common uniform register on product Z/m_j is prepared and unprepared
using polynomially many positive-amplitude conditional rotations to the
requested precision. Each cyclic factor uses log m_j bits and exact
interval counts; its size need not be a power of two. Charge both its
synthesis error and O(sqrt(delta)) inside the class-oracle error budget.
With a polynomial number Q of outer queries, take each clean-computation
error and each synthesis error below eta/(10Q), for the chosen overall
error eta. The required log(1/delta) and precision are polynomial in the
written input and log(1/eta). A verified coordinate is exact; unsuccessful
branches contribute only the bounded error just described.

Call x=(x_1,...,x_t) good when x_1 is REGULAR in E and sum O x_i=J.
Both conditions are tested exactly by ranks and integer HNF. At a
common Gaussian width s far above all bounds in (6), the probability
that x_1 vanishes in any one field factor is O(2^(-kappa')): choose a
basis vector with nonzero projection there, condition on the other
integer coordinates, and at most one coefficient can make that
projection zero. The one-dimensional conditional Gaussian has maximum
atom O(2^(-kappa')). A union bound over at most N factors suffices.

For every maximal ideal p of O, a reduced basis vector outside pJ
exists, and pJ and its translate by that vector are disjoint. The same
basis-line estimate as in the dyadic proof gives

    Pr[x in pJ] <= 3/5.

This argument needs neither maximality of O nor ideal factorization.
For regular x_1 of physical length at most T, the integral invertible
ideal x_1 J^(-1) has index at most T^N: its squared norm equals the
absolute norm of x_1 bar(x_1)/w, and AM--GM applies to its N positive
embeddings. An index of that size has at most N log_2 T distinct
maximal-ideal divisors. Consequently

    Pr[tuple not good] <= O(N 2^(-kappa')) + Pr[||x_1||>T]
                         + N log_2 T (3/5)^(t-1).          (7)

Choose the same s,T,t and coefficient cutoff for every reduced control
as in the [dyadic class-state proof](../../DYADIC_WITTPIC_CLASS_STATES.md), replacing n by N and increasing
kappa' for the at-most-N component-zero events. All register widths are
polynomial in the written order, input and requested accuracy.

## 5. LS erasure, invariant class states and relation recovery

For a good tuple set c_i=H_1i/H_11. Since x_1 is regular, H_11 is
invertible in E and c_i=x_i/x_1. The fractional O-module
C=sum O c_i is x_1^(-1)J, hence invertible. Thus J C^(-1) is principal
and has prescribed positive generator norm w H_11. LS finds one such
generator z. Every tuple with the same full Gram is exactly

    (epsilon z c_i)_i,          epsilon in mu(O).           (8)

Indeed equality of the norm gives a unitary ratio, and equality of the
generated ideals makes it an O-unit. Each component is an algebraic
integer all of whose conjugates have modulus one, hence a root of
unity. Conversely every epsilon gives the same Gram and physical
weights. The tuple can therefore be erased reversibly into its full
Gram plus its unique Smith phase coordinate. For each fixed Gram that register
is exactly the same uniform positive state, independently of which
deterministic LS generator was chosen; erase it using Section 4.

The common wide Gaussian and intrinsic physical cutoff are transported
by marked isometries. Accordingly the remaining pure Gram state is
determined by the Hermitian class alone, and different classes have
disjoint support. Goodness/cutoff failures are retained in a distinct
flag and charged in vector norm; there is no postselection. The common
coherent Gaussian construction, positive conditional phases, small-mass
cutoffs and hybrid error estimates are exactly those proved in the
dyadic prior. Equation (6) supplies every uniform bound it requires.

LS's finiteness of WPic(O) and the uniform reduced-description bound
give an exponential order bound of polynomial bit length. Standard
period finding, verified candidate orders using LS isometry tests,
and finite abelian Fourier sampling recover the relation lattice (2).
The same polynomial-number-of-calls amplification as in the prior
charges every failed query and every approximate preparation. Fixed
polynomial exponents are in the ORIGINAL written input and accuracy
bits; no expanded ideal powers, unpriced ordinary class group, or
numerical discriminant-sized loop occurs. The group algorithms are the
standard [quantum order-finding](https://doi.org/10.1137/S0097539795293172)
and [finite abelian hidden-subgroup methods](https://arxiv.org/abs/quant-ph/9903071),
with the clean phase-coordinate interface specified in Section 4.

## 6. What this adds to the cubic normalization

The published normalized cubic supplies precisely the actual order O,
its invertible compatible ideal (I,alpha), and all written algebra needed
for (3)--(5). Thus every later
supplied compatible candidate can be compared in deterministic
polynomial time, and supplied unitary quotient charges have a priced
quantum relation algorithm. This removes a previously unverified
general-CM arithmetic interface; it does not use the dyadic Weber
identification of Hermitian and ordinary classes.

The exponent-two corollary prices the stated unconstrained/linearly
pinned binary masks. It does NOT select a general bounded box of
valuation exponents merely from its relation lattice, supply a reference
with a short vector, list
positive codifferent values of bounded trace, or acquire a conic point.
Those operations require their own construction. In particular no
higher-cap cubic square supplier or unconditional global QP optimizer
is claimed here.

Primary/prior credit: the algorithm is an explicit general-order
extension of the repository's discrete Gram-state proof, using the
general CM-order arithmetic and uniform bounds of Lenstra--Silverberg.
It is not a claim of priority over the broader announced S-unit outputs;
the [prior-art and proof-status distinctions](../../WITTPIC_CLASS_STATE_PRIOR_ART.md) remain.

Author, root, proof auditor and Socratic peer final repository-copy
readbacks through (8), links and scope: all PASS. Only this factual
review record changed after the final mathematical reviews.
