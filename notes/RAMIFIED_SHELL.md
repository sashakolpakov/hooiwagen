# Exact search in a certified ramified coordinate ball

This is an exact deterministic algorithm for a certified subclass. It accepts
an arbitrary integral cyclotomic action in the supplied integer basis, including
nonfree modules. Its conditioning hypothesis is not universal; the final
section proves an intrinsic obstruction to making it universal by a change of
integer basis.

## Input and notation

Let \(n\geq 2\) be a power of two, let \(D=rn\), and suppose

\[
J\in M_D(\mathbb Z),\qquad J^n=-I,
\qquad G=G^T\in M_D(\mathbb Z),\qquad G\succ0,
\qquad J^TGJ=G.
\]

Thus \(L=\mathbb Z^D\), with \(\zeta\) acting as \(J\), is a torsion-free
rank-\(r\) module over \(R_n=\mathbb Z[\zeta_{2n}]\). No free \(R_n\)-basis is
assumed. Write

\[
\Pi=I-J,\qquad P=I+J,\qquad S=I-J^2=P\Pi,
\qquad Q=P^{-T}GP^{-1}.
\]

The additional input is a pair of rational numbers \(0<a\leq b\) for which

\[
aI\preceq Q\preceq bI,\qquad \kappa=b/a.                 \tag{1}
\]

Both inequalities can be checked exactly by rational positive-semidefinite
elimination, including singular endpoints. In particular, (1) is a verifiable
input condition, not an optimization oracle. \(Q\) may be rational even though
\(G\) is integral. The identity

\[
q_Q(Px)=q_G(x)                                             \tag{2}
\]

is exact. The proof never assumes that \(J\) is orthogonal for the ordinary
coefficient norm.

## The two elementary binary image codes

Geometric sums give

\[
2P^{-1}=\sum_{j=0}^{n-1}(-J)^j\in M_D(\mathbb Z),
\qquad
2S^{-1}=\sum_{j=0}^{n/2-1}J^{2j}\in M_D(\mathbb Z).        \tag{3}
\]

Indeed, multiplication by \(P\), respectively \(S\), telescopes to \(2I\).
Consequently

\[
2\mathbb Z^D\subseteq P\mathbb Z^D\subseteq\mathbb Z^D,
\qquad
2\mathbb Z^D\subseteq S\mathbb Z^D\subseteq\mathbb Z^D.   \tag{4}
\]

Since \(X^n+1\) is irreducible over \(\mathbb Q\), the characteristic
polynomial of \(J\) is \((X^n+1)^r\). Hence

\[
\det P=2^r,\qquad \det S=4^r,
\qquad
\mathbb Z^D/P\mathbb Z^D\simeq\mathbb F_2^r,
\qquad
\mathbb Z^D/S\mathbb Z^D\simeq\mathbb F_2^{2r}.           \tag{5}
\]

The index computations and (4) prove the quotient assertions without a choice
of module generators. Equivalently, if \(H_P\), respectively \(H_S\), is a
full-row-rank parity-check matrix for the column space of \(P\bmod2\),
respectively \(S\bmod2\), then

\[
y\in P\mathbb Z^D\iff H_Py=0,
\qquad
y\in S\mathbb Z^D\iff H_Sy=0,                             \tag{6}
\]

where the right-hand equalities are over \(\mathbb F_2\). The matrices have
\(r\) and \(2r\) rows. They are computed by binary Gaussian elimination.

For any full-row-rank binary matrix with \(k\) rows, choose \(k\) linearly
independent coordinate columns. Every syndrome is represented by a vector in
\(\{0,1\}^D\) supported on these columns, and therefore has a representative
of squared ordinary norm at most \(k\). This is constructive binary linear
algebra; no syndrome-weight minimization is being assumed.

## Exact global SVP

**Theorem 1.** Under (1), an exact shortest nonzero vector of \(L\) is found by
enumerating

\[
\left\{y\in\mathbb Z^D:
0<\|y\|^2\leq \lfloor4\kappa\rfloor,
\quad H_Py=0\right\},                                    \tag{7}
\]

minimizing \(q_Q(y)\), and returning \(x=P^{-1}y\).

**Proof.** By (3), every \(2e_i\) belongs to \(P\mathbb Z^D\), is nonzero,
and has \(q_Q(2e_i)\leq4b\). Thus the exact minimum is at most \(4b\).
Every vector with squared coefficient norm greater than \(4b/a\) has
\(q_Q(y)>4b\) and cannot improve this witness. Membership and recovery are
exact by (2), (3), and (6). The finite set in (7) contains a witness, so
minimizing it also proves existence of a global minimizer. \(\square\)

The implementation may improve the witness using a zero syndrome coordinate
column or two equal syndrome columns. This only decreases the required ball;
it is not an assumption in the theorem.

## Exact optimization in any nonzero primitive class

Let

\[
C=\delta+\Pi\mathbb Z^D,
\qquad \delta\in\mathbb Z^D\setminus\Pi\mathbb Z^D.
\]

The hypothesis on \(\delta\) makes \(C\) a nonzero class of the canonical
quotient \(L/\Pi L\simeq\mathbb F_2^r\). A given nonzero class is intended;
one need not combine the \(2^r-1\) classes.

**Theorem 2.** Under (1), an exact minimum of \(q_G\) on \(C\) is found by
enumerating

\[
\left\{y\in\mathbb Z^D:
\|y\|^2\leq\lfloor2r\kappa\rfloor,
\quad H_Sy=H_SP\delta\right\},                            \tag{8}
\]

minimizing \(q_Q(y)\), and returning \(x=P^{-1}y\).

**Proof.** Commutativity gives the exact affine image identity

\[
PC=P\delta+S\mathbb Z^D.                                  \tag{9}
\]

By (5) and the binary construction above, its syndrome has a representative
\(w\in\{0,1\}^D\) with \(\|w\|^2\leq2r\). It satisfies
\(w=P\delta+Sz=P(\delta+\Pi z)\) for an integer \(z\). Thus
\(P^{-1}w\in C\), and \(w\ne0\) because \(C\) does not contain zero. It gives

\[
\min_{x\in C}q_G(x)\leq q_Q(w)\leq2rb.
\]

Any \(y\) of squared norm greater than \(2rb/a\) has strictly greater energy.
Equations (6) and (9) characterize exactly the candidates in (8). In
particular, their membership already implies \(P^{-1}y\in C\); no extra
integrality or closest-vector assumption is needed. \(\square\)

This theorem does not require a strict kernel gap. When that promise is
available, it solves the promised primitive problem as a special case. A
threshold decision is obtained by comparing the returned exact minimum with
the given threshold.

## Explicit enumeration and bit cost

For an integer vector,

\[
\|y\|_1\leq\|y\|^2.
\]

Thus every integer vector in a ball of squared radius \(R\geq0\) can be
described by a word of at most \(\lfloor R\rfloor\) signed coordinate unit
increments. In particular, the number of vectors in the ball is at most

\[
\sum_{j=0}^{\lfloor R\rfloor}(2D)^j
\leq(2D)^{\lfloor R\rfloor+1}.                            \tag{10}
\]

One need not generate duplicate words. Recursively choose increasing support
coordinates, a positive integer magnitude at each chosen coordinate, and its
sign, subtracting the magnitude squared from the remaining integer radius.
This generates every point exactly once, including boundary points. Its
prefixes are themselves ball points, so polynomial work per generated point
suffices.

All matrix inversions, positive-semidefinite certificates, syndrome
computations, energy comparisons, and original-basis recovery use exact
rational or integer arithmetic of polynomial bit length in the input and
enumerated coordinate bit lengths. Consequently the running times are

\[
(2D)^{\lfloor4\kappa\rfloor+1}\operatorname{poly}(\text{input bits})
\quad\text{and}\quad
(2D)^{\lfloor2r\kappa\rfloor+1}\operatorname{poly}(\text{input bits}),
                                                               \tag{11}
\]

for global and primitive search, respectively. For fixed \(r\), a
polylogarithmic bound on \(\kappa\) in the full input length gives
quasipolynomial time. Constant \(r,\kappa\) gives polynomial time. No quantum
subroutine is required for this subclass.

The implemented radius is the sharper

\[
R=\left\lfloor q_Q(w)/a\right\rfloor
\]

for its actual feasible witness. Explicit radius and candidate caps may
return `RESOURCE_LIMIT`. A rejected spectral certificate and a resource
limit are not negative SVP or primitive-decision answers. An uncapped
completed search returns an exact minimum and replays its energy and coset
membership in the original basis.

## An unbounded-degree genuinely nonfree family

Use the certified degree-32 example in
[NONFREE_RECOVERY.md](NONFREE_RECOVERY.md):

\[
R_0=\mathbb Z[\zeta_{64}],\qquad
I=\mathfrak p_{94}/\mathfrak p_{154},\qquad
\mathfrak p_t=(193,\zeta_{64}-t).
\]

It has ordinary ideal class order 17, \(I\bar I=R_0\), and an explicit
integral Gram matrix \(G_0\succ0\) for normalized canonical trace, with an
integral action \(J_0\). These are fixed data, not part of a growing
precomputation or an unknown isometry oracle.

For any power of two \(d\), put

\[
R_d=\mathbb Z[\xi],\qquad \operatorname{ord}(\xi)=64d,
\qquad \zeta_{64}=\xi^d,\qquad I_d=IR_d.
\]

In the actual induced integer basis

\[
I_d=\bigoplus_{j=0}^{d-1}\xi^j I,
\]

the normalized canonical trace metric has Gram matrix

\[
Q_d=\operatorname{diag}(G_0,\ldots,G_0).                    \tag{12}
\]

Indeed, the relative trace of \(\xi^{j-k}\) is zero for distinct
\(0\leq j,k<d\), while normalization cancels the relative degree on diagonal
terms. The action \(J_d\) shifts these \(d\) blocks and uses \(J_0\) on the
wraparound. It is integral and preserves \(Q_d\).

The extended class is still nonprincipal: its seventeenth power is principal,
while principality of \(I_d\) would imply principality of \(I^d\) after taking
the relative ideal norm. This contradicts order 17 because
\(\gcd(d,17)=1\). Thus every \(I_d\) has ordinary class order 17.

Now set

\[
P_d=I+J_d,\qquad G_d=P_d^TQ_dP_d.                           \tag{13}
\]

These are integral invariant positive definite inputs of ring rank one and
degree \(32d\). Their transformed forms are exactly \(Q_d\). The fixed rational
bounds

\[
a_0=\frac1{\operatorname{tr}(G_0^{-1})},\qquad
b_0=\operatorname{tr}(G_0)
\]

satisfy \(a_0I\preceq Q_d\preceq b_0I\) for every \(d\). Therefore
\(\kappa_0=b_0/a_0\) is a constant independent of degree and coefficient
height. Theorems 1 and 2 consequently give polynomial-time algorithms on this
growing nonfree family in its supplied induced basis. The polynomial exponent
may be large; this is an asymptotic theorem, not a claim that the current
finite resource cap completes the degree-32 nonfree experiment. That
experiment explicitly records its code certificate and resource refusal.

A different unimodular input basis can change the certified value of
\(\kappa\). The general theorem accepts arbitrary bases when their supplied
certificate passes; it does not promise to find a suitable basis.

## Implementation and Lean scope

The [exact implementation](../code/experiments/ramified_shell.py) computes the
parity checks and binary witness, verifies both rational PSD bounds, and
enumerates the closed integer ball without floating-point pruning. Its
[replay](../code/experiments/ramified_shell.json) covers strongly coupled scalar
families through degree 16, dense rank-two prescribed classes, global SVP,
and a noncanonical integral action matrix. For the certified nonfree
degree-32 ideal it checks the full binary image and sparse witness, then
honestly returns a resource limit; it does not claim a completed exact
search on that example. The [explicit strong family](STRONG_RAMIFIED_FAMILY.md)
also has a proved minimum and strict primitive-kernel gap.

[RamifiedShell.lean](../formalization/RamifiedShell.lean) proves the actual integer-linear
identity \(P(\delta+\Pi z)=P\delta+Sz\), energy transport, and exact
original-coset decision equivalence to the bounded integral image at every
threshold. It constructs a finite grid and concludes a global minimizer
without assuming one. The sharp cutoff uses
\(q_Q(w)<a(K+1)\) and the integral squared-norm gap, matching the implemented
floor radius. The [focused audit](../formalization/ramified_shell_audit.json) passes
with warnings as errors and only standard axioms.

The supplied feasible witness and spectral bounds are verification
hypotheses in Lean. Binary elimination, the geometric-sum identities, the
matrix-inverse implementation, enumeration runtime and nonfree example are
mathematical arguments or exact Python checks, rather than further Lean
claims. The focused audit does not change the earlier global audit.

## Intrinsic obstruction to universal conditioning

The following bound holds for every supplied integer basis, including after
an arbitrary unimodular basis change:

\[
\boxed{\lambda_1(L)\lambda_1(L^*)\leq2\sqrt\kappa.}        \tag{14}
\]

Here the minima are lengths in the original Euclidean metric, so their
product is intrinsic and unchanged by common scaling of \(L\).

To prove (14), regard \(Y=P\mathbb Z^D\) with its ordinary coefficient
pairing. Equation (4) implies

\[
\lambda_1(Y)\leq2,
\qquad Y\subseteq\mathbb Z^D\Longrightarrow
Y^*\supseteq\mathbb Z^D\Longrightarrow\lambda_1(Y^*)\leq1.
\]

The original Euclidean lattice is isometric to \(Y\) with metric \(Q\).
Its dual is represented by the ordinary coefficient dual \(Y^*\) with metric
\(Q^{-1}\). From \(aI\preceq Q\preceq bI\),

\[
\lambda_1(L)\leq2\sqrt b,
\qquad \lambda_1(L^*)\leq1/\sqrt a,
\]

which proves (14).

The fixed-ring-rank dense primal/dual existence family established in
[ODD_DUAL_TRANSFERENCE_BOUNDARY.md](ODD_DUAL_TRANSFERENCE_BOUNDARY.md) has

\[
\lambda_1(L)\lambda_1(L^*)\geq cD
\]

for an absolute \(c>0\), including integral invariant inputs of polynomial
encoding height. The cited family uses the primary cyclotomic mean-value
theorem of
[Gargava--Viazovska](https://arxiv.org/pdf/2411.14973), followed by the
documented rational approximation and denominator clearing; this is an
existence assertion, not an efficient construction claim. Applied to (14),
it forces

\[
\kappa\geq c^2D^2/4.                                    \tag{15}
\]

Thus no universal choice of integer basis can guarantee polylogarithmic
conditioning for this transformation on the full target class. The exact
shell algorithm remains valid, but the residual inputs in (15) require a
different mechanism for quasipolynomial time. This is a boundary of the
present certified enumeration method, not a refutation of the desired
quantum algorithm.
