# A dimension-free logarithmic oscillator band theorem

This proves conditional transport and resource estimates for a finite
Hamiltonian. It does not prove the required spectral transport for the
[actual cyclotomic candidate](CHARACTER_OSCILLATOR.md). Internal level
crossings and a large unknown band rank are allowed. The separate
[warm-band](OSCILLATOR_WARM_BAND.md) and
[finite-grid](OSCILLATOR_FINITE_GRID.md) proofs supply those interfaces;
they do not supply an intermediate transport theorem. This is a mathematical
proof, not a Lean formalization.

Let
\[
 H(s)=K+e^sV,\qquad a\le s\le b,\qquad \ell=b-a,
\]
where \(K,V\) are finite-dimensional selfadjoint matrices and
\(\|K\|\le L\). Let \(P(s)\) be the spectral projector onto the lowest
\(m\) eigenvalues, counting multiplicity. Assume a known positive bound
\[
 E_{m+1}(s)-E_m(s)\ge g>0\quad(a\le s\le b).                 \tag{1}
\]
No gap inside the first \(m\) eigenvalues is assumed. Write \(Q=1-P\).
The rank \(m\), the matrix dimension, \(\|V\|\), and the energy width
of the low band do not appear in the estimates below.

## 1. Projector derivatives

Since \(H'=H-K\), differentiating \([H,P]=0\) gives
\[
 [H,P']=[K,P].                                               \tag{2}
\]
Set \(X=QP'P\). It solves
\[
 H_QX-XH_P=QKP.
\]
For any \(c\) between the two spectral edges, the inverse is
\[
 X=\int_0^\infty e^{-t(H_Q-c)}QKP\,e^{t(H_P-c)}\,dt.
\]
The product of exponential norms is at most \(e^{-tg}\). Thus
\(\|X\|\le L/g\). Since \(P'=X+X^*\) is off-diagonal,
\[
 \boxed{\|P'\|\le L/g.}                                    \tag{3}
\]

Differentiating (2) and again using \(H'=H-K\) gives
\[
 [H,P'']=2[K,P']-[K,P].                                     \tag{4}
\]
The same Sylvester inverse bounds the off-diagonal block by
\[
 \|QP''P\|\le L/g+4L^2/g^2.
\]
Differentiating \(P^2=P\) twice gives
\[
 PP''P=-2P(P')^2P,\qquad QP''Q=2Q(P')^2Q.
\]
Consequently
\[
 \boxed{\|P''\|\le L/g+6L^2/g^2.}                            \tag{5}
\]
These bounds are in operator norm, with no entrywise or rank loss.

## 2. Adiabatic error with explicit constants

Put \(A=[P',P]\), which is anti-selfadjoint and satisfies
\(\|A\|=\|P'\|\le L/g\). Let \(Y\) be the selfadjoint off-diagonal
solution of
\[
 [H,Y]=A.
\]
The Sylvester inverse gives
\[
 \|Y\|\le L/g^2.                                           \tag{6}
\]
Differentiating its equation gives
\[
 [H,Y']=A'-A+[K,Y],\qquad A'=[P'',P].
\]
Using the sharper off-diagonal bound preceding (5), its right side has
norm at most \(2L/g+6L^2/g^2\). Hence
\[
 \|QY'P\|\le2L/g^2+6L^2/g^3.
\]
The identities \(PYP=QYQ=0\), differentiated once, bound each diagonal
block of \(Y'\) by \(2\|P'\|\|Y\|\le2L^2/g^3\). Therefore
\[
 \boxed{\|Y'\|\le2L/g^2+8L^2/g^3.}                          \tag{7}
\]

Let \(U_\tau(a)=1\) solve
\[
 U_\tau'=-i\tau H U_\tau,
\]
and let \(U_A(a)=1\) solve Kato's corrected evolution
\[
 U_A'=(-i\tau H+A)U_A.
\]
Both are unitary. The identity \([P,A]=-P'\) proves
\(U_A(s)P(a)U_A(s)^*=P(s)\).

For \(D(s)=U_A(s)^*Y(s)U_\tau(s)\), direct differentiation gives
\[
 D'=i\tau U_A^*AU_\tau+U_A^*(Y'-AY)U_\tau.
\]
Integrating this identity in the derivative of
\(U_A^*U_\tau\) proves the full operator-norm estimate
\[
 \boxed{
 \|U_\tau(b)-U_A(b)\|
 \le {2L/g^2+\ell(2L/g^2+9L^2/g^3)\over\tau}.}               \tag{8}
\]
In particular, the same quantity bounds leakage from \(P(a)\) to
\(1-P(b)\). The proof uses a finite-dimensional ODE and integration by
parts, so it does not need any external adiabatic theorem with an
uncontrolled \(\|H'\|\) constant.

Thus setting the right side of (8) at most \(\varepsilon\) requires
physical simulated time \(\tau\ell\) polynomial in
\(\ell,L,g^{-1},\varepsilon^{-1}\). An explicit inverse
quasipolynomial gap bound and polynomial \(\ell,L\) therefore suffice
for quasipolynomial transport.

## 3. Large potential values only enter simulation precision bits

Assume a block encoding of \(K/L\) and coherent evaluation of diagonal
\(V\), with efficient phase gates for \(e^{itV}\). These are substantive
circuit hypotheses. A computable bounded Fourier multiplier has the
required block encoding by Fourier transform, reversible evaluation,
one controlled rotation, and uncomputation. This uses normalization
\(L\), not an unspecified sum of Hamiltonian coefficients.

The potential interaction picture is explicit:
\[
 W(s)=\exp[-i\tau V(e^s-e^a)],\qquad
 K_I(s)=W(s)^*KW(s).
\]
Then \(U_\tau=WU_I\) and \(U_I'=-i\tau K_IU_I\), with
\[
 \|K_I\|\le L,\qquad
 \|K_I'\|\le2\tau e^b\|V\|L.                                \tag{9}
\]
The truncated-Dyson algorithm applied to \(\tau K_I\) on an interval
of length \(\ell\) uses
\(\widetilde O(1+\tau L\ell)\) block-encoding queries. Its time-grid
register has size polynomial in
\[
 \log(1+\tau L\ell),\quad \log(1/\delta),\quad
 |a|+|b|,\quad \log(1+\|V\|).
\]
For example, a grid with
\(M\) larger than a constant times
\(\tau^2e^b\|V\|L\ell^2/\delta\), together with the usual norm-squared
term in the Dyson discretization bound, suffices; only \(\log M\)
qubits are needed. All query times are accessed coherently. Applying
each of \(M\) short evolutions sequentially would lose this benefit.
The diagonal phases require the same polynomial number of precision
bits. Thus exponentially large numerical energies can be harmless
when their bit lengths are polynomial.

The simulation ingredient is the primary-source truncated-Dyson
construction, Theorem 3 and Corollary 4 of Low and Wiebe,
[Hamiltonian Simulation in the Interaction Picture](https://arxiv.org/abs/1805.00675).
Its derivative dependence is logarithmic through the time register.
Here the reduction to that theorem is (9); the adiabatic theorem (8)
is independently derived above. This does not establish efficient
encoding of an arbitrary proposed kinetic operator or its finite-grid
approximation.

A compatible scale choice is available before truncation. With the
convention \(T_0=-\Delta/(4\pi^2)\), the linear Gaussian
\(\ell_\chi(x)e^{-\pi q(x)/(2s_w^2)}\) is a continuous first-band state
of \(T_0+q/(4s_w^4)\). Multiplying this Hamiltonian by \(s_w^2\)
gives kinetic \(s_w^2T_0\), initial potential coefficient
\(\alpha_a=1/(4s_w^2)\), and a first-band spacing independent of
\(s_w\). The [two-Babai symbol](CHARACTER_OSCILLATOR.md) agrees with the
quadratic near zero and has a bounded nonflat extension. With that symbol,
the [warm-band theorem](OSCILLATOR_WARM_BAND.md) and
[finite-grid comparison](OSCILLATOR_FINITE_GRID.md) justify the initial
band. Its scaled norm is polynomial in \(D\); take a bound \(L\) and
\(\alpha_b\ge8L\). Then
\(\ell=\log(\alpha_b/\alpha_a)=O(\log L+\log s_w)\), so the schedule
length is polynomial in the input bit length even when \(s_w^2\)
is polynomial in the numerical threshold \(B\). The initial-band
identification uses localization and spectral comparison, not merely
the availability of Gaussian trial states.

## 4. Endpoint hit bound and unknown band dimension

Suppose now \(0\le K\le L\), and work in a nontrivial primitive
\(J\)-character sector. The zero lattice point has no component in
this sector. Suppose the integer-valued potential has minimum
\(\mu\le B\) there, every nonzero shortest-vector \(J\)-orbit has
full length \(2n\), and \(m\) is the number of these shortest-vector
orbits. Each full orbit contributes exactly one vector to this
character sector. The minimum-potential subspace has dimension \(m\).

For \(H_\alpha=K+\alpha V\), min--max and positivity give
\[
 E_m(H_\alpha)\le\alpha\mu+L,\qquad
 E_{m+1}(H_\alpha)\ge\alpha(\mu+1).                          \tag{10}
\]
At \(\alpha>L\) the entire lowest \(m\)-dimensional band has an
external gap at least \(\alpha-L\), irrespective of its internal
splittings. Every state supported on that band has
\[
 \Pr[V>B]\le {L\over\alpha(B+1-\mu)}\le L/\alpha.             \tag{11}
\]
The same conclusion with numerator \(L+\eta\) holds for a state of
energy at most the sector ground energy plus \(\eta\).

The initial state need not span the unknown final band. Let \(P_r(a)\)
be a known lowest \(r\)-dimensional warm band and prepare
\(\rho_a=P_r(a)/r\). Bottom spectral projectors are nested, so
\[
 \operatorname{tr}(P_m(a)\rho_a)=\min(m,r)/r\ge1/r.             \tag{12}
\]
This is valid even when \(m\) is exponentially large and unknown.
Since the two projectors commute, (12) is a positive mixture
decomposition, with no interference from the remaining initial
population. If the path has the external gap (1) for this \(m\), (8)
and (11) give final hit probability at least
\[
 \boxed{ {1-L/\alpha\over r}-2\varepsilon,}                  \tag{13}
\]
before warm-state, finite-grid, and simulation errors. Trace-distance
errors add to this bound with the corresponding convention.
At fixed \(r\), \(\alpha\ge8L\), and sufficiently small constant
errors, this is constant. Actual lattice membership and integer energy
must still be checked after measurement.

The potential's spacing is an actual encoding hypothesis. Averaging
the \(2n\) original integer energies over finite-grid scalar orbits
can produce spacing \(1/(2n)\); in that case the spectral gap in (10)
is only \(\alpha/(2n)-L\). A computable orbit-MIN potential
\(\min_{j<2n}q(\operatorname{rep}(J^jx))\) is integer-valued and
exactly \(J\)-invariant. Recovering a representative attaining that
minimum uses \(2n\) exact comparisons. Agreement of this encoding
with the continuous warm oscillator inside a sufficiently large
guard region must still be proved. The adiabatic theorem itself
does not require any potential spacing.

There is also an initial-gap guard. If the exactly degenerate warm
first band has rank \(r\) and \(m<r\), the bottom-\(m\) gap vanishes
at that exact endpoint. Higher oscillator degeneracies can likewise
be cut by an unknown large \(m\). Uniform warm mixing removes a
preparation-rank penalty, but does not by itself prove a gapped
initial bridge. The conditional theorem requires a start where (1)
holds, or a separate argument ignoring those harmless warm crossings.

For the promised primitive instance \(M=K_0+\mathbb Z\delta\),
\(M/K_0\) has order two and
\(\lambda_1(K_0)^2>B\). Therefore every nonzero output in \(M\) of
energy at most \(B\) lies in the original coset \(\delta+K_0\).
This is why the low-band hit, rather than transport between individual
shortest vectors, is sufficient.

An explicit external-gap bound for a suitable band would close this
conditional theorem. The broader [open target](CHARACTER_OSCILLATOR.md)
is quantitative transport to short states; a state-specific argument
that tolerates harmless band degeneracies could suffice. The warm and
grid interfaces have separate proofs.
Positivity of \(V\) and \(J\)-symmetry alone have not supplied that
bound. The nontrivial character restriction is not a positivity
preserving restriction, and a finite Fourier quadratic multiplier
need not have a stoquastic position matrix.
