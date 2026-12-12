# Quantum channels for periodic responses: the missing short shift

Exact response evaluation gives explicit quantum phase circuits. It does
not automatically give the shortest representative of a response period
class. The channel below makes that distinction precise, including an
exact promised example where its natural hidden shift is too long.
The full quasipolynomial quantum exact-SVP algorithm remains unproved.

## Response values and their actual translation relation

Use an integral parent with positive quadratic form

\[
q(a,b)=(a+Pb)^{\mathsf T}A(a+Pb)+b^{\mathsf T}Sb,
\qquad \Phi_a a+\Phi_b b=j\pmod2.
\]

For a supplied auxiliary target \(x\), define

\[
R_j(b,x)=\min_{\Phi_a a=j-\Phi_b b}
             \|a+Pb-x\|_A^2,
\qquad r_j(b)=R_j(b,0).
\]

The [response implementations](SYMBOLIC_RESPONSES.md) evaluate these
values on their stated child classes. An unreachable syndrome must be
flagged; it is not exponentiated as an infinite phase. The finite-domain
channel below assumes a common feasible domain, which holds for the
free rank-one coefficient examples. A general projected code requires
its actual feasible domain and an explicit alignment map.

For ANY vector \(v=(a_*,s)\) of parent syndrome \(c\), put
\(e_*=a_*+Ps\). Translation of the minimizing child set gives

\[
\boxed{R_c(b+s,x+e_*)=R_0(b,x).}
\tag{1}
\]

This is exact, but every representative of the known parent coset gives
such a shift. Differences are the known sheared kernel
\(\{(s,a+Ps):(a,s)\in K\}\). Recovering an arbitrary shift of (1)
therefore does not select a short representative. Retaining a witness
quantizer would additionally require a lattice-translation-equivariant
tie rule; the value identity itself needs no tie convention.

The full response \(F_j(b,x)=b^{\mathsf T}Sb+R_j(b,x)\) satisfies

\[
F_c(b+s,x+e_*)=F_0(b,x)+2b^{\mathsf T}Ss+s^{\mathsf T}Ss.
\tag{2}
\]

Thus keeping the Schur energy changes ordinary shift covariance to a
quadratic/linear-phase relation. It cannot be discarded when recovering
the desired small-energy representative.

## An explicit phase/Fourier test channel

Let \(G\) be a known finite abelian group on which both corrections
\(r_0,r_c\) are defined and periodic. Suppose exact arithmetic computes
their rational values with polynomial bit cost. For a supplied rational multiple \(\tau\) of \(2\pi\), prepare

\[
|\Psi_\tau\rangle=
 \frac1{\sqrt{2|G|}}\sum_{b\in G}
 \left(e^{i\tau r_0(b)}|0,b\rangle+
       e^{i\tau r_c(b)}|1,b\rangle\right).
\tag{3}
\]

Uniform group preparation and the QFT use the known invariant-factor
presentation; phase arithmetic uses the response oracle. Arbitrary
rotations can be approximated to a stated error. No low-energy state
is assumed in (3).

Write \(g_j(b)=e^{i\tau r_j(b)}\) and use the normalized coefficient
\(\widehat g_j(\chi)=|G|^{-1}\sum_b g_j(b)\overline{\chi(b)}\).
Then \(\sum_\chi|\widehat g_0(\chi)|^2=1\). Define

\[
\Delta_\tau(s)=\min_\theta\frac1{|G|}\sum_b
 |g_c(b+s)-e^{i\theta}g_0(b)|^2.
\tag{4}
\]

If this quantity is small, Parseval shows that the Fourier-transformed
state (3) is within Euclidean norm \(\sqrt{\Delta_\tau(s)/2}\)
of

\[
\frac1{\sqrt2}\sum_\chi\widehat g_0(\chi)
 \left(|0\rangle+e^{i\theta}\overline{\chi(s)}|1\rangle\right)|\chi\rangle.
\tag{5}
\]

After measuring \(\chi\), the ideal label law is
\(p_\tau(\chi)=|\widehat g_0(\chi)|^2\), not automatically uniform.
Pairing two such ideal qubits and postselecting XOR one, with probability
one half, cancels the unknown \(\theta\). The new phase label is the
quotient of the two characters. Its distribution remains the difference
convolution of \(p_\tau\), not a free uniform-label oracle.

An algorithm based on (5) must prove short-shift alignment, an adequate
label distribution, recoverability at its actual modulus, and a runtime
for all preparations and selections. Making \(\tau\) so small that
both functions are nearly constant gives alignment but removes useful
Fourier information. The primitive gap alone has not supplied those
simultaneous properties.

## A known exact shift can have the wrong energy

Take the [quartic Pell parent](SYMBOLIC_RESPONSES.md):

\[
q(a,b)=A\|a\|^2+2a^{\mathsf T}Cb+A\|b\|^2,
\quad C=B\begin{pmatrix}1&-1\\1&1\end{pmatrix},
\quad A^2-2B^2=1,\quad A>1.
\]

Here \(A\) is odd, \(B\) is even, and the parent syndrome is
\(\sum a_i+\sum b_i\pmod2\). Its primitive minimum is one and
its kernel minimum is two. The exact corrections are

\[
r_j(b)=A\operatorname{dist}\!\left(-Cb/A,
             \{a\in\mathbb Z^2:\textstyle\sum a_i=j-\sum b_i\pmod2\}\right)^2.
\]

They have common period \(\Gamma=A D_2\), where
\(D_2=\{z\in\mathbb Z^2:\sum z_i\text{ even}\}\).
For \(s_0=Ae_1\), the target shifts by the even-sum integral vector
\(-Ce_1\), while the boundary parity flips. Consequently

\[
\boxed{r_1(b+s_0)=r_0(b).}
\tag{6}
\]

This exact shift is known without solving the shortest-vector problem.
Every \(s\in s_0+\Gamma\) has \(\|s\|^2\ge A^2\), so its parent
energy is at least \(q_S(s)=\|s\|^2/A\ge A\). Equality is attained
by \((a,b)=(-Ce_1,Ae_1)\). Thus the best parent lift of this shift
class has energy \(A>1\), and every true shortest projection differs
from \(s_0\) modulo \(\Gamma\).

For every phase scale \(\tau\), equation (6) and Parseval give

\[
\Delta_\tau(s)=2-2\left|\sum_\chi p_\tau(\chi)
                                \chi(s-s_0)\right|.
\]

If \(p_\tau\) has total variation distance at most \(\varepsilon\)
from the uniform distribution on the dual of \(G=\mathbb Z^2/\Gamma\),
then for any shortest projection \(s\),

\[
\boxed{\Delta_\tau(s)\ge2-4\varepsilon.}
\tag{7}
\]

The uniform average of the nontrivial character \(\chi\mapsto
\chi(s-s_0)\) is zero; changing measure alters it by at most
\(2\varepsilon\). Hence short-shift alignment and near-uniform
Fourier labels cannot both hold in this chart. This refutes that
specific simultaneous hypothesis, not other quantum constructions or
conditioned-coordinate preprocessing. A nonuniform-label solver would
still have to recover a representative of small Schur energy.

## Direct phase fusion does not change the shift marginal

Let two independently prepared states on \(G\) have normalized
amplitudes \(w_j(b)e^{i\phi_j(b)}\). Subtract their position registers
so \(s=c-b\), then Fourier-transform the first register. The joint
amplitude for \((s,\chi)\) is

\[
\frac1{\sqrt{|G|}}\sum_b
 w_0(b)w_1(b+s)e^{i(\phi_0(b)+\phi_1(b+s))}
 \overline{\chi(b)}.
\]

Summing its squared modulus over \(\chi\) gives exactly

\[
\boxed{\Pr[s]=\sum_b|w_0(b)|^2|w_1(b+s)|^2.}
\tag{8}
\]

The response phases disappear from this marginal. Conditioning on
Fourier labels can change a conditional distribution, but its selection
probability must be charged. It cannot increase the total mass of
accepted short shifts before that conditioning. The JOINT distribution
of shift and character can still depend on the response phases; retaining
and using that information is outside this marginal failure claim.
This conclusion is specific to independent-state subtraction/QFT fusion,
not to all entangled common-secret constructions.

The [exact channel replay](../code/experiments/response_phase_channel.py) uses
\(G=\mathbb Z^2/(3D_2)\), all 18 characters, and exact arithmetic
in \(\mathbb Q(\zeta_{12})\), with no floating-point decisions.
Its [report](../code/experiments/response_phase_channel.json) verifies all 12
chosen phases, Parseval/translation/correlation identities at every
shift, and 648 Bell/QFT joint probabilities. For phase label one,
\(s_0=(3,0)\) is the only shift even up to a global phase; its best
parent lift has energy three, whereas the eight true optimum lifts
have energy one. With the specified nonuniform integer amplitudes,
the marginal probability of an optimum projection is exactly
\(4/9\) for both tested phases, equal to the classical convolution.
The joint character statistics differ. These finite checks support
the displayed channel calculation; the general statements are proved
by the identities above, not by extrapolating the finite replay.

## What a positive continuation must retain

The efficient phase and response arithmetic is real. The unproved
operation must keep the global energy/window or an equivalent gluing
constraint and supply either a common short-secret state or an exact
implicit minimizer with quasipolynomial cost. It cannot replace the
window by [intrinsic complete finite Gauss invariants](QUANTUM_LOCAL_GAUSS_BOUNDARY.md),
which need not determine the minimum. Large numerical energy bounds do
not themselves prevent exact binary arithmetic; normalization, label
information and representative recovery are the unresolved costs here.
