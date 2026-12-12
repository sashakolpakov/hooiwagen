There is a constructive lower-certificate route for the primitive affine
minimum. Its correctness holds for the full input model. The bounded
search succeeds on the free nonunit benchmark. On the nonfree rank-one
input, the [trace calculation](ODD_DUAL_BOUNDARY.md) caps raw bounds at
two, but primitive energies are odd: a bound above one suffices for
minimum three. This does not establish incompleteness of the method.
A deformation of that input does give a genuine gap after affine
rounding: the cone is capped at 36 while the primitive minimum is at
least 52. See [ODD_DUAL_BOUNDARY.md](ODD_DUAL_BOUNDARY.md). The cone
alone therefore cannot supply the uniform exact optimizer.

Let (L=\mathbb Z^D\), (q(v)=v^{\mathsf T}Gv\), (J^n=-I\), and

\[
\Pi=I-J,\qquad C_\delta=\delta+\Pi L,\qquad \delta\notin\Pi L.
\]

An **odd dual form** for this coset is an integral covector \(\ell\)
such that

\[
\ell^{\mathsf T}\Pi\equiv0\pmod2,
\qquad \ell^{\mathsf T}\delta\equiv1\pmod2.
\tag{1}
\]

Such forms exist: \(L/\Pi L\simeq\mathbb F_2^r\), and a nonzero
class has a separating linear functional. There are exactly
\(2^{r-1}\) residue classes of such covectors modulo \(2L^*\),
although each has infinitely many integral lifts. These classes are
computed by linear algebra over \(\mathbb F_2\), without a freeness
assumption on the \(R\)-module.

For \(0\le b<n\), the covector
\(\ell_b=(J^{\mathsf T})^b\ell\) is also odd on \(C_\delta\):
the action of \(J\) on \(L/\Pi L\) is the identity. Put

\[
S_\ell=\sum_{b=0}^{n-1}\ell_b\ell_b^{\mathsf T}.
\tag{2}
\]

The terminal sign \((J^{\mathsf T})^n\ell=-\ell\) disappears in
the outer product, so \(J^{\mathsf T}S_\ell J=S_\ell\). For every
\(v\in C_\delta\),

\[
v^{\mathsf T}S_\ell v
=\sum_{b=0}^{n-1}(\ell^{\mathsf T}J^bv)^2\ge n.
\tag{3}
\]

**Certificate theorem.** Given integral odd dual forms \(\ell_i\),
integers \(m_i\ge0\), and an integer \(d>0\), suppose

\[
H=dnG-\sum_i m_iS_{\ell_i}\succeq0.
\tag{4}
\]

Then, for every \(v\in C_\delta\),

\[
dnq(v)=v^{\mathsf T}Hv+
 \sum_i m_i\sum_{b<n}(\ell_i^{\mathsf T}J^bv)^2
\ge n\sum_i m_i,
\qquad
\boxed{q(v)\ge\frac{\sum_i m_i}{d}.}
\tag{5}
\]

This proves a lower bound on all points of an infinite affine coset.
Checking (1) and (4) uses exact integer arithmetic and rational positive
semidefinite factorization, with polynomial cost in the certificate's
binary length. Floating point is unnecessary for verification. If the
content of the integral polynomial \(q\) is \(c>0\), (5) sharpens to

\[
q(v)\ge c\left\lceil\frac{\sum_i m_i}{dc}\right\rceil.
\tag{6}
\]

The intrinsic affine progression is stronger. Put
\(a=q(\delta)\), \(H_0=\Pi^{\mathsf T}G\Pi\),
\(b=2\Pi^{\mathsf T}G\delta\), and

\[
c_\delta=\gcd\bigl(\{(H_0)_{ii}+b_i,\ 2(H_0)_{ii}\}_i,
                       \{2(H_0)_{ij}\}_{i<j}\bigr).
\]

Then \(q(C_\delta)\subseteq a+c_\delta\mathbb Z\), and this is
the largest modulus with that property. Expand
\(z_i^2=z_i+2\binom{z_i}{2}\) to prove divisibility; evaluations at
\(\pm e_i\) and \(e_i+e_j\) prove maximality. Thus any real lower
bound \(L_0\) rounds to

\[
\boxed{q(v)\ge a+c_\delta
 \left\lceil\frac{L_0-a}{c_\delta}\right\rceil.}
\]

For every invariant integral metric, \(c_\delta\) is even:
\(q\bmod2\) is an additive functional, and isometry makes it vanish
on \((1-J)L\). This calculation applies to nonfree modules and
arbitrary bases. The gcd is computable with polynomial bit cost.

The certificate is preserved by arbitrary integral changes of basis.
For \(G'=T^{\mathsf T}GT\), \(J'=T^{-1}JT\), and
\(\delta'=T^{-1}\delta\), use \(\ell_i'=T^{\mathsf T}\ell_i\)
and \(H'=T^{\mathsf T}HT\).

**Constructive search.** For a finite candidate pool, maximize
\(\sum_i w_i\) subject to

\[
w_i\ge0,\qquad
G-\frac1n\sum_i w_iS_{\ell_i}\succeq0.
\tag{7}
\]

For a free rank-one coefficient presentation, all these invariant
matrices are scalar on the complex embedding spaces. The semidefinite
constraints reduce to \(n/2\) linear inequalities when \(n\ge2\).
At ring rank \(r\), each embedding instead gives a Hermitian block
of size \(r\). This uses the fixed ring rank in the convex optimization
step. It does not bound the number or coefficient size of the necessary
odd dual forms.

The binary ramified normalization replaces the layer metric by
\(G_j=a_j(J)^{\mathsf T}Ga_j(J)\), with exactly the same original
affine shell. The odd dual forms themselves are unchanged. Thus (7)
can be applied to each normalized layer without restricting the primal
vectors to units or principal generators.

On the degree-sixteen norm-97 benchmark, an exploratory pool of all
\(2^{15}\) sign covectors, supplemented in one layer by multiplication
with \((1+J+J^2)^{\mathsf T}\), yields eight rational certificates.
The sign-pool enumeration is exponential in the field degree. Rational
shrinking of the proposed weights makes (4) strictly positive definite;
exact LDL verification supplies the proof, not the numerical optimizer.
The exact replay now gives the first eight layer bounds

\[
(10,12,10,12,10,12,12,12),
\]

using 41 dual orbits in total. The corresponding unrounded bounds are

\[
\left(\frac{8669}{1000},\frac{1272}{125},\frac{1917}{200},
\frac{569}{50},\frac{2439}{250},\frac{5769}{500},
\frac{2437}{250},\frac{11353}{1000}\right).
\]

The second half of the layers has twice the first half's metric, since

\[
a_{j+8}=(1-\zeta^8)a_j,
\qquad q((1-\zeta^8)x)=2q(x).
\tag{8}
\]

The resulting layer lower bounds, with an independently checked upper
vector, can certify the global minimum without a primal enumeration
for the lower bound. This is a certificate construction for that input,
not a uniform complexity theorem.

**A polynomial tower construction of certificates.** The sign pool can
be replaced completely on standard coefficient lattices. Start with
\(A_0=B_0=1\), and recursively put

\[
A_{t+1}=A_t+X^{2^t}B_t,\qquad
B_{t+1}=A_t-X^{2^t}B_t.
\tag{9}
\]

At length \(n=2^k\), both coefficient vectors have entries \(\pm1\).
For every \(|z|=1\), the elementary complementary-square identity gives

\[
|A_k(z)|^2+|B_k(z)|^2=2n.
\tag{10}
\]

Consequently, for the standard negacyclic action,

\[
S_{A_k}+S_{B_k}=2nI_n.
\tag{11}
\]

Equations (4)--(5), with \(d=2\), \(m_1=m_2=1\), and \(H=0\),
certify the primitive minimum one using just two dual orbits. On
\(R^r\) with its standard coefficient metric, apply this pair to
each block whose primitive residue is one. It certifies the exact
coset minimum \(\operatorname{wt}(\delta)\), achieved by the
binary block-constant representative, using at most \(2r\) orbits.
The construction takes polynomial time and transports under any
supplied integral change of basis. Recovering such a change of basis
from an arbitrary metric is a separate task.

This is a precise tower mechanism for producing flat dual certificates.
Equation (10) supplies flat certificates. For general invariant metrics
the certificate search must also retain affine energy congruences.

**Bounded generation on the nonunit benchmark.** A second construction
now finds sufficient certificates for all eight independent norm-97
layers without enumerating the sign cube. It starts with Galois images
of the complementary pair and of the all-one vector. For each LP dual
solution \(y\), it performs coordinate descent on the quadratic pricing
form

\[
P_y=\operatorname{Re}(U_{n/2}^{*}\operatorname{diag}(y)U_{n/2}),
\qquad \ell=M s,\quad s\in\{\pm1\}^n,
\tag{12}
\]

where \(M\) is either the identity or \((1+J+J^2)^{\mathsf T}\).
There are \(n^2\) pseudorandom sign starts and \(O(n)\) tower starts,
at most \(8n\) coordinate flips per local search, and at most \(2n\)
LP rounds. Every proposed certificate is checked exactly before it is
accepted. The bounded routine may return failure; a local minimum of
(12) does not certify an optimal pricing solution.

This gives polynomial bounds on the number of generated candidates
and coordinate updates. It gives no worst-case success guarantee.
The actual benchmark run and its independent exact replay are in
`experiments/odd_dual_pricing.py/json`. Its input is the Gram matrix;
neither the minimizing vector nor the earlier exhaustive certificate
pool is supplied to the generator. The separate sparse upper search
sets the target bound automatically.
All eight layers close after two LP rounds each. The largest pool has
451 covectors; 39 dual orbits remain in the final certificates. Exact
replay gives first-half lower bounds
\((10,12,12,12,10,12,12,12)\), with the second half doubled, and a
separately found upper vector has energy ten.

The nonfree degree-32 example also has an exact primitive certificate.
A bounded search through 256 characteristic covectors leaves fourteen
dual orbits. Its rational lower bound is \(47/40\); the computed affine
progression is \(1+2\mathbb Z\), so the certified minimum is three,
attained by a basis vector. Run
`python3 experiments/odd_dual_nonfree.py` for exact replay, or add
`--discover` to regenerate the bounded local search and numerical LP.
The covectors, congruence and positive remainder are all verified over
the integers/rationals. No shortest vector is supplied to discovery.

**The dual candidates are themselves ramified.** Writing
\(S=I+J+\cdots+J^{n-1}\), condition (1)'s homogeneous part is exactly

\[
\{\ell\in L^*:\Pi^{\mathsf T}\ell\in2L^*\}
=S^{\mathsf T}L^*,\qquad
2L^*=S^{\mathsf T}\Pi^{\mathsf T}L^*.
\tag{13}
\]

Indeed \(\Pi^{\mathsf T}S^{\mathsf T}=2I\); injectivity of
\(\Pi^{\mathsf T}\) proves the reverse inclusion. Thus the
\(2^{r-1}\) allowed covector residue classes are cosets in a known
deep ramified dual shell. At free rank one, (13) is simply
\(\ell=(1+J+\cdots+J^{n-1})^{\mathsf T}y\), with primitive
\(y\). Binary normalization also applies to this shell. This exact
duality supplies structure for generation, but recursively calling an
unconstructed primitive solver here would be circular.

For the desired algorithm, a uniform construction must supply a
successful primitive vector in quasipolynomial time under the kernel-gap
promise. Verification alone does not provide the vector. Completeness
of this single congruence-rounded quadratic cone is false on the
deformed nonfree example. An extension must use additional constraints,
branching, or a different quantum sampling construction.

The thirteen general soundness, rounding, parity, complementary-step and trace-cap lemmas are formalized in
[lean/OddDualCertificate.lean](../formalization/OddDualCertificate.lean). The numerical
benchmark matrices are checked by exact Python arithmetic, rather than
instantiated in those Lean lemmas. Run
`python3 experiments/odd_dual_certificate.py` for exact replay;
`--discover` additionally regenerates the exponential numerical search.
Use `--replay-file experiments/odd_dual_pricing.json` to check the bounded
generator's certificates without importing a numerical library.
