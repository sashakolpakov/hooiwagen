# Exact periodic arithmetic responses in the scalar tower

The first constructive response operators can be evaluated by explicit
floor, rational arithmetic and finite-minimum circuits. They do not need
a list of all continuous quadratic pieces or an assumed exact-CVP oracle.
They cover diagonal children with arbitrary binary syndromes and free
quartic children with either parity class. A uniform closure theorem
for the general tower is still missing.

## The exact operation to implement

In an actual integral block presentation, write

\[
q(a,b)=a^{\mathsf T}Aa+2a^{\mathsf T}Cb+b^{\mathsf T}Db,
\qquad
\Phi_a a+\Phi_b b=c\pmod2,
\]

where the full Gram matrix is positive definite and the binary syndrome
has at most \(r\) coordinates. For an integer boundary vector \(b\),
put

\[
t(b)=-A^{-1}Cb,\quad c_b=c-\Phi_b b\pmod2,\quad
S=D-C^{\mathsf T}A^{-1}C.
\]

The exact response is

\[
\boxed{\min_{a\in\mathbb Z^d,\ \Phi_a a=c_b}
q(a,b)=b^{\mathsf T}Sb+
\min_{\Phi_a a=c_b}(a-t(b))^{\mathsf T}A(a-t(b)).}
\tag{1}
\]

The second term must be implemented rather than named as an oracle.
If a response is considered on real boundary inputs, its binary syndrome
is held separately fixed: reduction modulo two is not applied to a real
number. The algorithms below use exactly encoded rational targets and
integer boundary labels.

## Diagonal metric: an explicit syndrome circuit

Suppose \(A=\operatorname{diag}(w_1,\ldots,w_d)\), with rational
\(w_i>0\). For each coordinate and parity \(e\in\{0,1\}\), set

\[
z_i(e)=e-2\left\lfloor\frac{e-t_i}{2}+\frac12\right\rfloor,
\qquad c_i(e)=w_i(z_i(e)-t_i)^2.
\tag{2}
\]

These are exact nearest integers of the required parity; the displayed
formula chooses the lower integer on ties, as does the diagonal implementation. Let \(\phi_i\in\mathbb F_2^r\)
be column \(i\) of \(\Phi_a\). Initialize
\(V_0(0)=0\), \(V_0(s)=+\infty\) for \(s\ne0\), and update

\[
V_i(s)=\min_{e\in\{0,1\}}
       \{V_{i-1}(s+e\phi_i)+c_i(e)\}.
\tag{3}
\]

Induction on coordinates proves that \(V_d(c_b)\) is exactly the
second term of (1). Predecessor bits recover a minimizing child vector.
An unreachable syndrome returns \(+\infty\), not a spurious vector;
\(\Phi_a\) need not have full row rank. A fixed comparison order gives
a deterministic witness, without asserting global lexicographic or
scalar-equivariant tie selection.

The arithmetic count is \(O(d2^r)\), with polynomial coefficient-bit
cost. The same construction works if a supplied unimodular integral
matrix \(U\) certifies \(A=U^{\mathsf T}\operatorname{diag}(w_i)U\):
replace the target by \(Ut\), the syndrome matrix by
\(\Phi_aU^{-1}\), and recover \(a=U^{-1}z\). The certificate
and all inverse identities are checked rationally. This is a supplied
orthogonalization, not a universal diagonalization claim.

For rational \(A^{-1}C\), choose an even positive integer \(P\)
such that \(P A^{-1}C\) has even integral entries. Translation
\(b\mapsto b+Pv\) changes the child target by an even integer vector
and preserves the boundary syndrome. Thus the correction term of (1)
is periodic on that known lattice, although its numerical period can
be exponentially large in its encoding length. The circuit (2)--(3)
does not enumerate the period domain. The quadratic Schur term is
retained explicitly and is not periodic.

## Free quartic metric: 625 candidates for either parity class

Let the child be \(\mathbb Z[\zeta_8]\) in its free coefficient
basis, with invariant positive integral Gram matrix

\[
G(c,a)=cI+a(T+T^{\mathsf T}),\qquad c>0,\quad c^2>2a^2,
\qquad T^4=-I.
\]

The existing [quartic unit reduction](ARITHMETIC_ROUTE.md) computes an
integral unimodular multiplication matrix \(U\) and reduced parameters
\(c_0,a_0\) such that

\[
U^{\mathsf T}G(c,a)U=G(c_0,a_0),\quad 2|a_0|\le c_0,
\quad\kappa(G(c_0,a_0))\le3+2\sqrt2<6.
\tag{4}
\]

Its number of reduction steps is bounded by the input coefficient bit
length. The reduction identities and bound have existing Lean proofs in
[QuarticReduction.lean](../formalization/QuarticReduction.lean); the affine-response
extension below is a mathematical argument unless separately marked.
All these units reduce to one modulo \(1-\zeta_8\), so \(U\) preserves
the sum of coefficients modulo two.

For any rational target \(t\), set \(t'=U^{-1}t\), and round each
coordinate half upwards to obtain \(z_0\). Every point of either
sum-parity class has a representative at Euclidean distance at most
one from \(t'\). To see this, let \(e=z_0-t'\), so
\(|e_i|\le1/2\). If the parity is wrong, choose an index attaining
\(v=\max_i|e_i|\), and change that coordinate of \(z_0\) by the
unit step minimizing its squared error. The new squared distance is

\[
\sum_i e_i^2+1-2v\le4v^2+1-2v\le1
\qquad(0\le v\le1/2).
\tag{5}
\]

Hence a closest point in the requested parity class has reduced energy
at most \(\lambda_{\max}\), and Euclidean distance less than
\(\sqrt6\) from \(t'\). Each coordinate differs from \(z_0\) by
less than \(\sqrt6+1/2<3\). It is therefore sufficient to evaluate

\[
\boxed{z_0+v,\qquad v\in\{-2,-1,0,1,2\}^4,}
\tag{6}
\]

retain the requested parity, compare the 625 exact rational energies,
and recover \(U(z_0+v)\). This computes the exact value and a witness
for every target and both parity classes. Numerical coefficient
height and the number of continuous Voronoi pieces do not enter the
candidate count.

For a free rank-one degree-eight parent, the restricted degree-four child metric
has this form. Thus its conditional response can be evaluated explicitly
in polynomial bit cost, including its prescribed parity constraint.
This statement computes the response at a supplied boundary; it does
not optimize the entire parent by that evaluation alone.

Orthogonal sums of a supplied number of such quartic children can also
be evaluated without enumerating combinations of block choices. Compute
the two parity costs and witnesses for each block by (6), then combine
the block parities by the two-state version of (3). More general binary
constraints require the appropriate per-block syndrome table; the
625 bound above asserts only the sum-parity classes it proves.

## Implementations and exact checks

[periodic_response.py](../code/experiments/periodic_response.py) implements (2)--(3)
and a parent-block wrapper. The wrapper checks the supplied unimodular
orthogonalization, the Schur PSD certificate, the original-coordinate
quadratic energy, and the parity equation. Its
[report](../code/experiments/periodic_response.json) contains 68 independent
small brute-force comparisons, four full parent-block comparisons,
unreachable syndromes, exact ties and large-period Pell inputs.

[quartic_response.py](../code/experiments/quartic_response.py) implements the
625-point evaluator after exact unit preprocessing, including rational
metrics by denominator clearing. Its affine helper evaluates a supplied
Schur term; it does not certify an arbitrary supplied term as a Schur
complement. The actual parent tests derive that term from the full Gram
matrix and check equality with the returned original-coordinate energy.
The [report](../code/experiments/quartic_response.json) includes 390 independent
quartic queries, exact tie counts, 5,211-bit inputs, and six actual
degree-eight parent checks. Its \(\texttt{QuarticSumResponse}\) also
implements the orthogonal-sum extension: 45 sum queries and six dense
degree-sixteen parent checks cover the growing-dimension operation,
including noncontiguous block indices and large integer boundaries.

[QuarticResponse.lean](../formalization/QuarticResponse.lean) proves the actual
reduced quartic window theorem globally. For real \(c>0\),
\(2|a|\le c\), every real target, every integer parity and every
threshold, existence of a bounded-energy point in that parity class
is equivalent to existence in the 625-point window. The proof derives
its spectral sandwich, the parity-correcting radius-one witness, and
strict improvement outside the window. It also proves existence of a
global minimizer and that every global minimizer lies inside the window;
closest-point existence is not an assumed interface.

The [focused replay](../formalization/check_quartic_response.py) checks every named
statement and its [axiom dependencies](../formalization/quartic_response_audit.json),
which use only the standard Lean foundations. Unit preprocessing has a
separate existing proof; the current file does not formalize the Python
implementation, the orthogonal-sum DP, quantum circuits or growing-degree
exterior optimization. The original global audit remains separate.

## Why continuous piece counts are not the right runtime measure

There is an exact promised quartic example with exponentially many
active real pieces in its original chart. Let

\[
u=\zeta_8+\zeta_8^2+\zeta_8^3\in R^\times,\qquad
q_k(x)=\|u^k x\|_{\mathrm{coeff}}^2.
\]

The unit preserves the primitive parity, so at threshold one
\(\min_Cq_k=1\) and \(\lambda_1(K)^2=2\). Its even/odd split has

\[
G_k=\begin{pmatrix}A_kI_2&C_k\\C_k^{\mathsf T}&A_kI_2\end{pmatrix},
\quad C_k=B_k\begin{pmatrix}1&-1\\1&1\end{pmatrix},
\quad A_k^2-2B_k^2=1,
\]

where \(A_k+B_k\sqrt2=(3+2\sqrt2)^k\). For any integer vector
\(a\) with \(\|a\|^2\le A_k/16\), choose the real boundary
\(b_a=-C_k^{\mathsf T}a/A_k\). Then

\[
q_k(a,b_a)=\frac{\|a\|^2}{A_k}\le\frac1{16},\qquad
-\frac{C_kb_a}{A_k}=(1-A_k^{-2})a.
\]

Thus \(a\) is the unique nearest child integer on an open boundary
neighborhood, also after restricting to its fixed sum parity. There
are \(\Theta(A_k)\) such pieces in either class, while the input bit
length is \(\Theta(k)\). Nevertheless their entire response is

\[
\frac{\|b\|^2}{A_k}+
 A_k\operatorname{dist}\!\left(-C_kb/A_k,
              \{a\in\mathbb Z^2:\textstyle\sum a_i=p\pmod2\}\right)^2,
\]

which has a constant-size floor/finite-minimum formula.

This example concerns REAL boundary regions in a fixed raw chart.
Only eight full integer vectors satisfy \(q_k\le1\), and the unit
basis change reduces the metric to the identity. It does not refute
energy-pruned integer messages after the conditioned-code reduction,
or a symbolic response circuit. It shows why an explicit list of raw
continuous pieces must not be used as an automatic runtime bound.

## Coherent evaluation and the precise remaining obligation

Fix the input bit lengths and register bounds. The operations above are
finite exact classical computations on integer/rational encodings:
floors, additions, products, comparisons and predecessor selection.
They can be reversibly implemented, with polynomial overhead and work
registers uncomputed after copying the value and witness. Thus they give
explicit coherent value/recovery oracles for the stated child classes.
No quantum norm comparison, arbitrary-target CVP gate, or unknown-vector
preparer is assumed.

Efficient evaluation is not efficient elimination. A sum of periodic
floor corrections under a dense affine change of variables need not
remain diagonal, quartic, or a bounded-state syndrome problem. The
missing general theorem must keep the primitive promise and provide
quasipolynomial-time minimization or a closed response representation
whose merge operation has that bound. Merely evaluating a compact
response at supplied boundaries, Fourier-transforming its known period,
or counting register bits does not prove that theorem.

The full exact-SVP objective remains unproved. These response operators
are constructive components directed at the scalar tower, with their
remaining closure and search obligations explicit.
