The remaining determinant search in [TRACE_NORM_LIFT.md](TRACE_NORM_LIFT.md)
should retain its ramified target condition and kernel-gap promise. Fixed
ring rank and one forbidden projection kernel alone describe a broader
problem. In fact, arbitrary principal-ideal Euclidean CVP reduces to
that broader relative determinant problem at ring rank two.

The following reduction is our calculation. It uses the already proved
trace-to-norm threshold and graph classification; it supplies no new
relative optimization algorithm.

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\),
\(0\ne g\in R\), \(I=gR\), \(t\in R\), and \(B\ge1\) an integer.
Write \(q_0\) for coefficient squared norm. The CVP question is
\[
\exists v\in t+I:\quad q_0(v)\le B.
\tag{1}
\]
Form the free rank-two module
\[
E_t=\{(x,u)\in R^2:x-tu\in I\}
     =R(g,0)+R(t,1),
\qquad M=I\times\{0\},
\tag{2}
\]
with metric \(2q_0(x)+\tau q_0(u)\), where
\[
\tau=16(nB)^2,\qquad
T=\tau^{n-1}(\tau+2nB+1).
\tag{3}
\]
Then
\[
\boxed{\quad (1)\quad\Longleftrightarrow\quad
\exists\ R\text{-submodule }W\subseteq E_t:
          W\not\subseteq M,\quad\Delta(W)<T.\quad}
\tag{4}
\]
Here \(\Delta\) is the Gram determinant, and one may restrict to
saturated submodules.

To prove this, the graph of \(v\in t+I\) has determinant
\[
\Delta(R(v,1))=N_{K/\mathbb Q}(\tau+2v\bar v).
\]
The positive embeddings of \(2v\bar v\) sum to \(2nq_0(v)\).
The existing trace threshold, with integral energy \(2q_0\) and bound
\(2B\), therefore gives
\[
q_0(v)\le B\quad\Longleftrightarrow\quad
\Delta(R(v,1))<T,\qquad \tau^n<T<2\tau^n.
\tag{5}
\]

Conversely, take a transverse \(W\), put \(K_0=W\cap M\), and let
\(\mathfrak a\ne0\) be its last projection ideal. The determinant
product inequality gives
\[
\Delta(W)\ge\Delta(K_0)\tau^nN(\mathfrak a)^2.
\tag{6}
\]
Every nonzero integral sublattice of \(M\), of integer rank \(d\), has
Gram matrix \(2S^{\mathsf T}S\) and determinant
\(2^d\det(S^{\mathsf T}S)\ge2\). Thus (5)--(6) force \(K_0=0\)
and \(N(\mathfrak a)=1\). The last projection \(W\to R\) is
bijective, so \(W=R(v,1)\) for a unique \(v\in t+I\). Equation (5)
proves (4). This determinant gap needs no ramification assumption;
the factor two in the metric provides it directly.

The construction has polynomial bit cost. If \(C_g,C_t\) are the
negacyclic multiplication matrices, the input Gram matrix and action are
\[
G_E=\begin{pmatrix}
2C_g^{\mathsf T}C_g&2C_g^{\mathsf T}C_t\\
2C_t^{\mathsf T}C_g&2C_t^{\mathsf T}C_t+\tau I_n
\end{pmatrix},\qquad
J_E=\operatorname{diag}(J_0,J_0),
\]
and
\[
\Delta(E_t)=2^n\tau^n|N(g)|^2.
\tag{7}
\]
A qualifying graph supplies a bounded CVP answer by taking the
preimage of one under its last projection, using integer linear algebra.

Liu--Feng--Pan's
[principal-ideal CVP preprint, Theorem 3.6](https://arxiv.org/html/2608.23828v2#S3.SS2)
proves NP-completeness for Euclidean CVP on principal power-of-two
cyclotomic ideals. Combined with (4), that theorem makes generic
relative determinant search NP-hard even for free rank-two inputs.
This consequence uses their hardness theorem; it is not an independent
Lean verification of that preprint. A quasipolynomial quantum algorithm
for the generic problem would consequently put NP in quasipolynomial
quantum time. No separation excluding that consequence is assumed here.

**The specialization to preserve.** For our original primitive problem,
the forbidden kernel is \(M_0=\pi L\), and the affine target lies in
\[
\delta\in\pi^{-1}M_0\setminus M_0,
\quad\text{equivalently}\quad
\pi\delta\in M_0,\quad\delta\notin M_0.
\tag{8}
\]
Thus its class is fixed by \(J\) on the ambient torus and has order
two. There are exactly \(2^r-1\) such nonzero classes, and the solver
only needs to succeed under \(\lambda_1(M_0)^2>B\). The CVP reduction
above does not preserve these restrictions. In particular, merely
replacing \(L\) by \(\pi^{-1}I\) would require the additional
condition \(\pi t\in I\); it does not turn an arbitrary CVP target
into an original primitive target.

The distinct
[coefficient infinity-norm hardness theorem](https://arxiv.org/abs/2611.14334)
also concerns power-of-two cyclotomic ideals and rank-two modules.
It does not establish hardness for Euclidean SVP, which remains the
unchanged objective here. Neither cited theorem disproves that objective.

The exact experiment
[relative_cvp_graph.py](../code/experiments/relative_cvp_graph.py) checks the
input matrices, determinant identity, threshold equivalence, proper
projection ideals and nonzero kernel intersections on explicit
nonramified principal-ideal CVP inputs. Its bounded-CVP comparator is
exponential enumeration. It validates the reduction on those examples,
not the hardness theorem or a quasipolynomial optimizer.
