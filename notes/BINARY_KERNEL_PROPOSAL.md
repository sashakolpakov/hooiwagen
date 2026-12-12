This finite quantum proposal has been **refuted as a uniform primitive
solver**. The exact minimum-19 counterexample in
[the certificate](experiments/profile_cover_counterexample.md) satisfies
the strict kernel promise but gives success probability zero for all
64 prescribed bases. The proposal and normalization below remain
well-defined; their proposed uniform coverage statement (5) is false.
This does not refute a different algorithm or the full exact-SVP goal.

Let \(D=rn\), \(\Pi=1-J\), \(K=\Pi L\),
\(C=\delta+K\ne K\), and suppose
\(\lambda_1(K)^2>B\ge1\). A successful output is any \(v\in C\)
with \(q(v)\le B\). This is the promised bounded primitive search
in [PRIMITIVE_COSET.md](PRIMITIVE_COSET.md), including nonfree modules
and arbitrary integral bases and invariant integral metrics.

Use the units \(u_j=a_j\pi^{-j}\), \(0\le j<n\), from
[binary normalization](BINARY_RAMIFIED_NORMALIZATION.md), and put
\(W_s=u_s(J)\) for \(s<n\), \(W_s=u_{s-n}(J)^{-1}\) otherwise.
These are integral automorphisms of every input module. They preserve
the entire kernel: the preconditioning changes the basis presented to
LLL, not the kernel's point set. The metric distortion bound for the
different scalars \(a_j\) does not imply a probability bound here.
For each \(s<2n\), apply deterministic exact LLL to the **kernel** basis
\(\Pi W_s\), giving an integral unimodular \(T_s\) and

\[
 M_s=\Pi W_sT_s,\qquad
 H_s=M_s^{\mathsf T}GM_s
     =A_s\operatorname{diag}(d_{s,i})A_s^{\mathsf T},\qquad
 c_s=-M_s^{-1}\delta.
\tag{1}
\]

Fix its rules as follows: \(\delta_{\rm LLL}=3/4\); begin with
column \(k=2\); size-reduce that column against \(k-1,\ldots,1\)
in descending order, rounding each coefficient to
\(\lfloor\mu+1/2\rfloor\). On Lovasz equality advance; on a
strict violation swap columns \(k-1,k\) and set
\(k=\max(k-1,2)\). Every arithmetic operation is exact. The
[implementation](../code/experiments/deterministic_gram_lll.py) replays its
unimodular basis, Gram--Schmidt data, size bounds and Lovasz inequalities
over the rationals. This fixes the basis-selection rule in the proposed
structural statement; an existential choice of reduced basis would be
insufficient.

Here \(A_s\) is unit lower triangular and all \(d_{s,i}>0\).
The columns of \(M_s\) are a basis of exactly \(K\). Also
\(2c_s\in\mathbb Z^D\), since \(2L\subseteq\pi L\).
No short vector, minimum value, or theta normalization is used in (1).
For fixed rank, computing all \(2n\) bases and their rational data
takes polynomial bit complexity in the original input length. The
binary units have coefficient bit length \(O(n\log n)\); evaluating
them on the input action and exact LLL preserve polynomial bit length.

Choose \(s\) uniformly and choose \(D\) independent fair bits.
Starting at \(i=D\) and proceeding downwards, compute

\[
 h_i=c_{s,i}-\sum_{j>i}(A_s)_{ji}(z_j-c_{s,j}),\qquad
 z_i\in\operatorname*{argmin}_{k\in\mathbb Z}|k-h_i|.
\tag{2}
\]

There is one nearest integer except at a half-integer. In that case
the \(i\)-th bit selects either endpoint with probability one half.
At other steps that bit is ignored. Output \(v=\delta+M_sz\).
All possible outputs lie in \(C\), and there are at most \(2^D\)
outputs per basis. This is a polynomial-size exact rational computation
from \(D+\log_2(2n)\) fair bits. Intermediate integer bit lengths
are polynomial by the descending triangular recurrence.

Keep the bits and reversible arithmetic registers. This gives a finite
coherent proposal whose good predicate is the exact integer comparison
\(q(v)\le B\). Amplitude amplification acts on these uniform input
bits; no pure state on distinct lattice points, uncomputation of their
preimage counts, or approximate rotation is required. The proposal's
preparation and inverse have polynomial gate cost by reversible
simulation. Circuit semantics have not been formalized in Lean.

The success probability has an exact geometric formula. For \(v\in C\)
define

\[
 r_s(v)=A_s^{\mathsf T}M_s^{-1}v,\qquad
 t_s(v)=\#\{i:|r_s(v)_i|=1/2\},\qquad
 \mathcal P_s=\{v:|r_s(v)_i|\le1/2\ (1\le i\le D)\}.
\]

Then

\[
\boxed{\Pr[v\mid s]=
 \begin{cases}2^{-t_s(v)},&v\in C\cap\mathcal P_s,\\
 0,&v\notin\mathcal P_s.
 \end{cases}}
\tag{3}
\]

To prove (3), set \(z=M_s^{-1}(v-\delta)\in\mathbb Z^D\).
Along its descending path in (2),
\(z_i-h_i=(z-c_s)_i+\sum_{j>i}(A_s)_{ji}(z-c_s)_j=r_s(v)_i\).
Thus a coordinate outside the stated interval excludes the path; every
strict interior coordinate is forced, and every boundary coordinate
uses one fair bit. The other bits are unrestricted. This proves the
preimage count \(2^{D-t_s(v)}\), including all normalization factors.

Consequently the exact probability of bounded success is

\[
 p=\frac1{2n}\sum_{s<2n}
       \sum_{\substack{v\in C\cap\mathcal P_s\\q(v)\le B}}
                       2^{-t_s(v)}.
\tag{4}
\]

The proposed sufficient structural statement was the following.
For every promised yes input of bit length \(\ell\), there exist
\(s<2n\) and \(v\in C\cap\mathcal P_s\), with \(q(v)\le B\),
such that

\[
\boxed{t_s(v)\le C_r\bigl((\log_2 n)^2+\log_2(\ell+1)\bigr).}
\tag{5}
\]

If (5) holds, (4) gives
\(p\ge(2n)^{-1}2^{-C_r(\log_2 n)^2}(\ell+1)^{-C_r}\).
The bounded amplification routine already analyzed in
[GIBBS_FACTORY.md](GIBBS_FACTORY.md) then gives primitive search in
\(\operatorname{poly}_r(\ell)n^{O_r(\log n)}\) time. If
\(C\cap\{q\le B\}=\varnothing\), the success probability is zero;
no false positive is accepted.
Every run has the same prescribed cutoff. The existing ramified-layer
reduction would give the full exact-SVP target. This is a conditional
implication: **(5), and every positive uniform lower bound on (4) for
this fixed family, is contradicted by the exact counterexample.**

The order of preprocessing matters. Reducing \(L\), then forming
\(\Pi W_sT\), fails on an explicit isometric unit distortion of the
nonfree degree-32 minimum-three lattice. All 64 choices have zero good
probability; their supports of two or four points were completely
audited over the rationals. That failed variant is retained in
[binary_nearest_plane.py](../code/experiments/binary_nearest_plane.py) and its
[data](../code/experiments/binary_nearest_plane.json).
Reducing the actual kernel in (1) succeeds on this input.

The corrected [implementation](../code/experiments/binary_kernel_proposal.py)
and its [exact support data](../code/experiments/binary_kernel_proposal.json)
check eleven inputs: standard degrees 2--16, the norm-97 input, the
nonfree minimum-three input, its minimum-54 metric deformation, quartic
unit powers 2, 8 and 32, and the nonfree unit distortion. In each case
the identity-unit kernel basis has good probability one. This proves
only a \(1/(2n)\) lower bound for the full mixture on these inputs.
The test routine uses only \((G,J,\delta,n,B)\), never a supplied
shortest vector or a list of minima. These finite checks provide no
uniform bound for arbitrary growing-degree inputs, and no part of
this proposal has been added to the Lean theorem audit.

A further [metric stress check](../code/experiments/kernel_metric_probe.py)
uses \(F=1+J+J^3\) and \(H=8G+F^{\mathsf T}GF\) on the base
nonfree module. The complete base minimum set gives
\(\min_{q(v)=3}q(Fv)=7\), hence primitive minimum \(31\).
The kernel has minimum at least \(36\): \(F\) is injective and
preserves \(K\), so every nonzero \(y\in K\) satisfies
\(8q(y)+q(Fy)\ge8\cdot4+4\). Since \(F=1\bmod\pi\),
every point of \(C\) outside the base minimum set has energy at
least \(8\cdot5+3=43\). The finite base certificates are research
verification data, not input to the proposal.
The [stress data](../code/experiments/kernel_metric_probe.json) records the
result for the fixed deterministic algorithm above. Earlier PARI-LLL
measurements are retained separately; their basis indices must not be
attributed to this exact algorithm.
