# Fixed sections of integral involutions and the size of their orthogonal blocks

Analytical note, 10 December 2026. This elementary fixed-section calculation limits the small-block reader for a specified acquired fixed section on large-minimum inputs. It does not alter the half-field parity theorem or give a lower bound for other original-word algorithms. No mathematical execution is used.

## 1. Exact projection and discriminant

Let \(L\) be a positive definite integral unimodular lattice of ordinary rank \(N\), with bilinear form \(\langle\, ,\,\rangle\), squared norm \(q\), and minimum \(\mu(L)\). Let \(S\) be a written integral isometry of \(L\) with \(S^2=1\). In particular, \(S(L)=L\) is required. Put
\[
 V_+=\operatorname{Fix}(S),\qquad A=L\cap V_+,\qquad P_+=(1+S)/2.
\]
The zero fixed-space case has no nonzero blocks and is vacuous below. Since \(S\) is rational, \(A\) spans \(V_+\). It is primitive in \(L\): if \(d x\in A\) for \(x\in L\) and a nonzero integer \(d\), then \(d(Sx-x)=0\), hence \(x\in A\).

There is an exact lattice equality, with the dual taken inside \(V_+\),
\[
                         P_+L=A^\#.                         \tag{1}
\]
Indeed, for \(x\in L\) and \(a\in A\), \(\langle P_+x,a\rangle=\langle x,a\rangle\in\mathbb Z\), giving one inclusion. Conversely, \(y\in A^\#\) defines an integral homomorphism \(a\mapsto\langle y,a\rangle\) on \(A\). Primitivity makes \(L/A\) free abelian, so this homomorphism extends to \(L\). By \(L=L^\#\), it is represented by some \(x\in L\). Then \(P_+x\) and \(y\) have the same pairings with the spanning lattice \(A\), so they are equal.

Consequently
\[
                       2A^\#=(1+S)L\subseteq A.             \tag{2}
\]
Thus the finite discriminant group \(A^\#/A\) has exponent at most two. This uses the actual original form, not a rescaled fixed-section metric.

## 2. Every actual orthogonal block is large when the original minimum is large

Suppose an acquired decomposition is an equality of lattices
\[
                              A=\mathop{\perp}_{j=1}^{u} A_j,
\]
where each nonzero \(A_j\) has rank \(b_j\). Mere orthogonality of finite-index sublattices is not sufficient. Taking duals gives \(A^\#=\perp_j A_j^\#\). Equation (2) implies \(2A_j^\#\subseteq A_j\) for every \(j\). An integral rank-\(b_j\) Gram matrix presents its discriminant group with at most \(b_j\) generators. Hence
\[
                 \det\operatorname{Gram}(A_j)
                   =|A_j^\#/A_j|\le 2^{b_j}.              \tag{3}
\]
The elementary Hermite bound \(\gamma_b\le b\) follows by applying Minkowski's convex-body theorem to cubes in orthonormal coordinates and taking a decreasing limit of their side lengths. Since every nonzero word of \(A_j\) is an original word of \(L\), (3) gives
\[
 \mu(L)\le\mu(A_j)
 \le\gamma_{b_j}\det\operatorname{Gram}(A_j)^{1/b_j}
 \le 2\gamma_{b_j}\le2b_j,
 \qquad\boxed{\ b_j\ge\mu(L)/2\ }.                       \tag{4}
\]
This holds for every nonzero block, not just the largest one. In particular, if \(\mu(L)\ge cN\) for fixed \(c>0\), every such block has rank at least \(cN/2\). The hypothesis of a reader requiring maximum block rank \(O(\log^2 N)\) is absent for all sufficiently large \(N\). This is a failure of that sufficient small-block condition, not a complexity lower bound for the fixed section itself.

## 3. Application and acquisition scope

The [half-field source](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/A_HALF_FIELD_TEST_FOR_THE_CRITICAL_FRICKE_BIT.md), reviewed in the historical immutable snapshot at SHA256 1a20b850920b43fa612d3563ed20a190cc69b7da1eb64dde79de1506b7b8bfe5, was read in full. On its successful prescribed-generation branch, the canonical unary lattice \(I\) is ordinary integral unimodular and \(Sx=\delta\gamma(x)\) is an integral involutive isometry. Its section is exactly \(A=I\cap\operatorname{Fix}(S)=I\cap wF\). Thus (4) applies to each actual orthogonal block used by its final fixed-section reader. That reader explicitly charges \(n^{O(1)}2^{O(b)}\operatorname{poly}(\beta)\), plus decomposition acquisition, and only gives its stated strict quasipolynomial conclusion under a small-\(b\) hypothesis. This calculation does not question its parity identity or the prescribed shell's occupied fixed section.

For written \(S\), the actual \(A\) is acquired by the integer kernel of \(S-1\) in an original lattice basis. Exact rational linear algebra and HNF compute that primitive kernel and its Gram with polynomial dependence on dimension and original input bit length. Equations (1)--(4) require no enumeration, shell witnesses, supplied minimum, new modular-form claim, or orthogonal decomposition oracle. If a decomposition is supplied or acquired separately, its equality with \(A\) and orthogonality can be checked exactly; discovering it retains the cost of that algorithm.

Source scope: the cited half-field snapshot supplies the application and reader contract only. Its prescribed-generation and parity-theorem dependencies are not newly reproved here. The projection, exponent-two discriminant, and block-rank bounds have complete elementary proofs above. Arbitrary sublattices of \(A\), changed metrics, affine/capped sections, and alternative processing of the joint original lattice are outside this statement.

Source-version scope: the linked immutable public half-field source preserves the complete reviewed historical prefix byte-for-byte. Its later appended sections are not imported or newly certified by this note.

Reviewed private precursor: SHA256 `cfb118d6beb73dafd8b64a187d76b35a73f64960e44d0139d9d11d89d186bfb9`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
