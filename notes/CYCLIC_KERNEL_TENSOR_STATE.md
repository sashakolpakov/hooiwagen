# Preparing the initial state by contracting cycles of physical words

This construction lets the feature vector itself have exponentially many coordinates. It uses up to \(2d+1\) copies of the physical word graph. The matrix tested by the algorithm has only \(d+1\) rows. Its entries are moments of a common operator on the large feature space. The cyclic permutation identity also appears in quantum estimation of functionals of density operators. Here each cycle is summed by an exact graph transfer, and pinning one copy gives the normalization needed for state preparation. [Ekert et al., direct estimation of quantum-state functionals](https://arxiv.org/abs/quant-ph/0203016)

## Inputs and a rational residue filter

The physical words on a positive energy shell are paths of a written layered graph. For a pure word state assume one path per word. Let \(\phi(x)\) be a real feature vector and suppose only its rational kernel \(\kappa(x,y)=\langle\phi(x),\phi(y)\rangle\) is written. For example \(\phi(x)=\bigotimes_i v_i(x_i)\) has kernel \(\prod_i\langle v_i(x_i),v_i(y_i)\rangle\). These local vectors may depend on the graph state. More generally allow a kernel given by a written linear transfer on a pair of paths in the common ordering. A cycle of \(j\) copies then has at most the \(j\)-th power of the single-graph state count times the \(j\)-th power of the pair-kernel transfer size, with edge choices charged as well.

Use a rational filter \(K(x)\) that is one on every target and in \([0,\epsilon]\) elsewhere. On the original coefficient shell and its centered or uncentered raw linear lift \(a(x)\), take any bound \(|a(x)|\le pB\). A direct construction takes \(L>(2B+1)\log_2(2pB+1)/\epsilon\) distinct small primes, and averages the \(L\) indicators
\[
       a(x)\bmod q\ \in\ \{pj\bmod q:\ -B\le j\le B\}.
\]
Every native word passes every indicator. For a foreign word each accepting prime divides the nonzero integer \(\prod_{j=-B}^B(a(x)-pj)\), which has absolute value at most \((2pB+1)^{2B+1}\). Thus \(K(x)\le\epsilon\) there. Only one small counter at a time per physical copy is needed after expanding the average. For a packed, bounded integer equality \(a(x)=0\), use the single factor \(a(x)\) in this proof. Its size enters only logarithmically. Grades with no large wrap bound can alternatively use the character construction with certified finite precision. [Cyclic character filter](CYCLIC_CHARACTER_FILTER_STATE.md)

## Cyclic moments without forming the operator

Write \(v=\phi(x)\), pick rational \(\epsilon<\tau<1\), and use the following matrices only in the proof:
\[
    G=\sum_x vv^\mathsf T,\quad G_K=\sum_x K(x)vv^\mathsf T,\quad
    C=G_K-\tau G.
\]
For \(j\ge1\),
\[
 \operatorname{tr} C^j
   =\sum_{x_1,\ldots,x_j}\ \prod_{i=1}^j
       (K(x_i)-\tau)\,\kappa(x_i,x_{i+1}),\qquad x_{j+1}=x_1 .
\]
This follows by multiplying \(j\) rank-one matrices and taking the trace. For \(j=1\) use the diagonal kernel. Expand each \(K-\tau\) as its \(L\) tests and a constant, run the \(j\) physical copies together in their common order, and apply the local pair kernels around the cycle. This computes the signed total exactly. A prefix moment \(\operatorname{tr}(G_\pi C^j)\), with \(G_\pi=\sum_{x\succeq\pi}vv^\mathsf T\), adds one pinned copy and omits its \(K-\tau\) factor. The \(j=0\) case is a single pinned sum of \(\kappa(x,x)\).

Build the rational Hankel matrix \(H_{ij}=\operatorname{tr} C^{i+j+1}\) for \(0\le i,j\le d\). Exact symmetric elimination decides whether there is a rational vector \(q\) with \(q^\mathsf T Hq>0\), and returns one if so. For \(Q(z)=\sum_{i=0}^d q_i z^i\), this tested scalar equals \(\operatorname{tr}(C Q(C)^2)\). The test costs \(S^{O(d+1)}\) bit operations for \(S\) polynomial in the written graph and local kernel sizes, input bit lengths, \(B\), \(1/\epsilon\), and \(d\), for the native rational filter. The packed equality version replaces the wrap and energy factors from the filter by a polynomial in \(\log(2+\max|a|)\). Other graph costs remain. To bound rational bit growth, use common denominators for the written rational entries. Each term has at most a linear number of layers times copies of such factors. The logarithm of the number of terms is polynomial in depth, number of copies and log branching. The final rational matrix has only \(d+1\) rows.

On success, give word \(x\) weight \(v^\mathsf T Q(C)^2v=\|Q(C)v\|^2\). Its prefix mass is the corresponding linear combination of \(\operatorname{tr}(G_\pi C^j)\). These are nonnegative rational masses, and the total is positive because a strictly positive tested scalar is impossible at zero total. Conditional rotations prepare their normalized square roots. Their expected filter value is
\[
       \frac{\operatorname{tr}(G_K Q(C)^2)}
            {\operatorname{tr}(G Q(C)^2)}>\tau .
\]
Since the filter is at most \(\epsilon\) off target and one on target, the actual target probability exceeds \((\tau-\epsilon)/(1-\epsilon)\). Thus the Hankel matrix itself certifies a physical initial state before any accepting path is named. At the first occupied native energy the target words are exactly the minima.

The same certificate yields a deterministic witness. Price the signed mass
\[
        m_\pi=\sum_{x\succeq\pi} (K(x)-\tau)\|Q(C)\phi(x)\|^2 .
\]
Use the same cycles with the first copy pinned and its \(K-\tau\) factor included. The root mass is strictly positive and the child masses sum to their parent's. Follow any child of positive mass. At a leaf a positive mass requires \(K(x)>\tau\), which can occur only at a genuine target. This uses at most one search down the original physical digit tree and exact rational comparisons.

## When the test must succeed

If \(C\) has at least one positive eigenvalue and at most \(d\) distinct negative eigenvalues, take \(Q\) to be the product of \(z-\lambda\) over those distinct negative values. All negative terms in \(\sum_\lambda \lambda Q(\lambda)^2\) then vanish while a positive term remains. This real witness implies an open set of positive quadratic evaluations and hence a rational witness. The algorithm learns it from the small Hankel matrix. Multiplicities, the number of distinct positive eigenvalues, the dimension of the feature tensor, and the cost of finding the unknown negative eigenvalues never enter the test.

There is a second guarantee for a dispersed negative spectrum. Let \(a>0\) be a positive eigenvalue, \(T_-=\sum_{\lambda<0}|\lambda|\) with multiplicity, and \(D\ge\max_{\lambda<0}|\lambda|\) with \(D>0\). If
\[
                      a(1+a/D)^{2d}>T_- ,
\]
then \(Q(z)=(1+z/D)^d\) gives a positive trace, since its magnitude on the negative spectrum is at most one. This certificate also holds if there are many distinct negative eigenvalues. The displayed quantities suffice for the existence proof and need never be supplied. On any input, positive inertia of \(H\) is the exact criterion for success of this degree-\(d\) procedure.

## An exact decision on shells with few spectral values

When the feature vectors of the physical words are linearly independent, a negative semidefinite \(C\) certifies that the shell is empty of native words. Indeed if \(x_*\) is native there exists a dual vector \(c\) with \(\langle c,\phi(x)\rangle=\mathbf1_{x=x_*}\), hence \(c^\mathsf T Cc=1-\tau>0\). In the other direction a shell containing only foreign words has \(C\preceq0\) for any kernel. Independence can hold by construction on every shell. Taking strictly positive definite local digit kernels and their tensor product gives a strictly positive definite Gram on the full digit box and on every subset of distinct words.

Here is an input check for the negative conclusion without forming \(C\). Form the positive semidefinite matrix \(M_{ij}=\operatorname{tr} C^{i+j+2}\), \(0\le i,j\le d\), by at most \(2d+2\) copies. A vector in its nullspace is precisely a polynomial \(P\) of degree at most \(d\) vanishing at every nonzero eigenvalue, because its quadratic value is \(\sum_\lambda \lambda^2P(\lambda)^2\). If the nullspace is nontrivial, take a monic polynomial of smallest degree in it. By interpolation it is the product of \(z-\lambda\) over all distinct nonzero eigenvalues, including the empty product at \(C=0\). Exact rational elimination finds it, and univariate root isolation decides if any of these eigenvalues is positive. Equivalently, on this branch any positive eigenvalue already makes the earlier test \(H\) pass. Thus a failed \(H\) together with a singular \(M\) proves \(C\preceq0\). With independent word features this is a genuine empty-shell certificate. With at most \(d\) distinct nonzero eigenvalues this pair of tests decides the shell unconditionally and a positive answer returns a witness. All tested grades and false trial kernels must be charged in an optimization procedure.

For polylogarithmic \(d\) and quasipolynomial \(S\) the complete preparation is quasipolynomial. A failed test excludes all filters of this degree for this centered operator; it does not exclude physical target words. A proof that an input-chosen kernel always passes with affordable \(d\) at a first shell, or converts a failure into a preserving cut with the same total bound, would complete the coverage step. [Full-shell threshold tensor](THRESHOLD_PRODUCT_TRANSFER.md)
