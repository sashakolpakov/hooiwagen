# Selecting physical windows by the error in a tensor contraction

Fix a written alphabet product of length \(n\). A guard specifies the words at a tested positive energy. There is one string per physical word. Let \(I(x)\) be the indicator of passing both the guard and the original lattice check. A fully specified string can be checked in polynomial bit time. We seek exact prefix counts and the uniform state on the occupied shell. The procedure uses an input-computed list of tensor trains, or equivalently layered weighted automata in the same physical order. It does not require any minimizing path at initialization.

Use real rational path functions \(0\le b_j(x)\le1\) for \(1\le j\le m\), and put \(P=\prod_j b_j\) pointwise. The following two choices are available on the split-prime coefficient input.

* Use the rational filter \(K\) which equals one on native guarded words, is at most \(1/4\) on foreign ones and is zero off the guard. Use \(b_j=K\) and \(m=\lceil\log_4(16\sqrt M)\rceil\) for an upper bound \(M\ge1\) on the number of strings. Then \(\|P-I\|_2\le1/16\). Each \(K\) is a sum of small-counter automata, encoded by their direct sum. The number \(M\) enters through its bit length. [Native rational filter](CYCLIC_KERNEL_TENSOR_STATE.md)
* Alternatively use a product of individual Boolean tests. If their conjunction is known to equal the native test, \(P=I\) exactly. For a bounded raw score equality \(y(x)=0\), test divisibility by a panel of primes whose product exceeds \(\max |y|\). For a native congruence one can split into the disjoint raw carries and add the counts, or test the bounded product of differences as in the rational filter. In the latter case each prime tests membership in the set of allowed carry residues, and the product of the primes must exceed the bound on the product of differences. Include the guard. All costs of the individual tests and of all carries are charged.

### One-sided approximate multiplication

Choose written rational tensors \(A_0=1,A_1,\ldots,A_m\) on the same strings. Define the pointwise defects \(e_j=A_j-b_j A_{j-1}\). A tensor need only approximate **one multiplication** at a time. In a tensor train, pointwise products use tensor products of local matrices and sums use direct sums. Squared norms or inner products on a prefix are contractions along one physical string. Ordinary tensor-train rounding is one way of proposing \(A_j\). The certificate uses exact contractions of the written rational results, including any error in those proposals. [Oseledets, tensor-train arithmetic and rounding](https://epubs.siam.org/doi/10.1137/090752286)

For each \(j\), use a nonnegative, cheaply contractible \(u_j\) satisfying \(u_j\ge(\prod_{i>j} b_i)^2\) pointwise. The constant one works. For Boolean tests one may use any product of a few of the later tests. For a repeated filter, a cheap necessary Boolean guard \(h_j\) gives \(u_j=h_j+(1-h_j)4^{-2(m-j)}\), since outside the guard every word is foreign or excluded. The guards may differ with \(j\), and may be optimized against the actual defects.

On a physical prefix \(\pi\) compute
\[
 D_\pi=m\sum_{j=1}^m\ \sum_{x\succeq\pi}e_j(x)^2u_j(x).
\]
This is nonnegative and additive over digit children. Expanding the recurrence gives \(A_m-P=\sum_j e_j\prod_{i>j}b_i\). Cauchy–Schwarz proves
\[
                  \|(A_m-I)|_\pi\|_2\le \sqrt{D_\pi}+1/16.
\]
In particular there is no stability assumption on a truncated tensor between multiplications.

### Two-sided contraction uses only errors on the same word

Choose a second bank \(C_0,\ldots,C_m\) with \(C_m=1\), working backwards. Put \(d_k=C_{k-1}-b_k C_k\). Use the corrected tensor
\[
                  T=A_m-\sum_{j=1}^m e_j C_j .
\]
An exact identity on every physical word is
\[
                  T-P=-\sum_{j<k}e_j d_k\prod_{j<i<k}b_i .
\]
Indeed \(C_j=\prod_{i>j}b_i+\sum_{k>j}d_k\prod_{j<i<k}b_i\) by backward substitution. Insert this in the forward expansion. For each pair choose a priced nonnegative \(u_{jk}\ge(\prod_{j<i<k}b_i)^2\). With \(s=\binom m2\), the replacement for \(D_\pi\) is
\[
                  D_\pi=s\sum_{j<k}\ \sum_{x\succeq\pi}
                                   e_j(x)^2 d_k(x)^2 u_{jk}(x).
\]
The same norm bound holds for \(T-I\). If \(s=0\) the correction is exact for \(P\). Every term sees the same word on both sides. If for every ordered pair the two errors have disjoint support on the intervening accepted paths and the chosen guards enforce those disjointnesses, \(D_{\emptyset}=0\). Either individual direction can then have exponentially large squared error. More generally this procedure pays for the measured joint error. It never estimates it by multiplying the two marginal error masses.

Given fixed finite banks of candidate path functions at each step, one can choose their coefficients from the input. In the forward formula \(D_{\emptyset}\) is a sum of nonnegative quadratic forms in all the coefficients of the \(A_j\), with the prescribed endpoint. In the two-sided formula first fix the forward tensors. Minimizing \(D_{\emptyset}\) over all the backward bank coefficients is again one rational least-squares problem because only \(d_k\) depends on those coefficients. One can also reverse the roles with the other side fixed. The Gram entries use the same bounded number of train products as a pinned error calculation. Exact elimination works with singular Gram matrices. This buys the best coefficients in the fixed linear bank on the fitted side. Joint global optimization over both unknown banks is a different problem.

### Exact prefix counts from a squared-error budget

Use \(T=A_m\) in the one-sided case. If \(D_\pi\le1/64\), then \(\|(T-I)|_\pi\|_2\le3/16<1/4\). Let \(h(a)=3a^2-2a^3\). Both \(0\) and \(1\) are fixed points with zero derivative. For \(v\in\{0,1\}\) and any real \(a\),
\[
       |h(a)-v|\le (3+2|a-v|)|a-v|^2 .
\]
Consequently \(\left|\sum_{x\succeq\pi}h(T(x))-\#\{x\succeq\pi:I(x)=1\}\right|<(3+1/2)/16<1/2\). Round to obtain the **exact integer count**. This conclusion holds even when that count is exponential. Replacing the cubic with the squared norm would generally introduce an error proportional to the square root of the count. Two and three pointwise copies of the final tensor compute the cubic sum.

For a prefix with \(D_\pi>1/64\), subdivide by the next physical digit. At a full string use the original verifier. At each depth all prefix budgets sum to \(D_{\emptyset}\); at most \(64D_{\emptyset}\) exceed the threshold. Starting from any prefix therefore takes at most \(1+O(n|\mathcal D|(1+D_{\emptyset}))\) pinned evaluations or leaf checks for alphabet \(\mathcal D\). A tighter observable bound uses the actual number of subdivided prefixes, useful when a few very large errors share long prefixes. The prefix count routine gives ordinary rank/unrank and reversible conditional preparation of the uniform native state. State-synthesis precision enters through the working bit length. An empty count is an exact negative answer. Apply this to every required energy, charging the entire grade or cap search.

The complete cost is polynomial in the written tensor dimensions, bit lengths, \(m,n,|\mathcal D|\), bank and guard costs and \(1+D_{\emptyset}\). For instance, \(T\) is a sum of \(m+1\) train products with a constant number of factors each. A joint error term also has a constant number of factors beyond its explicitly charged guard. Bit growth is bounded using common denominators of the finite cores and the logarithm of the path count. Approximate SVD proposals can be rounded to rational cores and their construction time must be included. For an explicit bank the least-squares construction needs no truncation oracle.

Thus a quasipolynomial measured joint error and quasipolynomial written resources suffice for the whole remaining prefix tree, including failed prefixes. This permits nonzero errors on exponentially many physical paths. The theorem does not supply an a priori bound on that error for the unrestricted tower input. In particular, the physical ordering is part of the price; an inexpensive verifier with interleaved coordinates need not have small train dimensions in a separated ordering.
