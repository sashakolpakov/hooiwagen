# A factor-free list decoder for an affine block floor

Let \(d\mid n\) be powers of two, \(R=\mathbb Z[X]/(X^n+1)\),
\(Y=X^d\), and \(O=\mathbb Z[Y]\subset R\). Then \(R=\bigoplus_{j<d}X^jO\).
On the squared coefficient floor \(d\) with all \(d\) block parities odd,
the \(j\)-th coefficient in this decomposition is one of the \(2n/d\)
signed roots \(T=\{\pm Y^b:0\le b<n/d\}\). Position and sign masks can
further restrict this to \(T_j\subseteq T\).
Fix any integral odd-index ideal \(I\subseteq R\) and any affine
constraint \(x\in a+I\). Both may depend on the source graph.

For distinct \(t,t'\in T\), the element \(t-t'\) divides \(2\) in \(O\).
Indeed the nontrivial dyadic root \(t/t'\) has order \(2u\) and
\((1-t/t')(1+\cdots+(t/t')^{u-1})=2\). Therefore reduction modulo
**any proper odd-index ideal of \(O\)** distinguishes every pair of choices
in a lane.

## Computing all completions

For \(U\subseteq\{0,\ldots,d-1\}\), compute the ordinary lattice
\(I_U=\{w\in I:w_j=0\text{ for }j\in U\}\) and its projections
\(J_{j,U}=\{w_j:w\in I_U\}\) at the remaining coordinates. These are
\(O\)-ideals of odd index, since each contains \([R:I]O\). Their bases
and indices follow from integer kernels, projection and Hermite normal
form. Call \(U\) admissible if all these remaining ideals are proper.

For an admissible \(U\), enumerate the \(\prod_{j\in U}|T_j|\) choices on
\(U\). In each branch solve the integer affine equations
\(x\in a+I,\ x_U=t_U\). If consistent, the solutions are \(x_0+I_U\).
For each remaining lane test its list against \(x_{0,j}+J_{j,U}\). At
most one entry can pass by the divisor-of-two identity. Finally test the
assembled word against \(a+I\) and all physical masks and scores, since
the different projections need not admit a common extension. Every
permitted floor word occurs. In particular the product above bounds the
number of completions for every offset. If the source includes a dyadic
condition in addition to the odd ideal, it can be checked on the full
candidate. If the combined ideal is supplied, its odd part is accessible
by repeated saturation by \(2\).

There is a sufficient condition from the input ideal alone. Suppose that
at some odd prime \(\mathfrak p\) of \(O\), the space
\[
 W=(I+\mathfrak pR)/\mathfrak pR\subseteq (O/\mathfrak p)^d
\]
has dimension \(k\). Choose \(k\) coordinate functionals that form a
basis of \(W^*\). A vector of \(I_U\) for this set of indices reduces
to zero at \(\mathfrak p\), so every \(J_{j,U}\subseteq\mathfrak p\).
The algorithm finds an admissible \(U\) by trying sets in order of size
without computing any prime or residue field. Through size \(k\) this takes
\((2n+1)^{O(k)}\operatorname{poly}(\text{input bits})\) bit operations
including all rejected sets, all branches of the first accepted set,
and all output. Thus \(k=\log^{O(1)}n\) suffices for deterministic
quasipolynomial time. The public test can also succeed with different
prime divisors in the remaining projections.

For example, if \(\mathfrak p R\supseteq I\), the empty set qualifies and
there is at most one completion, recoverable in polynomial time. Thus a
fiber with two distinct floor words cannot use **even one** complete
odd prime fiber above the degree-\(n/d\) subfield as part of its checks,
regardless of additional primitive checks or their precision. More
generally, \(R/O\) is unramified at every odd prime, so \(k\) above equals
the sum of relative residue degrees of the primes over \(\mathfrak p\)
omitted by \(I\). Positive valuations all impose zero in their respective
residue factors.

## Where this prices a first-minimum test

In the protected block-floor reduction, every possible accepting word
at the decision threshold has a root tag and can be normalized by signed
rotation to this affine problem. Under that protection, listing these
words and testing their original scores decides the actual threshold.
A new construction using a different tag needs its own proof that
homogeneous or other tag words cannot win. Small \(k\) supplies a
positive algorithm for the protected case and a restriction on
multi-prime constructions aiming at hardness. The prime-supply
hypothesis for the existing unrestricted reduction remains open.
[Protected first-minimum test](BLOCK_FLOOR_FIRST_MINIMUM.md) ·
[Descent of a whole kernel and the earlier nine-word bound](BLOCK_FLOOR_COMPLEXITY_CONSEQUENCES.md) ·
[Cost of higher-degree consecutive-moment syndromes](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md)
