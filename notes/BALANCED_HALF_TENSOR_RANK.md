# A rank bound for tensors of exact balanced-half matches

Let \(P\) be the coefficient lattice defined by the original split prime \(p\) and primitive root \(\omega\). Work at its true squared minimum \(B\), and put \(h=\lceil B/2\rceil\) and \(\mathcal H=\{u\in\mathbb Z^n:q(u)\le h\}\). Write \(\sigma(u)=u(\omega)\bmod p\). Form the matrix on the ordered half words
\[
 A_{u,v}={\bf1}_{\sigma(u)=\sigma(v),\ q(u-v)=B}.
\]
The diagonal is excluded by the positive energy \(B\). This is the exact indicator for genuine first-shell differences on a product source in which one half word is read before the other. [Balanced split counts](BALANCED_SPLIT_SHELL_COUNT.md)

Let \(K\) be the number of original residue labels for which some entry of \(A\) is one. On grouping rows and columns by \(\sigma\), the matrix is block diagonal with \(K\) nonzero blocks. Each nonzero block has at least one singular value at least one, since it has an entry equal to one. The block rows and columns have size at most \(M=2n+1\) by the obtuse half-fiber bound, so all its singular values are at most \(M\). Thus for every real or complex matrix \(T\) of rank at most \(R\),
\[
                \|A-T\|_{\mathrm F}^2
                \ \ge\ \max(K-R,\ \|A\|_{\mathrm F}^2-R M^2,\ 0).
\]
These are the two lower bounds from singular-value truncation. A tensor train of bond dimension \(R\) across this order has flattening rank at most \(R\), including after restricting to the feasible half-word domains. Its squared error here is the unnormalized sum over the ordered pairs of physical half words.

For any shortest word \(f\), write \(W(f)=\prod_i(1+|f_i|)\). Its at least \(W(f)/(1+2s(f)+\|f\|_1)\) signed allocations give entries equal to one. Within one native residue label, at most \(M\) such allocations can represent the **same** \(f\): once \(u\) is supplied, \(v=u-f\) is fixed. Consequently
\[
                K\ \ge\
                \frac{W(f)}{M(1+2s(f)+\|f\|_1)}.
\]
On the typical hard native primes described by the balanced split count, \(W(f)>2^{.033465n}\) for every shortest \(f\). Thus even a single shortest orbit forces an exponentially large bond dimension for an inverse-quasipolynomial relative improvement in this squared error or for quasipolynomial absolute error. The statement is a restriction on the ordering and the physical pair source.

## Nearly separated orderings and bounded residue masks

Consider a cut where some left-half digits of \(u\) are read on the right and some right-half digits of \(v\) are read on the left. Let \(c\) be the total number of these displaced digits, and let \(J=2\lfloor\sqrt h\rfloor+1\). Fix their values. This partitions the cut matrix into at most \(J^c\) disjoint rectangles. Within any rectangle the unknown row digits belong only to \(u\), and the unknown column digits only to \(v\). Their individual half-energy constraints still factor because the moved digits are fixed. Native membership is still equality of original labels. The restrictions of \(T\) to the rectangles all have rank at most \(R\). Summing the block bounds in the unpinned digits gives
\[
                  \|A-T\|_{\mathrm F}^2\ge K-RJ^c.
\]
Indeed the count of nonzero label blocks over all the rectangles is at least \(K\). Each kept native pair contributes once to some rectangle, and a label may occur in more than one.

This argument also covers filtering the error to a specified set of reports of small-modulus additive tests on both halves. Fix all left reports and all right reports. In the resulting rectangles any Boolean combination of tests of their values is fixed. If the product of their moduli is \(Q\), there are at most \(Q^2\) further subdivisions. For an unweighted accepted set of reports, let \(K_{\rm kept}\) count the native labels with at least one accepted pair. Squared error summed only over this accepted domain is at least \(K_{\rm kept}-RJ^cQ^2\). One can use the exact number of nonempty accepted rectangles instead of \(J^cQ^2\). Consequently quasipolynomially many such rectangles retaining an inverse-quasipolynomial fraction of labels preserve the exponential obstruction on typical hard primes. More strongly interleaved digit orders, residue tests with large interfaces, nonproduct domains and gates that retain only a few labels are distinct cases for algorithm design.

## Exact finite check

On the previously studied \(n=8,p=881,\omega=767\) input, the original ball verifies minimum seven. The replay finds 1,120 matching pairs on 336 original labels, with exact matrix rank 736. Exchanging one digit of each half across the cut gives 822 nonempty blocks among its five occupied rectangles, with ranks summing to 900. A further parity mask keeps 560 matching pairs on 224 original labels in eight occupied rectangles, with ranks summing to 492. The projected rank computations use only blocks in a single residue class at a time. This verifies the matrix interpretation and counts on the finite input. It does not address the performance of a different digit ordering. [Exact replay](../code/experiments/balanced_half_tensor_rank.py)

Complete-site orders and canonical allocation reduce the representation burden to actual shortest words. [Interleaved rank bounds](INTERLEAVED_NATIVE_SHELL_RANK.md)
