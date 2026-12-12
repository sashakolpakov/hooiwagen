# A rational shift in the Hermitian value ideal

Let \(K=\mathbb Q(\zeta_{2n})\) with \(n\ge2\) a power of two, \(H=K^+\), and \(d=n/2\). Give a rank-one cyclotomic lattice \(I\) the squared metric \(q(x)=\operatorname{Tr}_{H/\mathbb Q}(\alpha x\bar x)/d\), with integral Gram matrix \(G\) and totally positive \(\alpha\). Write \(\nu=\alpha N_{K/H}(I)\) and \(g=(\det G)^{1/n}=N_{H/\mathbb Q}(\nu)^{1/d}\). These quantities and the ideal model are computable from the matrix and scalar action. [Rank-one representation and determinant](TRACE_BOUND_EXACT_SVP.md)

**Theorem.** Given a positive rational cap \(B\in\nu\) such that \(B/g\le 1.7342\), one can list all nonzero vectors with squared length at most \(B\) in bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\beta)\) time, where \(\beta\) includes the input and cap bit lengths. This solves exact SVP whenever the given cap also satisfies \(\mu\le B\).

The cap can also be recovered from the input. Compute the positive generator \(M\) of \(\nu\cap\mathbb Q=M\mathbb Z\) by lattice intersection. Since \(M\in\nu\), one has \(M\ge g\). A positive rational element \(B\in\nu\) of size at most \(1.7342g\) must therefore equal \(M\). The optimization promise is equivalently \(\mu\le M\le1.7342g\). A concrete family below has \(B=\mu\), with \(\mu/g=1.7336504354\ldots\). The proof uses a degree bound of 200000 for the scalar list. This is a complexity result with large fixed constants.

## Evaluation and the volume of multiplication

It suffices first to recover every totally positive \(b\in\nu\) of mean trace at most \(B\). Include \(b=B\) directly. For every other such \(b\), the nonzero ideals \((b)/\nu\) and \((b-B)/\nu\) are integral. Write \(c=1.7342\). Thus the geometric means of \(|\sigma b/B|\) and \(|\sigma b/B-1|\), over embeddings of \(H\), are each at least \(1/c\).

Set \(k=200000,\ a=62900,\ m=1600,\ s=k+a\), and \(L=k+m+1\). Take the polynomial module \(M=\bigoplus_{j=0}^k(\nu O_K)^{-j}T^j\). It evaluates integrally at each \(b\in\nu\). In the local variable \(x=sT/B\), use the Laguerre inner product with measure \(x^ae^{-x}dx\) on \([0,\infty)\). Equip a polynomial \(p\) with the Laguerre norm of \((x/s-1)^m p\). All Gram coefficients are rational since the measure's moments are factorials. The ordinary Laguerre metric in degrees through \(k\) has normalized determinant
\[
  D=\left(\frac{B}{sg}\right)^{k/2}
       \left(\prod_{j=0}^k j!(j+a)!\right)^{1/(2(k+1))}.
\]
Multiplication scales its normalized determinant by \(V^{1/(k+1)}\), where \(V\) is the Euclidean \((k+1)\)-dimensional volume of the images of an orthonormal basis. [Laguerre determinant and evaluation lemma](TRACE_BOUND_EXACT_SVP.md)

Let \(J\) be the compression of multiplication by \(x/s\) to Laguerre degrees \(0,\ldots,L-1\), in the orthonormal basis with positive leading coefficients. It is real symmetric tridiagonal. Its diagonal at index \(j\) is \((2j+a+1)/s\) and its off-diagonal between indices \(j-1,j\) is \(\sqrt{j(j+a)}/s\), by the Laguerre recurrence. On inputs of degree at most \(k\), the first \(m\) multiplications by \(x/s-1\) stay in this space. Consequently \(V\) is bounded by the product of the largest \(k+1\) singular values of \((J-1)^m\). For \(\eta=1/200\), put \(A=(1+i\eta)\mathrm{Id}-J\). Each eigenvalue \(t\) of \(J\) satisfies \(|t-1|\le |t-1-i\eta|\), and the latter quantity is at least \(\eta\). There are \(m\) omitted factors. Therefore
\[
           V\le (|\det A|/\eta^m)^m .
\]

The degree-\((k+m)\) Laguerre evaluation bound for the product polynomial at \(x_\sigma=s\sigma b/B\) is \(\sqrt L e^{x_\sigma/2}x_\sigma^{-a/2}\). Divide by \(|\sigma b/B-1|^m\) to evaluate \(p\). Taking geometric means across embeddings gives the upper bound \(\sqrt L e^{s/2}(c/s)^{a/2}c^m\). Together with the determinant formula, the logarithm of the squared product of evaluation norm and normalized determinant is bounded above by
\[
\begin{aligned}
 F={}&\log L+s+(k+a)\log(c/s)
       +\frac1{k+1}\sum_{j=0}^k\log(j!(j+a)!)\\
     &+2m\left(\log c+\frac{\log |\det A|-m\log\eta}{k+1}\right).
\end{aligned}
\]
The verifier below certifies \(F<-11.60\). The canonical-filtration evaluation lemma now gives one nonzero polynomial of degree at most \(k\) vanishing at all of the eligible \(b\ne B\). Compute it by the fixed-ring-rank quantum filtration algorithm, factor over \(K\), and filter its linear roots for membership in \(H\) and \(\nu\), positivity, and the trace cap. For each retained scalar (including \(B\)), the cofactor norm \(X=N_{H/\mathbb Q}((b)/\nu)\) satisfies \(X^{1/d}\le B/g\le c<2\) by the arithmetic-geometric mean inequality. Dyadic prescribed-norm reconstruction on \(I,b/\alpha\) lists every realizing vector. The fixed auxiliary rank, polynomial-bit rational metric, halving recursion, and bounded-error running time are as in the two underlying algorithms. [Evaluation lemma and fixed-rank filtration](TRACE_BOUND_EXACT_SVP.md) · [Dyadic prescribed-norm reconstruction](DYADIC_NORM_COMPLETION.md)

## Finite certificate and example

The verifier computes midpoints \(r_j\) of complex ball enclosures of the tridiagonal elimination pivots. Starting from the diagonal of \(A\), it forms each successive pivot from the previous midpoint and the exact squared off-diagonal. Its ball check certifies that the difference between each midpoint and the recurrence evaluated at the previous midpoint has modulus below \(\delta=2^{-70}\). Thus \(\prod_jr_j=\det(A+E)\) for a diagonal complex matrix with \(\|E\|_2\le\delta\). Each singular value of \(A\) is at least \(\eta\), so each singular value of \(1+A^{-1}E\) is at least \(1-\delta/\eta\). It follows that \(\sum_j\log|r_j|-L\log(1-\delta/\eta)\) bounds \(\log|\det A|\) above. The 96-bit ball computation gives an upper bound below \(-11.60952\) for \(F\). [Executable determinant and minimum certificate](../code/experiments/shifted_trace_bound.py)

Take \(n=64,\ p=44337281,\ r=3^{(p-1)/128}\bmod p\), \(P=(p,\zeta_{128}-r)\), \(I=P^{-1}\), \(\alpha=p\), and \(B=p\). Here \(p\) splits completely and \(p\in\nu=p(P\cap O_H)^{-1}\). The Gram is integral because \(pI\bar I=p(P\bar P)^{-1}\subset O_K\) and the normalized trace of an algebraic integer of this dyadic field is integral. Its determinant is \(p^{62}\), from the index \([I:O_K]=p\) and the metric scale \(p\). Every nonzero coset of \(I/O_K\) has coefficient numerator proportional modulo \(p\) to \((1,r^{-1},\ldots,r^{-63})\). The exact centered-residue check over all 346385 signed-rotation orbits gives minimum coefficient energy outside \(O_K\) of \(5072307184283717/1965794486472961>1\). The unit shell in \(O_K\) consists of the 128 signed monomials, so \(\mu=p\) and \(\mu/g=p^{1/32}=1.7336504354\ldots\). Extending the ideal and metric to larger dyadic fields gives orthogonal copies with the same \(\mu\), \(g\) and cap condition. [Coset proof and extension argument](TRACE_BOUND_EXACT_SVP.md) · [Finite replay](../code/experiments/shifted_trace_bound.py)
