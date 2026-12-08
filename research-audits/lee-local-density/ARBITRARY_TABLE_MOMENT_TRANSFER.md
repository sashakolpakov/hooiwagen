# What odd-prime moment checks retain under arbitrary dyadic symbol placements

Let \(q\) be an odd prime, \(N\) a power of two, \(R=\mathbb Z[X]/(X^N+1)\) and \(d=rN\). Assign each \(a\in\mathbb F_q\) an arbitrary symbol \(w_a\in R^r\). All tracks, positions, signs and coefficients may depend on \(a\). Let \(L_k\) be the \(R\)-span of \(\sum_a z_aw_a\) for \(z\in\mathbb Z^q\) of exact sum zero with \(\sum_a a^jz_a=0\bmod q\) for \(0\le j<k\). These are the homogeneous checks in the odd-prime-conductor construction. [Liu–Feng–Pan, §3.1](https://arxiv.org/html/2609.01469v2#S3.SS1)

Put \(u_a=w_a-w_0,\ D=\max_a\|u_a\|_1\) in the coefficient basis and \(M=\max(1,\lceil8D\rceil)\). If each symbol has one-norm at most \(W\), then \(D\le2W\). For \(1\le k\le\sqrt q/2\),
\[
                         [L_1:L_k]\le M^{d}.                            \tag{1}
\]
If \(q^f>M^d\), where \(f=\operatorname{ord}_{2N}(q)\), all the checks together give **exactly \(L_1\)**. Thus every difference \(u_a\) is already an actual transferred homogeneous word. For \(N\ge4\), \(q\equiv3,5\bmod8\) gives \(f=N/2\), so \(q>M^{2r}\) suffices at every such \(N\).

## An additive character in a small box

The rotations \(X^j u_a\), \(0\le j<N\), span \(L_1\) integrally. We have \(qL_1\subseteq L_k\subseteq L_1\). The case \(D=0\) is immediate. Every character of \(L_1/L_k\) extends additively to \(\mathbb Z^d\), by putting the embedding of \(L_1\) into Smith form and taking the required roots in \(\mathbb R/\mathbb Z\). This covers deficient rank and nonsaturated \(L_1\). Pick one extension per character in the \(d\)-torus. Two in the same box of the \(M\)-mesh differ by a character \(\theta\) that vanishes on \(L_k\), is nonzero on \(L_1\), and admits coefficient representatives of absolute value at most \(1/M\).

For each \(j\) define \(P_j(a)\in\mathbb F_q\) by \(\theta(X^ju_a)=P_j(a)/q\bmod1\). The readings are \(q\)-torsion because \(qL_1\subseteq L_k\). The integral exact-sum-zero words map onto the finite-field moment kernel: take integer lifts of its coordinates, then subtract their entire sum, divisible by \(q\), from the zeroth coordinate. The values \(P_j(a)\) annihilate that kernel since all rotated lifts give words of \(L_k\). Therefore \(P_j\) is a polynomial function of degree less than \(k\). Every phase has distance at most \(D/M\le1/8\) from zero, as rotations are signed permutations. The real part of its normalized exponential sum is at least \(\cos(\pi/4)\).

For a nonconstant polynomial of degree \(b<k<q\), the complete additive Weil bound gives absolute mean at most \((b-1)/\sqrt q<1/2\). Thus \(P_j\) is constant, and \(P_j(0)=0\) makes it zero. This holds for every rotation, contradicting nontriviality on \(L_1\). At most one chosen extension lies in each box, proving (1). The small character is used only in the proof. [Complete additive character bound, Theorem 2.1](https://doi.org/10.1016/j.jnt.2017.11.012)

The quotient is a module over the product of fields \(R/qR\). Each field has cardinality \(q^f\), since the primitive \(2N\)-th roots all have Frobenius orbit size \(f\). Thus its size is \(q^{fh}\) for an integer \(h\ge0\), proving the equality criterion and \(h\le d\log M/(f\log q)\). For \(q\equiv3,5\bmod8\) the order follows by squaring and the dyadic valuation of \(q^2-1\).

## A split prime where a further check survives

Take \(q=257,\ N=128,\ r=1\) and a primitive \(256\)-th root \(\omega\bmod q\). Set \(w_a=0\) when \(\binom a2=0\bmod q\). Otherwise take the unique signed power-basis monomial evaluating at \(\omega\) to \(\binom a2\bmod q\). Here \(D=1\). Since \(w_0=w_1=0,w_2=1\), the integral second difference maps to 1 and passes the first two checks. Thus \(L_1=L_2=R\). Every three-moment word evaluates to zero at \(\omega\), giving \(L_3\subseteq(257,X-\omega)\) proper. Here \(f=1\), showing why the residue degree matters.

For large residue degree and low symbol costs, even arbitrary placements lose the original growth of homogeneous distance. Whenever the labels vary and the equality criterion holds there is a nonzero homogeneous difference of squared coefficient cost at most \(D^2\). Under a different physical metric, its actual squared cost is at most four times the largest squared symbol cost by the triangle inequality, provided the original coefficient condition is independently met. The index bound concerns the full \(R\)-span. A different homogeneous kernel, or a reduction without a short symbol table, needs its own analysis. The fixed-rank progression theorem covers unbounded symbol heights for a different set of placements. [Matrix progressions](DYADIC_MATRIX_MOMENT_TRANSFER.md)
