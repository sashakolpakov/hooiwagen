# A stronger dense-window distance bound and a physical shortest-word decoder

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), \(p\equiv1\bmod 2n\) a prime, and \(\omega\in\mathbb F_p\) of order \(2n\). Write \(q_0(x)=\sum_{i<n}x_i^2\) in the coefficient chart. For \(1\le b\le n\), define \(S(x)=(x(\omega),x(\omega^3),\ldots,x(\omega^{2b-1}))\). Every nonzero integral word with \(S(x)=0\) satisfies
\[
 q_0(x)\ \ge\ H(n,b)
 =2b+1+\max\{0,\min(b,3b+1-n)\}.                                      \tag{1}
\]
At \(b=n/2\) this gives \(3n/2+1\). In a two-track marked graph it certifies and recovers an original first orbit of grade \(3n/2\) from the syndrome of an unknown signed word. The previous graph decoder supplied unique decoding through coefficient one-norm \(b\) and the homogeneous floor \(2b+1\). Here the extra information is that all allowed signed symbols are opposite pairs in a specified multiplicative group of order \(2n\). [Consecutive odd syndromes and their decoder](../../NEGACYCLIC_LEE_GRAPH.md) · [Distance certificates from measured projected dual rows](READING_PADDING_DISTANCE_FROM_THE_PROJECTED_DUAL.md)

## Using the squared positions

For \(x\ne0\) let \(s=\sum_i|x_i|\), \(t=|\{i:x_i\ne0\}|\) and \(\rho=s-t\). In a multiset \(A\), put \(|x_i|\) copies of \(\operatorname{sign}(x_i)\omega^i\). Its occupied signed positions and their negatives are disjoint, and their squares occupy \(t\) distinct elements of \(\mu_n(\mathbb F_p)\). The odd power sums of \(A\) vanish through degree \(2b-1\). For \(s\le2b\), the first \(s\) power sums agree with those of \(-A\), so Newton identities would give equality of the two multisets since \(p>2b\). Thus \(s\ge2b+1\). For general \(s\) the same identities applied to the first \(2b-1\) degrees show that the odd elementary symmetric coefficients through \(2b-1\) vanish.

Write \(\epsilon=s\bmod2\), and form the monic locator
\[
 F(X)=\prod_{\alpha\in A}(X-\alpha)
     =X^\epsilon P(X^2)+X^{1-\epsilon}Q(X^2).
\]
Here \(P\) is monic of degree \(\lfloor s/2\rfloor\). The vanished coefficients imply \(\deg U\le s-2b-1\) for \(U(Y)=Y^{1-\epsilon}Q(Y)^2\), with the usual convention at zero. Let \(R_0(Y)\) be the monic product of the \(n-t\) missing squared positions \(Y-u\). Let \(D(Y)\) be the product of the \(t\) occupied factors with their multiplicities decreased by one. Then \(\deg D=\rho\), \(D(0)\ne0\), and \(\gcd(R_0,D)=1\). Multiplying \(F(X)\) by \((-1)^s F(-X)\) gives the exact identities
\[
 (Y^\epsilon P^2-U)R_0=(Y^n-1)D,\qquad
 Z=Y^\epsilon P^2R_0=Y^nD+W,\qquad W=UR_0-D.                           \tag{2}
\]
Put \(l=\max(0,n-2b-1)\). Since \(\deg R_0=n-s+\rho\), one has \(\deg W\le l+\rho\).

Always \(W\ne0\). Otherwise (2) and coprimality give \(R_0=1\), since \(R_0(0)\ne0\). The equality \(Y^\epsilon P^2=Y^nD\) at \(Y=0\) forces \(\epsilon=0\), as \(n\) is even and \(D(0)\ne0\). But then \(U=YQ^2\) cannot equal \(D\). This also treats full support.

Assume \(h=q_0(x)<3b+1\), since larger grades already satisfy (1). Each coefficient contributes \(a^2\ge a+2(a-1)\) for \(a=|x_i|\ge1\). Therefore \(h\ge s+2\rho=t+3\rho\), which gives \(\rho<n\) from \(h\le3b\le3n\) and \(t\ge1\). In particular \(n+\rho<p\). The differential expression
\[
 DY Z'-(nD+YD')Z=DY W'-(nD+YD')W
\]
is divisible by \(P\) from the left side of (2). On the right its leading coefficient is the leading coefficient of \(DW\) times \(\deg W-n-\rho\). This is nonzero in \(\mathbb F_p\), as \(0\le\deg W\le l+\rho<n+\rho<p\). Its degree is at most \(l+2\rho\), so \(b\le\lfloor s/2\rfloor\le l+2\rho\). Together with \(h\ge s+2\rho\) and \(s\ge2b+1\), this proves (1).

One further consequence concerns signed ternary coefficients \(x_i\in\{-1,0,1\}\). They have \(\rho=0\) and \(h\le n\). If \(3b+1>n\), the same argument would give \(b\le l<b\). Thus no nonzero such word belongs to the kernel, including at full support.

## Recovering a first word from the measured graph

Take the marked graph \(L=\{(x,y)\in R^2:S(x)=S(hy)\}\), with \(q(x,y)=q_0(x)+M q_0(y)\), \(M\) a positive integer. From \(h\) only its syndrome is used. Every nonzero graph word through
\[
          B=\min\{H(n,b)-1,\ 2M-1,\ M+b\}                              \tag{3}
\]
has \(y\) a signed monomial. Rotate it to \(y=1\). The remaining word has coefficient one-norm at most \(q_0(x)\le B-M\le b\). The consecutive-odd-syndrome decoder reconstructs the unique such one-norm candidate or excludes it. It computes the truncated quotient \(\prod_{\alpha\in A}(1+\alpha T)/(1-\alpha T)\) from the odd sums, recovers its coprime numerator and denominator by linear algebra, and reads the signed coefficients from the roots. Check exact membership and \(q_0(x)\le B-M\) in the original input. The empty case decides the entire ball. Otherwise the returned word and all its signed rotations are exactly the first shell. Work is polynomial in \(n\) and the written bits when \(p,\omega\) are given. [Decoder and graph recognition](../../NEGACYCLIC_LEE_GRAPH.md)

For every \(n\ge2\) dyadic set \(b=n/2\), \(M=n\), so \(B=3n/2\). Each syndrome of a signed coefficient word of Hamming weight \(b\) gives an instance attaining that cutoff, with exactly \(2n\) first words. Distinct payloads yield \(2^b\binom nb\) distinct syndromes by unique decoding. Their signed positions are recovered from the original relation. For \(n>2\) the earlier cutoff was \(n\). This family concerns original grades and does not require an estimate on the least split prime. Its normalized scale depends on that prime.

A measured version also works for an injective integral marked chart of a source into \(R^{1+t}\). Let \((x,y_1,\ldots,y_t)\) be its coordinates, and certify by rational positive-semidefinite testing that the physical grade dominates \(\gamma q_0(x)+\sum_i\lambda_i q_0(y_i)\), with positive rational weights. Compute the pure \(x\)-lattice by integer normal forms and test the \(b\) displayed zeros on its generators. For a rational cutoff \(B\), require
\[
 B<\gamma H(n,b),\qquad B<2\min_i\lambda_i,\qquad
 \left\lfloor(B-\lambda_i)/\gamma\right\rfloor\le b
               \quad\text{for each }i\text{ with }\lambda_i\le B.
\]
All survivors have one signed-root \(y_i\). For each possible \(i\) solve for a source lift \((h_i,e_i)\) by normal forms, where \(e_i\) is the tuple with coordinate \(i\) equal to one. Skip infeasible lifts. Any point at this normalized tuple has syndrome \(S(h_i)\), so one decoder call followed by the original rational grade and membership tests finds every survivor there. Rotate all accepted witnesses and compare their actual costs. This prices all \(t\) trials including failures and allows extra relations and cross terms in the written Gram. It assumes the measured integral chart or a separately priced acquisition. For the full graph in the two given coefficient tracks, its pure quotient exponent is the prime \(p\) and its dimension over \(\mathbb F_p\) is \(b\). Factoring \(X^n+1\) in \(\mathbb F_p[X]\) and testing its \(n\) primitive roots recovers a suitable progression in randomized polynomial bit time even when the syndrome data were omitted. The projected-dual chart test has its own stated range. [Recovering a dual coordinate chart](READING_PADDING_DISTANCE_FROM_THE_PROJECTED_DUAL.md)

## Finite check

At \(n=8,p=17,\omega=3\), exhaustive meet in the two four-coordinate halves through coefficient grade 30 gives the following values. The counts include both signs.

| \(b\) | Bound (1) | First kernel grade through 30 | Number there |
|---:|---:|---:|---:|
| 1 | 3 | 3 | 32 |
| 2 | 5 | 6 | 16 |
| 3 | 9 | 12 | 16 |
| 4 | 13 | 17 | 16 |
| 5, 6, 7, 8 | 16, 19, 22, 25 | empty | 0 |

To reproduce, enumerate \(v\in[-5,5]^4\) with \(q_0(v)\le30\). For the first half, tabulate its first \(b\) odd syndromes and grade with integer multiplicity. For each second half, shift the evaluations by the fourth powers of the corresponding roots, negate, and add matching counts whose total grade lies in \([1,30]\). At \(b=4,M=8\) the measured syndrome \((4,0,13,10)\) at roots \((3,10,5,11)\) decodes to \(x=(1,0,1,0,0,1,0,-1)\). The graph first has grade \(12\) and consists of the 16 signed rotations of \((x,1)\).
