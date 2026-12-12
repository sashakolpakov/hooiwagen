# Recovering signed ideal defects from the Gram of a hidden tower

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta]\), with \(\zeta\) a primitive \(2n\)-th root and \(n\ge4\) a power of two. The input consists of a rational positive Gram on a rank-one \(R\)-lattice and the integral isometry giving the action of \(\zeta\). Write \(K=\mathbb Q(\zeta)\), fix \(d=2-\zeta\), and let \(E=\mathbb Q(\zeta^{n/b})\) be a standard bottom field of degree \(b\), with \(m=n/b>2\). Use the known tower multiplier
\[
                    F=\prod_{j=2b,4b,\ldots,n}(3+\zeta^{n/j}).
\]
When \(b=O(\log^2(2n))\), the algorithm below returns the true first squared grade and all its ties in \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) quantum time on the following input family. The original presentation, the base ideal and its positive metric are all allowed to be unknown. Here \(\beta\) is the written bit size. A successful branch verifies its conclusion on the supplied metric and lattice.

Choose any field chart. In it denote the fractional ideal by \(I\), and the form by \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\). The family consists of inputs with
\[
            I=L\,A/\bar C,\qquad L=cFJ,\qquad
            J=J_0R,\qquad \theta=\alpha c\bar c\in E^+,
            \qquad A\mid(d),\quad C\mid(d).                         \tag{1}
\]
Here \(J_0\) is any fractional ideal of \(O_E\), and \(\theta\) is totally positive. The unconditional family guarantee within (1) is \(A+C=R\). Thus the place over one rational prime may occur in the numerator and the place over another in the denominator, with arbitrary allowed multiplicities. A second, measured guarantee permits an arbitrary common part and prices its remaining divisor list. General two-sided inclusions \(dL\subset I\subset\bar d^{-1}L\) give exactly the last factor of (1), with possibly nontrivial common part. No bound on the archimedean distortion of \(\theta\) is required.

The aligned two-sided Galois sum was obtained in round 74 of the global-search dialogue. Round 75 of the acquisition dialogue applied the intrinsic Gram ideal to a one-sided defect, with a scalar-generator test for a bounded-distortion weighted standard base. The construction below uses integral Gram decomposition after correcting the lattice. This also handles arbitrary weighted base ideals. The hidden tower, orthogonal component recognition and complete list algorithms are earlier results. [Marked-Gram tower recognition](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md) · [Complete short-word lists in verified towers](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md)

## The observable allocation

Take a nonzero input vector and its \(n\) mark rotations as a rational field basis. A rational solve gives \((I,\alpha)\). Replacing this chart by \((aI,\alpha/(a\bar a))\) preserves \(\alpha I\bar I\). Compute
\[
 D=F^{-1}I,\qquad V=(\alpha)D\bar D,\qquad
 H_0=\sum_{\sigma\in{\rm Gal}(K/E)}\sigma\!\left((d\bar d)V\right),
 \qquad W=V/H_0 .                                                    \tag{2}
\]
The quotient \(R/(d)\cong\mathbb Z/(2^n+1)\) follows by substituting \(2\) for \(\zeta\). For each \(p\mid 2^n+1\), the order of 2 modulo \(p\) equals \(2n\) since \(n\) is dyadic and \(2^n=-1\bmod p\). Thus \(p\) splits completely. The only prime of \((d)\) over \(p\) is \(P=(p,d)\), with exponent \(e_p=v_p(2^n+1)\). Its conjugate is different since \(p\mid 2^2-1\) would force \(p=3\), which does not divide \(2^n+1\). Write \(u_p=v_P(A)\) and \(v_p'=v_P(C)\).

On a true chart, \(V=(\theta)J\bar J(A\bar A)/(C\bar C)\). After multiplying by \((d\bar d)\), its correction to the invariant ideal \((\theta)J\bar J\) has nonnegative valuation \(e_p+u_p-v_p'\) at \(P,\bar P\) and zero elsewhere. Every relative orbit at \(p\) has \(m>2\) places, so its minimum correction is zero, including when \(P,\bar P\) are in the same orbit. Ideal sum takes coordinatewise minima. Consequently
\[
 H_0=(\theta)J\bar J,\qquad
 A_0=(W\cap R)+(d),\qquad C_0=(W^{-1}\cap R)+(d),\qquad
 \mathfrak E=(d)/(A_0C_0).                                           \tag{3}
\]
The valuations of \(A_0,C_0,\mathfrak E\) at \(P\) are \((u_p-v_p')_+\), \((v_p'-u_p)_+\), and \(e_p-|u_p-v_p'|\) respectively. All are zero at other places. The hidden common part is a single integral ideal \(Z\mid\mathfrak E\), with \(v_P(Z)=\min(u_p,v_p')\). Thus \(A=A_0Z\), \(C=C_0Z\). For an offered \(Z\), form
\[
                         L_Z=I\,\frac{\bar C_0\bar Z}{A_0 Z}.          \tag{4}
\]
On the correct trial \(L_Z=L\). Equations (2)–(3) are invariant under the chart change above, and (4) transforms by the same scalar \(a\) as the input. These computations use ideal products, sum, intersection, inversion, and rational linear algebra. They require no factorizations.

Always try \(Z=R\) and optionally \(Z=\mathfrak E\). In particular \(Z=R\) alone covers every coprime pair \(A,C\), irrespective of the size of \(N\mathfrak E\). For a full scan, reject inconsistent cases unless \(A_0,C_0\) are coprime divisors of \((d)\), \(\mathfrak E\) is integral, and \(W=A_0\bar A_0/(C_0\bar C_0)\). If \(q=N\mathfrak E\), every divisor of \(\mathfrak E\) is \((z,d)\) for a positive rational integer \(z\mid q\), by the cyclic quotient above. Thus a complete trial set costs exactly \(\tau(q)\) divisor candidates after integer factorization. Quantum factorization and primality verification have polynomial binary cost with amplification. A capped scan can use the factorization to compute \(\tau(q)\) before listing anything. It therefore admits arbitrary common parts whenever \(\log\tau(q)=O(\log^2(2n))\). For other values it can still run the endpoint branches in (4). In particular \(A=C\) gives \(W=R\) for every such allocation.

## The physical certificate and its cost

For each trial, verify \(dL_Z\subset I\subset\bar d^{-1}L_Z\) by ordinary HNF. Flatten the square of the tower multiplier on \(L_Z\) using \(G_*(u,v)=G((F\bar F)^{-1}u,v)\). Take its finest integral orthogonal decomposition. In module rank one the mark permutes the components transitively since the rational mark is irreducible. If their orbit length is divisible by \(m\), group indices modulo \(m\), and verify the full integral direct sum, its cyclic shift and the invariance of the first block under \(T^m\). On (4) with \(L_Z=cFJ\), the flattened space is the orthogonal sum of \(cF\zeta^j J_0\) for \(0\le j<m\), in the metric induced by \(\theta\). The decomposition refines those blocks. Grouping its orbit therefore recovers them up to cyclic shift, without constructing \(c\). Degree \(b\) or the bottom field can be tried over all allowed dyadic values. The finitely bounded cases \(m\le2\) in the stated \(b\) range allow ordinary exact SVP directly.

In the recovered coordinates verify the exact positive split identities of the complete tower list algorithm on the original Gram and its diagonal restrictions. For \(3+\zeta\), the restricted Gram is ten times the preceding child Gram, the normalized weight on each arm is \(4/10\), and the two mixed isometric readings have weight \(3/10\) each. Each verified child minimum is a parent minimum in the inherited normalization. These actual Gram tests apply independently to false arithmetic trials. [Integral decomposition and restoration](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md) · [Admission tests and complete list costs](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md)

At a passing trial compute the first squared grade \(\mu_Z\) on \(L_Z\) and list every word through \(81\mu_Z\). Each true winner \(x\in I\) has \(q(x)\le9\mu_Z\), since multiplying a shortest word on \(L_Z\) by \(d\) gives a nonzero input word and every embedding has \(|d|\le3\). Moreover \(\bar d x\in L_Z\) and \(q(\bar d x)\le81\mu_Z\). Divide every listed word by \(\bar d\), check input membership, remove zero, and retain the lowest exact input grades. This returns every tie on any passing branch. At the base, 19 exceeds twice the cap radius in units of \(\sqrt{\mu_Z}\), so one ordinary closest-vector computation per class modulo 19 finds all affordable words. At each parent the cited two-reading reconstruction prices all ordered pairs from one complete child list and tests the original grade. Its fixed-radius bound and \(b=O(\log^2(2n))\) give strict quasipolynomial cost, inclusive of losing pairs and wrong trials.

All ideals and Gram matrices in (2)–(4) have polynomial written height in the dimension and input bits. The \(O(\log n)\) factors of \(F\) have bounded coefficient sum, all divisor integers have \(O(n)\) bits, and every product or linear solve has polynomial bit length by standard lattice determinant bounds. The many relative conjugates in (2) enter a single ideal sum by integral linear algebra. The HNF tests and all candidate grades are rational. The marked orthogonal-decomposition subroutine has the quantum success guarantee of the cited theorem and is amplified over the actual trial budget. With \(D_0\) divisor trials allowed per bottom field the full time is \(D_0\,2^{O(\log^2(2n))}\operatorname{poly}(\beta,\log(2+D_0))\). Failing all allowed branches reports failure of this search.

The normalized minima in these examples can grow polynomially. The inclusions alone give \(\mu(L)/9\le\mu(I)\le9\mu(L)\). Also \(g(I)/g(L)=(NA/NC)^{2/n}\), where \(g\) denotes squared normalized determinant; both this ratio and its inverse are at most \((2^n+1)^{2/n}\). A fixed weighted base for the \(3+\zeta\) tower therefore retains its \(\Theta((n/b)^{\log_2(10/9)})\) normalized minimum across these defects. [Tower growth in the coefficient norm](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md)

## Exact check in changed marked coordinates

The PARI/GP check constructs the physical fractional ideal, changes its integral basis, builds the mark and rational Gram, and starts (2) again from a nonmonomial orbit anchor. It compares \(H_0\) and the corrected ideal against the original base and tower in the recovered coordinates. In degree 32, \(2^{32}+1=641\cdot6700417\). The input defect norms \((641,6700417)\) give visible norms \((641,6700417)\) and ambiguity 1. The pair \((4294967297,6700417)\) gives \((641,1)\) with ambiguity 6700417. The balanced pair \((641,641)\) gives \((1,1)\) with ambiguity 4294967297. In degree 8 the two one-sided choices independently compute the input and tower minima by ordinary enumeration and check the lifted winner's grade and membership. [Reproducible arithmetic and metric check](../../../code/research-audits/dyadic-single-row/check_visible_signed_tower_defects.gp)
