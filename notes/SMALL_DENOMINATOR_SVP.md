# Exact shortest vectors in dyadic coefficient overideals of exponential index

Write \(K=\mathbb Q(\zeta_{2n})\), \(n\ge2\) dyadic, \(R=O_K\), and \(q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). In the power basis this is the sum of the squares of the rational coefficients. For a nonzero field element \(x\), let \(A=\{a\in R:ax\in R\}\) be its integral denominator ideal and \(H=NA\).

**Denominator theorem.** Every nonzero \(x\) other than a root of unity satisfies
\[
 q_0(x)\ge 2 H^{-4/n}.
\]
If \(H\) is odd, it also satisfies
\[
 q_0(x)\ge \sqrt{H^{-8/n}+8H^{-4/n}}-1.                         \tag{1}
\]
In particular a nonroot of squared norm at most one needs \(H\ge 2^{n/4}\), or \(H\ge((2+\sqrt5)/2)^{n/4}\) for odd \(H\). The exponential bases are \(1.189207115\ldots\) and \(1.206377507\ldots\), respectively. Equality in the first threshold occurs in every dyadic degree divisible by four.

## Proof by splitting coefficients

Put \(F=\mathbb Q(\zeta_{2n}^2)\) of degree \(n/2\), allowing \(F=\mathbb Q\). Write \(x=u+\zeta_{2n}v\). The dyadic power basis gives \(R=O_F\oplus\zeta_{2n}O_F\) and \(q_0(x)=q_F(u)+q_F(v)\) with normalized coefficient norms. The contraction \(C=A\cap O_F\) has \(N_F C\le H\) since \(O_F/C\) injects into \(R/A\). Both \(Cu\) and \(Cv\) are integral. For either nonzero component \(w\), the ideal \(C(w)\) has norm at least one. Arithmetic-geometric mean therefore gives
\[
                 q_F(w)\ge |N_F(w)|^{4/n}\ge H^{-4/n}.
\]
If both components are nonzero their contributions give the first inequality.

For odd \(H\), \(w\) is integral at every prime over two, so \(2w\bar w-1\ne0\). Set \(z=H^{-4/n}\), \(b=w\bar w\), and take geometric means over the embeddings of \(F\). The preceding norm bound gives \(\operatorname{GM}(b)\ge z\). Also \((2b-1)C\bar C\) is a nonzero integral ideal, giving \(\operatorname{GM}|2b-1|\ge z\). The geometric mean is superadditive on nonnegative vectors, by the weighted arithmetic-geometric mean inequality. Apply it to \((1+2b)^2=(1-2b)^2+8b\), then bound the geometric mean of \(1+2b\) by its arithmetic mean. This gives
\[
                 (1+2q_F(w))^2\ge z^2+8z.
\]
Adding the resulting lower bounds for the two nonzero components yields (1).

If only one component is occupied, remove its root-of-unity factor and descend to \(F\). For \(y\in F\), its denominator in \(K\) is the extension of its denominator in \(F\), by the prime valuations under extension. Thus \(H^{1/n}\), oddness and squared energy are preserved throughout these descents. The remaining case is a root of unity times a rational \(a/b\) in lowest terms with \(b>0\). Now \(H=b^n\). For \(b\ge2\), \(a^2/b^2\ge 2/b^4\) and the second bound is negative. For \(b=1\), a nonroot has \(|a|\ge2\), and both bounds hold. Solving (1) at \(q_0(x)\le1\) gives the odd threshold, since \(1/(2\sqrt5-4)=(2+\sqrt5)/2\).

For sharpness take \(x=(1-\zeta_8)^{-1}=(1+\zeta_8+\zeta_8^2+\zeta_8^3)/2\). Its squared coefficient norm is one, and its denominator is the prime over two of norm two in degree four. Extension to degree \(n\) gives \(H=2^{n/4}\) and preserves the squared norm. This exhibits extra vectors at the boundary. The exact optimal odd-denominator threshold remains open.

## The only extra shell before the odd threshold

Put \(c=((2+\sqrt5)/2)^{1/4}\). For arbitrary denominator \(H<c^n\), every nonzero word through squared norm one is a root of unity or a root rotation of a word in \((1-\zeta_8)^{-1}\mathbb Z[\zeta_8]\) having four coefficients \(\pm1/2\). All these words have squared norm exactly one. Thus the numerical minimum of every coefficient overideal of index below \(c^n\) is one, including at even index.

To prove the classification, descend to the first mixed degree \(d\), writing \(x=u+\zeta_{2d}v\) there after rotation. Let \(H_d^{1/d}=H^{1/n}\) and \(z=H_d^{-4/d}\). The rational case supplies only roots in this range. For a mixed component \(w\) with \(2w\bar w\ne1\), the proof of (1) gives \(1+2q_F(w)\ge\sqrt{z^2+8z}>2\), independently of the parity of \(H\). Thus such a component costs strictly more than one half. Every other nonzero component has \(w\bar w=1/2\) and costs exactly one half. A vector through one requires two components with \(w\bar w=1/2\). That equation has no rational solution, so \(d\ge4\) and \(i\in F\).

For either component set \(w'=(1+i)w\). It has absolute square one. At the unique prime over two, the valuation of \(w\) is minus half the valuation of 2, so \(1+i\) removes its entire dyadic denominator. All other denominator factors persist. Hence the denominator of \(w'\) has norm at most \(H_d/2^{d/4}\). Its normalized denominator in degree \(d/2\) is smaller than \(c^2/\sqrt2<2^{1/4}\). By the first denominator inequality \(w'\) is a root of unity. Up to a root rotation the mixed word is consequently \((1+\zeta_{2d}^k)/(1+i)\) with \(k\) odd. The numerator generates the unique norm-two prime. Its normalized denominator is \(2^{1/2-1/d}\), at least \(2^{3/8}>c\) if \(d\ge8\). Therefore \(d=4\).

The exceptional denominator in \(K\) is always \(D_*=(1-\zeta_8)R\), of norm \(2^{n/4}\). In degree four the nonintegral coset of \((1-\zeta_8)^{-1}R_4/R_4\), with \(R_4=\mathbb Z[\zeta_8]\), consists of half-integer coefficient vectors. Precisely 16 have squared length one. Extension to \(K\) is an orthogonal sum of \(n/4\) quartic blocks. For \(n\ge4\), an overideal \(D^{-1}\) with \(ND<c^n\) therefore has exactly \(6n\) shortest vectors if \(D_*\mid D\), and exactly \(2n\) otherwise. In the first case there are \(4n\) nonintegral words and the \(2n\) coefficient units. In degree two the root shell alone occurs in the stated range.

## Consequences for exact SVP

For any integral ideal \(D\), the overideal \(D^{-1}\supset R\) has index \(ND\) over \(R\). Every element has denominator dividing \(D\). If \(ND<2^{n/4}\), the complete shortest shell is the \(2n\) signed coefficient units. For odd \(ND\), the larger threshold in (1) suffices. This gives the exact answer in polynomial time with the coefficient coordinates supplied and admits exponential index.

More generally let \(L\subset K^r\) have supplied coordinates and an arbitrary positive rational metric \(q\) satisfying \(q\ge a q_0\), \(a>0\), where the tuple coefficient energies add. Compute the overideals \(E_i=R+\operatorname{pr}_i L=D_i^{-1}\) by ideal arithmetic. Let \(1\le B<2\). If, for every \(i\), either \(2(ND_i)^{-4/n}>B\) or \(ND_i\) is odd and the right side of (1) at \(H=ND_i\) exceeds \(B\), every nonzero word with \(q\le aB\) is one of the \(2nr\) signed coordinate units. Test those units for membership in \(L\) and evaluate \(q\) exactly. This decides the threshold in polynomial bit time and finds every minimizer if at least one word is present through the threshold. For \(L\supset R^r\), one can take \(aB\) to be the least energy of the coordinate units whenever the conditions hold. These tests allow different denominator indices in the different coordinates and require no bound on the index of \(L\cap R^r\) in \(R^r\).

For the ideal of \(n/2-s\) consecutive odd checks at a split prime \(p\), its similarity to the dual of the first \(s\) checks scales squared energy by \(p\). The dual is a coefficient overideal of odd index \(p^s\). Thus for \(p^s<((2+\sqrt5)/2)^{n/4}\), the squared minimum is exactly \(p\), with all \(2n\) minimizers obtained from one Jacobi sum. Its prescribed generator is computable in time polynomial in the input bit length. In particular for \(s=1\) and \(p\) within constant factors of \(2^{n/4}\) the statement holds in every sufficiently large degree. At \(n/2+1\) checks the normalized instance is the original one-check ideal, where the growing-degree numerical problem remains open. [Jacobi sum identity, search algorithm and exact replays](JACOBI_HALF_SYNDROME_SVP.md)

At degree 64 take \(p=65537\), \(\omega=13987\). The prime is just above \(2^{n/4}\) and below the odd threshold. At 31, 32 and 33 consecutive checks the squared minima are \(65537,65537,196611\). Both of the first two shells have 128 vectors. Direct centering of all cosets of the one-check dual finds its least nonintegral squared energy \(220020/65537>3\). The replay also constructs the Jacobi sum and verifies the single-check minimum three by ruling out a one- or two-term relation and producing \(-1+\zeta^6-\zeta^{32}\). The latter word gives the upper-side minimum by the similarity. [Exact replay](../code/experiments/small_denominator_svp.py)
