# Recovering products of linear denominators for a cyclic reciprocal ideal

Alexander Kolpakov

Let R be the degree-n dyadic cyclotomic integer ring with X^n = −1 and n ≥ 4. Write q₀ for squared coefficient length. Given an odd integer m > 1 and ω^n = −1 mod m, put P(a) = (a,X−ω) for every a dividing m. The search objective is the least q₀ of a nonzero word in P(m)⁻¹. Every unary marked input reduces to this problem in polynomial bit time. [Unary reciprocal ideal and reduction](UNARY_DEGREE_ONE_DYADIC_GRAPH.md#the-reciprocal-ideal)

For integer budgets 1 ≤ d ≤ n/4 and k ≥ 1, the algorithm below returns a globally shortest word or certifies that no product ℓ in P(m) of at most d primitive integral linear factors has μ₀((ℓ)P(m)⁻¹) ≤ k. Its deterministic bit cost, including failures, is

\[
  2^{O(d^2+d\log(k+1))}(2n+1)^{O(4^d k)}\operatorname{poly}(n,\log m,\log(k+1)).                 \tag{1}
\]
This gives the target bound when \(4^d k=O(\log n)\). The input consists of the modulus, root and budgets.

## A coefficient bound for every winning numerator

Set \(J=(\ell)P(m)^{-1}\). It is integral, and every source word has a unique numerator \(f\in J\) with energy \(q_\ell(f)=q_0(f/\ell)\). Write \(\ell=\prod_{j=1}^e (v_j-u_jX)\) with coprime integer coefficients and \(u_j\ne0\), fixing the sign of each factor. Put \(A_j=(|v_j|-|u_j|)^2\), \(B_j=|v_ju_j|\) and \(D_j=1-\operatorname{sgn}(v_ju_j)X\), taking \(D_j=1\) if \(B_j=0\). At every embedding,
\[
  |v_j-u_jX|^2=A_j+B_j|D_j|^2 .
\]
Expand the product of these identities. For a nonzero \(f_0\) realizing \(\mu_0(J)\), each \(f_0\prod_{j\in S}D_j\) belongs to \(J\) and is nonzero. Multiply the expanded identity by \(|f_0/\ell|^2\) and average over embeddings. The normalized trace of squared magnitudes equals \(q_0\), so the resulting weighted sum of these competitors' \(q_\ell\)-costs equals \(\mu_0(J)\). The weights are nonnegative and sum to \(\prod_j(A_j+B_j)\). Bounding \(\max_\sigma|\sigma\ell|^2\) by \(\prod_j(|u_j|+|v_j|)^2\) yields, for **every** global winner \(x\),
\[
 q_0(\ell x)\le \mathcal K(\ell)\mu_0(J),\qquad
 \mathcal K(\ell)=\prod_{j=1}^e\frac{(|u_j|+|v_j|)^2}{u_j^2+v_j^2-|u_jv_j|}\le4^e.              \tag{2}
\]
The last inequality follows from \(3(|u_j|-|v_j|)^2\ge0\). For any nonmonomial factor the first inequality is strict because \(X\ne\pm1\) at every embedding. This includes factors with \(|u_j|=|v_j|\). One factor and \(J=R\) give \(q_0(\ell x)\le3\) even when division by the binomial gives a dense word. Prior sparse-numerator work searches on a supplied anchor's field line. [Classical binomial pivot](CLASSICAL_BINOMIAL_PIVOT.md)

## Recovering the factors from the congruence

For \(a\mid m\) the index of \(P(a)\) is \(a\) by evaluation. If a residual product \(F\in P(a)\) of at most \(e\) factors admits \(0\ne f\in(F)P(a)^{-1}\) with \(q_0(f)\le k\), ideal divisibility and AM–GM give
\[
 {|N F|\over a}\le |N f|\le k^{n/2},\qquad
 \prod_{j}\max(|u_j|,|v_j|)\le |N F|^{1/n}\le\sqrt{k}\,a^{1/n}.                 \tag{3}
\]
The factors in (3) are those of \(F\), with multiplicity. Indeed \(|N(v-uX)|=v^n+u^n\). Ordinary coefficient convolution gives \(\|F\|_2\le2^e\sqrt{k}\,a^{1/n}\). All polynomials here have degree at most \(e<n\).

Start at \((a,e)=(m,d)\) with empty prefix. At \(a=1\) test the accumulated product. At \(e=0\) and \(a>1\) discard the branch. Otherwise form the rank \(e+1\) integer lattice of coefficient vectors \(g\) with \(g(\omega)=0\bmod a\). When
\[
    a^{1-2e/n}>2^{3e^2}(k+1)^e,                                                  \tag{4}
\]
ordinary LLL supplies a nonzero \(g\) of length at most \(2^{e/2}2^e\sqrt{k}\,a^{1/n}\) whenever an admissible \(F\) exists. A longer first vector excludes the branch. By the Sylvester Bézout identity, evaluation at \(\omega\) makes the integer resultant of \(g,F\) a multiple of \(a\). Hadamard applied to the shifted coefficient rows bounds its absolute value by
\[
   \|g\|_2^{\deg F}\|F\|_2^{\deg g}\le 2^{(5/2)e^2} k^e a^{2e/n}<a .
\]
Thus \(g,F\) have a common factor over the rationals. Try every primitive linear factor \(L\) of \(g\). A nonzero constant has no such branch. When (4) fails, enumerate primitive pairs directly in the coefficient square of half-width \(\lfloor\sqrt{k}\,a^{1/n}\rfloor\). Univariate factorization over the rationals uses deterministic polynomial bit time. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

Append each trial \(L\) and pass to \((a/a_1,e-1)\), where \(a_1=\gcd(a,L(\omega))\). Along a successful path \(F/L\) evaluates to zero modulo \(a/a_1\). Evaluation gives \((L)P(a/a_1)\subseteq P(a)\), hence
\[
  (F)P(a)^{-1}\subseteq (F/L)P(a/a_1)^{-1}.
\]
The same short numerator certifies the residual condition. This allows repeated primes, repeated factors and \(a_1=1\). When \(a\) first reaches one, the accumulated prefix already belongs to \(P(m)\). Removing any unpeeled factors enlarges its numerator ideal relative to the full product and preserves the grade witness.

At each leaf verify evaluation modulo \(m\). For membership \(f\in J\), divide by \(\ell\) and multiply by the two generators of \(P(m)\), testing integrality. Enumerate nonzero integral numerators through \(k\). Once a witness passes, enumerate through \(\lfloor\mathcal K(\ell) k\rfloor\), test membership, and reprice by the exact rational \(q_0(f/\ell)\). Equation (2) gives the global minimum. Exhaustion of all leaves certifies the stated absence.

If (4) fails then \(\log_2 a=O(e^2+e\log(k+1))\) since \(e\le n/4\). Hence \(\log(1+\sqrt{k}a^{1/n})=O(e+\log(k+1))\). At residual degree \(e\) this bounds the logarithm of the branching factor in either case. Multiplying over the depths gives the first factor of (1). Each integer word through grade \(K\) is a sum of at most \(\lfloor K\rfloor\) signed coordinate units. This prices both numerator searches, including duplicates. Compare fractional powers by integer powers. Arithmetic on prefixes, powers and trial factors has polynomial bit length in the written input and budgets by the LLL return cutoff, ordinary rational factor-height bounds and (3) in the small branch. The algorithm uses gcds with the modulus throughout.

## Products whose degree is recovered in polynomial time

Fix \(2\le s\le n/4\). Choose a positive even integer \(T\) divisible by every \(|j^n-i^n|\) with \(1\le i<j\le s\). Set \(A_j=jT\), \(m_j=A_j^n+1\), \(m=\prod_j m_j\), and give the algorithm just \(m\) and the CRT root \(\omega=A_j\bmod m_j\). A common prime of \(m_i,m_j\) would divide \(j^n-i^n\) and hence \(T\), impossible. The monic product \(F=\prod_j(X-A_j)\) belongs to \(P(m)\) and has norm \(m\), so \((F)=P(m)\).

If a split product \(\ell\) of degree \(e<s\) succeeds at budget \(k\), (3) gives
\[
 |\ell(A_j)|\le (1+sT)^e \sqrt{k}\,m^{1/n}\le\sqrt{k}(1+sT)^{e+s}.
\]
Choose \(T\) so this is less than \(T^n\) for \(e\le s\). Divisibility by \(m_j\) then forces all \(s\) distinct integers \(A_j\) to be roots, impossible for \(e<s\).

There is an input-only shortcut on this family, even at \(s=n/4\). Try each degree up to \(n/4\), computing one LLL vector \(g\) from the evaluation kernel. At degree \(s\) its norm is at most \(2^{s/2}(1+sT)^s\). Hence
\[
 |g(A_j)|\le\sqrt{s+1}\,2^{s/2}(1+sT)^{2s}<T^n
\]
after enlarging \(T\). Thus \(g\) is an ordinary rational multiple of \(F\), and its primitive part recovers the monic \(F\). Test its factors, \(F\in P(m)\), \(|NF|=m\), and \(\mathcal K(F)<2\). By (2) all winning numerators are then signed coordinate units. The last test holds on the family since each factor contributes \(1+3A_j/(A_j^2-A_j+1)\le1+6/T\). One may take \(T\) divisible as above and larger than \(2^{4s+10}(s+1)^{4s+4}(k+1)\). This suffices for the inequalities and keeps polynomial bit size. Trying all degrees and these exact tests costs polynomial bit time. When they pass, \(1/F\) is a shortest word since all signed rotations have the same coefficient length. Thus the family admits polynomial search even when the least successful small-cofactor degree grows linearly with \(n\).

## Scope on arbitrary ideal classes

At a prime modulus a split product that vanishes at the evaluation root has a linear factor that vanishes there. Removing the other factors preserves a short witness by ideal inclusion. Additional factors increase coverage at composite moduli.

There is a stronger class restriction for all integral denominators. Start with any of the polynomial-bit rank-one inputs in the good class set of the large-class-minimum theorem. The same-rank pencil acts on a unary source by an invertible field scalar. Thus the reciprocal ideal \(V=P(m)^{-1}\) has the source class. For any \(0\ne\ell\) with \(\ell V\subseteq R\) and any \(0\ne f=\ell v\in\ell V\), the theorem's linear reading gives \(n^{-1}\sum_\sigma|\sigma f|>c n^{3/4}\). The squared mean is at most \(q_0(f)\). Hence \(\mu_0(\ell V)>c^2n^{3/2}\), simultaneously for **every** such denominator, regardless of degree or height. This excludes a polylogarithmic \(k\) as a uniform coverage certificate. Exact optimization inside large-coefficient ideals remains a separate question. [Class theorem and polynomial-height inputs](../../IDEAL_CLASS_MINIMUM.md) · [Class-preserving unary pencil](SAME_RANK_CYCLIC_CUBE.md)

The same theorem tests additive changes of coordinates that charge the entire rotation orbit. Given a nonzero integral coefficient functional \(h:V\to\mathbb Z\), set \(t(v)=\sum_{j=0}^{n-1}h(X^jv)X^{-j}\). The signed seam gives \(t(Xv)=Xt(v)\), so \(t\) is multiplication by a field element with \(t(V)\subseteq R\). For \(v\ne0\) the rotations span the field and \(t(v)\ne0\). Consequently \(\sum_j h(X^jv)^2=q_0(t(v))>c^2 n^{3/2}\). For a matrix of integral additive readings with \(D\) nonzero rows, its mean squared output over the full orbit exceeds \(D c^2\sqrt n\). A selected rotation can still have short readings. The bound applies to the whole orbit with the unweighted coefficient metric.


The written reciprocal ideal also has a trivial Galois stabilizer for every \(m>1\) here. If \(X\mapsto X^j\) stabilizes \(P(m)\), evaluating \(X^j-\omega\) at the given root gives \(\omega^j=\omega\bmod m\). As \(m\) is odd and \(n\) is dyadic, \(\omega\) has order exactly \(2n\). Hence \(j=1\bmod 2n\). Inversion of ideals preserves stabilizers. A group-representation reduction requiring invariance under a nontrivial subgroup therefore lacks that hypothesis on this presentation. [Qu and Xu, hypothesis on the Galois subgroup](https://eprint.iacr.org/2026/2042)

## Exact finite replay

The replay exercises both size regimes, successful and unsuccessful degree and grade budgets, and repeated prime factors. It checks 47 fixture/budget cases and scans 66,808 distinct nonzero labels across the small instances. At \(n=8,m=257^2,\omega=49603\), degree one at \(k=1\) declines. Degree two recovers \((2-X)^2\). The numerator ideal is \(R\), but the winning numerator grade is two and the true source grade is \(5082/66049\), with 16 tied labels. At \(n=4,m=313,\omega=5\), increasing \(k\) from one to two recovers \(5-X\) and source grade \(21/313\). For the larger CRT input with factors \(510-X,1020-X\), independent partial fractions and the actual centered label check the answer without an exhaustive scan of that modulus. [Exact replay](../../experiments/split_reciprocal_denominators.py)

