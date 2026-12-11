# Unknown binomial filters from circuits with arbitrary ideal cofactors

Let \(R=\mathbb Z[X]/(X^n+1)\), \(K=\mathbb Q(X)\), with \(n\ge4\) a power of two. A written homogeneous equation over \(K\) on \(r\) tracks defines the actual section \(L=R^r\cap\ker_K A\). The positive rational squared norm \(Q\) on this section makes \(X\) an isometry. Fix a support budget \(k\). The [ordinary circuit algorithm](SPARSE_PROJECTIVE_CIRCUITS_AND_DENSE_SHORTEST_WORDS_AFTER_IDEAL_DIVISION.md) acquires every primitive integer circuit word \(Y\) on at most \(k\) ordinary columns up to simultaneous signed rotation in bounded-error classical time \((2+k)^{O_r(k)}\operatorname{poly}(n,\beta)\), for binary input length \(\beta\). Its [position charts](EXACT_SHORTEST_WORD_SEARCH_ON_SPARSE_SUPPORTS_IN_CYCLOTOMIC_TENSOR_SECTIONS.md) allow arbitrary circuit coefficients.

Suppose an original first word \(x\) becomes a circuit word up to rational scaling after applying a filter \(g=c-s\theta\), where \(\theta=X^j\) with \(j\) odd, \(c,s\) are coprime integers, and \(cs\ne0\). The algorithm knows neither the stride nor the two coefficients. After rotation and a choice of sign,
\[
                        gx=hY,\qquad h\in\mathbb Z_{>0}.
\]
Indeed \(gx\) is integral and the ordinary coordinates of \(Y\) have gcd one. The methods below recover this first word under their respective sufficient conditions. They allow arbitrary nonzero content ideal \(D=\sum_i RY_i\). The earlier ideal-generator test in the linked circuit paper certifies a whole unary first orbit when its ideal and metric tests pass. Here the guarantee in arbitrary rank comes from retaining a first word. When every first meets the promise, the complete tied output follows by restoring rotations, comparing actual \(Q\), and retaining all equal least grades. Otherwise one retained first suffices for exact optimization. All trials check original membership and discard zero. A monomial unit filter requires only testing \(Y\) itself.

## The integer multiplier and the size of the common quotient

Put \(M=\max(|c|,|s|)\), \(q=c^n+s^n\), \(d=N(D+(g))\). Since \(R=\mathbb Z[\theta]\), the quotient by \(g\) is \(\mathbb Z/q\), with \(\theta\mapsto c/s\bmod q\). Indeed \(q=|N_{K/\mathbb Q}g|\), \(s\) is coprime to \(q\), and the relation expresses \(\theta\) as an integer in this quotient. The image of \(D\) is \(d\mathbb Z/q\), of exponent \(q/d\). Thus the least positive integer \(a\) for which \(aY/g\) is integral is \(a=q/d\). Every such integral word belongs to \(L\) by homogeneity. Minimality of \(x\) forces \(h=q/d\). Once a trial supplies \(g\), compute this least multiplier by clearing the ordinary coordinate denominators of \(Y/g\), and test the resulting word. This enforces membership in \(gL\) before division. Rational scalar multiples of \(Y/g\) that are integral all arise this way up to integer multiplication, since \(Y\) is primitive.

Since \(Y\in L\), \(Q(Y)\ge Q(x)\). In the \(Q\)-norm the triangle inequality gives
\[
                   h\le \frac{\|(c-s\theta)x\|_Q}{\|x\|_Q}
                         < |c|+|s|\le2M,\qquad
                   d>\frac{q}{2M}\ge\frac{M^{n-1}}2 .
\]
Equality in the triangle inequality would require \(\theta x\) to be a real multiple of \(x\). The primitive \(2n\)-th roots are all nonreal. In particular \(D=R\) excludes a nonmonomial filter of this kind, since it would give \(h=q\ge |c|+|s|\). For \(M=1\) test the finitely many sign pairs directly. The norm and a basis of \(D\) are obtained by HNF of the columns of the multiplication matrices of the \(Y_i\).

## Cuts and univariate interpolation

Try every odd stride and simultaneous rotation. In the signed power basis for \(\theta\), let \(P(T)\ne0\) be the ordinary polynomial of any nonzero track of the rotated \(Y\), of degree \(a<n\). If the corresponding track of \(x\) has even one zero, some rotation puts it in position \(n-1\). In this rotation \((c-sT)x_i(T)\) has degree less than \(n\), so \(hP(T)\) equals this ordinary product. Its rational root \(c/s\) is found by factoring \(P\) over \(\mathbb Q\). This works at arbitrary numerical filter height and uses at most \(2nr\) cut polynomials per stride.

There is a second criterion using only the numerator. For every cut polynomial, \(d\mid s^aP(c/s)\) since \(P(\theta)\in D\) and \(\theta=c/s\bmod d\). If \(M^{n-a-1}>2\|P\|_1\), then \(|s^aP(c/s)|\le \|P\|_1 M^a<d\), forcing the same rational root, even when the original track is fully occupied. The degree can be minimized by cutting in a largest empty arc. A track with \(l\) occupied sites has a rotation of degree at most \(n-\lceil n/l\rceil\), by the sum \(n\) of the \(l\) cyclic gaps. Try all rational roots in lowest terms, with either common sign.

The ideal supplies additional polynomials without restricting their support to a single track. For \(1\le t<n-1\) form the full lattice
\[
       \Lambda_t=\{(f_0,\ldots,f_t)\in\mathbb Z^{t+1}:
                      \textstyle\sum f_i\theta^i\in D\}.
\]
HNF computes this preimage. Its determinant is the size of its image quotient in \(R/D\), hence at most \(ND\). Ordinary \(3/4\)-LLL gives a nonzero polynomial \(F\) of degree at most \(t\) with \(\|F\|_1\le\sqrt{t+1}\,2^{t/4}(ND)^{1/(t+1)}\). Again \(d\mid s^tF(c/s)\). Thus every protected pair either occurs in the rational root list of \(F\) or satisfies
\[
                 M\le (2\|F\|_1)^{1/(n-1-t)}.
\]
This applies also if \(F\) is constant, in which case its rational root list is empty. Testing every coprime signed pair in this measured box completes the search. With \(t=n/2-1\) the right hand side is at most \(3(ND)^{4/n^2}\). Consequently a winning circuit with \(\log ND=O(n^2\log^2(2n))\) can be handled in time \(\exp(O(\log^2(2n)))\operatorname{poly}(\beta)\) when \(k\log(2+k)=O(\log^2(2n))\) and \(r\) is fixed. Set the numerical trial budget in advance and skip larger residual boxes on every circuit, including false ones. Rational root factoring and integer lattice reduction have polynomial bit cost independently of that budget. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

## A menu of split prime powers

Fix a positive integer \(h_0\), the number of prime powers allowed in a trial. For this branch take \(n\ge8\). Smaller fixed dimensions permit direct fixed-rank SVP. Factor \(ND\), using supplied factors or bounded-error polynomial-bit quantum factoring. For each odd split rational prime \(\ell\mid ND\), compute the primes \(P\mid\ell\) of \(R\) dividing \(D\), their ideal valuations, and the Hensel root of \(T^n+1\) defining \(P\) in the \(\theta\) basis through precision \(\ell^{v_P(D)}\). Factoring the squarefree polynomial modulo \(\ell\) and ideal membership by integer normal forms suffice. Include every \(1\le e\le v_P(D)\). There are at most \(O(\log ND)\) pairs \((P,e)\) in total since \(\prod_P (NP)^{v_P(D)}=ND\). [Shor's factoring algorithm](https://arxiv.org/abs/quant-ph/9508027)

Try all tuples of at most \(h_0\) of these powers over distinct rational primes. Combine their roots to \(a\bmod\Delta\) by CRT, where \(\Delta\) is their product. List all shortest vectors of the determinant-\(\Delta\) planar lattice \(u\equiv av\bmod\Delta\) by Gauss reduction. A correct tuple dividing \(D+(g)\) gives \(c\equiv as\bmod\Delta\). If \(\Delta\ge c^2+s^2\), the primitive pair \((c,s)\) is among the at most six shortest vectors. A strictly shorter independent vector would have nonzero determinant with it of absolute value less than \(\Delta\), and a shorter collinear lattice vector contradicts ordinary primitivity. Equality at the bound is allowed.

For any odd \(\ell\mid d\), the image of \(c/s\) modulo \(\ell\) has order exactly \(2n\), because its \(n\)-th power is \(-1\) and \(n\) is dyadic. Hence \(\ell\equiv1\bmod 2n\). Exactly one prime \(P\mid\ell\) divides \(g\), with \(v_P(g)=v_\ell(q)\) by the norm. The local exponent of \(D+(g)\) is \(\min(v_P(D),v_P(g))=v_\ell(d)\), so the menu includes that exact power. Also \(v_2(q)\le1\) by coprimality and even \(n\). For \(M\ge2\) the odd part \(d_{\rm odd}\) therefore exceeds \(M^{n-1}/4\ge M^{n-3}\). If the number of distinct primes dividing \(d_{\rm odd}\) is at most \(h_0(n-3)/3\), the largest \(h_0\) prime powers, or all of them if fewer, have product at least \(M^3\ge c^2+s^2\). Thus one trial recovers the protected filter. A sufficient input test replaces this unknown number by the number of odd split rational prime divisors of \(ND\).

At fixed \(h_0\) the extra work per circuit is \((n\beta)^{O(h_0)}\operatorname{poly}(k)\), including the stride and chart arithmetic, with a fixed original-height exponent. More explicitly, the bit length of \(ND\) is polynomial in \(n,k,\beta\) by the circuit minor bound, and the tuple count is \(O((1+\log ND)^{h_0})\). If \(h_0\) grows, use that actual count or a prior proven compression preserving this particular circuit/filter promise. A general height reduction for the original minimum need not preserve it. All guarantees above concern filters of primitive stride; a shorter-order stride requires its own contraction and quotient analysis.

## A six-term circuit with no binomial generator of its content ideal

Take dyadic \(n\ge16\), \(l=n/4\), and any positive odd multiple \(c\) of three. Put
\[
       Y_1=(c-X)(1-X),\qquad
       Y_2=(c^l-X^l)(1-X^l),\qquad U=Y_2/Y_1\in R .
\]
Supply the equation \(v=Uu\) and the marked metric \(Q(u,v)=q_0(u/(1-X))+q_0(v-Uu)\), where \(q_0\) is the ordinary coefficient sum of squares. This metric is positive definite even on the ambient space. On the section its actual squared norms are those of \((1-X)^{-1}R\). Since \(2/(1-X)=1+X+\cdots+X^{n-1}\) and \(N(1-X)=2\), this lattice consists of the standard integer cube and its all-half translate. The translated coset has minimum \(n/4>1\). Consequently every first of the original section is a common rotation of \(x=(1-X)(1,U)\). Its second track equals \((1-X^l)\sum_{a=0}^{l-1}c^{l-1-a}X^a\), with \(2l\) occupied positions.

The two support sets \(\{0,1,2\}\) and \(\{0,l,2l\}\) of \(Y=(Y_1,Y_2)\) give six ordinary columns. Their nine cross-sums are distinct and less than \(n\). Comparing coefficients in \(Y_2P=Y_1F\) on those supports identifies the two outer products, hence forces \((P,F)\) proportional to \(Y\). All six coefficients are nonzero and \(Y_1\) is monic, so \(Y\) is a primitive circuit. The true filter is \(c-X\) with integer multiplier one, and the zero cut finds it.

Here \(D=Y_1R\), of norm \(2(c^n+1)\). This norm has 2-adic valuation two and is a quadratic nonresidue modulo three. For an odd stride the norm of any integer binomial \(a+bX^j\) is \(a^n+b^n\); its 2-adic valuation is either zero, one, or at least \(n\). At any even stride its norm is a rational square since \(a+bX^j\) belongs to a subfield of even index. Multiplication by a signed monomial leaves the ideal unchanged. Thus the content ideal of this particular winning circuit has no integral binomial generator at any stride. The family separates the two tests on the given circuit; the explicit metric also gives the independent short proof of optimality above.
