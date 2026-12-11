# Exact shortest-vector search from a fixed affine syndrome

Let \(R=\mathbf Z[X]/(X^n+1)\) for dyadic \(n\ge2\), and fix the module rank \(r\). An algorithm for the following coefficient-norm problem would solve exact SVP on all rational invariant metrics of rank \(r\), including nonfree modules. On input a split prime \(p\), a primitive \(2n\)-th root \(a\bmod p\), and nonzero coefficients \(c_i\in\mathbf F_p\) with \(c_r=1\), return a least-norm word satisfying
\[
                 (1-a)\sum_{i=1}^r c_i z_i(a)=1\bmod p.            \tag{1}
\]
The reduction makes \(nr\) calls and takes expected polynomial bit time for its own work. All calls have the original conductor and module rank. In unary the input to a call consists just of \((p,a)\). Zero is automatically infeasible. Marked height compression allows the query sizes to be polynomial in \(n\) alone at fixed \(r\). A \(2^{O_r(\log^2 n)}\operatorname{poly}(\log p)\) optimizer on (1) would give the requested general bound.

The construction uses the ramified flag and the same-rank Euclidean prime reduction. A local basis choice fixes the right hand side on every member of the flag. [Ramified flag](LEADING_THETA_EXPONENT.md) · [Same-rank Euclidean split-prime check](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Affine solver with a small binomial cofactor](../../RATIONAL_BINOMIAL_TARGETS.md)

## Covering every possible first word

Put \(\pi=1-X\). Then \((2)=(\pi)^n\), \(R/\pi=\mathbf F_2\), and \(W=2/\pi=1+X+\cdots+X^{n-1}\). Refine each quotient in \(L\supseteq\pi L\supseteq\cdots\supseteq\pi^nL=2L\) by a linear flag over \(\mathbf F_2\). Scalars act on the quotient through \(\mathbf F_2\), so the intermediate modules are \(R\)-stable. Each quotient has dimension \(r\) by local freeness. HNF and binary elimination give \(nr\) adjacent pairs \(M\supset J\) of index two and \(v\in M\setminus J\). The cosets \(v+J\) partition \(L\setminus 2L\). Every minimum is there because a nonzero word in \(2L\) could be divided by two at smaller grade.

Clear the denominator of the input form \(q\) to obtain integer grades on \(L\). Take \(B\ge\max(1,q(v))\) for the current pair. Transport \(v\) and the form through the Steinitz chart of \(J\). For \(\varepsilon\le 1/(128(B+1))\), the Euclidean compiler supplies an invertible field matrix \(A\) and a positive real scale \(Y\). It gives \(AJ=\ker\ell\) inside \(R^r\) for \(\ell(z)=\sum_i c_i z_i(a)\), with
\[
 (1-\varepsilon)Y^2q(y)\le q_0(Ay)\le(1+\varepsilon)Y^2q(y)
\]
on the ambient space. Increase its polynomial-bit lower prime cutoff so that \(\tau=\sqrt{nr}/(2Y)\le1/(128\sqrt{B+1})\). The next section ensures \(2Av=W e_r\bmod 2R^r\), where \(e_r\) denotes the last track. Since \(2v\in J\), \(2Av\in AJ\).

The componentwise ceiling \(u=\lceil Av\rceil\) in the coefficient basis is \(Av+W e_r/2\). Thus \(y=v+j\mapsto z=u+Aj\) is a bijection from \(v+J\) onto (1): \(2\ell(u)=W(a)\) and \((1-a)W(a)=2\). Decode \(y=v+A^{-1}(z-u)\). At the closest grade \(\mu_C\le B\), normalized output length is at most \(\sqrt{(1+\varepsilon)\mu_C}+\tau\). At any higher grade it is at least \(\sqrt{(1-\varepsilon)(\mu_C+1)}-\tau\). The gap of the radicands exceeds \(0.98\), their square roots sum to at most \(3\sqrt{B+1}\), and \(2\tau\le1/(64\sqrt{B+1})\). The two ranges are strictly separated. Price the decoded answers in the original metric and take a least one over all \(nr\) calls.

The corresponding parity-constrained version is exact at the level of feasible sets:
\[
      2A(v+J)=\{s\in\ker\ell:s=W e_r\bmod 2R^r\}.
\]
For the reverse inclusion divide \(s-2Av\) by two in \(R^r\). It stays in \(\ker\ell\) since \(p\) is odd. In (1) this variable is \(s=2z-W e_r\). Minimizing \(q_0(s)\) on its parity class also decodes by the Gram sandwich. The additive error estimate above applies when minimizing \(q_0(z)\).

## Orienting the last track at the ramified prime

Use \(J=I_1\oplus\cdots\oplus I_r\), with \(I_1\) integral and \(I_i=R\) for \(i>1\). Divide \(I_1\) by its full \(\pi\)-power, updating the chart and the form. The resulting integral ideal is prime to \(\pi\). Each summand now has local lattice \(R_{(\pi)}\). Since \(v\notin J\) and \(\pi v\in J\), the class of \(\pi v\) in \(J/\pi J=\mathbf F_2^r\) is nonzero. Orient it to the first coordinate. In unary this holds automatically. For \(r\ge2\), binary row additions generate \(\mathrm{GL}_r(\mathbf F_2)\). Each lifts to an elementary module automorphism using an element of \(I_i I_j^{-1}=\operatorname{Hom}_R(I_j,I_i)\) of residue one. Its local lattice at \(\pi\) is the full local ring, so an ordinary ideal basis contains such an element. Recompute the transported Hermitian form before choosing its triangular factor.

In unary multiplication by the sampled \(x\) sends \(I_1\) to a prime over an odd rational prime. Hence \(x\) has local residue one at \(\pi\). For \(r\ge2\), use the prescribed-determinant construction with every initial entry on or below the diagonal rounded into \(\pi I_1^{-1}\) in column one and into \(\pi R\) in the remaining columns. Keep the unit superdiagonal. Take all paired rounding parameters and single coarse corrections in \(\pi R\) as well. Rounding in these lattices increases the house error bound by at most \(\max_\sigma|\sigma\pi|\le2\), using the original rounding routine on the target divided by \(\pi\). All determinant and accuracy estimates apply, and the final exact corner correction remains in \(I_1^{-1}\).

Modulo \(\pi\) the resulting matrix is a cyclic permutation. Before the corner repair, all entries on and below the diagonal vanish and the superdiagonal entries are one. The final determinant has residue one, forcing the corner to have residue one. The first coordinate goes to the last. Thus \(A\pi v=e_r\bmod\pi\) locally. Globally \(A\pi v\in AJ\subset R^r\), so multiplication by \(W=2/\pi\) proves \(2Av=W e_r\bmod 2R^r\). The suffix norm estimate still gives every \(c_i\ne0\).

All \(nr\) calls, including those on losing branches, have polynomial written size. Applying marked height compression first, followed when needed by orthogonal padding above its incumbent, bounds all their sizes by a polynomial in \(n\) at fixed \(r\). The decoded lifts retain their original bit costs. [Marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)

An exact Gaussian-integer replay checked this local matrix repair in ranks two through six at \(Y=2^{64},2^{128}\). It took diagonal targets \(D_j=(3+4i)(j+2)(Y+jY^{3/4})\), lower entries \(U_{lj}=(l+ji)(3+4i)Y\) for \(l>j\), and determinant \(x=\prod_jD_j+1+2i\). Before the repair the on/below-diagonal entries were the nearest elements of \((1-i)\mathbf Z[i]\) to \(U_{lj}+2(l-j+1)\), with \(U_{jj}=D_j\). Coarse and paired corrections used the same Gaussian rounding. All ten exact determinants equalled \(x\), all ten reductions modulo \(1-i\) were the required cyclic permutation, and the largest real or imaginary entry correction relative to the triangular target was at most \(272Y^{3/4}\). This checks the arithmetic repair independently of prime generation.

## A promise on one winning call

Take the deepest member \(M\) of the flag containing an original shortest word and its successor \(J\). Then \(\mu(v+J)=\mu(L)\) and \(\mu(J)\ge\mu(L)+1\) in the cleared squared grades. Every closest solution at this call decodes to a source minimum. Its normalized output length is at most \(\sqrt{(1+\varepsilon)\mu(L)}+\tau\), while the normalized shortest length in the homogeneous kernel \(AJ\) is at least \(\sqrt{(1-\varepsilon)(\mu(L)+1)}\). The former is strictly smaller. A routine for (1) correct whenever its affine minimum lies strictly below its homogeneous minimum would suffice. It must respect the time bound on every call, or be stopped after that budget. Discard failures and infeasible words, decode all feasible candidates, and take the least original grade. Thus one need not recognize the winning calls.

For the parity formulation the corresponding reverse operation is exact. Put \(K_0=\ker\ell\), choose \(s_0\in K_0\) with \(s_0=W e_r\bmod 2R^r\), and adjoin \(s_0/2\) to \(K_0\) as an ordinary generator. Such an \(s_0\) exists and HNF finds it since \(p\) is odd. This extension is \(R\)-stable: \((X-1)s_0/2\) is integral and is killed by \(\ell\). Its two cosets are \(K_0\) and the parity class divided by two. If the squared minimum of the parity class is strictly below \(4\mu(K_0)\), every shortest word in the extension doubles to a least word of the class. This comparison uses \(q_0(s)\). The pole objective on \(z=(s+W e_r)/2\) includes a linear term.

## The possible distance on winning branches

Put \(m=z-W e_r/2\) for a feasible pole word and \(K_0=\ker\ell\). Its class modulo \(K_0\) has order two and is fixed by \(X\). Hence \(m-Xm,m+Xm\in K_0\). Neither vanishes since \(m\ne0\) and \(X\ne\pm1\). The parallelogram identity gives \(4q_0(m)\ge2\mu(K_0)\), so
\[
             \|z\|\ge\sqrt{\mu(K_0)/2}-\sqrt n/2 .
\]
Only the last track carries the shift. A large compiler scale \(Y\) makes the subtractive term arbitrarily small relative to the homogeneous shortest length.

Both ends of the resulting range occur as limits for unary winning calls. On \(L=R\), \(n\ge4\), take rational \(0\le t<1\) and \(q_t(x)=q_0((1+tX)x)\). The first flag pair has \(J=\pi R\) and coset \(1+\pi R\). The identity
\[
            q_t(x)=(1-t)^2q_0(x)+t\,q_0((1+X)x)
\]
shows that the signed monomials are exactly the source minima. Every nonzero \(x\in R\) has \(q_0(x)\ge1\) and \(q_0((1+X)x)\ge2\), since \(1+X\) has norm two and no grade-one element is divisible by it. Signed monomials attain both bounds. On \(J\), \(q_0(x)\ge2\) by coefficient-sum parity. The word \(x=1-X\) attains both lower bounds there because \(1-X^2\) has grade two. Hence the only winning flag branch has squared ratio
\[
          \frac{\mu(1+\pi R)}{\mu(\pi R)}
             =\frac{1+t^2}{2(1-t+t^2)} .
\]
It increases from \(1/2\) to one as \(t\) tends from zero to one. Taking \(t=1-2^{-h}\) makes the relative gap exponentially small in \(h\). The compiler can take \(\varepsilon\) arbitrarily small and \(Y\) arbitrarily large at polynomial cost in the requested precision, so the canonical prime ratios approximate these values to any prescribed binary accuracy. This family has explicit minima. It shows why the strict winning promise gives no fixed multiplicative margin below one.

## A dual certificate for discarding a losing unary call

In unary let \(P=\ker\ell\), and let \(d\in P^{-1}\) be a unit at \(\pi\). For \(s=2z-W\) from any feasible pole word, \(ds\) is integral and every one of its \(n\) coefficients is odd. Indeed locally \(s=W\bmod2\) and \(d=1\bmod\pi\), so \(ds=W\bmod2\). Therefore \(q_0(ds)\ge n\). For a bank \(d_i\) and nonnegative rational weights \(u_i\) of sum one, put
\[
       D^2=\max_\sigma\sum_i u_i|\sigma d_i|^2 .
\]
The weighted inequalities and Parseval give \(D\|s\|\ge\sqrt n\). In particular
\[
              \|z\|\ge \tfrac12\sqrt n\, (1/D-1).
\]
If this lower bound is at least the length of any verified nonzero kernel word, the strict promise cannot hold on this call. No knowledge of the kernel minimum is required. One inexpensive bank is the set of local units among the vectors of an ordinary LLL basis of \(P^{-1}\). It is nonempty because \(P^{-1}\) is locally the full ring at \(\pi\). For any proposed rational weights, an upper bound on \(D^2\) and the comparison can be certified by real algebraic arithmetic. Each rejected or inconclusive test has polynomial bit cost for a polynomial-size written bank.

For example a supplied generator \(g\) of \(P\) gives \(d=1/g\) and a kernel incumbent \(g\). The strict branch is excluded whenever \(\sqrt n\,(\min_\sigma|\sigma g|-1)\ge2\|g\|\). For \(n\ge 16\) this holds for arbitrarily tall prime generators of embedding ratio less than \(\sqrt2\), uniformly once the smallest embedding exceeds a sufficiently large absolute constant. Such well-conditioned generators occur even on the arbitrary-right-hand-side affine hard family. [Arbitrary affine targets on one prime](AFFINE_DISTANCE_TABLE_ON_ONE_SPLIT_PRIME.md)

### Recovering pole words from finite lists

For each chosen dyadic unit \(d_i\in P^{-1}\), compute the integral ideal \(I_i=d_iP\) and its odd norm \(m_i\). Multiplication gives a bijection between feasible pole words \(z\) and integer vectors \(v_i\in R\) satisfying the following additive congruence.
\[
  W+2v_i=d_i(2z-W)\in I_i,\qquad
  q_0(d_i z)=q_0(v_i+o_i),\qquad o_i=(W+d_iW)/2 .
\]
Indeed \(s=d_i^{-1}(W+2v_i)\) belongs to \(P\) and reduces to \(W\) modulo two. This last equality follows locally from \(d_i^{-1}=1\bmod\pi\) and \(\pi W=2\), then globally from \(s\in R\). Thus \(z=(s+W)/2\) is integral and \(2z(a)=W(a)\). No approximation to the inverse is needed.

Fix a list budget \(K\ge1\). Since 2 is invertible modulo \(I_i\), the congruence specifies one class \(v_i=-W/2\) in the group \(G_i=R/I_i\). Compute its Smith coordinates and the images of the ordinary basis vectors by integer normal forms. At coefficient position \(j\), let \(h_j\le m_i\) be the order of the image of \(X^j\). In each of the \(h_j\) scalar residue classes keep the nearest \(K+1\) integer lifts to \(-(o_i)_j\), with a fixed rule for ties. These lifts come from rounding in one arithmetic progression and merging its two monotone tails. Add one position at a time, retaining the cheapest \(K+1\) distinct prefixes for each accumulated group value. Every continuation adds the same cost to all prefixes with that group value, so this truncation also preserves the first \(K+1\) costs at a tie. At the prescribed final class the first \(K\) records give actual pole words. The cost \(c_i\) of record \(K+1\) bounds the transformed cost of every word omitted from that list. This uses at most \(O(nm_i^2(K+1)^2)\) candidate sums plus sorting, exact rational arithmetic and witness reconstruction, with polynomial bit overhead in the written input and \(\log(m_i(K+1))\). [Related additive-state minimization](ODD_INDEX_AFTER_GAUSSIAN_CONTENT.md)

One may instead run the same recurrence with the trivial group, keep its first \(K\) ambient words and test each for membership in the required class. Its \((K+1)\)-st ambient cost remains a valid lower bound \(c_i\) for every omitted *feasible* word. This version needs no loop of length \(m_i\). Test the size of each ideal before running the group calculation and charge every attempted list, including rejected ambient vectors. For a written bank, fixed limits on the state counts, list lengths and number of attempts give a uniform work bound even when no certificate is found. The preceding LLL basis gives one input-only bank. Additional proposed multipliers must be acquired and checked within their own budget.

Reprice every feasible output in the ordinary coefficient norm. For a supplied squared cutoff \(B\), or the smallest grade \(B\) of an actual word thus obtained, the sufficient test is
\[
            \sum_i u_i c_i>B\max_\sigma\sum_i u_i|\sigma d_i|^2,
            \qquad u_i\ge0,\quad\sum_i u_i=1 .
\]
Indeed, any pole word omitted from every list has weighted transformed cost at least the left side, whereas Parseval bounds that cost by \(D^2 q_0(z)\). The strict inequality therefore certifies *all* pole words through \(B\), including ties and the empty set. With an attained \(B\) it certifies the exact minimum and all minimizers. With an attained \(B\), weak inequality already proves its optimal value, though some tied words may be absent. For proposed rational weights the strict comparison is an exact positivity test at all real embeddings of one written field element. The best margin for a given bank is also computable. Maximize a variable \(\delta\) subject to \(\sum_i u_i(c_i-B|\sigma d_i|^2)\ge\delta\) at each embedding and the simplex constraints on the weights. All coefficients lie in the same explicitly represented real cyclotomic field. Cramer determinants at an optimal vertex have polynomial degree and bit height in the written bank and the field degree, so a strictly positive optimum exceeds an effective inverse power of two of polynomial bit length. Rational approximations below one eighth of this bound turn the strict test into an ordinary polynomial-bit linear program, followed by the exact positivity check on its returned weights. A failed comparison leaves the returned words as verified candidates.

In the example \(n=4,p=17,a=8\), the element \(g=2-X^3\) vanishes at \(a\) and has norm 17, so \(P=(g)\). One can find it by testing \(2-X^j\) for \(0\le j<n\). For \(d=1/g=(8+X-2X^2+4X^3)/17\), one has \(I=R\) and \(o=(11,12,10,14)/17\) in the coefficient basis. The first six transformed grades are \((7,10,12,14,15,17)/17\). The first five lift to original grades \(3,2,4,2,3\), giving \(B=2\). The sixth cost is \(1>2/(5-2\sqrt2)=B D^2\), so the two grade-two words are the entire first shell.

There are strict-winning calls on which this certificate requires large lists or a large quotient. For all but an exponentially small fraction of unary ideal classes, every nonzero \(s\in P\) and every \(0\ne d_i\in P^{-1}\) satisfy \(\|d_i s\|>c n^{3/4}\). This follows from the lower bound on the mean of the absolute embedding values and the quadratic-mean inequality. Let \(z\) be one feasible word through \(B\ge n\) and set \(s=2z-W\). Then \(\|s\|\le3\sqrt B\), so weighted Parseval gives \(BD^2>c^2n^{3/2}/9\). In every ambient list the \((K+1)\)-st cost is at most \(n(1+(K+1)^{1/n})^2\), since taking the nearest \(\lceil(K+1)^{1/n}\rceil\) integers at each coefficient already gives \(K+1\) distinct words through that bound. Consequently, if all the lists use the ambient recurrence, the strict certificate requires at least one budget \(K+1\ge(c' n^{1/4})^n\) for large \(n\), regardless of the multipliers or weights. [Ideal-class minimum theorem, part 2](../../IDEAL_CLASS_MINIMUM.md)

The explicit group recurrence can also be expensive on these same classes. There are at most \(X^2\zeta_K(2)\le X^2\zeta(2)^n\) integral ideals of norm at most \(X\), whereas there are at least \(n^{n/4}e^{-O(n)}\) classes. Taking \(X=n^{n/16}\) eliminates a fraction \(e^{-\Omega(n\log n)}\) of classes that might have such a representative. In every remaining class each \(I_i=d_iP\) has \(m_i>X\). To realize the two bounds on a strict-winning call, start the unary flag with any representative of a class satisfying both. Each flag ideal \(\pi^j L\) and its split prime representative have that class. The winning-branch argument supplies at least one strictly winning prime. Choose the lower prime cutoff so \(p^{1/n}>2\sqrt n+1\). Every feasible \(z\) then has \(\|\pi z-1\|\ge p^{1/n}\) by the field norm, hence grade greater than \(n\). These estimates concern the finite-list certificate and the explicit residue-state computation. [Class count in this tower](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision)

## Complexity of solving every affine call

At rank two the closed-cutoff problem for (1) is NP-hard under a zero-error expected polynomial-time reduction. Start with the hard class \(b_2+\pi L\) of a free rank-two module in the ramified CVP construction. Apply the single-pair construction to \(J=\pi L,\ M=J+R b_2,\ v=b_2\), so \([M:J]=2\). For the closed source threshold \(b\) take \(B\ge\max(1,b,q(v))\). Every source word of grade at most \(b\) gives normalized squared energy below \(b+1/8\), while every word of grade at least \(b+1\) gives normalized squared energy above \(b+7/8\), by the squared bounds above. Take a positive rational \(S\) approximating \(Y^2\) to relative error at most \(1/(64(B+1))\). The integer threshold \(\lfloor S(b+1/2)\rfloor\) preserves the decision. The target is in NP because each through-cutoff coefficient word has polynomial bit length and its syndrome and energy are exactly verifiable. Randomization enters through prime generation. [Ramified rank-two reduction](RAMIFIED_AFFINE_CVP_COMPLEXITY.md) · [Liu, Feng and Pan, Theorem 1.1 and §3](https://arxiv.org/html/2608.23828v2#S3)

Those hard source instances have an explicitly cheaper homogeneous competitor. The hardness statement applies to unrestricted affine queries at rank two. The strict winning promise, the unary fixed-pole case, and the homogeneous first minimum remain open.

## The residual optimization in unary

An integer representative of \(1/(1-a)\) gives a feasible word immediately. There is a cheap orientation test for an actual optimum. The map \(z\mapsto Xz+1\) permutes the coset since \(a/(1-a)+1=1/(1-a)\). Comparing a minimizer with its first \(j\) forward and inverse iterates gives
\[
 \sum_{i=n-j}^{n-1} z_i\le j/2,\qquad
 \sum_{i=0}^{j-1} z_i\le j/2\qquad(1\le j\le n).
\]
For the first comparison expand \(q_0(X^jz+1+\cdots+X^{j-1})\). For the second use \(X^{-j}(z-(1+\cdots+X^{j-1}))\). These tests identify least elements among the at most \(2n\) affine rotations of a supplied word. Finding a winning orbit in time quasipolynomial in \(n\) and polynomial in \(\log p\) remains open.

For example \(n=4,\ p=17,\ a=8\) gives the required residue \(12\). No signed power of \(8\) is \(12\bmod17\); \(-1+X^2\) and \(X-X^2\) both attain the minimum grade two.

The half-degree split \(z=u(X^2)+Xv(X^2)\) gives a use for a supplied set of multiplicative classes. Put \(s=v(a^2)\) and \(t=(1-a^2)^{-1}\). The other child label is \((1-a)^{-1}-as\). Applying \(z\mapsto Xz+1\) sends \(s\) to that other label, and \(s-t\) to \(-a(s-t)\). Since \(n\) is even, \(-a=a^{n+1}\) generates \(\langle a\rangle\). Each value of \((s-t)^{2n}\) gives at most \(2n\) possible labels \(s\). Finite-field polynomial factorization finds them in expected polynomial bit time. For each, price the two affine CVPs at half degree and add their costs. This yields a global solution if the supplied value bank includes a minimizing pair. Each candidate requires two child solves at their actual, generally unrestricted, right hand sides.

The common choice \(s=t\) always gives two feasible child classes and fails at every sufficiently large prime. For a child representative \(v\) of \(t\), \((1-X^2)v-1\) belongs to the half-degree prime above \(p\). It is nonzero because \(1-X^2\) is a nonunit in the half field's integer ring. The norm and AM–GM give \(\|v\|\ge(p^{2/n}-1)/2\). The other child would also have label \(t\), so their squared cost is at least \((p^{2/n}-1)^2/2\). Minkowski gives a nonzero parent prime word of length at most \(\sqrt n\,p^{1/n}\); its rotations form a rational basis. Nearest-plane rounding in their integral span bounds the actual squared affine optimum by \(n^2p^{2/n}/4\). When \(p^{1/n}>n+1\) this is strictly smaller than the common-choice cost. A complete recursion needs another method for acquiring the child labels.
