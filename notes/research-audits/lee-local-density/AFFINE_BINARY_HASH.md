# Completing every prescribed binary label on one short Lee coset

Let \(n\) be a power of two, \(1\le h\le n\), and let \(\mathcal B_h\) be the \(N=\binom nh\) binary words of weight \(h\). Suppose an efficiently computable syndrome takes at most \(P\) values on \(\mathcal B_h\). Write \(R_2=\mathbb F_2[X]/(X^n+1)=\mathbb F_2[X]/(X+1)^n\), and let \(L_d\) read the first \(d\) ordinary power-basis coefficients. Suppose \(d\le n/(2h)\).

Choose a uniform \(x_0\in\mathcal B_h\) and retain its syndrome \(s\). Independently choose a uniform \(a\in R_2\) and a uniform \(d\)-bit offset \(b\). With probability at least
\[
 1-\frac{4^dP}{N},
\]
**every** prescribed \(y\in\mathbb F_2^d\) has a binary representative \(x\in\mathcal B_h\) of syndrome \(s\) satisfying \(L_d(ax)+b=y\). The same assertion holds with \(a\) uniform among the units if \(d<n/(2h)\). One may also fix the offset to zero: translating all the labels by \(b\) does not affect the event that all labels occur.

## The distribution of the syndrome and the labels

The selected syndrome is sampled with probability \(M_s/N\), where \(M_s\) is its fiber size on \(\mathcal B_h\). In particular \(\Pr(M_s<m)\le mP/N\) for every \(m>0\), and the sharper identity
\[
 \mathbb E\,[1/M_s]=\#\{s:M_s>0\}/N\le P/N
\]
allows direct averaging of the hash failure probability.

For distinct \(x,x'\) in a fiber, \(f=x-x'\) has at most \(2h\) nonzero binary coefficients. The cyclic translates of \(f\) span an ideal of dimension \(k\ge n/(2h)\). Indeed choose a basis from the translates. Its supports must together cover all \(n\) coordinates because the full collection covers them. Write this ideal as \((X+1)^vR_2\), with \(k=n-v\). For \(d\le k\), \(L_d\) maps this ideal onto \(\mathbb F_2^d\): multiply \((1+X)^v\) by a polynomial of degree less than \(d\), with coefficients determined successively from the nonzero constant term. The product has degree at most \(n-1\), so there is no wrap in this triangular calculation. For uniform \(a\), the product \(af\) is uniform on the ideal. Thus \(L_d(af)\) is uniform.

For a uniform unit \(a\), \(af\) is uniform on the elements of exact \((1+X)\)-valuation \(v\). If \(d<k\), the kernel of \(L_d\) on this ideal contains \(X^d(1+X)^v\), of exact valuation \(v\). Adding this element pairs the two possible leading valuation bits in every projected fiber, proving the same uniformity for units. The independent offset now makes the pair of labels of \(x,x'\) independent and uniform. Conditional on a fiber of size \(M\), the count for any one label has expectation \(M2^{-d}\) and variance \(M2^{-d}(1-2^{-d})\). Chebyshev's inequality bounds its probability of absence by \(2^d/M\). Union over the \(2^d\) labels and the exact size-biased expectation above give the stated guarantee.

## The reciprocal Lee example

For \(p\equiv-1\bmod 2n\) prime and the reciprocal odd-moment ideal with \(k\) checks, take \(h=4k\le n\) under the usual condition \(2k<p\). Every word in \(\mathcal B_h\) has even parity, so \(P=p^{2k}\) is a valid upper bound. These representatives have squared norm \(4k\), whereas every nonzero ideal word has squared norm at least \(4k+2\). The probability statement is conditional on the supplied arithmetic parameters and unconditional over the three specified random draws. [Reciprocal Lee checks, index and minimum](../../../manuscripts/dyadic-decoding/reciprocal-lee.tex)

At \(n=65\,536\), \(p=131\,071\) and \(k=22\), choose \(h=88\) and \(d=96\). Here \(96<n/176\), and exact integer arithmetic gives
\[
 2^{21}\,4^{96}\,131071^{44}<\binom{65536}{88}.
\]
One sampled coset and multiplier therefore admit all \(2^{96}\) labels with failure probability less than \(2^{-21}\). At \(d=100\) the same comparison gives failure less than \(2^{-13}\). These bounds do not enumerate the large fibers. The finite replay checks the comparisons and tests the uniform difference law exhaustively in degree eight. [Exact arithmetic replay](../../../code/research-audits/lee-local-density/check_hash.py)

Given an order-\(2n\) root in the quadratic field, evaluate the \(k\) syndrome coordinates on the planted support by \(O(kh\log n)\) finite-field multiplications and \(O(kh)\) additions, each of polynomial bit cost in \(\log p\). An exact partial Fisher–Yates shuffle selects the support using expected \(O(h\log n)\) random bits; an array implementation takes \(O(n+h)\) word operations. The binary multiplier requires \(n\) random bits, or \(n-1\) when its last bit is filled to make a unit. The optional offset uses \(d\) bits. A proposed witness can be checked by direct signed-root evaluations and \(O(hd)\) binary additions. This prices the generation of the common data and verification of one witness. Finding a witness for an arbitrary supplied label is an additional problem.

## What an invariant checker can read

Multiplication by \(a\) is ring-linear on \(R_2\). The final coefficient window \(L_d\) is generally only \(\mathbb F_2\)-linear. For example, at \(a=1\) and \(0<d<n\) its kernel contains \(X^{n-1}\) but does not contain \(X^n=1\). More generally, if \(x\mapsto L_d(ax)\) is surjective and can be identified with a map of \(R_2\)-modules onto a \(d\)-dimensional module, its kernel must be the unique codimension-\(d\) ideal \((1+X)^dR_2\). This forces \(a(1+X)^d=0\): every nonzero ideal contains a polynomial with nonzero constant coefficient, so no entire nonzero ideal can be annihilated by \(L_d\). Necessarily \(v_{1+X}(a)=n-d\), since rank \(d\) also requires \(\dim aR_2\ge d\). Conversely at that valuation the window is an isomorphism on \(aR_2\), so it can be endowed with that module structure.

Every constant-weight word has the *same* residue modulo \(1+X\), even when the integer representatives are signed. Hence a genuine affine ring-quotient label \(ax+b\bmod(1+X)^d\) on these words lies in just one of the two residue classes modulo \(1+X\). It covers at most \(2^{d-1}\) possible labels. Any difference divisible by \((1+X)^d\) remains invisible to every such multiplier. This can happen even for a difference of weight two: \(1+X^{2^j}=(1+X)^{2^j}\), with \(d\le 2^j<n\), arises by exchanging one occupied position for another at that displacement.

A checker with access to a designated ordinary coefficient window can evaluate the labels directly. To implement the same condition by a dyadic invariant norm one would need to control the other rotations, integer lifts of the parity conditions and short unintended multiples. The cited odd-prime-conductor reduction additionally imposes literal coordinate and pair-correlation tests and proves separation under multiplication. The hash theorem supplies affine parity completions; its probability proof does not establish these further metric properties, a suitable prime supply for every instance size, or hardness of dyadic SVP. [Liu, Feng and Pan, Sections 3.3 and 4.3](https://arxiv.org/html/2609.01469v2)
