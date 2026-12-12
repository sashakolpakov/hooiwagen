# Parity masks on a child of an actual minimum

Let \(P\) be the native degree-\(n\) kernel at a specified split prime, let \(\mu\) be its least nonzero squared coefficient length, and split a minimizing word into equal conductor blocks. On almost every prime in the interval \(2^{n/4}\le p<2^{n/4+1}\), a fixed sufficiently large number of blocks ensures that one actual block word \(b\) has energy \(16e<\mu\) and \(u=\Omega(n)\) nonzero coordinates. On the full signed grade \(X_e\) of this block the original residue map is injective on \(X_e-X_e\): a collision there gives a native word of energy at most \(16e\). The short-support prime count, the choice of block depth, and the signed-cloud doubling bound are proved in the [blind rational carry note](BLIND_RATIONAL_CARRY_SEARCH.md).

## A scalar transfer after parity conditioning

Choose \(k\) binary parities of digit-local literal encodings. The choices may depend on the prime and even on \(b\). For adaptive masks, fix the masks on the path containing \(b\). Let \(X'\subseteq X_e\) contain every sign choice of \(b\) with the same answers to these masks. This includes the nonzero support of a scalar physical mark that is an arbitrary function of the magnitudes and those \(k\) answers, provided its value at \(b\) is nonzero. Write \(A'\) for the corresponding set of native residues. Injectivity gives \(|A'|=|X'|\) and \(|A'-A'|=|X'-X'|\).

Flipping each of the \(u\) signs has a fixed vector of increments in \(\mathbb F_2^k\). Delete \(l\le k\) pivot sites whose increments span all \(u\) increments; let \(\pi\) keep the remaining physical coordinates. Any sign choice on the other \(u-l\) sites can be completed on the pivot sites to give the original answers. Consequently \(\pi X'\) contains the full projected sign cube of \(b\).

Starting at \(Y=\pi X'\), successively add the two-point increments \(\{0,2b_i e_i\}\) on fresh axes of that cube. Translating by \(-\pi b\) puts each resulting set inside \(\pi X'-\pi X'\). After \(h\) additions, the sum of the squares on unused axes is at most \(e\) pointwise. Some unused axis has mean square at most \(e/(u-l-h)\). Partition the uniform law on \(Y\) by the other coordinates and the residue on this axis modulo \(2|b_i|\). A fiber of size \(m\) has conditional variance at least \((2b_i)^2(m^2-1)/12\), by ordering its coordinates and using their spacing. Every occupied fiber gains at least one point under the next addition. Thus the relative gain is at least \(\mathbb E(1/m)\ge1/\sqrt{1+3e/(u-l-h)}\).

A projection fiber has at most \(N_l(e)=\#\{z\in\mathbb Z^l:\|z\|_2^2\le e\}\) points. At \(l\ge1\), bounding \(\|z\|_1\) by \(\sqrt{le}\), then choosing signs and nonnegative magnitudes, gives \(N_l(e)\le2^l\binom{l+\lfloor\sqrt{le}\rfloor}{l}\). Take \(N_0(e)=1\). For \(u>l\), using the first \(\lfloor(u-l)/2\rfloor\) additions yields
\[
 \frac{|A'-A'|}{|A'|}
 \ \ge\ \frac{(1+1/\sqrt{1+6e/(u-l)})^{\lfloor(u-l)/2\rfloor}}{N_l(e)} .
\]
For \(e\le n\), \(u=\Omega(n)\), and \(k=o(n)\), the numerator is \(\exp(\Omega(n))\) and \(\log N_l(e)=o(n)\). By the cyclic interval bound, any representation of this scalar transfer in **any** coordinate with denominator degree \(d\) and at most \(s\) numerator residues satisfies \(2s\max(1,d)\ge |A'-A'|/|A'|\). This uses the occupied support, so arbitrary nonzero scalar weights on \(X'\) are permitted. [Cyclic interval bound](BLIND_RATIONAL_CARRY_SEARCH.md)

## An isolated reading at the correct child residue

There is a separate obstruction even when the actual complementary residue \(r_0=h\cdot b\bmod p\) is supplied. Let \(G_i\) be transfers on the parity arm of \(b\), all with the same raw lift and with marks \(\phi_i\) of degree at most \(t\) in sign variables on the magnitudes of \(b\). The constant and all digit-local bit marks have \(t\le1\), regardless of their number. Write \(E=X\partial_X\) and \(C=k_0(X^p)\) for a base field \(k_0\) of odd characteristic \(p\).

Suppose \(\sum_i W_i(E)G_i\), with \(W_i\in C[T]\) of degree at most \(s\), is supported only at \(r_0\) and has a nonzero reading there. Each sign choice has a distinct residue. Removing its common nonzero raw monomial therefore makes its coefficient the evaluation of
\[
                P(\varepsilon)=\sum_i W_i(r(\varepsilon))\,\phi_i(\varepsilon).
\]
Here \(r(\varepsilon)=h\cdot x(\varepsilon)\bmod p\) is linear in the \(u\) signs. The sign polynomial \(P\) has degree at most \(s+t\). On the affine binary fiber of the parity answers, \(P\) vanishes everywhere except at \(b\).

Write \(L\subseteq\mathbb F_2^u\) for the row space of the sign-mask matrix, of dimension \(l\le k\). The characters of that affine fiber are indexed, up to a constant sign, by \(\mathbb F_2^u/L\). Its point indicator has every Fourier coefficient nonzero over \(C\), since \(p\) is odd. A sign monomial of degree at most \(s+t\) represents a character with a representative of Hamming weight at most \(s+t\). Thus **every** coset modulo \(L\) must contain such a representative. In particular
\[
                       \sum_{j=0}^{\min(s+t,u)}\binom uj\ \ge\ 2^{u-l}.
\]
At \(k=o(n)\), this forces \(s+t\ge(1/2-o(1))u\). With no mask the covering radius is exactly \(u\). The polynomial rows produced by division at \(T=r_0\) in the rank-drop construction preserve their degree bound. Consequently all their isolated right-hand sides at this child residue vanish identically at sublinear \(s+t\), even on the arm containing the true signs. Homogeneous equations can still constrain those signs. A coupled root transfer, or a chart restricting more than these parity answers and magnitudes, requires its own analysis. [Rank-drop and parity readout](BLIND_RATIONAL_CARRY_SEARCH.md)

## A bound on the number of occupied residues after differentiation

Suppose the same Euler-weighted sum has \(L\) occupied residues and its coefficient on the true word \(b\) is nonzero. Allow each mark to be a sum of functions of at most \(t\) original signs. This includes sign polynomials of degree \(t\). For \(t+1\le u\) one has the stronger bound
\[
                 L+s\ \ge\ 2^{\max(0,\lfloor u/(t+1)\rfloor-k)} .
\]
In particular, for fixed \(t\) and \(k=o(n)\) either the Euler degree or the number of occupied residues is exponential on this child. A reading isolated at the single supplied residue has \(L=1\).

Partition the \(u\) sign sites into \(t+1\) blocks with sizes differing by at most one. In each block permit the sign configurations whose flips contribute zero to all \(k\) masks. If the restricted mask matrix on block \(j\) has rank \(l_j\), exactly \(N_j=2^{u_j-l_j}\) configurations remain there, including the original signs. Every product of these block configurations stays on the correct parity arm. Put \(N=\min_j N_j\), which is at least the displayed power of two. Within each block the additive residues of different permitted configurations are distinct: fixing the other blocks to \(b\) would otherwise give two different words of \(X_e\) with the same native residue.

If \(L+s<N\), in each block discard every configuration different from the original one that occurs as the projection of a different occupied word of the product. Injectivity on \(X_e\) bounds the number discarded per block by \(L-1\). At least \(s+2\) remain in each block. Choose that many, including its original configuration, and take their Cartesian product. Only \(b\) can have a nonzero coefficient on this grid. Indeed every other occupied word would use one of its discarded projections at a block where it differs from \(b\).

For each block let \(D_j\) be the distinct residues of its chosen configurations. Apply the linear functional on values at \(D_j\) with weights
\[
                  w_j(y)=\bigg(\prod_{\substack{z\in D_j\\ z\ne y}}(y-z)\bigg)^{-1}.
\]
Lagrange interpolation shows that this functional vanishes on polynomials of degree at most \(s\): it reads the coefficient of degree \(s+1\) in the interpolant. Every weight is nonzero in characteristic \(p\). Apply the tensor product of these functionals to \(P(\varepsilon)\), after removing the common raw monomial at each word as above. Each \(t\)-local summand of a mark misses at least one block. With the other blocks fixed, the factor \(W_i(r(\varepsilon))\) is a polynomial of degree at most \(s\) in the missing block's residue, since the full residue is their sum plus a constant. The tensor functional therefore kills every summand. Its value on the chosen grid is also the nonzero value at \(b\) times the product of its nonzero weights, a contradiction. Thus \(L+s\ge N\). For an exponential right-hand side the argument itself forces enough distinct residues; it assumes no numerical inequality between \(p\) and \(s\) beyond the existence of the chosen nodes in the contradiction case.

## Many blocks retain almost all sign entropy

Choose \(m>t\) blocks instead, still of nearly equal sizes and with zero mask increment in each. Let \(N_j\) be the number of sign choices in block \(j\), indexed by their distinct residues, and \(N=\min_jN_j\). On the product of these grids every \(t\)-local summand is a function of at most \(t\) block variables. Interpolate that function separately on those variables, and multiply by the univariate polynomial \(W_i\) at the sum of all residues. Reduce each coordinate modulo its monic grid polynomial \(\prod_{y\in D_j}(T_j-y)\). For each resulting monomial, the total degree outside the touched axes is at most \(s\). Reduction in one coordinate never raises its degree or any other degree. Each surviving monomial in the sum therefore has some set of at most \(t\) exceptional axes with this property.

The resulting polynomial is nonzero at \(b\). If its lexicographically leading monomial has exponents \(\alpha_j\), the polynomial is nonzero at at least \(\prod_j(N_j-\alpha_j)\) grid points. Indeed, at every point of the remaining variables where the leading coefficient in the first variable is nonzero, at least \(N_1-\alpha_1\) first-coordinate choices survive. Induct on that leading coefficient. For every nonexceptional axis \(\alpha_j\le s\), and on every exceptional axis the remaining factor is at least one. Thus **within the sign choices of \(b\)** there are at least \((N-s)^{m-t}\) occupied points whenever \(N>s\).

Put \(a=\max(1,t)\) and \(D=k+1+\log_2(s+2)\). If \(aD=o(u)\), take \(m=\lceil\sqrt{ua/D}\rceil\). Eventually \(m>t\), and \(\lfloor u/m\rfloor-k\ge1+\log_2(s+1)\). Therefore \(\log_2(N-s)\ge\lfloor u/m\rfloor-k-1\), and the logarithm of the occupied sign count is at least
\[
        (m-t)(\lfloor u/m\rfloor-k-1)
         \ \ge\ u-O(\sqrt{uaD}) \ =\ u-o(u).
\]
This condition includes polylogarithmic \(t,k,\log(s+2)\) on the stated child.

## Entropy growth of physical differences

Let \(\mathcal Y\) be the entire occupied physical support of the marked Euler sum on the child. Let \(Y\) be uniform on \(\mathcal Y\), and let \(S\), independently of \(Y\), be uniform on its occupied sign choices of \(b\) from the preceding grid. Order the \(u\) sign sites after the other coordinates, on which \(S\) is constant. All entropies below use base two. The chain rule and conditioning on the finer past \(D_i=(Y_{\rm out},Y_{<i},S_{<i})\) give
\[
 H(Y-S)-H(Y)\ \ge\
 \sum_{i=1}^u \left[H(Y_i-S_i\mid D_i)-H(Y_i\mid Y_{\rm out},Y_{<i})\right]
 =\sum_{i=1}^u I(S_i;Y_i-S_i\mid D_i).
\]
For the equality, conditioning also on \(S_i\) turns \(Y_i-S_i\) into a translate of \(Y_i\); independence removes all the \(S\)-coordinates from the conditioning on \(Y_i\).

In a fixed past let \(\theta=\Pr(S_i=|b_i|\mid S_{<i})\). The sum over sites of the expected deficits \(1-h_2(\theta)\) is \(u-H(S)=o(u)\), where \(h_2\) is binary entropy. The expected number of sites with \(\theta\notin[1/4,3/4]\) is therefore \(o(u)\). The sum of the expected conditional second moments of the \(Y_i\)'s is at most \(e\), so at most \(u/4\) sites in expectation have a conditional second moment greater than \(4e/u\). Both good conditions hold at at least \(u/2\) sites in expectation for all sufficiently large \(u\).

In such a context at least \(3/4\) of the integer law of \(Y_i\) is in the interval \([-4\sqrt{e/u},4\sqrt{e/u}]\). Some integer \(y_0\) has probability at least \(\eta=3/[4(1+8\sqrt{e/u})]\). The two conditional laws of \(Y_i-S_i\) given the sign assign probabilities differing by at least \(\eta\) to the event \(Y_i-S_i\le y_0\): the difference is the mass in \((y_0-|b_i|,y_0+|b_i|]\), which contains \(y_0\). Observing just this event gives mutual information at least \((2/\ln 2)\theta(1-\theta)\eta^2\). This follows by applying \(h_2''(x)\le-4/\ln 2\) to the two Bernoulli probabilities and their mixture. The full observation has at least this much mutual information. Since \(e=O(u)\) on the actual block, summing gives \(H(Y-S)-H(Y)=\Omega(u)\).

Now \(H(Y)=\log_2|\mathcal Y|\) and \(Y-S\) belongs to \(\mathcal Y-\mathcal Y\). Injectivity on the physical difference set transfers the resulting doubling bound to the actual occupied residue set \(A'\):
\[
                  |A'-A'|/|A'|\ \ge\ 2^{\Omega(u)} .
\]
Thus even **after** applying Euler rows of degree \(s\) to \(t\)-local marks on the true parity arm, any scalar output nonzero on \(b\) requires \(s'\max(1,d')\ge 2^{\Omega(u)}\) in every rational coordinate with numerator support \(s'\) and denominator degree \(d'\), under the stated condition on \(t,k,s\). This conclusion uses the other child's actual residue only to specify which word must be retained. It leaves joint operations on the two children open.
