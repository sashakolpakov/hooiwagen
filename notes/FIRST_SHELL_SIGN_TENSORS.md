# Tensor contractions on the signs of an actual shortest word

Suppose the support and nonzero magnitudes \(d_i\) of a shortest native word are supplied. Write \(j_i\) for the original site, \(b_i=d_i\omega^{j_i}\bmod p\), \(s\) for the support size, and \(L(x)=\sum_i b_i x_i\) on \(x\in\{1,-1\}^s\). Assume \(p\) is odd, the \(b_i\) are nonzero, and \(s\ge3\). The magnitudes can contain integers larger than one. Write \(z\) for the unknown correct signs.

The zero set is exactly \(\{z,-z\}\). If two sign words have the same syndrome, halving their physical difference gives a native word on the changed coordinates. A nonempty proper subset would have strictly smaller energy. If every coordinate changes, the two sign words are antipodes, and equality of their syndromes forces their common syndrome to be zero. Another zero word would have a proper collision with \(z\). Thus all other signs have distinct syndromes, and \(p\ge 2^s-1\).

## The final tensor has rank two. Computing it by scalar arithmetic can require exponential intermediate rank

Consider any division of the sites into two nonempty sets. The left and right sums each range over sets \(A,C\subset\mathbb F_p\) of distinct values, by the proper-collision argument. A function \(G(L)\) has matrix entries \(G(a+c)\) across this division. The indicator of \(L=0\) has precisely two ones in distinct rows and distinct columns. Its matrix rank is exactly two.

Choose a balanced division and let \(m=\min(|A|,|C|)=2^{\lfloor s/2\rfloor}\). For a polynomial \(G\) of degree \(d<m\), the rank is **exactly \(d+1\)**. Expand \(G(a+c)\) in the two monomial bases of degrees zero through \(d\). The coefficient matrix is zero beyond the antidiagonal. On the antidiagonal its entries are the leading coefficient times \(\binom di\), all nonzero because \(p>d\). The two Vandermonde evaluation matrices both have full column rank.

If the final indicator is **given by its tensor-train cores**, one can recover all the signs in \(O(sR^2)\) field operations at bond dimension \(R\). Pin the first sign to \(+1\), leaving exactly one supported word. Contract prefix and suffix vectors using the sum of the two local matrices at every free site. For site \(j\), replace its local sum by the plus matrix minus the minus matrix between those two vectors. This contraction equals the actual sign \(z_j\) in the pinned orientation. There is no sampling or normalization cost in this readout. The next result concerns how one obtains those cores.

The following bounds apply to straight-line circuits with scalar input \(L\) and field constants, when each intermediate is represented as a function on the sign cube. They are bounds on exact matrix ranks across every balanced physical split.

- With addition, subtraction and multiplication, some intermediate has rank at least \(m/2+1\), for \(m\ge4\). Take \(k=m/2\). Until the first gate that cannot be represented on the spectrum by a polynomial of degree below \(k\), all gate values have such representatives. The output indicator vanishes on \(2^s-2\) distinct nonzero syndromes and takes value one at zero, so it cannot have such a representative. The first crossing is a product of degree between \(k\) and \(2k-2<m\), and the preceding rank formula applies. This includes repeated squaring to produce \(1-L^{p-1}\).
- If division is allowed with denominators nonzero on the entire spectrum, some intermediate has rank at least \(k=\lfloor\sqrt m\rfloor\), for \(m\ge4\). Use this \(k\) in the same first-crossing argument. A multiplication crossing gives rank at least \(k+1\). For a division, cancel the gcd to obtain \(P/Q\) with degrees below \(k\). A constant denominator leaves a polynomial of degree below \(k\), so at a crossing \(q=\deg Q\ge1\). Over the algebraic closure fix one pole \(\alpha\). Given \(j\) previously selected translates \(P(X+c)/Q(X+c)\), at most \(jq\) of the distinct \(c\in C\) have \(\alpha-c\) among the poles already used. Select \(k\) translates, each with a new pole, using \((k-1)q<m\). These rational functions are linearly independent. After clearing denominators any linear combination has numerator degree at most \((k-1)q+\deg P<m\). Its vanishing on all of \(A\) would therefore be a rational-function identity. Evaluation on \(A\) preserves independence and gives the rank bound.

An exact tensor train whose intermediate represents one of these matrices must have a bond dimension at least its matrix rank at the corresponding cut. The scalar expression \(1-L^{p-1}\) itself has a small arithmetic circuit, and a modular adder can test one specified sign string efficiently. The rank calculation addresses expanding those scalar gates as tensors over the physical signs. It leaves open a direct contraction that uses the input coefficients in a different way or reconstructs the two supported strings implicitly.

## Exactly how much Boolean degree is needed to obtain every linear sign relation?

Work in the Boolean function algebra
\(\mathcal A=\mathbb F_p[x_1,\ldots,x_s]/(x_i^2-1)\). Its basis consists of squarefree monomials \(x_S=\prod_{i\in S}x_i\). A **direct multiplier** for a relation \(h\) is \(g\in\mathcal A\) with \(Lg=h\). Degree always means degree in this reduced basis. The homogeneous linear relations vanishing at the two correct signs form a space of dimension \(s-1\).

The smallest degree bound on multipliers sufficient to obtain **all** these relations is

\[
                        \begin{cases}
                           s-1 & s\ \mathrm{odd},\\
                           s-2 & s\ \mathrm{even}.
                         \end{cases}
\]

For the proof change signs in the coordinates so \(z=\mathbf1\), and absorb those signs into the \(b_i\). Put \(\kappa=\mathbf1_{\{\mathbf1,-\mathbf1\}}\) and let \(\phi=1/L\) off that pair and zero on it. Then \(L\phi=1-\kappa\). Fourier coefficients are normalized over the sign cube, so \(\widehat\kappa(S)=2^{1-s}\) on every even subset and zero on odd subsets. For \(h_i=x_i-x_s\) it suffices to use even multipliers by averaging \(g(x)\) and \(g(-x)\). Every even multiplier for \(h_i\) is \(h_i\phi+c_i\kappa\) since the kernel of multiplication by \(L\) consists of functions supported on the two zeros.

For odd \(s\) every such even multiplier has degree at most \(s-1\). For even \(s\), choose \(c_i\) to cancel the one degree-\(s\) coefficient. This proves both upper bounds since the \(h_i\) span the linear relations.

Suppose instead every \(h_i\) had a multiplier below the indicated bound. For every even subset \(S\) above the proposed degree,
\[
 \widehat\phi(S\mathbin{\triangle}\{i\})-
 \widehat\phi(S\mathbin{\triangle}\{s\})=k_i
\]
for constants \(k_i\) independent of \(S\), with \(k_s=0\). For distinct \(i,j\), subtract their equations. If \(S'=S\mathbin{\triangle}\{i,j\}\) is also high and even, replacing \(S\) by \(S'\) reverses the difference, so \(k_i=k_j\). For odd \(s\) take \(S=[s]\setminus\{i\}\) and \(S'=[s]\setminus\{j\}\). For even \(s\) take \(S=[s]\), \(S'=[s]\setminus\{i,j\}\). All \(k_i\) are thus zero. At any such nonempty high \(S\), the coefficient of \(L\phi\) is \(\sum_j b_j\widehat\phi(S\mathbin{\triangle}\{j\})=0\), since all the displayed Fourier coefficients are equal and \(\sum_j b_j=0\). The coefficient of \(1-\kappa\) there is \(-2^{1-s}\ne0\), a contradiction.

There is a separate exact bound for finding a nonzero kernel element \(u\) with \(Lu=0\). The two point masses at \(\pm z\) span the kernel. Their even and odd combinations have nonzero coefficients on all subsets of their respective parity. Hence the kernel first appears at degree \(s-1\), with dimension one there and two at degree \(s\). Its first element suffices to read all relative signs. For even \(s\) the element is odd and its singleton coefficients give the signs up to a common scale. For odd \(s\) the even element gives \(z_i z_j\) by dividing a pair coefficient by its constant coefficient. Searching the full squarefree basis through degree \(s-1\) writes \(2^s-1\) monomials. An implicit representation of the multiplier or of the kernel can have a different cost.

## An exact minimum-shell check

At \((n,p,\omega)=(8,881,767)\) give the decoder seven unit magnitudes on sites \(0,1,2,3,4,6,7\). Exactly the two signings \(\pm(1,-1,1,-1,-1,1,-1)\) work. Independent physical enumeration checks 12,369 integer words including zero through energy seven, finds no nonzero native word at smaller energy, and finds sixteen shortest words. For this supplied support **every one** of the 21 pair relations needs direct multiplier degree six. In degrees zero through five the only homogeneous linear consequences are multiples of \(L\). The script checks both Walsh coefficients of the possible multipliers and the rank of their coefficient matrices. [Reproduce the finite computation](../code/experiments/sign_tensor_degree.py)

With the first three sites on the left and four on the right, exact elimination over \(\mathbb F_{881}\) gives ranks \(1,2,\ldots,8\) for \(1,L,\ldots,L^7\). The reciprocal \(1/(1+L)\) is defined on the whole cube and has rank eight. The zero indicator has rank two.
