# Recovering assignments in a masked moment fiber

Let \(n\) be dyadic and \(\omega\) of order \(2n\). Use \(\mathbb F_p\) for \(p\equiv1\bmod 2n\) or \(\mathbb F_{p^2}\) for \(p\equiv-1\bmod 2n\), where \(p\) is an odd prime. A word chooses one signed physical position in each of \(d\) disjoint blocks. Its signed locators \(z=\pm\omega^i,\ 0\le i<n\), are distinct even up to sign. The supplied syndrome gives their odd power sums of orders \(1,3,\ldots,2k-1\), where \(1\le k\le n\) and \(2k<p\). For a longer explicit syndrome use the first \(n\) checks and charge verification of the full written syndrome on every returned word. Put \(\ell=k\) in the split case and \(\ell=2k\) in the reciprocal case.

Each block has a supplied list of signed positions. Both signs may be offered at one site. Write \(N\) for the sum of the list sizes, and fix \(1\le a\le d\). **Every word with the supplied syndrome agreeing with at least \(a\) lists can be recovered in expected classical time polynomial in \(n,d,N,\log p\) whenever**
\[
                          a^2>N(d-\ell-1).
\]
The lists and syndrome may depend on the input graph. The algorithm reports all ties and empty fibers. A strict integer gap of one suffices.

The two ingredients are the [odd-moment and reciprocal Lee formulas](../../../manuscripts/dyadic-decoding/reciprocal-lee.tex) and Wu's rational list interpolation. We specialize them to paired signed locators, incorporating the known weight at infinity to reach the integer threshold. [Berlekamp's negacyclic codes](https://repository.lib.ncsu.edu/bitstreams/985bf59c-bb87-477f-95f4-1cb9a8e787c9/download) · [Beelen, Høholdt, Nielsen and Wu, §III](https://arxiv.org/pdf/1211.0122#page=4)

## The rational function fixed by the moments

For the unknown word set \(P(T)=\prod_z(1-zT)\), \(f(T)=P(-T)/P(T)\). The numerator and denominator are coprime. Compute from the supplied moments \(b_j\)
\[
 F(T)=\exp\!\left(2\sum_{j=1}^k b_j T^{2j-1}/(2j-1)\right)\bmod T^{2k+1}.
\]
Expansion of the individual factors gives \(f(T)=F(T)\bmod T^{2k+1}\). At infinity \(f(\infty)=(-1)^d\). For reciprocal locators \(z^p=z^{-1}\), giving \(f(1/T)=(-1)^d F^{(p)}(T)\bmod T^{2k+1}\), where Frobenius acts on the coefficients. The total number of local coefficients is \(M=(2k+1)+1\) in the split case and \(M=2(2k+1)\) in the reciprocal case. Both equal \(2\ell+2\).

Choose nonzero \(\gamma\) outside the signed locator sites and their inverses. A quadratic extension of the split field supplies such an element even for \(p=2n+1\). Set \(Z=1/(T-\gamma)\), sending zero and infinity to the finite sites \(-1/\gamma\) and zero. Compose each local expansion with the change of variable in its truncated local ring. Polynomial CRT gives \(J\) modulo the product \(m\) of the two local moduli, of degree \(M\). The primitive polynomial pair
\[
 (A,B)=\big(Z^dP(-\gamma-1/Z),\, Z^dP(\gamma+1/Z)\big)
\]
has degrees at most \(d\) and satisfies \(A=JB\bmod m\). Its denominator is nonzero at both sites since \(P(0)=1\) and \(\deg P=d\).

The polynomial module of all approximating pairs has basis \((m,0),(J,1)\). Reduce it to two rows \(g,h\) with distinct leading positions, breaking ties by the same column order. When both pivots agree, cancel the leading term of the larger row. This lowers its degree or its leading position at that degree. The determinant is a constant times \(m\), so the resulting row degrees satisfy \(\delta_g+\delta_h=M\). The distinct pivots also give the degree bounds
\[
 (A,B)=ug+vh,\qquad \deg u\le w_g=d-\delta_g,\quad
 \deg v\le w_h=d-\delta_h.
\]
The polynomials \(u,v\) are coprime, since \(A,B\) are. A negative weight forces its coefficient to vanish, leaving at most one primitive projective candidate.

## Projective list interpolation

Suppose \(w_g,w_h\ge0\) and \(W=w_g+w_h=2(d-\ell-1)>0\). Each offered locator \(z\) prescribes a denominator zero at \(T=1/z\) and a numerator zero at \(T=-1/z\) if it is chosen. At either converted abscissa the basis determinant is nonzero, so each requirement gives one projective ordinate \([u:v]\). The resulting list contains \(2N\) points. Opposite offers at one physical site give distinct ordinates at their shared abscissas. The \(2a\) hits of any one word have distinct abscissas.

Let \(\Delta=(2a)^2-2NW>0\), \(s=1+\lfloor2NW/\Delta\rfloor\), \(L=\lfloor2as/W\rfloor\). Seek a nonzero polynomial \(Q(Z,Y_0,Y_1)\) homogeneous of degree \(L\) in the last two variables. For the coefficient \(q_j(Z)\) of \(Y_0^jY_1^{L-j}\) use the bound
\[
                    \deg q_j+jw_g+(L-j)w_h<2as.
\]
Require a zero of multiplicity \(s\) at each projective point. In an affine chart at the ordinate this gives at most \(\binom{s+1}{2}\) linear Hasse derivative conditions. The number of monomials is at least
\[
 (L+1)(2as-LW/2)\ \ge\ (2as)^2/(2W)\ >\ 2N\binom{s+1}{2}.
\]
The first count sums the degree allowances, replacing any negative counts by zero. The last inequality uses \(s\Delta>2NW\). Linear algebra therefore supplies \(Q\).

The specialization \(Q(Z,u(Z),v(Z))\) has degree less than \(2as\). At each of the \(2a\) hits it vanishes to order at least \(s\), since the graph of the local affine ordinate passes through the point and the complementary projective coordinate is a unit. It vanishes identically. Recover the rational roots from linear-in-\(Y\) factors of \(Q(Z,Y,1)\), treating the projective point at infinity separately. Gauss's lemma permits bivariate factorization over the finite field after removal of content in \(Z\). Finite-field factorization takes expected polynomial bit time. The matrix sizes, polynomial degrees and number of factors are polynomial even when \(\Delta=1\). If \(W=0\), both coefficients are constant and every true ordinate occurs in the input point list.

For each projective candidate take a coprime representative, enforce the degree bounds, undo the change of variables on \(ug+vh\), and normalize by \(P(0)=1\). Verify the numerator, the locator roots, one choice in each block, the number of list agreements and every input moment. Scanning all \(2n\) locators recovers the unlisted positions as well. These checks price all candidate factors. If \(N=0\), the required \(a\ge1\) immediately gives the empty list. This proves constructive recovery at the [incidence counting threshold](square-prime-planting/README.md).

The reciprocal implementation matched direct enumeration for all 961 syndromes in degree eight at prime 31. Thirteen syndromes had two answers. An independent odd-weight panel checked the sign at infinity on 448 words. [Reciprocal replay](rational-list-replay/reciprocal-README.md)

## How much filler a planted syndrome needs

Suppose \(s_0\) payload blocks each have at most two permitted signed choices and the other \(f_0=d-s_0\) blocks are unrestricted. Supply empty lists for the filler. Taking \(a=s_0\) and \(N\le2s_0\) returns every permitted completion when \(s_0>2(d-\ell-1)\). For the usual \(\ell\ge(d+a_{\rm tag})/2\), this includes \(f_0<a_{\rm tag}+2\). Scoring the outputs decides whether a qualifying assignment occurs. Polynomially many supplied offsets cost polynomially many decoding calls. With arbitrary pairs of choices in all \(d\) blocks, \(2\ell+2>d\) suffices.

Consequently a polynomial-time source-dependent planting scheme in this range whose YES/NO answer is equivalent to an accepted completion would give a randomized polynomial-time algorithm for its source by decoding and scoring its own output. The [conditional hardness construction](TWO_SIDED_BLOCK_FLOOR.md) has many unrestricted filler blocks, outside the inequality. An unrestricted dyadic shortest-vector input need not provide these odd moments or any short option lists.

### Work when the filler exceeds the bound

In the block-floor construction choose any \(t=(d-\ell-\lceil s_0/2\rceil)_+\) filler blocks and try their signed positions. Here \(u_+=\max(u,0)\), \(\ell\ge d/2\), and \(t\le f_0\). After subtracting their moments the remaining weight is \(d-t\) and every payload list is intact. The strict inequality now holds. For \(H\) choices per filler block, all permitted completions can be recovered and scored in \(H^t\operatorname{poly}(n,\log p)\) expected work. A polylogarithmic excess \(f_0-a_{\rm tag}\) therefore costs at most quasipolynomial time on every supplied syndrome.

The literal scored decision also needs to handle contaminated syndromes. The original score separates higher base grades and unpermitted root tags, and the zero tag contributes no nonzero word. Every remaining competitor has a nonzero even tag of squared norm at most six in the two-sided parameter range. Enumerate these tags in polynomial time. Their residuals have \(\|x\|_1\le d-a_{\rm tag}\). Enumerate up to \((d-a_{\rm tag}-\ell)_+\) signed unit terms of \(x\), subtract their moments, and use unique Lee decoding through weight \(\ell\) on the remainder. In the reciprocal case the parity of \(x\) follows from the block equation and can be updated. Check the original parity, base energy and score. This adds \((2n+1)^{(d-a_{\rm tag}-\ell)_+}\operatorname{poly}(n,\log p)\) work. These bounds include all failed trials for the explicitly presented checks. Their exponents can be linear in the source size in the conditional reduction.

### Unequal option lists

For candidates agreeing with all nonempty lists let \(m_i\) be their positive cardinalities, \(C=d-\ell-1>0\), \(K=\sum_i1/m_i\). If \(K>C\) with inverse-polynomial positive slack, there is again expected polynomial-time complete recovery. Give the two interpolation points for each option in block \(i\) multiplicity \(s\lambda_i\), with nonnegative integer weights. The monomial count works with score \(A=\sum_i\lambda_i\) if \(A^2>C\sum_i m_i\lambda_i^2\). Choose \(s\) with \(s(A^2-C\sum m_i\lambda_i^2)>C\sum m_i\lambda_i\). The substitution now has at least \(2sA\) zeros with multiplicity, while the interpolation has at most \(2\sum m_i\binom{s\lambda_i+1}{2}\) conditions. For \(M_0>2d/(K-C)\) take \(\lambda_i=\lfloor M_0/m_i\rfloor\). Then \(A/M_0\ge K-d/M_0>\sqrt{CK}\) while \(\sum m_i(\lambda_i/M_0)^2\le K\). The slack bound makes the numerical interpolation size polynomial. [Tal and Roth, interpolation with reliability scores](https://webee.technion.ac.il/people/idotal/papers/slides/listLee_slides.pdf#page=6)

### Split-field replay

A split implementation uses \(P(T)=E(T^2)+TO(T^2)\). In the variable \(U=T^2\) the moments fix \(O/E=(1-F)/(T(1+F))\bmod U^\ell\), and the sum of the parameter degrees after shifted basis reduction is \(d-\ell-1\). One option \(z\) prescribes \(E(z^{-2})+z^{-1}O(z^{-2})=0\). This gives the same threshold with one point per signed option. Complete lists obtained by the implementation matched exhaustive enumeration on all 306 syndromes of the two fixtures. Two candidates at degree eight both have Lee distance four from each designated center with unique-decoding radius two. The replay exercises actual interpolation and factorization in the split case. [Parameters and counts](rational-list-replay/README.md) · [Executable](../../../code/research-audits/lee-local-density/rational-list-replay/check.py)

## An entire Euclidean ball from a supplied syndrome

There is an application without position lists. For an integer squared budget \(B>0\), either of these sufficient conditions gives complete ordinary coefficient-ball recovery for every supplied syndrome in expected polynomial time:
\[
\begin{array}{ll}
B\le 2n/3: & B^2>2n(B-\ell-1),\\
B>2n/3: & B<3(\ell+1)-2n/3.
\end{array}
\]
Check zero directly. In the applications \(k\le n\), so \(B=O(n)\). Try each integer Lee weight \(d\le B\). In \(P(T)\) repeat a locator once per unit of its coefficient magnitude. Opposite signs never occur in the same word, so the numerator and denominator remain coprime. Offer all \(2n\) signed locators. A support of size \(v\) gives \(2v\) distinct matched abscissas. A repeated locator contributes one pair of matches here; recover its full multiplicity from the factored \(P\). The interpolation proof therefore lists all such words when \(v^2>2n(d-\ell-1)\). For \(d\le\ell\) use the unique Lee decoder and the known parity of \(d\).

For positive magnitudes \(m_i\), \(m_i^2-m_i\ge2(m_i-1)\). Thus \(v\ge(3d-B)/2\). In the first range \(\ell+1>B-B^2/(2n)\ge2B/3\), and in the second \(\ell+1>B/3+2n/9\), making the support bound positive for \(d>\ell\). Write \(g(d)=(3d-B)^2/4-2n(d-\ell-1)\). In the first range its derivative for \(d\le B\) is at most \(3B-2n\le0\), hence \(g(d)\ge g(B)>0\). In the other range
\[
 g(d)=\tfrac94(d-B/3-4n/9)^2+2n(\ell+1-B/3-2n/9)>0.
\]
Check squared energy on each recovered word. For example, near \(\ell/n=4/9\) the guaranteed squared budget approaches \(2n/3\) with strict slack, compared with unique Lee weight \(\ell\). This is affine recovery. It yields no new guaranteed nonzero word of the homogeneous kernel. Tal and Roth gave Lee-metric list decoding for alternant codes. Greferath and Zumbrägel applied Wu interpolation to quaternary negacyclic codes. Peikert and Veliche Hostetler give a Euclidean list-decoding bound for prime-field generalized Reed–Solomon codes. The parameters priced here are signed block agreements, the integer deficit from the interpolation threshold and the bit length of the characteristic. [Tal and Roth, ISIT 2003](https://webee.technion.ac.il/people/idotal/papers/conference/listLee_ISIT.pdf) · [Greferath and Zumbrägel](https://arxiv.org/abs/2202.03977) · [Peikert and Veliche Hostetler, Theorem 4.2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/LIPIcs.ITCS.2026.106/LIPIcs.ITCS.2026.106.pdf#page=11)

At \(n=8,p=17,\omega=3,\ell=1\), syndrome 1 and budget two give seven unordered signed pairs in addition to the single weight-one word. The pairs solve \(u+v=1\) in \(\mathbb F_{17}\); remove \(u=0,1,1/2\) and identify \(u\) with \(1-u\). A separate executable checked the complete nonzero ball through four at \(n=8,p=17,\ell=3\), including all doubled axes. The complete lists there use only the zero or negative parameter-weight branches. Its other fixtures exercise nonconstant interpolation and repeated roots. [Executable and scope](../../../code/research-audits/lee-local-density/rational-list-replay/repeated.py)

The [two-track Lee graph](../../NEGACYCLIC_LEE_GRAPH.md) now has cap decision and enumeration for every multiplier in a larger parameter range. Give the tag squared price \(M_0>0\). Suppose \(T\le2\ell\), \(T/M_0=O(1)\), and the residual cap \(T-M_0\) is covered by the ball algorithm or by unique decoding; use integral budgets by rounding down. For the reciprocal checks include the defining parity equation. A zero tag contributes no nonzero word through \(T\) by the homogeneous Lee bound. Enumerate every nonzero tag with squared norm at most \(T/M_0\), compute its required syndrome, list through \(T-M_0\) for the other coordinate, and check the full cost and parity. If \(T<M_0\) there are no nonzero tags. Total expected cost is \(n^{O(1+T/M_0)}\operatorname{poly}(n,\log p,\text{written bits})\), including negative decisions. For instance, \(\ell=n/4,\ M_0=\lceil0.22n\rceil,\ T=n/2\) admits at most two-unit tags while the largest residual budget is about \(0.28n\), beyond the unique Lee range. For the unrestricted graph \(\Gamma_H(Q)=\{(x,y):y=Hx\bmod Q\}\) with dyadic \(Q\), reduction modulo any odd prime is onto \((R_n/pR_n)^2\). Indeed the graph contains \(Q R_n^2\), and \(Q\) is a unit modulo \(p\). Consequently a nonzero odd-field linear syndrome cannot be forced on all graph words by this congruence. Even the set of minima can span the entire reduction. At \(Q=2,H=1\) the words \((e_i,e_i),(e_i,-e_i)\) all have the minimum squared norm two, and their reductions span both tracks for every odd prime. Using the moment decoder on a general dyadic input would require identifying additional information about at least one short word, with the cost of finding that information included.

## Pricing a deficit at the interpolation threshold

For arbitrary block menus, recovery at equality and a bounded distance beyond it can be priced without a prediction of which blocks are wrong. Reject \(a>N\) first and put
\[
 t=\max\{0,\lfloor d-\ell-1-a^2/N\rfloor+1\}.
\]
There is an all-words algorithm in \((2n)^{O(t)}\operatorname{poly}(n,d,N,\log p)\) expected time. In particular equality costs only polynomial work, and a polylogarithmic deficit gives a quasipolynomial bound for every syndrome.

For \(t=0\) use the interpolation theorem. Otherwise enumerate sets of at most \(t\) unlisted signed positions in distinct blocks, subtracting their moments and deleting their blocks. Each choice is an actual position among \(2n\); all failed guesses are charged. In a branch with \(t\) guesses keep the original requirement of \(a\) agreements. Here \(d\) fell by \(t\) and \(N\) did not increase, so interpolation applies or the requested number of agreements is impossible. This covers all words with at least \(t\) misses. In every branch with \(j<t\) guesses also run a full-agreement search, covering words with precisely those \(j\) misses. Skip this search if fewer than \(a\) blocks remain.

For the full-agreement search write \(D\) for the remaining block count and \(U\) for its total offers. A nonempty answer needs every list nonempty. Its deficit \(F=D-\ell-1-D^2/U\) is at most \(d-\ell-1-a^2/N-j\). Remove singleton lists by substituting their forced positions. Removing \(b\) singleton blocks changes the deficit by
\[
                 -\,\frac{b(U-D)^2}{U(U-b)}\le0
\]
when \(U>b\); if every block was forced, check the resulting word directly. Now all lists have size at least two. If \(F<0\) interpolate. Otherwise branch over the largest list, of size \(m\ge U/D\). Subtracting one choice decreases the deficit by at least \(1-D/U\ge1/2\), since \((D-1)^2/(U-m)\ge D(D-1)/U\). A last remaining block can be tested directly. Thus at most \(2\max(F,0)+O(1)\) nontrivial full-agreement guesses are needed. The number of branches for both stages is \((2n)^{O(t)}\); filter and deduplicate the verified answers. This step changes neither the prime needed to construct the original hard instances nor the asymptotic linear filler excess in those instances.
