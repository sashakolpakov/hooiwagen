# Reading a tower target with missing digits

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\) a power of two, and let \(p\equiv1\bmod 2n\) be prime. Lift a primitive root \(\omega\) to \(\hat\omega\bmod p^h\) by Hensel's lemma. The unknown \(z\) may be the evaluation \(f(\hat\omega)\) of an original word or the evaluation of one coefficient block over a lower field. The views \(\hat\omega^j z\bmod p^h\) are readings of **one** word. This is a structured instance of the hidden-number question of recovering a scalar from partial observations of its modular multiples. Here the multipliers come from the tower, and an entire base-\(p\) digit can be unavailable at an unknown position. [Boneh and Venkatesan](https://crypto.stanford.edu/~dabo/pubs/abstracts/dhmsb.html)

## Two observations suffice with different missing digits

Write \(i=\hat\omega^{n/2}\bmod p^h\), so \(i^2=-1\). Suppose the written windows give
\[
        z=c_0+p^{u_0}a,\qquad iz=c_1+p^{u_1}b
           \pmod{p^h},\qquad |a|,|b|\le pB .
\]
Here the \(u_j\) lie in \([0,h)\). The two unknown integers are independent. The model includes an unknown ordinary digit, and also an unknown *raw sum* of digits against an affordable integer word. A short list of centers or missing positions is allowed, with all choices charged.

There is a deterministic algorithm which, for each fixed center and position pair, returns either \(O((1+B)^2)\) **full values**, or one class fixing \(z\bmod p^{h-1}\). Every compatible \(z\) is covered. The bit cost is polynomial in \(B,h,\log p\). Unknown positions cost at most \(h^2\).

Find one feasible integer pair by fixed-dimensional integer programming. The signed representative of \(z\) and the two congruence quotients are extra integer variables. An infeasible pair of windows gives an empty list. For a difference from the feasible pair, write \(U=\max(u_0,u_1)\). The unit \(i\) ensures that both reading differences are divisible by \(p^U\). Thus in each low-position row the corresponding coefficient difference is divisible by \(p^{U-u_j}\). After dividing out \(p^U\) the two normalized differences \(A,C\) lie in a translated rectangle with each side at most \(2pB\), and satisfy
\[
                         C\equiv i A\pmod {p^{h-U}}.
\]
Every nonzero point of this difference lattice has positive \(A^2+C^2\) divisible by \(p^{h-U}\). Its minimum spacing is at least \(p^{(h-U)/2}\). If \(h-U\ge2\), packing disks in the rectangle gives \(O((1+B)^2)\) points. They can be found at this cost even in a translated rectangle. In a Gauss-reduced planar basis both Gram–Schmidt lengths are at least \(\sqrt3/2\) times the first minimum. Enumerate the enclosing disk by slicing twice and check the actual windows. If \(h-U=1\), the feasible representative already fixes \(z\bmod p^{h-1}\). This last digit can genuinely be unrestricted. Fixed-dimensional integer feasibility has polynomial bit cost. [Lenstra](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)

For a quick uniqueness test, take \(u_0=u_1\), or replace the common power of \(p\) by **any** common modular weight \(g\). Two feasible values differing by \(\Delta z\ne0\) have coefficient differences \(\alpha,\beta\) of magnitude at most \(2pB\). The identity \((i\alpha-\beta)\Delta z=0\bmod p^h\) gives
\[
           p^{h-v_p(\Delta z)}\mid \alpha^2+\beta^2
                           \le 8p^2B^2 .
\]
The integer on the right is positive because a nonzero reading difference needs a nonzero coefficient difference. For \(p>8B^2\) any one feasible representative fixes the first \(h-2\) digits. This version requires no inverse of \(g\).

## The useful rotations need not be known

Suppose for at least \(\beta n\) of the \(n\) orientations \(j=0,\ldots,n-1\), a list of at most \(L\) centers and one missing-position window per center includes the actual reading. Locations and centers can differ by orientation. For \(\beta n\ge2\), put \(m=\lceil\beta n\rceil\) and let \(q\) be the largest power of two strictly below \(m\). Two good indices agree modulo \(q\). Their relative multiplier is a primitive \(2D\)-th root with
\[
                         2\le D\le n/q\le 2/\beta .
\]
Try all such pairs of indices and centers. For each pair the preceding proof works with \(C^D+A^D\) in place of \(C^2+A^2\). Indeed \(D\) is even and the relative root has \(D\)-th power \(-1\). Every nonzero difference point has Euclidean length at least \(p^{(h-U)/D}\), since \(|A|^D+|C|^D\le(A^2+C^2)^{D/2}\). If \(h-U\ge D\), enumerate \(O((1+B)^2)\) points. Otherwise one feasible point fixes the scalar through precision \(h-D+1\). Divide out the known first rotation, a unit, in either case.

Thus \(O(n^2 L^2 h^2(1+B)^2)\) full values or prefixes suffice, each losing at most \(\lfloor2/\beta\rfloor-1\) top digits (truncate at zero). A class is used once, irrespective of its number of scalar values. Correct reports on a positive fraction for *one minimum* suffice. No density is needed on any different word, and the algorithm has charged every wrong row and every wrong pair. With one named position per center, the factor \(h^2\) drops.

## Many common unknown weights

Let \(k\mid n\) be dyadic, \(\eta=\hat\omega^{n/k}\), and fix \(s>r\) distinct exponents \(0\le j_1,\ldots,j_s<k\). Suppose the reports put
\[
 \eta^{j_b}z\in c_b+\sum_{\ell=1}^r g_\ell[-T,T]\pmod{p^h}
                  \qquad (1\le b\le s)
\]
with integer coefficients in the intervals. Centers can differ and all \(sr\) coefficients may vary independently. Take two feasible values, and assemble the differences of their coefficient arrays into an \(s\times r\) integer matrix. Its entries have absolute value at most \(2T\). Choose \(H\ge1\) with \((H+1)^{s-r}>(4sT+1)^r\). Pigeonholing \([0,H]^s\) by its \(r\) dot products gives a nonzero integer relation \((a_b)\) of sup norm at most \(H\). There are at most \((4sTH+1)^r\) dot-product vectors. Writing \(A(X)=\sum a_b X^{j_b}\), we have \(\Delta z A(\eta)=0\bmod p^h\). The algebraic integer \(A(\zeta_{2k})\) is nonzero by degree. Its absolute norm is divisible by \(p^{h-v_p(\Delta z)}\) by the resultant identity at the lifted root. Parseval and the geometric-mean bound over the \(k\) embeddings give
\[
                    |N A(\zeta_{2k})|\le(\sqrt{s}H)^k .
\]
Consequently a single joint feasible representative fixes \(z\) modulo \(p^{\max(0,h-e)}\), \(e=\lfloor\log_p((\sqrt{s}H)^k)\rfloor\). Integer comparisons of squares suffice. Find a representative with \(sr+O(s)\) integer variables and charge fixed-dimensional feasibility. In particular there is no loop of size \(p^r\).

For reports available on an unknown fraction \(\beta\), choose a dyadic \(k\mid n\) with \(\beta k\ge 2r\). In some residue class of orientations modulo \(n/k\) at least \(2r\) reports are correct. Try the cosets, subsets of \(2r\) sites and their center lists there. The common factor from the coset is another known rotation. For \(k=O(r/\beta)\), \(T=pB\), \(p\) exponential in \(n\), and polynomial \(B\), the lost precision is \(O(r/\beta)\) for polylogarithmic \(r/\beta\). The selected tuples cost at most \(n(1+kL)^{2r}\) before feasibility and verification. This uses the low-degree subfield on the selected coset. Using the degree-\(n\) norm of the same sparse polynomial would give a weaker estimate.

## Obtaining the reports before choosing a word

A concrete supplier uses a Boolean path graph with additive physical digits. The graph may be the signed dictionary graph obtained from the stopped search. It must cover the word in the views where the guarantee is invoked. For an evaluation \(z=\sum_i w_i x_i\bmod p^h\), expand each fixed coefficient \(\hat\omega^j w_i\) in base \(p\). Its digit in position \(t\) defines an integer row \(S_{j,t}(x)\), the sum of those coefficient digits against the physical digits. For a coefficient word of squared norm \(\le B\), \(\|x\|_1\le B\), so \(|S_{j,t}|\le(p-1)B\). Keeping the actual raw sums avoids any independence assumption about carries.

To generate a report, try the unobserved position. At each retained position compute concrete lists using the graph. For example, propagate the evaluation span of all monomials of total degree at most \(a\) in the previous readings, the next digit row, and the native checksum, over \(\mathbb F_p\). An additive edge translates the arguments of the monomials by its known vector, so the new path-evaluation span is obtained by a matrix multiplication and one span sum. At the sink its annihilator consists exactly of relations valid on every represented path. Specialize its basis at the native checksum zero and previously named readings. A nonzero univariate specialization yields at most \(a\) possible residues, for \(a<p\). Use any such specialization and find its roots by finite-field polynomial operations. A nonzero constant closes the branch. If every specialization vanishes identically, this supplier gives no restriction at that step. On a verified arithmetic cube the same computation uses just the two edge translations per switch. It preserves the allowed choices before forming the feature span.

Each retained residue has at most \(2B+1\) lifts to an integer raw digit sum. Sum these lifted readings with their base powers to form \(c_j\). The omitted term is exactly \(p^{u_j}[-pB,pB]\), regardless of its carries. Different retained orders may be tried with all attempts charged. With \(h,a,\log(2+B)\) polylogarithmic, the monomial dimension, the order search, and \(((2B+1)a)^{h}\) choices are quasipolynomial, given a quasipolynomial size graph. Each orientation can have its own successful relations. The one-hole theorem does not assume any common exceptional position across orientations. A supplier may also use a graph in another frame when the digit readings and these range bounds are available there.

For the original target \(z=f(\hat\omega)\) a recovered class at precision \(l\) is one affine coset of \(P^l\), \(P=(p,X-\omega)\), of index \(p^l\). Every signed rotation is an isometry of this ideal. Irreducibility makes its canonical first filtration space either zero or the entire rational space, so its least normalized subdeterminant is \(p^{l/n}\). At \(p^{l/n}>3\sqrt B\), the available bounded-distance algorithm with \(\gamma=3\) finds every physical vector in that coset through \(B\). The spacing also gives uniqueness. For a block in degree \(m\) the identical argument uses exponent \(l/m\). Verify all produced physical words in the original lattice and metric. If using several block sources, the same word must meet the required conditions in those blocks, and the number of chosen class tuples is charged. [Available tower decoder](PUBLISHED_BOUNDARY.md)

For the native hard interval \(p\ge2^{n/4}\), it suffices to choose \(h>\lfloor2/\beta\rfloor+4\log_2(3\sqrt B)\) in the one-hole case. The coverage hypothesis must hold at this selected precision. Prepare a uniform index over **all** class trials, using a fixed verified native fallback at an empty or invalid trial. With an exact completion oracle an occupied minimizing trial has probability at least the reciprocal of the full trial count. For the bounded-error tower primitive amplify each call to error smaller than the inverse of the total trial count; direct verification detects invalid reported words. Alternatively run all calls and keep a least-energy verified result. Once a minimum is included, this last operation prepares a minimizing basis state on the success event without any postselection on an unknown branch.

## A preparation with a completely specified menu of centers

There is a second application in which even the source multiplier, the common weights and all the correct observation sites may be unknown. Its hypothesis is a restriction on the angular readings of a minimum. The menu itself uses only \(n,p,\omega,B\) and a bound \(U\le p/2\).

For a possible multiplier \(t\in\mathbb F_p^\times\), write \(a_i=\operatorname{center}_p(t\omega^i)\). Every affordable native \(f\) has \(\sum_i a_i f_i=p b\) with \(|b|\le B/2\). At a pivot \(i_0\) let \(u=a_{i_0}\). Define the residual
\[
              y=u f(\hat\omega)-p b\,\hat\omega^{i_0}\pmod{p^h}.
\]
Suppose some nonzero minimum, some pivot, and some multiplier with \(|u|\le U\) have the following property. On at least \(\beta n\) orientations, the values \(\hat\omega^j y\) belong to a common **centered** rank-\(r\) progression \(\sum_{\ell=1}^r g_\ell[-T,T]\). The weights can depend on the minimum and need never be specified. Select \(k,s\) as in the density argument above, with \(s=2r\), and compute its precision loss \(e\). Zero is a feasible comparator on the entire progression. Applying the norm proof to the true residual and zero gives \(y=0\bmod p^{h-e}\), with no computation involving the unknown weights or sites.

Try only the \(n(2\lfloor B/2\rfloor+1)\) pairs \((i_0,b)\). For each pair find the integer words \(Y\) of norm at most \(U\sqrt B\) in the single coset
\[
                  Y(\hat\omega)=p b\,\hat\omega^{i_0}\pmod{p^{h-e}} .
\]
At \(p^{(h-e)/n}>3U\sqrt B\) this costs one ideal-coset decoding call and gives at most one word. For each nonzero \(Y\) take the shortest nonzero vector of \(P\cap\mathbb QY\), by integer saturation and the original prime check. On the covered trial \(Y=u f\), so its line returns a minimum. Thus the uniform trial index has inverse-polynomial minimum probability on this class when \(B\) is polynomial. All \(p-1\) possible multipliers are paid by the **same** menu, including at \(U=(p-1)/2\). For this largest \(U\) the required precision has order \(n+\log B+e\) on the hard interval and remains polynomial in input bits. No high-digit path transfer or original \(p\)-entry table is needed for this version.

The centered-progression condition is genuinely restrictive. The proof shows precisely which observation failure an unsuccessful full scan certifies if it misses all minimizers. No claim that the raw native equality by itself forces that observation is used.

## Applying the same argument beyond the native coefficient metric

Use the integral calibrated coordinates of the fixed-rank tower. Their polynomial coefficient caps at a polynomial-factor incumbent come from the [dual frame bound](PROJECTIVE_RESIDUE_DESCENT.md). Choose an auxiliary prime \(\ell\equiv1\bmod 2n\). Searching successive integers costs polynomial time by Linnik's bound for the least prime in a progression, and a primitive \(2n\)-th root can be found by trying residues at this small prime. Set \(b=\ell^v\ge2^{n/4}\) with \(v\) least positive, and use base \(b\) and modulus \(\ell^{vh}\). Hensel lifting still gives the required rotations. This choice uses polynomially many bits. [Least-prime bound](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.12990)

The two-view packing proof applies verbatim with \(b\) as base. A hole at position \(u\) factors \(\ell^{vu}\), and the squared or degree-\(D\) norm is divisible by \(b^{h-U}\). The list gives exact values or a class modulo \(b^{h-D+1}\). A named class in each calibrated coordinate can be decoded independently at its coefficient cap, then inverted using the joint injective frame. Fixed module rank keeps the product of quasipolynomial candidate lists quasipolynomial. All original affine and metric checks remain in force. The input graph for these coordinates need not have small width on every original module.

Over this tall prime-power base one can acquire retained *integer* digit sums by the same monomial transfer over \(\mathbb Q\), using an exact named raw target or other input-priced equalities as the prior constraints. Integer polynomial roots give the actual sums directly. Bit lengths of the features are polynomial in the written degree and input heights, and a representative basis can be chosen from actual path rows. This variant needs rational relations with nonzero specializations. Factoring a polynomial over a prime-power residue ring would not justify the finite-field root bound.

The unconditional parts are the cost of each attempted window, the arithmetic recovery from incomplete reports, and the verification of its state preparation. To finish the general objective one still needs a common minimum with sufficiently many informative input-derived reports, or a preserving cut with a total progress bound when the digit spans saturate.

## Learning the common weights from whole graph languages

There is a stronger end-to-end test when the input supplies additive graphs or lists of candidate readings. It does not require supplying a common dictionary, individual centers, or coefficient witnesses.

For each \(j\) let a trimmed finite acyclic graph with a source and sink output an additive modular score on its paths. Its language must include the desired reading \(\eta^j z\) at the sites used. The graphs may have unrelated path witnesses. A list is the graph of parallel edges. Suppose that at a fraction \(\beta\) of the sites **the entire score language** is contained in a translate, allowed to vary with \(j\), of one progression \(\sum_{\ell\le r}g_\ell[-T,T]\bmod Q\), \(Q=p^h\). The \(g_\ell\) and translates may all be unknown and \(T\) may be as large as a fixed power of \(p\). Assume a dyadic \(k\mid n\) with \(2r\le\beta k\), \(r\ge1\). We give a test that succeeds on every such family. It prices the written graphs, without enumerating their languages.

Try the suborbits and subsets of \(2r\) sites from the density proof. For every vertex \(v\) of a selected graph, compute one actual prefix score \(b_v\), with \(b_{\rm source}=0\). Set \(c_j=b_{\rm sink}\). For every edge \(e:v\to w\) of score \(s_e\) form \(u_e=b_v+s_e-b_w\bmod Q\). This is the difference of two complete path scores, since both prefixes can take the same suffix from \(w\). Hence every \(u_e\) at a good site belongs to the **same centered progression** with coefficient bound \(2T\). Every path score is its \(c_j\) plus the sum of the \(u_e\) along the path. All these quantities apart from the hidden progression have now been obtained from the input.

Here is a general finite dictionary algorithm. Given a list \(u_1,\ldots,u_m\bmod Q\) and a bound \(T_0\ge1\), suppose \(u_i=g\cdot v_i\) with some common \(g\) and integer vectors \(v_i\in[-T_0,T_0]^r\). If all \(u_i=0\) there is nothing to learn. Otherwise try tuples of \(t\le r\) observed scalars \(s_1,\ldots,s_t\). Some tuple has hidden coefficient vectors forming a rational basis of all the \(v_i\). There is then a nonzero \(t\)-column minor \(D_0\) and Cramer coefficients of magnitude at most \(K=\lceil(\sqrt t\,T_0)^t\rceil\), with
\[
                D_0 u_i = \sum_\nu b_{i\nu}s_\nu \pmod Q
\]
simultaneously for all \(i\). The following procedure finds a substitute for \(D_0\) without scanning the integers through \(K\).

For each \(i\), let \(\Lambda_i=\{(b,m')\in\mathbb Z^{t+1}:b\cdot s=m'u_i\bmod Q\}\). Compute the rational span \(V_i\) of its vectors of sup norm at most \(K\), retaining independent actual vectors from the box. Given the current span, test its defining rational hyperplanes one at a time for a vector in the box on either strict side. This is fixed-dimensional integer feasibility with one extra congruence quotient. Stop after full rank or after every such test fails. By HNF compute the positive generator \(d_i\) of the last coordinates of \(\Lambda_i\cap V_i\); reject the tuple if this projection is zero. Take \(\Delta=\operatorname{lcm}_i d_i\); reject if \(\Delta>K\). The true pivot tuple survives since every \(d_i\) divides \(D_0\).

Obtain a vector at last coordinate \(\Delta\) in \(\Lambda_i\cap V_i\). Its first entries can be reduced to magnitude at most \((t+1)K^2\). Indeed take a retained short row \(v_0\) with last coordinate \(m_0\ne0\). The differences \(m_0 v-m_v v_0\) over the other retained rows, with \(m_v\) their last coordinates, span the rational kernel in \(V_i\). They belong to \(\Lambda_i\) and have sup norm at most \(2K^2\). Subtract rounded coefficients in an independent set of these rows to come within \(tK^2\) in sup norm of the rational point \(\Delta v_0/m_0\), whose sup norm is at most \(K^2\). This constructs and verifies
\[
                     \Delta u_i=\sum_\nu b'_{i\nu}s_\nu\bmod Q,\qquad
                               |b'_{i\nu}|\le(t+1)K^2.
\]
It costs \(m^{O(r)}2^{\operatorname{poly}(r)}\operatorname{poly}(\log Q,\log(2+T_0))\) bit operations, including all pivot failures. The all-zero case uses \(\Delta=1\) and no weights.

Use this with \(T_0=2T\) on the pooled edge scores. For maximum path length \(L_0\), every selected language multiplied by \(\Delta\) is covered by its known center \(\Delta c_j\) and the **learned** dictionary of \(t\) steps with coefficient bound \(T'=L_0(t+1)K^2\). Apply the \(2r\)-site arithmetic join above to the scalar \(\Delta z\). From a prefix of length \(l\) remove the multiplier by solving the scalar congruence; a compatible \(z\) has a fixed prefix of length at least \(l-v_p(\Delta)\), with \(v_p(\Delta)\le\log_p K\). Empty congruences close their branch. All failed pivot and site selections are priced.

For the native hard interval, \(T\le p^{O(1)}\), quasipolynomial graph size, and \(k=O(r/\beta)\), the total digit loss is \(O(r^2/\beta+r)\) for polylogarithmic \(r/\beta\). This follows by inserting \(\log_p T'=O(r)\) into the norm bound with \(s=2r\), then paying \(\log_p K=O(r)\). Choose \(h\) from the explicit bounds before generating the score graphs, leaving \(p^{l/n}>3\sqrt B\) after all losses. If the progression hypothesis holds at that precision, the whole state construction and search have quasipolynomial cost. On an entire good orbit one may use the [full-orbit filtration or LLL prefix](FULL_ORBIT_WINDOW_INDEX.md) instead. A failed dictionary search certifies the absence of the specified small progression cover on those whole languages. It does not exclude affine structure restricted to a minimizing path.
