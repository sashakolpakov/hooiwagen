# A rotation-invariant quartic with a polynomial-size inverse at every dyadic depth

Let \(n\ge4\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)=\mathbb Z[\zeta]\), and \(\pi=1-\zeta\). Write \(\tau(\zeta)=\zeta^{-3}\). Define
\[
                         W(f)=f^3\tau(f).
\]
This integral quartic gives the same output on the entire signed rotation orbit. At coefficient energy \(\|f\|^2\le B\), every coefficient of \(W(f)\) has absolute value at most \(nB^2\). Indeed \(\tau\) permutes signed coefficient positions. Each coefficient of \(f^2\) and \(f\tau(f)\) is bounded by \(B\) by Cauchy–Schwarz. Multiplying these two products gives the claim.

The whole tag determines a nonzero vector up to its \(2n\) rotations. Every truncated tag has an explicit preimage consisting of one ideal or at most \((2n)^3\) cosets of one ideal. Finding these cosets costs polynomial time in \(n\) and the numerical \(\pi\)-adic precision. This gives an exact cut whenever a partial invariant tag can be acquired.

## Why every level has bounded width

Put \(K_2=\mathbb Q_2(\zeta)\), \(\mathcal O=\mathbb Z_2[\zeta]\), and \(U=\mathcal O^\times\). The polynomial of \(1-\zeta\) is Eisenstein at two. Thus \(\pi\) is a uniformizer, the residue field is \(\mathbb F_2\), and \((\pi^n)=(2)\). For \(U_j=1+\pi^j\mathcal O\), the quotient \(U/U_1\) is trivial and each residue at level \(j\ge1\) has two lifts to level \(j+1\). All these groups and ideals are stable under \(\tau\).

The order of \(-3\bmod 2n\) is \(s=n/2\). For a power of two \(m\ge2\), \(v_2(3^m-1)=2+\log_2 m\). The initial value is \(3^2-1=8\), and each further squaring adds one because \(3^m+1\equiv2\bmod8\). This proves the order, checking \(n=4\) directly. A unit with \(W(u)=1\) satisfies \(\tau(u)=u^{-3}\), so \(u^{(-3)^s-1}=1\). Every root of unity in \(K_2\) has order dividing \(2n\). Indeed an odd-order root reducing to one is one by the binomial expansion, and the Eisenstein degree of a primitive \(2^j\)-th root is \(2^{j-1}\le n\). All \(2n\) roots in \(R\) satisfy \(W(u)=1\). Applying the same argument to the ratio of nonzero elements with equal tags proves separation up to rotation.

The map \(W:U\to U\) is a homomorphism. On \(V=1+4\mathcal O\), logarithm and exponential are inverse isomorphisms with \(4\mathcal O\); their series converge there by the valuations of their denominators. In these coordinates \(W\) acts by \(3+\tau\). The determinant of this additive map is \((3^s-1)^2\), since the \(n\) field embeddings are permuted in two cycles of length \(s\). Its cokernel on \(4\mathcal O\) has size \(2^{2\log_2(2n)}=(2n)^2\). It has trivial kernel on \(V\). As \([WU:WV]=[U:V]/|\ker(W|_U)|\), it follows that
\[
                         [U:WU]=(2n)^3.
\]
On the finite group \(U/U_j\), kernel and cokernel sizes of an endomorphism agree. Its cokernel is \(U/(WU\,U_j)\). Thus every unit target modulo \(\pi^j\) has at most \((2n)^3\) preimages, including at singular levels.

## A vector from an exact tag, or a cut from a partial one

For \(w\bmod\pi^J\), \(J\ge1\), the zero reading has complete preimage \(\pi^{\lceil J/4\rceil}R\), since \(v_\pi W(f)=4v_\pi(f)\). Otherwise set \(4v=v_\pi(w)<J\), rejecting if the valuation is not divisible by four. Because \(W(\pi)\) generates \(\pi^4 R\), division by \(W(\pi)^v\) gives a well-defined unit target modulo \(\pi^{J-4v}\). Starting with the only unit class modulo \(\pi\), try both lifts at each step and test \(u^3\tau(u)\) modulo the next power. The bound above controls every intermediate list, including for an unattainable target. Multiplying the final classes by \(\pi^v\) gives exactly the preimage cosets modulo \(\pi^{J-3v}\). In either case the index of each modulus in \(R\) is at least \(2^{\lceil J/4\rceil}\). Intersect these cosets with all original membership constraints using integral linear algebra. The actual index gained inside the current lattice depends on that intersection.

For an exact nonzero \(w\) and a written bound \(C\) on the coefficients of \(f\), choose \(2^b>2C\). Reject \(v\ge nb\), since a nonzero bounded \(f\) cannot vanish modulo \(2^bR\). Lifting the normalized unit through \(nb-v\) levels suffices. Multiply back by \(\pi^v\), reduce modulo \(2^bR\), center the coefficients, and check \(W(f)=w\), the energy, and membership. The zero tag has only the zero preimage at infinite precision. Ring polynomial arithmetic and integral bases for \(\pi^jR\) through \(O(nb)\) levels take polynomial bit cost in \(n,b\) and the written tag height. Degree two can be treated by direct Gaussian arithmetic.

An exact nonzero tag in the fraction field can also be inverted without a supplied coefficient or denominator bound on its preimage. Take a positive integer denominator \(t\) of \(w\), set \(W_1=t^4w\in R\), and compute \(d=|N_{K/\mathbb Q}W_1|\) by a determinant. For a solution \(y=tf\) the vectors of valuations on each \(\tau\)-orbit of prime ideals satisfy \((3+P)v(y)=v(W_1)\), where \(P\) is a permutation. The reverse triangle inequality gives \(2\|v(y)\|_\infty\le\|v(W_1)\|_\infty\). Since \(d/(\tau^i W_1)\in R\) for every \(i\), the valuation of \(d\) at any member of this orbit bounds every entry of \(v(W_1)\) from above. Thus \(g=dy\) is integral for every fractional solution, with tag \(W_2=d^4W_1\). Let \(U=\max(2,\|W_2\|_1)\) in the coefficient basis. Each conjugate of \(W_2\) has absolute value at most \(U\) and at least \(U^{-(n-1)}\) by its nonzero integral norm. The vector of logarithmic absolute values satisfies the same permutation equation, so \(\max_\sigma |\sigma g|\le U^{(n-1)/2}\). The normalized Fourier inversion formula bounds every coefficient by this maximum. The resulting precision and \(\log d\) have polynomial bit length and the *number of dyadic levels* is polynomial in \(n\) and the written input bit length. Invert the integral tag and divide the verified answers by \(dt\). This argument uses ideal valuations only in the proof; no ideal or integer factorization is required.

On the native degree-eight, \(p=97\) example the tag of a squared-norm-four vector had valuation four. Across 23 unit levels the largest list contained 1,024 classes and the procedure made 6,623 image tests. At \(p=881\) the tag of a squared-norm-seven vector was a unit. Across 24 levels the largest list contained 2,048 classes, with 7,647 tests. Each exact tag returned all 16 rotations. The experiment supplies the tags to test inversion and audits every unit target at the first eight levels in degree four. [Dyadic inverse replay](../code/experiments/dyadic_quartic_inverse.py)

## Using the tag in a scalar objective

The scalar value-to-vector reduction applies with the coefficients of \(W(f)\) as its output coordinates. Use \(R_{\rm bound}=nB^2\) and \(B_{\rm sum}=n^2B^2\) at bounded native coefficient energy. Distinct vectors with the same tag become one output; define the base objective of an output as the least base objective of its feasible preimages. In particular one may use base cost zero on a fixed original grade, then test the decoded candidates on that grade. The scalar perturbation \(\langle t,W(f)\rangle\) preserves signed rotation for every \(t\). Obtaining sufficiently frequent approximate scalar values on the original domain is still required. [Perturbed scalar prices](PERTURBED_NATIVE_VALUES.md)

In higher module rank, take rational \(K\)-coordinates using a field basis and clear fixed denominators so every searched \(x=(x_1,\ldots,x_r)\) is in \(R^r\). This changes coordinates only; use the original integral membership and metric on verification. A rational field basis can be found by adding complete scalar orbits that increase the rational span. The change of basis and its denominator have polynomial bit length by determinants. A known energy cap bounds the written bit lengths of all coordinates using the diagonal of the inverse Gram matrix. For a nonzero \(x\), choose its first nonzero coordinate \(x_j\). Include \(j\), \(W(x_j)\), and all \(x_i\overline{x_j}\) in its tag. These entries are unchanged under simultaneous signed rotation. Invert \(W(x_j)\), then divide the cross products by the conjugate of each candidate for \(x_j\). Hence each complete feasible tag gives one rotation orbit even for nonfree modules. When the supplied metric has large height, encode these tag entries canonically in binary and apply the scalar theorem to those bits. Computing a price on bit features is a separate cost.

For a known reflection \(T\) normalizing signed rotations with \(T^2=1\), use the sorted pair of tags of \(x\) and \(Tx\). Clear denominators and fix one common encoding on the whole finite chart. Every perturbed scalar objective on the sorted pair now respects both symmetries. In particular, one can adjoin the reflected copy of the original feasible domain and take the **union** in the ambient chart. On this union, price the least original cost among the admissible orbit representatives. This value is well defined and invariant; it is the original metric on each copy when \(T\) is an ambient isometry. A recovered pair supplies at least one original word by inverting both entries and testing membership. For a larger explicitly enumerable group normalizing rotations, the same construction sorts all tags over the quotient by rotations and charges its size. The feasible union can be a proper subset of the symmetric lattice generated by the two copies. Computing a scalar price there, or proving that a larger relaxation has a useful Fourier response, is the remaining selection step. The quadratic fixed-child theorem alone supplies no such quartic optimization guarantee. [Exact conductor fold](CONDUCTOR_FOLD.md)

## Keeping original membership as a linear condition on invariant tags

For \(k\ge3,\ k\equiv3\bmod8\), take \(\tau_k(\zeta)=\zeta^{-k}\) and \(W_k(f)=f^k\tau_k(f)\). Signed rotations preserve this tag. The dyadic argument gives the same bound \((2n)^3\) on every unit level. Indeed \(-k\equiv5\bmod8\) has order \(s=n/2\) modulo \(2n\); \(v_2(k^2-1)=3\) and each further squaring adds one. The additive determinant becomes \((k^s-1)^2\). The kernel again consists precisely of the \(2n\) roots of unity by iteration. For a nonzero tag modulo \(\pi^J\) the valuation is \((k+1)v\) and the preimage cosets are modulo \(\pi^{J-kv}\); a zero tag gives \(\pi^{\lceil J/(k+1)\rceil}R\). Exact inversion with a coefficient cap proceeds as above.

For the native prime check \(P=(p,\zeta-\omega)\), take the smallest such \(k\) with \(p^k>B^{n/2}\). At coefficient energy at most \(B\), Parseval and AM–GM give \(|N f|\le B^{n/2}\). Hence \(v_Q(f)<k\) for every prime above the split \(p\) when \(f\ne0\). In particular
\[
 v_P(W_k(f))=k\,v_P(f)+v_{\tau_k^{-1}P}(f),\qquad
 f\in P\quad\Longleftrightarrow\quad W_k(f)\in P^k .
\]
The equivalence also holds at zero. Lift \(\omega\) to the unique root \(\widetilde\omega\) of \(X^n+1\) modulo \(p^k\) reducing to \(\omega\); the derivative is a unit modulo \(p\). Evaluation at this lift has a kernel containing \(P^k\) of the same index \(p^k\). Thus a **single input-computed linear congruence on the invariant coefficients**,
\[
               \sum_i (W_k(f))_i\,\widetilde\omega^i=0\bmod p^k,
\]
retains exactly the native words among true bounded physical images. This condition can be imposed before inversion. At \(p\ge2^{n/4}\) and \(B\le n\), \(k=O(\log n)\) and \(\|W_k(f)\|_\infty\le\|f\|_1^{k+1}\le(nB)^{(k+1)/2}\) has quasipolynomial numerical size. Computing the lifted row takes polynomial bit work. Enumerating its residue states could cost \(p^k\). An arbitrary polynomial passing the row still requires a test of whether it is an attainable tag.

The construction is factor-free for an arbitrary integral ideal \(I\). For a bounded nonzero integral word \(g\) choose \(k\equiv3\bmod8\) with \(2^k>|Ng|\) throughout the search domain. Then \(0\le v_Q(g)<k\) at every prime, so
\[
                     g\in I\quad\Longleftrightarrow\quad W_k(g)\in I^k .
\]
Taking the floor after division by \(k\) recovers \(v_Q(g)\) from \(v_Q(W_k(g))\) at every \(Q\). Compute the powered ideal with integral ideal arithmetic.

Here is an explicit version for any full-rank rotation-stable submodule \(L\subset R^r\), including nonfree modules. In the coefficient basis use the rational forms \(\ell_i\) from the rows of the inverse integer basis matrix of \(L\), using column basis vectors. Joint integrality characterizes \(L\). Form the \(K\)-linear maps
\[
             A_i(x)=\sum_{j=0}^{n-1}\ell_i(J^{-j}x)\zeta^j .
\]
Shifting indices and using \(J^n=-1\) gives \(A_i(Jx)=\zeta A_i(x)\). Since \(L\) is stable under \(J^{-1}\), membership is equivalent to \(A_i(x)\in R\) for all \(i\); the converse uses only the constant coefficients. Clear a common integer denominator \(D\) so \(g_i(x)=D A_i(x)\) is integral on the ambient \(R^r\). On a bounded coefficient box choose \(k\) from \(|Ng_i|\le\|g_i\|_1^n\), handling zero directly. The exact membership rule on the bounded physical image becomes
\[
              x\in L\quad\Longleftrightarrow\quad
              W_k(g_i(x))\in D^kR\quad\hbox{for every }i .
\]
These are coordinatewise divisibility checks on rotation-invariant auxiliary tags. The numerical \(k\), the bit lengths of all tags and moduli, and the number of checks are polynomial in the dimension and written coefficient bit bounds. For large heights this is a bit-complexity statement. Deciding whether an admitted tuple has a common short physical preimage still needs to be priced. Sorting such bundles under a known reflection expresses original-or-reflected membership as the disjunction of the checks on the two entries.

At degree 32, \(p=257,\omega=11\), the bounded search uses \(k=11\) at the first occupied energy three and also at caps eight and 32. The replay compared the lifted tag row with the original check on all 41,728 positive-grade words through three and found the same 128 minima. It also tested an energy-eight foreign word whose cubic-power tag \(W_3\) passes the row modulo \(257^3\) because the conjugate valuation equals three. The \(W_{11}\) row correctly rejects that word, and both invariant tags are unchanged on all 64 rotations. [Powered tag and original-prime replay](../code/experiments/powered_rotation_tag.py)

## An exact one-element tower for the native coefficient metric

For ordinary shortest-vector search with the coefficient metric the orientation can be chosen after decoding. Already \(W=W_3(f)\) satisfies \(W(\omega)=0\bmod p\) precisely when \(f\in P\) or \(\tau(f)\in P\). Both words have exactly the same energy. Thus the minimum on this enlarged union equals the original minimum. Use the higher powered row when membership of the specific decoded word matters.

Let \(\sigma(\zeta)=-\zeta\), \(F=\mathbb Q(\zeta^2)\). The elements \(S=W+\sigma W,\ D=W\sigma W\) lie in \(F\) and are unchanged under both signed rotation of the input and \(\sigma\). From them, factor \(T^2-ST+D\) over \(K\) and invert each candidate quartic tag. Moreover \(D(\omega^2)=0\bmod p\), evaluating in the lower power basis, precisely when one of \(f,\sigma f,\tau f,\sigma\tau f\) satisfies the original check. All have the same coefficient energy. Thus on attained pairs this fold preserves the optimizer even when \(\sigma P\ne P\). Both elements have polynomial numerical height at polynomial \(B\). The second element alone can have a much larger fiber.

One can carry a single element through every subsequent norm, keeping enough information for polynomial-bit recovery at the bottom. For \(b\mid n/2\) set \(F_b=\mathbb Q(\zeta^b)\), \(\Gamma_b=\mathrm{Gal}(K/F_b)\), and
\[
       P_b(T)=\prod_{\gamma\in\Gamma_b}(T-\gamma W),\qquad
       Y_b=P_b(H)=N_{K/F_b}(H-W).
\]
Use the same integer \(H\) at every level. From \(\|W\|_1\le(nB)^2\) and the signed-permutation action, every coefficient of \(P_b\) has lower-field power-basis sup norm at most \(C=(1+(nB)^2)^{n/2}\): the degree-\(j\) elementary symmetric function has coefficient bound \(\binom bj\|W\|_1^j\). Choose \(H=p(\lfloor2C/p\rfloor+1)\). Then \(H>2C\) and \(p\mid H\). The transition is exactly
\[
                         Y_{2b}=N_{F_b/F_{2b}}Y_b .
\]
At \(b=n/2\) the element is a Gaussian integer. Its coefficients at every level have bit length \(O(n(\log p+n\log(2+nB)))\). Its numerical search range can nevertheless be very large.

Given \(Y_b\), subtract the known leading \(H^b\). Successively take centered base-\(H\) digits in each integral coefficient, divide out \(H\), and reject any bad coefficient bound or final remainder. This reconstructs the entire monic \(P_b\) uniquely on the physical image. Factor over \(K\), retaining its at most \(b\) field roots. For each candidate \(W\) use the dyadic inverse to list bounded physical preimages. Recompute \(Y_b\), then verify the energy and original check in the allowed orientations. All these point tests have polynomial bit complexity. On the attainable set, equal packed elements correspond to words differing by a member of \(\Gamma_b\) and a signed rotation, since their monic polynomials identify a conjugate quartic tag. [A. K. Lenstra, polynomial-time factorization over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

The single lower-field check is \(Y_b(\omega^b)=0\bmod p\). On an attained value it is equivalent to the existence of a native word among \(\gamma f,\tau\gamma f\) for \(\gamma\in\Gamma_b\). Evaluate the product and use \(H\equiv0\bmod p\). Checking the orientations takes \(O(b)\) original membership tests per word. At the bottom \(\tau\) itself fixes \(\mathbb Q(i)\), so every required orientation occurs in the same decoded orbit. The resulting Gaussian index-\(p\) lattice of possible values has a polynomial-time test of attainability at a named point. Computing a price over its attained points, or covering a winning point by affordable cuts, remains open. The representation alone gives no bound on this search cost. This objective-preserving union uses the coefficient metric; arbitrary invariant trace metrics can distinguish the Galois orientations.

### An exact closest-point question at the bottom

A choice of the initial shift makes the **nearest attained nonzero Gaussian point to a known center** recover an original shortest vector. Take a cap \(B\) known to contain a native word, \(C_w=(nB)^2\), and \(C=(1+C_w)^{n/2}\). At every embedding \(|\gamma W|\le C_w\) by the coefficient one-norm. Choose integers \(M,H\), both divisible by \(p\), with
\[
                  M>4C_w,\qquad H>\max\{2C,2n(MB+C_w)\}.
\]
For a trial word of energy \(1\le e\le B\) set \(T_e=H+Me\). Start at \(T_e-W(f)\) and use successive unshifted relative norms, giving \(Z_b=P_b(T_e)\). The coefficient energy is invariant under Galois and rotations. The same linear prime row applies since \(p\mid T_e\).

At every embedding,
\[
 |Z_b-T_e^b|
 \le (T_e+C_w)^b-T_e^b
 \le b C_w (T_e+C_w)^{b-1}
 <2b C_w H^{b-1},
\]
since \(b\le n\) and \((1+1/(2n))^n<2\). The real centers \(T_e^b-H^b\) increase by at least \(bM H^{b-1}\) per unit of energy. Hence the possible distances \(|Z_b-H^b|\) lie in disjoint intervals ordered by \(e\). At \(b=n/2\) these are ordinary Euclidean distances in the Gaussian plane. From a written terminal candidate one can recover the possible \(e\) by binary search and exact comparisons of the real coordinate with the center intervals. Decode in base \(T_e>2C\), factor, invert, and verify.

Take the terminal candidate set to consist of the values of all physical words of energies \(1,\ldots,B\) passing the Gaussian congruence. Every nearest point to \(H^b\) in this set gives an original minimum after the orientation check. The cap, center, row and polynomial-time verifier come from the input. The center itself belongs to the ambient Gaussian congruence lattice, so ordinary Gaussian closest-vector search would accept it. The restricted problem requires an attained nonzero image. Bounding the total work of finding the nearest such image, or excluding a whole range of unattained images at once, remains the missing selection result for this construction.

On the degree-eight \(p=97\) replay, a supplied energy-four word failed the original prime check, as did its individual \(\sigma\) and \(\tau\) transforms. Their composition gave a native word. The two lower-field tags gave 32 reflected-orbit representatives and 16 native minima. In the full norm tower, the largest final Gaussian coordinate used 165 bits in the fixed-base test. Factoring the polynomial decoded from that value gave all four field roots and returned the native minima. The energy-shifted test used a common cap eight and compared attained words at energies four and eight. The squared distances from \(H^4\) had bit lengths 331 and 333; exact radial tests recovered the two energies before base decoding. These replays give the algorithm a Gaussian value for inversion. They do not supply an algorithm for locating a nearest attained value in the entire Gaussian congruence lattice. [Reflection, Gaussian decoding and radial order replay](../code/experiments/reflected_quartic_pair.py)

A single auxiliary Gaussian prime can price whole families of candidate orbit polynomials or produce a lower-field line from a constraint on a reflection quotient. An oriented version of the norm also carries the original prime evaluation and physical mask bits through every edge. The leading polynomial coefficients alone admit a broad range of local values. [Partial Gaussian polynomial search](GAUSSIAN_RESIDUE_SELECTOR.md) · [Oriented norm and masks](GAUSSIAN_ORIENTED_MASKS.md) · [Leading coefficient tests](GAUSSIAN_LOCAL_DIGITS.md) · [Input-only mask replay](PINNED_NEGATIVE_MASKS.md)
