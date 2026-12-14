# Recovering strict pole words from a subfield of bounded relative distortion

Alexander Kolpakov

Let \(R=\mathbf Z[\zeta]\), where \(\zeta=\zeta_{2n}\) and \(n\) is dyadic. The input consists of an odd prime \(p\) and \(a\) of order \(2n\) in \(\mathbf F_p^\times\). Write \(P=(p,\zeta-a)\), \(\pi=1-\zeta\), and \(D=\pi^{-1}P\). Use the ordinary squared coefficient norm \(q_0\), equivalently \(\operatorname{Tr}_{K/\mathbf Q}(v\bar v)/n\) on \(K=\mathbf Q(\zeta)\). The affine problem asks for a minimum among the integral words \(z\) with \((1-a)z(a)=1\). It is *strictly winning* if its minimum is below \(\mu(P)\), the positive homogeneous squared minimum of \(P\). This promise suffices on one branch of the reduction from general unary SVP. [Fixed-pole reduction](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md#a-promise-on-one-winning-call)

Fix \(0<\lambda\le1\) rational and a degree bound \(e_{\max}\). Upon acquiring a subfield presentation of \(D\), the algorithm computes \(\mu(P)\) and all affine words through that grade, with their original norms. It decides the strict comparison and returns every affine minimizer whenever the affine grade is at most \(\mu(P)\). If its search finds no presentation, it reports that outcome.

For fixed \(\lambda\) and \(e_{\max}=O(\log^2(2n))\), the cost is bounded-error quantum \(2^{O_\lambda(\log^2(2n))}\operatorname{poly}(\beta_{\rm in})\), where \(\beta_{\rm in}\) is the written input length. The only quantum step is a complete unary short-vector list. The presentation and the subsequent physical search are verified using classical arithmetic. A sufficient acquisition condition is the existence, for some standard \(E=\mathbf Q(\zeta^h)\) of degree \(2\le e=n/h\le e_{\max}\), of an \(O_E\)-ideal \(A\) and \(\theta\in K^\times\) with

\[
       D=\theta A R,\qquad
       \frac{\max_{\sigma\mid v}|\sigma\theta|^2}
            {\min_{\sigma\mid v}|\sigma\theta|^2}\le\frac52
              \quad\text{for every embedding }v:E\hookrightarrow\mathbf C .
\]

Here one may take \(\lambda=2/5\). The scale and phases can vary across embeddings. The input specifies neither the presentation nor any child residue.

## Recovering the subfield presentation

Try each proper standard \(E\) in the specified range. For \(e=n\le e_{\max}\) use the direct small-dimensional branch below. For a proper field let \(\tau\) generate the cyclic group \(H=\operatorname{Gal}(K/E)\). For \(e\ge2\) the exponent \(1+2e\) on \(\zeta\) has order \(h\) modulo \(2n\), by the dyadic lifting formula. Form the fractional ideal \(J=D(\tau D)^{-1}\). Its absolute ideal norm is one, so its squared determinant scale in the coefficient metric is one. List every nonzero \(\rho\in J\) through \(q_0(\rho)\le5/2\) by the complete unary list theorem. For each entry test \((\rho)=J\) and the relative norm \(\prod_{j=0}^{h-1}\tau^j\rho=1\). Solve \(\theta=\rho\,\tau\theta\) by rational linear algebra. Cyclic Hilbert 90 gives a nonzero solution after the norm test, and the quotient of any two such solutions belongs to \(E^\times\). Choose any nonzero solution. Compute \(A=(\theta^{-1}D)\cap E\) by HNF and test the full ideal equality \(A R=\theta^{-1}D\). This checks the ramified valuation as well as all odd places.

Compute the totally positive element \(\alpha=h^{-1}\sum_{\gamma\in H}\gamma(\theta\bar\theta)\in E^+\). Keep the presentation if \(\theta\bar\theta\ge\lambda\alpha\) at every embedding. This is an exact sign test, or the equivalent positive-semidefiniteness test on a rational trace matrix. Multiplying \(\theta\) by an element of \(E^\times\) scales both sides equally above each base embedding and rescales \(A\) inversely.

Under the displayed sufficient condition, \(\rho=\theta/\tau\theta\) generates \(J\) and has \(q_0(\rho)\le5/2\). The recovered presentation passes at \(\lambda=2/5\). In general the actual tests only require the average \(q_0(\rho)\le5/2\) and the stated one-sided lower bound. The list theorem bounds the cost of all trials. Weak stability also bounds the list cardinality polynomially in \(n\) at this constant squared radius. Candidates have polynomial bit height because their coefficient lengths are bounded and an ideal denominator for \(J\) is known from HNF. Rational nullspaces, ideal transport, traces and positivity tests retain polynomial bit height on rejected trials as well. Amplify the list calls over at most \(\log_2 n\) fields to a fixed total failure probability. [Complete unary \(5/2\) list](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md) · [Weak stability and constant-radius list size](AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md)

In fact squared distortion \(C\le(5+\sqrt{21})/2\) on each fiber suffices with \(\lambda=1/5\). On each \(\tau\)-cycle the numbers \(\log|\sigma\rho|^2\) lie in \([-\log C,\log C]\) and sum to zero. The secant bound for the exponential on that interval gives \(q_0(\rho)\le(C+C^{-1})/2\le5/2\), with the constant case immediate. Also \(\theta\bar\theta\ge\alpha/C\).

In the coefficient metric, an exponentially narrow quotient profile permits a deterministic classical replacement for the unary list in this step. With \(J=D/\tau D\), nearest plane at \(1\) in \((J\bar J)\cap K^+\) recovers \(\rho\bar\rho\) if its coefficient-norm distance to \(1\) is below \(2^{-(n/2+1)/2}\). Prescribed generation tests \(J\) at that value before the Hilbert–90 and extension checks above. [Deterministic narrow-profile descent](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md#all-masks-above-one-prepared-prime)

## The physical cap and the integral affine class

On \(E\) use \(q_\alpha(b)=\operatorname{Tr}_{E/\mathbf Q}(\alpha b\bar b)/e\). Compute its positive squared minimum \(\mu_A\) on \(A\) by ordinary exact SVP in dimension \(e\). For a minimizing \(b\), \(\pi\theta b\in P\). Since \(|\sigma\pi|\le2\) and \(q_0(\theta b)=q_\alpha(b)\),
\[
                      \mu(P)\le q_0(\pi\theta b)\le 4\mu_A=:B.       \tag{1}
\]

Write \(w=\sum_{j<h}\zeta^j w_j\in A R\) and \(c=\pi^{-1}/\theta=\sum_{j<h}\zeta^j c_j\) in the relative power basis. The affine candidate is \(z=\pi^{-1}+\theta w\). Every feasible \(z\) occurs, since \(\pi z-1\in P\). Conversely require **\(z\in R\)**. After this check, \(\pi z-1\in P\) follows from \(w\in A R\), hence \(z\) has the required residue. One can also check \((1-a)z(a)=1\bmod p\) directly. The integrality check matters. We have \(D\cap R=P\) and \([D:P]=2\), so exactly one class of \(D/P\) offsets \(\pi^{-1}\).

Distinct relative powers are orthogonal for a weight in \(E^+\), because \(\operatorname{Tr}_{K/E}\zeta^{i-j}=0\) for \(0<|i-j|<h\). The lower bound at the embeddings gives
\[
 q_0(z)\ge\lambda\sum_{j<h}q_\alpha(w_j+c_j).                       \tag{2}
\]
For every \(j\) compute one closest \(b_j\in A\) to \(-c_j\) in \(q_\alpha\), choosing any at a tie. If \(w_j\ne b_j\), the triangle inequality gives
\[
        \sqrt{\mu_A}\le\|w_j-b_j\|_\alpha\le 2\|w_j+c_j\|_\alpha .
\]
Consequently at most \(s=\min(h,\lfloor16/\lambda\rfloor)\) packets of any through-\(B\) word differ from the chosen \(b_j\). This includes alternate tied closest points.

To find the best word on a chosen support, fix \(w_j=b_j\) off that support. Intersect its full affine set with \(\pi^{-1}+\theta w\in R\) by rational linear equations and HNF. Skip an empty intersection. Use the true coefficient Gram and ordinary exact affine CVP on the resulting lattice of rank at most \(es\), accounting for the fixed orthogonal component of the target.

To list every word, (2) and the triangle inequality give \(q_\alpha(w_j-b_j)\le16\mu_A/\lambda\). Compute this homogeneous difference list once. Take \(m=\lfloor8/\sqrt{\lambda}\rfloor+1\). In each of the \(m^e\) classes of \(A/mA\), find a closest representative to zero by exact CVP and filter at that cap. Two distinct words through the cap in one class would be at distance at least \(m\sqrt{\mu_A}>8\sqrt{\mu_A/\lambda}\), exceeding the ball diameter. Enumerate the changed supports and the differences from this list. Retain only integral pole words through \(B\) and reprice each in \(q_0\). Their odd- and even-child residues are obtained by direct evaluation. For the homogeneous computation set \(c=0\), \(z=\theta w\), and check \(0\ne z\in P\) in the same enumeration. Equation (1) ensures this gives the true \(\mu(P)\). Filtering the affine list through that grade completes the strict-winning test.

Outside the unary acquisition, the complete-list version uses
\[
          n^{O(1+s)}\,m^{\,O(e(1+s))}\,2^{O(e)}
                         \operatorname{poly}(\beta_{\rm in})
\]
classical bit operations per accepted presentation, including failed integrality checks and all output words. Physical witness heights are polynomial in the input and the logarithm of the written cap by the coefficient norm. The intermediate heights obey the ordinary polynomial bit overhead of exact lattice algorithms in rational Gram coordinates. For \(n\le e_{\max}\) find \(\mu(P)\) directly and list the affine ball through \(\mu(P)\) by taking one closest representative in each translate of \(mP\) for any fixed \(m>2\). Its diameter is below the minimum distance between two points in one translate. [Exact ordinary CVP and SVP](https://doi.org/10.1137/100811970)

For a small exact example take \(n=4\), \(E=\mathbf Q(i)\), \(P=(5-4\zeta)\), \(p=881\) and \(a=662\). Here \((1-a)^{-1}=877\bmod p\), \(A=O_E\) and \(\theta=4+\pi^{-1}\). The squared embedding values of \(\theta\) are \(21\pm\sqrt2/2\), so \(\alpha=\mu_A=21\) and (1) gives \(B=84\). Each nearest \(b_j\) is zero since \(c=(125+100\zeta+80\zeta^2+64\zeta^3)/881\). At \(\lambda=2/5\) the bottom difference list consists of the 129 Gaussian integers of squared norm at most 40. Enumerating the two packets and checking integrality and evaluation gave the same two complete sets as direct coefficient enumeration in \([-9,9]^4\) through 84. Each set had 40 words after excluding homogeneous zero. The homogeneous minimum was 41 with eight ties. Eight affine words had grade at most 41, and \(-4\) was the unique affine minimizer of grade 16.

## Strict inputs with growing normalized minimum

Take dyadic \(e\asymp\log^2(2n)\) dividing \(n\). In \(O_E\) take a canonical unitary ideal \(A_0\), so \(A_0\bar A_0=O_E\), with \(u=\mu(A_0)\ge c e\). Such ideals occur in all sufficiently large dyadic degrees, with polynomial-bit presentations. A degree-\(e\) class sampler and ordinary exact SVP give a randomized construction and certify the measured minimum. The coefficient grades on \(A_0\) are integers and its squared determinant scale is one. [Ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md) · [Canonical unitary sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Set \(\pi_E=1-\zeta^h\) and take the deepest \(j\) for which \(A=\pi_E^j A_0\) contains a word of grade \(u\). There is a \(j<e\) because \(\pi_E^e A_0=2A_0\) as ideals. At most \(e\) degree-\(e\) SVPs find it. Then \(\mu(A)=u\), \(\mu(\pi_E A)\ge u+1\), and \(g(A)=2^{2j/e}<4\), where \(g\) denotes squared determinant scale. Canonical extension gives an orthogonal sum of \(h\) copies of \(A\). Every nonzero word in \(\pi A R\) with at least two nonzero packets costs at least \(2u\). A lone packet \(\zeta^i b\) belongs to \(\pi A R\) precisely if \(b\in\pi_E A\), by contraction at the totally ramified dyadic prime. At the odd places it already belongs to \(A R\). Thus \(\mu(\pi A R)\ge u+1\).

Apply the narrow-archimedean prime sampler to \(\pi A R\). It returns an actual \(x\) with \(P=x\pi A R\) a split prime, \((1-\varepsilon)Y^2\le|\sigma x|^2\le(1+\varepsilon)Y^2\) for every embedding, and arbitrarily large lower bound on \(Y\) of polynomial bit length. Take \(\varepsilon\le1/[16(u+1)]\) and \(\sqrt n/(2Y)\le1/[16\sqrt{u+1}]\). For a shortest \(b\in A\), \(x b\) belongs to \(D=x A R\) outside \(P\), since \(b\notin\pi_E A\). The nontrivial class of \(D/P\) maps to the nontrivial class of \(\pi^{-1}R/R\), represented by \(-\pi^{-1}\). Hence \(z=\pi^{-1}+x b\) is an integral pole word. Since \(q_0(\pi^{-1})=n/4\),
\[
       \|z\|\le Y\sqrt{(1+\varepsilon)u}+\sqrt n/2
          <Y\sqrt{(1-\varepsilon)(u+1)}
          \le\sqrt{\mu(P)} .
\]
Every pole word uses nonzero \(w\in A R\) and thus has length at least \(Y\sqrt{(1-\varepsilon)u}-\sqrt n/2\). The squared determinant scale \(g(P)=p^{2/n}\) is at most \((1+\varepsilon)Y^2\,2^{2/n}g(A)\). Both the affine and homogeneous minima divided by \(g(P)\) are therefore \(\Omega(e)\), and the affine minimum is strictly smaller. On the bare \((p,a)\) the presentation with \(\theta=x\) meets the acquisition condition, regardless of the arguments of its embeddings. [Narrow split-prime sampler and binary scale](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

The ordinary class of \(D\) must extend from \(E\) under the stated sufficient condition. Its physical metric need not descend. For every single split prime above with \(h>1\), \(D\bar D=(\pi\bar\pi)^{-1}P\bar P\) is not \(H\)-invariant. The two marked primes lie over distinct places of \(E\) since \(i\in E\), and the other primes in each \(H\)-orbit are unmarked. More precisely, any ideal interval containing both \(D\) and an exactly polarized \(C=c A'R\) with \(c\bar c\in E\) has index at least \(p\). Above the base place under \(P\), the valuations of \(D\bar D\) form \((1,0,\ldots,0)\), while those of \(C\bar C\) form a constant integer vector. Their total absolute difference is at least one. Each such difference is bounded by the absolute valuation differences of \(D\) and \(C\) at the upper prime and its conjugate. All these primes have norm \(p\). The sampler can make \((\log p)/n\) arbitrarily large within a prescribed polynomial bit budget.

The earlier interval descent recovers exactly polarized extensions within an ideal interval, and the unitary construction uses one after a small prime twist. Orthogonal block-support search already prices a verified support bound. Here the short quotient list recovers an ordinary extension in a physically distorted chart, and (2) recovers the affine pole words with no supplied child labels. The unrestricted strict-winning problem remains open. [Polarized interval descent](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md#consequence-for-original-metric-shortest-vectors) · [Unitary twists of orthogonal packets](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md) · [Earlier block-support search](../../BLOCK_SUPPORT_SEARCH.md)

## A strictly winning family with trivial ordinary class stabilizer

Fix an absolute integer \(L\) sufficiently large that every sufficiently large dyadic \(n\) has a prime \(p_0\le n^L\) with \(p_0=1\bmod 2n\), by effective Linnik. Find it by scanning this polynomial range and select a prime ideal \(Q_0\) above it by scanning for a root of order \(2n\). Take \(A_0\) of degree \(e\asymp\log^2(2n)\) as above and put \(M=Q_0 A_0 R\). Here \(Q_0\) changes the ordinary ideal class. The prime defining the final pole will be a different, arbitrarily large split prime. [Effective least-prime bound](https://doi.org/10.4064/aa150-1-4) · [Earlier small split-prime twist construction](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

Put \(k=L+1\) and \(H_0=2k\). For large \(n\), \(\binom nk>n^L\). Two of the first \(p_0+1\) distinct \(k\)-term sums of distinct power-basis roots agree modulo \(Q_0\). Their difference \(t\in Q_0\) is nonzero by rational linear independence and has house at most \(H_0\). Thus
\[
        \mu(A_0)\le u_M:=\mu(M)\le H_0^2\mu(A_0).
\]
For the upper bound multiply a shortest bottom word by \(t\). The lower bound uses the orthogonal sum \(A_0 R\). Consequently every shortest word in \(M\) occupies at most \(H_0^2\) relative packets. The construction can list the whole shell: enumerate these supports, take the homogeneous bottom list through \(H_0^2\mu(A_0)\) by the modulo-\(m\) method above, and verify membership in \(M\). This costs \(n^{O_L(1)}2^{O_L(e)}\operatorname{poly}(\beta_{\rm in})\).

Let \(j<n\) be deepest such that \(\pi^j M\) contains a word \(w\) of the original grade \(u_M\). Full-shell enumeration and at most \(n\) HNF membership tests per word find \(j\). All words in \(\pi^{j+1}M\) have squared grade at least \(u_M+1\) by integrality. Write \(j=h\ell+r\), \(0\le r<h\). The large exponent \(r\) satisfies
\[
                     2^{\operatorname{popcount}(r)}\le H_0^2.       \tag{3}
\]
Indeed \(Q_0\) is odd and \(\pi_E R=\pi^h R\) as ideals. Thus \(\pi_E^{-\ell}w\in A_0 R\) has exact remaining dyadic order \(r\) relative to \(A_0 R\). At the dyadic place divide by any local generator of \(A_0\). Reducing its \(h\) lower-field coefficients modulo \(\pi_E\) gives a nonzero binary polynomial \(f(X)\) in \(\mathbf F_2[X]/((1+X)^h)\) with exact \((1+X)\)-order \(r\). It has at most \(H_0^2\) nonzero coefficients, since division by the same base scalar preserves packet support.

For any such polynomial, \(\operatorname{wt}(f)\ge2^{\operatorname{popcount}(r)}\). To verify this, write \(f=f_0+X^{h/2}f_1\). If \(r<h/2\), the polynomial \(f_0+f_1\) has the same order on length \(h/2\) and no larger weight. If \(r\ge h/2\), then \(f_0=f_1\), and \(f=(1+X)^{h/2}f_0\) has twice the weight of \(f_0\) whose order is \(r-h/2\). Induction from length one proves (3). The ideal \(\pi^r R\) therefore has an explicit generator
\[
            d_r=\prod_{i:\;r_i=1}(1-\zeta^{2^i}),\qquad
            \max_\sigma|\sigma d_r|\le H_0^2 .
\]
Each factor generates \(\pi^{2^i}R\) by total ramification and its absolute norm. This uses the cost of multiplying by \(d_r\) even when the numerical index \(2^r\) is large. [Ramified exact-valuation shells](EXACT_THIN_GAP_RAMIFIED_SEARCH.md)

Sample \(P=x\pi^{j+1} M\) by the narrow prime theorem, now using \(u_M\) in the bounds on \(\varepsilon,Y\). One may require \(p>n^L\). Then \(D=x\pi^j M\), and the overideal needed for the presentation is
\[
              C=(Q_0\pi^r)^{-1}D=x(\pi_E^\ell A_0)R.
\]
This is an equality of fractional ideals, independent of the unit relating \(\pi^h\) and \(\pi_E\). For the chosen word \(w\in\pi^j M\setminus\pi^{j+1}M\), \(z=\pi^{-1}+xw\) is an integral pole word by the same index-two argument. Its length is strictly below the kernel minimum, using \(u_M\) and \(u_M+1\) in the preceding gap estimate. The lower bounds for both physical minima also follow as before. In fact \(g(M)=p_0^{2/n}\), \(2^{2(j+1)/n}\le4\), and the new scale \(g(P)\le(1+\varepsilon)Y^2\,4p_0^{2/n}\). Both normalized squared minima are \(\Omega(e)\). The bottom high-minimum draw can be verified by the degree-\(e\) SVP computation. Given such a draw, the rest of the construction is deterministic except for zero-error expected polynomial-bit prime sampling with the specified growth and distortion.

On the **bare input** scan all eligible \(p_0\le n^L\) and all \(Q_0\) above them, all permitted \(e\), and all \(0\le r<h\) satisfying (3). Recover \(t,d_r\) by the stated routines. Form \(C=(Q_0\pi^r)^{-1}D\) by HNF. The ideal and \(d_r\) have polynomial bit height even when \(2^r\) is exponentially large. Apply the quotient-generator presentation test to \(C/(\tau C)\), and retain only the original certified metric comparison on \(C=\theta A R\). On every such trial
\[
                t d_r C\subseteq D\subseteq C,\qquad
                \mu(P)\le4H_0^6\mu_A .
\]
For the last inequality use \(\pi t d_r\theta b\in P\) on a shortest \(b\in A\) and its house bound. Run the affine packet search with this enlarged cap. On each proposed support now impose **both** \(\theta w\in D\) and \(\pi^{-1}+\theta w\in R\), by HNF for the support optimizer or by exact membership for the enumerated words. For homogeneous points require \(0\ne\theta w\in P\). At most \(\lfloor16H_0^6/\lambda\rfloor\) packets change, and the bottom difference cap is \(16H_0^6\mu_A/\lambda\). All these constants are fixed for fixed \(L,\lambda\). The polynomial-size prime and \(r\) bank, all false quotient lists and all physical tests still cost \(2^{O_{L,\lambda}(\log^2(2n))}\operatorname{poly}(\beta_{\rm in})\). The general finite-cofactor search also prices other measured defects. [Bounded-cofactor packet search](BOUNDED_COFACTOR_SUBFIELD_PACKET_SEARCH.md)

Finally the ordinary class \([D]=[M]\) has trivial stabilizer in \(\operatorname{Gal}(K/\mathbf Q)\) for large \(n\). Suppose an involution \(\delta\ne1\) fixes it. Choose \(\gamma\in H\) of order at least four, possible since \(h\ge4\). As \(\gamma\) fixes \(A_0R\), the fractional ideal with formal divisor \((1-\gamma)(1-\delta)Q_0\) is principal, say \((v)\). Let \(\iota\) be complex conjugation. The divisor of \(v/\bar v\) is
\[
                         (1-\gamma)(1-\delta)(1-\iota)Q_0 .
\]
The inner two factors give a nonzero pattern on the subgroup generated by \(\delta,\iota\), also when \(\delta=\iota\). That subgroup has exponent two. Its \(\gamma\)-translate is disjoint, and all sites are distinct as \(p_0\) splits completely. Thus \(\psi=v/\bar v\) is a nonroot norm-one element, whose denominator ideal has norm at most \(p_0^4\). Here \(p_0>3\). At every prime over three, \(\sigma_3\psi=\psi^3\bmod3\) for \(\sigma_3(\zeta)=\zeta^3\). Equality in the field would make \(\psi\) torsion on iteration. Otherwise clearing the denominator of the difference by \(\operatorname{den}(\psi)^3\,\sigma_3\operatorname{den}(\psi)\) and using the archimedean bound two gives
\[
                    (3/2)^n\le (N\operatorname{den}\psi)^4\le p_0^{16}.
\]
This is impossible at large \(n\). Every nontrivial subgroup of the dyadic Galois group contains an involution. In particular \([D]\) cannot extend from any proper subfield, while the repaired subfield search still returns an original strictly winning pole word and every tie. [Earlier divisor argument and Frobenius bound](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer)

For the standard half-field involution \(\tau_2\), every class accepted by this last prime bank still satisfies \((1-\tau_2)[D]=(1-\tau_2)[Q_0]\), in additive class notation. The dyadic factor is principal and the corrected class is extended. The polynomial bank therefore produces only polynomially many images, while the image of \(1-\tau_2\) on canonical unitary classes has size at least \(n^{n/8}\exp(-O(n))\). Each fiber has the same cardinality. This limits the coverage of the specified prime corrections even though the examples they do reach have trivial stabilizer. [Class-group image bound](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)
