# Exact SVP from a hidden sparse Hermitian profile

Let \(R=\mathbb Z[\zeta_{2n}]\), with dyadic degree \(n\ge2\). The input consists of an integral positive Gram matrix \(G\) and an integral isometry \(J\) giving its lattice \(L\) ring rank one, with \(\zeta=\zeta_{2n}\) acting by \(J\). Write \(q(x)=x^{\mathsf T}Gx\), \(q_0(z)=\operatorname{Tr}(z\bar z)/n\) for squared coefficient length, and \(\ell\) for the written input length. An anchor is any nonzero \(v\in L\). Its cyclic sublattice \(Rv\) has finite index \(H=[L:Rv]\), including when \(L\) is nonprincipal.

The anchor's normalized Hermitian profile is
\[
 h=\frac{1}{q(v)}\sum_{j=0}^{n-1}\langle v,J^jv\rangle\,\zeta^j
   =1+\sum_{j=1}^{n/2-1}b_j(\zeta^j+\zeta^{-j}).
\]
It is totally positive and satisfies \(q(zv)=q(v)\operatorname{Tr}(h z\bar z)/n\). Call a positive lag active when \(b_j\ne0\). Its paired negative lag is counted only once. [Hermitian form convention](POLARIZATION_DECODING.md)

**Theorem.** Suppose some anchor has at most \(s\) active lags and \(\sigma(h)\ge1/\kappa\) at every embedding, with integers \(s\ge0,\ \kappa\ge1\). If
\[
                             4\kappa\log_2 H\le n,
\]
the complete shortest shell of \(L\) can be found from \(G,J\) in zero-error expected quantum time
\[
    [\,2n(1+s\kappa)\,]^{O(s)}(2n+1)^{O(\kappa)}
           n^{O(\log n)}\operatorname{poly}(\ell).
\]
The anchor, its energy, index, support and amplitudes need not be given. With \(s,\kappa=O(\log n)\) this is literal \(n^{O(\log n)}\operatorname{poly}(\ell)\). For instance the index may be \(2^{c n/\log n}\) when \(\kappa\le C\log n\) and \(c\) is sufficiently small. A second algorithm replaces the displayed index condition by an index cap \(H\le H_0\) at a multiplicative cost \(H_0^{O(1)}\); it is also quasipolynomial when \(\log H_0=O(\log^2 n)\). The ordinary minimum is the common energy of the returned words.

The same time bounds hold for a dense profile under either of two approximation assumptions. Write \(\operatorname{av}\) for the uniform average over complex embeddings and \(\|z\|_c=(\operatorname{av}|\sigma z|^2)^{1/2}\) for the Euclidean norm of the full power-basis coefficient vector.

* Some real \(s\)-lag polynomial \(p_0=1+\sum_{j\in S}c_j(\zeta^j+\zeta^{-j})\), with \(|c_j|\le1\), satisfies \(\operatorname{av}|\sigma(h-p_0)|\le1/(32\kappa)\).
* Keeping \(s\) lags and the constant in \(h_S\) leaves \(\|h-h_S\|_c\le1/(2\kappa)\), equivalently \(2\sum_{j\notin S}b_j^2\le1/(4\kappa^2)\).

Neither condition requires the relevant support to be supplied. The first permits arbitrarily large pointwise errors on a small fraction of the embeddings. The second permits a larger mean-square tail and uses a prescribed-value search.

## Recovering an anchor from the given matrices

Each \(|b_j|\le1\) by Cauchy–Schwarz. Enumerate all supports of size at most \(s\) and all amplitudes on the grid \([-1,1]\cap m^{-1}\mathbb Z\), with \(m=32\max(1,s)\kappa\). Include the constant term one in every trial \(t\). Discard trials that are not totally positive, using positive definiteness of the rational symmetric matrix \(G t(J)\). More generally the theorem allows a dense profile if some set \(S\) of at most \(s\) lags leaves paired coefficient mass \(2\sum_{j\notin S}|b_j|\le1/(32\kappa)\). For the nearest grid values on \(S\),
\[
       |\sigma(t-h)|\le s/m+2\sum_{j\notin S}|b_j|
                    \le1/(16\kappa)\le\sigma(h)/16 .
\]
Thus this positive trial has \(16/17\le\sigma(h/t)\le16/15\) everywhere. There are at most \([2n(1+s\kappa)]^{O(s)}\) trials, and just one for \(s=0\).

On each positive trial use the Gram matrix \(G_t=G\,t(J)^{-1}\). The inverse is \(G\)-self-adjoint, and clearing a common positive denominator gives a positive integral invariant Gram in polynomial bit complexity. The determinant ratio below is unchanged by that clearing. In the coefficient basis of \(Rv\) the twisted form is multiplication by \(q(v)h/t\), with coefficient trace pairing. Hence, for \(g_t=(\det G_t)^{1/n}\) in the original input basis,
\[
   \frac{q_t(v)}{g_t}
    = H^{2/n}\,
      \frac{\operatorname{AM}_{\sigma}\sigma(h/t)}
           {\operatorname{GM}_{\sigma}\sigma(h/t)}
    \le \frac{17}{15}H^{2/n}.
\]
The power of \(H\) comes from the square of the index in the Gram determinant. Under the theorem's index bound, \(H^{2/n}\le2^{1/(2\kappa)}\le\sqrt2\). The same acquisition works whenever \(H^{2/n}\le3/2\).

For each twisted integral Gram call the bounded-error algorithm that lists every nonzero word through \(\lfloor(17/10)g_t\rfloor\), using the determinant and grading after clearing denominators. The cutoff is computed by integer root comparisons. The fixed-ratio rank-one theorem applies since \(17/10<1.733458\), and with probability at least \(2/3\) the good trial returns the anchor. Its running time is \(n^{O(\log n)}\operatorname{poly}(\ell+\log(2+s\kappa))\) per trial. [Rank-one trace-bound solver](TRACE_BOUND_EXACT_SVP.md)

For every output, check that it gives a nonzero lattice word \(w\) in the input coordinates, then compute its original profile and index
\[
             H_w=|\det(w,Jw,\ldots,J^{n-1}w)|.
\]
Its exact support and smallest tail after keeping \(s\) lags are read from these rational coefficients. Only the spectral floor and index are needed to price the original shell once \(w\) is found. The floor is tested by \(h_w=1/\kappa\) or positive definiteness of \(G(h_w(J)-I/\kappa)\). A field element with a vanishing embedding is zero, so these tests include equality. For the first algorithm verify \(H_w^{4\kappa}\le2^n\) by integer comparisons, stopping powers once they exceed the bound. For the second verify \(H_w\le H_0\).

Stop at the first verified anchor and apply the deterministic shell computation below. If an entire grid pass produces none, repeat it with independent randomness. On a promised input each pass succeeds with probability at least \(2/3\), so the expected number of passes is at most \(3/2\). Even an output from a failed list call yields the correct shell if it passes the anchor checks. This gives zero error and the stated expected cost. One may interleave deterministic exact SVP and complete shell enumeration to ensure termination on arbitrary inputs, or try increasing \(s,\kappa\) when these bounds are unknown.

## A dense tail measured in mean absolute embedding error

Use mesh \(1/(64\max(1,s)\kappa)\) for the sparse candidates \(p\), so the best rounding of \(p_0\) adds at most \(1/(64\kappa)\) at any embedding. Clip \(p\) from below at \(\lambda=1/\kappa\). A rational field element implements this clipping to the required accuracy. Put \(M=1+2s\), \(Y=(p+M)/(2M)\), and \(d=(64\kappa M)^2\). Use the Bernstein polynomial
\[
 t=\sum_{i=0}^d \max(\lambda,2Mi/d-M)\binom diY^i(1-Y)^{d-i}.
\]
At an embedding \(0\le\sigma Y\le1\), these weights are binomial probabilities. Thus \(\sigma t\ge\lambda\). Clipping is 1-Lipschitz, and the binomial variable after rescaling has standard deviation at most \(M/\sqrt d\). It follows that \(|\sigma t-\max(\lambda,\sigma p)|\le1/(64\kappa)\) uniformly. The polynomial can be evaluated in the field with bit cost polynomial in the written input and the numerical \(s,\kappa\).

Since \(h\ge\lambda\) at every embedding, exact clipping can only decrease its distance from \(p\). For the promising trial, \(\delta=\kappa\operatorname{av}|\sigma(h-t)|\le1/16\). The common spectral floor gives \(\operatorname{AM}(h/t)\le1+\delta\) and \(|\operatorname{av}\log(\sigma(h/t))|\le\delta\), by the Lipschitz bound for the logarithm on \([\lambda,\infty)\). Therefore
\[
   \frac{\operatorname{AM}(h/t)}{\operatorname{GM}(h/t)}
      \le (1+\delta)e^\delta\le\frac{1+\delta}{1-\delta}
      \le\frac{17}{15}.
\]
The trace cutoff, anchor checks and expected-time argument above now apply, also when \(H^{2/n}\le3/2\) in the index-cap version.

For a concrete distinction, set \(m=n/4\), \(F_m=m^{-1}|1+\zeta+\cdots+\zeta^{m-1}|^2\), and \(h=1+(F_m-1)/256\). This is a rational profile on \(R\) after a common Gram scaling. The nonnegative \(F_m\) has mean one, so \(\min h\ge255/256\) and \(\operatorname{av}|h-1|\le1/128\). The constant trial works with \(\kappa=2\). Yet \(b_j=(1-j/m)/256\) for \(1\le j<m\), so even after keeping \(O(\log n)\) lags the coefficient tail has Euclidean norm \(\Omega(\sqrt n)\). At \(\zeta=e^{\pi i/n}\) the real part of each of the \(m\) summands in the geometric sum is at least \(1/\sqrt2\), giving \(F_m\ge m/2\). Every \(O(\log n)\)-lag trial with bounded coefficients has value \(O(\log n)\) there. This example separates the approximation assumptions for the indicated anchor.

## Recovering the exact Hermitian value from a coefficient tail

Identify the rational module with \(K=\mathbb Q(\zeta)\) using any nonzero scalar orbit. The resulting ideal \(I\) and trace weight \(\alpha\) satisfy \(q(x)=\operatorname{av}(\alpha x\bar x)\). The ideal \(P=\alpha I\bar I\) is the integral ideal generated by the Hermitian pairings of input basis vectors. Its normalized determinant in the coefficient Euclidean metric is
\[
  g=(NP)^{1/n}=(\det G)^{1/n}.
\]
Indeed the coefficient covolume of \(I\) is \(NI\), and multiplication by \(\alpha\) contributes \(N_K\alpha\) to the Gram determinant. The minimum normalized subdeterminant of \(P\) is exactly \(g\): the first term of its canonical filtration is invariant under the scalar isometry and the rational scalar action is irreducible. Also \(\|z\|_c\ge g\) for \(0\ne z\in P\) by AM–GM on its conjugates. [Invariant pairings and the rank-one decoding radius](HIDDEN_DIAGONAL_DOMINANCE.md#rational-targets-and-exact-chart-recognition)

The desired value is \(b=Eh\in P\), where \(E=q(v)\). In either acquisition regime \(H^{2/n}\le3/2\), so \(E/g=H^{2/n}/\operatorname{GM}(h)\le3\kappa/2\). Compute \(a_*=\lceil16g\rceil/16\) by integer root comparisons; \(g\le a_*\le17g/16\) because \(P\) is integral. For each support of at most \(s\) lags, grid the constant and the paired coefficients in \([-2\kappa a_*,2\kappa a_*]\) with step \(a_*/(32(2s+1))\), putting zero off the support. These intervals include each true coefficient since \(|b_j|\le1\) in the normalized profile. The head incurs at most \(17g/1024\) Euclidean error. The assumed tail incurs at most \(E/(2\kappa)\le3g/4\). Their sum is strictly below \(4g/5\).

Theorem B(a) on \(P\), centered at each rational grid point with \(\gamma=5/4\), therefore lists \(b\) at the good center. There are \(n^{O(s)}(1+\kappa(2s+1))^{O(s+1)}\) centers and a fixed list bound per call. For each resulting candidate \(\theta\), require \(\theta\in K^+\) to be totally positive and compute \(\mathfrak a=(\theta/\alpha)/N_{K/K^+}I\). Reject a nonintegral ideal or \(X=N_{K^+}\mathfrak a\) with \(X^{2/n}>3/2\). At the true value \(X=N_K((v)/I)=H\). The recursive prescribed-norm algorithm with \(c=3/2\) lists the solutions of \(x\bar x=\theta/\alpha\) in \(I\), including \(v\). Verify the anchors in the original basis. Amplify the two successive bounded-error calls to success at least \(5/6\) each on the true branch. A grid pass then succeeds with probability at least \(2/3\). Independent passes up to the first verified anchor again give zero error and the claimed expected time. [Theorem B(a), precise radius and list bound](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Prescribed-norm theorem](DYADIC_NORM_COMPLETION.md)

## Recovering every shortest word

Use the recovered anchor \(w\) to identify \(L\) with a fractional ideal \(A=w^{-1}L\supseteq R\) in coefficient coordinates. For \(z\in A\) write \(\mathfrak d(z)=\{a\in R:az\in R\}\). The injection \((R+Rz)/R\hookrightarrow A/R\) gives
\[
            N\mathfrak d(z)=|(R+Rz)/R|\ \mid\ H_w .
\]
Every competitor \(wz\) through \(q(w)\) satisfies \(q_0(z)\le\kappa\) by the spectral floor. The sharp dyadic denominator bound proved by the literature-audit collaborator says that a nonintegral \(z\) in this coefficient ball satisfies \(4q_0(z)\log_2N\mathfrak d(z)\ge n\). It allows all odd, ramified and mixed denominators. Thus the strict index bound forces all these \(z\) to be integral. The same holds at equality when \(\kappa>1\): the mean-one profile is strictly above \(1/\kappa\) at some embedding and every conjugate of a nonzero \(z\) is nonzero, so \(q_0(z)<\kappa\). [Sharp energy bound and equality cases](SHARP_DENOMINATOR_ENERGY_GAP.md) · [Independent endpoint audit](research-audits/original-target-2026-12-05/continuation/HIDDEN_PROFILE_GRID_AUDIT.md)

Every \(z\in R\) of squared coefficient norm at most \(\kappa\) has coefficient \(\ell^1\)-norm at most \(\kappa\). Enumerate sums of at most \(\kappa\) signed coordinate units and deduplicate. Retain the nonzero \(wz\) of least original energy, including all ties. This lists the complete first shell because \(w\) itself is an incumbent.

At equality with \(\kappa=1\), all embeddings of \(h_w\) equal one and \(H_w=2^{n/4}\), so \(n\ge4\). The inverse of \(A\) is an integral ideal of this norm. Uniqueness of the prime over two gives \(A=(1-\zeta)^{-n/4}R\). The denominator theorem excludes nonintegral vectors through every radius of squared coefficient energy less than one. At energy one its equality classification adds exactly the vectors with four coefficients \(\pm1/2\) on a single residue class modulo \(n/4\). All have denominator \((1-\zeta)^{n/4}R\), so all belong to \(A\). The \(2n\) signed monomials and these \(16(n/4)=4n\) additional vectors give the whole shell after multiplication by \(w\), at energy \(q(w)\).

For the index-cap version, first check \(H_0^{2/n}\le3/2\), equivalently \(2^nH_0^2\le3^n\). If this holds, the same grid acquisition returns a suitable anchor. Enumerate the \(H_w\) cosets of \(A/R\) using Smith form. Center the coefficient entries of each representative \(y\) in \([-1/2,1/2)\). If a point \(z\in y+R\) has \(q_0(z)\le\kappa\), this nearest representative also satisfies \(q_0(y)\le\kappa\) and \(q_0(z-y)\le4\kappa\). Thus \(H_w(2n+1)^{O(\kappa)}\) signed-unit trials suffice, with exact coefficient and original-energy checks. If the check on \(H_0\) fails, generic exact SVP and one exact CVP per class modulo \(4L\) cost \(2^{O(n)}\operatorname{poly}(\ell)\le H_0^{O(1)}\operatorname{poly}(\ell)\). Once the minimum is known, each such class has at most one word through the minimum radius, found by its nearest-point call. This covers every degree and every index in the second statement. [Single-exponential exact lattice algorithms](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

## An exponential-index nonfree example

Take \(n=128e\) with \(e\) a power of two and \(p=257\). Choose any degree-one prime \(P\) above \(p\) in \(K_{128}=\mathbb Q(\zeta_{256})\); it exists since \(256\mid p-1\). Extend it to \(\mathfrak b=P R\), of norm \(H=257^e\), and take \(L=\mathfrak b^{-1}\). With \(a=1+\zeta+\cdots+\zeta^5\), use the integral metric
\[
                 q(x)=p^2\bigl(3q_0(x)+q_0(ax)\bigr).
\]
Indeed \(pL\subset R\). The anchor \(1\) has index \(H\) and normalized profile \((3+a\bar a)/9\). Its five positive lags have coefficients \((5,4,3,2,1)/9\); its spectral floor is at least \(1/3\). The strict gap holds because \(12\log_2 257<128\). All competitors through \(9p^2=q(1)\) therefore have integral coefficients. Squared coefficient norm at least three costs at least \(9p^2\); a monomial costs \(9p^2\). For a pair of signed coefficients the largest absolute correlation is the first lag \(5/9\), attained with the minimizing sign precisely at adjacent positions on the signed cycle. Hence the complete shortest shell is the \(2n\) rotations of \(1-\zeta\), each of energy \(8p^2\).

There is an independent coefficient check in degree 128. At the primitive root \(3\bmod257\), the nonintegral cosets in \(P^{-1}\) are multiples \(k(1,3^{-1},\ldots,3^{-127})/257\bmod R\), with the entries read modulo 257 and \(1\le k\le256\). This follows by dualizing the coefficient check at \(3^{-1}\). The absolute values of the centered numerators run through \(1,\ldots,128\) in each coset. Their least squared coefficient length is exactly \(2752/257>3\). Checking all signed pairs in the integral coset gives 256 winners of energy 528392, against anchor energy 594441.

For a dense perturbation in every degree of this family, use \(99h/100+t_0/100\), where \(t_0\) has constant one and positive-lag coefficients \((-1)^j/(4n)\) at every \(j>5\). Its spectral floor is at least \(99/(100\cdot3)+3/(100\cdot4)>1/3\), and the paired tail after lag five is below \(1/400\). All \(n/2-1\) lags are active. The largest absolute correlation is still the first lag, now \(11/20\). The same \(2n\) signed words therefore minimize at normalized energy \(9/10\) against anchor energy one. A common denominator restores integral input. The finite replay checks every fractional coset and signed pair in degree 128, both profiles' gridding bounds, and the full sets of minimizing pairs. It uses this explicit anchor; discovery of a hidden anchor in the theorem uses the trace-bound algorithm. [Exact standard-library replay](../code/experiments/hidden_sparse_profile.py)

Both of these degree-\(128e\) examples already meet the untwisted rank-one trace bound. To see this uniformly, put \(W_0(z)=3+a(z)a(z^{-1})\) and form \(W_{k+1}(z^2)=W_k(z)W_k(-z)\). The coefficients of \(W_3\) at lags zero through five are \(1335003,82107,23484,573,-2,-1\), with equal negative-lag coefficients. Thus \(W_3\ge1122669>(11/2)^8\) on the unit circle. At the primitive \(2n\)-th roots the geometric mean of \(W_0\) is the eighth root of the geometric mean of \(W_3\) at the primitive \(2n/8\)-th roots. In particular it exceeds \(11/2\). Writing \(g_L=(\det G_L)^{1/n}\), the sparse example satisfies
\[
 \frac{\mu}{g_L}
  =\frac{8\,257^{1/64}}{\operatorname{GM}(W_0)}
  <\frac85,
\]
using \(257^{1/64}<11/10\). In anchor-energy units the dense perturbation raises the minimum from \(8/9\) to \(9/10\) and leaves every embedding at least \(99/100\) of its sparse value. Its ratio is consequently below \((45/44)(8/5)=18/11<1.7\). [Untwisted determinant-ratio theorem](TRACE_BOUND_EXACT_SVP.md)

The example does separate every marked free comparison based on two small indices. More generally take \(L=\mathfrak b^{-1}\) with integral \(\mathfrak b\) coprime to \(\bar{\mathfrak b}\), of norm \(H\), and compare it to any \(gR\) in the same marked rational module. Write \(C=L\cap gR=UL=VgR\) with integral ideals \(U,V\). The two indices are \(a=NU,\ b=NV\), and \((g^{-1})=\mathfrak b V/U\). If \(f=g^{-1}\) has \(f/\bar f\) a root of unity, equality of the conjugate divisors gives \(\mathfrak b V\bar U=\bar{\mathfrak b}\bar VU\), hence \(\mathfrak b\mid\bar VU\) and \(ab\ge H\). Otherwise \(f/\bar f\) has squared coefficient norm one and is nonintegral by Kronecker's theorem. Its denominator divides \(\bar{\mathfrak b}\bar VU\), giving \(Hab\ge2^{n/4}\). Therefore \(ab\ge\min(H,2^{n/4}/H)\); when \(H^2\le2^{n/4}\) the comparison \(g=1\) attains \(H\). Here \(257^2<2^{32}\), so the optimal product is exactly \(257^e\). In particular the lattice is nonfree and the small principal-overlattice and two-sided principal-comparison hypotheses fail. [Sparse-row decoder](HIDDEN_DIAGONAL_DOMINANCE.md) · [Two-sided principal comparison](HIDDEN_BAND_METRIC_RECOVERY.md)

## A family beyond both untwisted trace bounds

In degree \(n=512e\) take the extension of a degree-one prime over \(12289\) in degree 512 and use the width-ten metric of the full-degree phase example. Then \(s=10,\ \kappa=6,\ H=12289^e\). The optimal marked comparison-index product is again \(H\), whereas \(\mu/g_L>63/33>1.90\). This exceeds both the original trace threshold \(1.73345844\ldots\) and the rational-shift threshold \(1.7342\) on the input Gram. In degree 512 the exact replay returns 2,048 shortest words of squared length 9,514,229,823 in two scalar orbits. [Construction and determinant certificate](NONFREE_FULL_PHASE_SVP.md) · [Integer replay](../code/experiments/nonfree_full_phase.py) · [Rational-shift trace theorem](SHIFTED_TRACE_BOUND_EXACT_SVP.md)

For this fixed-prime tower an earlier classical algorithm also applies from \(G,J\) alone. If \(d\) is the order of the downstairs ideal class, extension makes the \(d\)-th power of the input ideal principal. A generator \(z\) of that power gives a norm-one generator \(\bar z/z\) in the Galois class-relation test. Both \(d\) and the primitive cap \(63\cdot12289^2\) are bounded independently of \(n\), so that theorem gives a polynomial in \(n\) with constants depending on these bounds. The construction also gives a family using a growing product \(Q\) of split primes, attaining primitive minimum \(63Q=\exp(\Theta(n))\) with the same ten lags and spectral bound six. Its exponential primitive cap lies outside that fixed-energy theorem. The sparse-profile theorem gives a common running-time bound for both families and covers other choices of lags and amplitudes. [Bounded-energy Galois class relations](SHORT_GALOIS_CLASS_RELATIONS.md) · [Growing-prime construction](NONFREE_FULL_PHASE_SVP.md#exponentially-many-ordinary-similarity-classes)

When the normalized metric template itself is supplied, dividing the input metric by that template also lets the older reference-ideal lemma recover the coefficient chart, using \(F=R\) and \(H^{2/n}\le3/2\). The issue addressed by the approximation theorems is acquisition when the template is unknown. For any qualifying anchor in the exponential-index version one necessarily has \(\mu/g_L\le q(v)/g_L\le\kappa\,2^{1/(2\kappa)}\). Canonical unimodular ideal classes with minimum \(\Omega(n)\) therefore cannot admit such an anchor with \(\kappa=O(\log n)\), regardless of the permitted tail. [Reference-ideal chart recovery](HIDDEN_SIGNED_IDEAL_SVP.md#one-reference-ideal-recovers-a-hidden-chart) · [Lower bounds for most canonical classes](IDEAL_CLASS_MINIMUM.md)
