# Shear presentations, pure ancestry and the marked line test

Start in the systematic graph basis of the [shuffled shear theorem](../../SHUFFLED_SHEAR_GRAPH_SVP.md). There are \(D=2n\) columns and the last \(n\) belong to the second physical lane. Each pass visits every target \(i\) once and adds a signed current donor \(j\ne i\). Donors are independent and uniform over the \(D-1\) alternatives for their target. A column has *pure ancestry* if every leaf of its expression tree belongs to the original second lane. Multiplicities and sign cancellations do not enter this definition. Every such column is a nonzero vector in that lane, since the updates are unimodular.

Arbitrary fixed visit orders, fresh random orders, and even choices of the next target based on earlier visits are allowed in the first two bounds. Under online ordering the target must be specified before drawing or inspecting its own donor. These bounds are uniform in the underlying graph and signs. The public line test uses the Gram and scalar marking, with no ancestry data.

## From one pass to the next

Let \(s\ge2\) be the number of pure-ancestry columns entering a pass. At the \(j\)-th visit among these \(s\) previously pure targets, the target is still pure and \(s-j\) other such columns remain unvisited. A fresh donor from those \(s-j\) columns makes this target pure at the end of the pass. In its first \(\lfloor s/2\rfloor\) visits each conditional success probability is therefore at least \(\lceil s/2\rceil/(D-1)\). Coupling these trials to independent uniforms gives a binomial lower bound in stochastic order. Its mean is at least \(s^2/(9n)\) since \(\lfloor s/2\rfloor\lceil s/2\rceil\ge 2s^2/9\). A Chernoff bound with relative loss \(1/4\) proves
\[
 \Pr(s_{\rm next}<s^2/(12n)\mid\text{past})
 \le e^{-s^2/(288n)} .
\]
Starting from \(s_0=n\), put \(l_j=12n\,12^{-2^j}\). Provided \(l_{h-1}\ge2\), induction and the union bound give
\[
 \Pr(s_h<l_h)\le h\exp(-l_h/24).
\]
For fixed \(h\) this leaves a linear number of pure columns except with exponentially small probability as \(n\to\infty\). If \(2^h\le(1-\epsilon)\log n/\log12\), it leaves at least \(12n^\epsilon\) except with probability at most \(h\exp(-n^\epsilon/2)\). Poor small-degree constants limit what this theorem says about any particular four-pass fixture.

There is also an upper limit for this ancestry argument. Once an original mixed leaf enters the formal tree it stays. To survive, each of the \(s\) starting pure targets must select a donor among the other \(s-1\) initially pure targets. These necessary donor events are independent conditional on the previous passes: one may presample and conceal each target's donor. The number of actual survivors is at most their binomial count, of mean at most \(s^2/D\). Put \(L=\lceil100\log D\rceil\). With \(z=\max(3s^2/(2D),L)\), exponential Markov at parameter \(\log(3/2)\) gives
\[
 \Pr(s_{\rm next}>z\mid\text{past})
 \le \exp[-(\log(3/2)-1/3)z]\le D^{-7}.
\]
For all large \(D\), \(3L^2/(2D)\le L\). Iterating on the good events gives
\[
 s_j\le\max\{(2D/3)(3/4)^{2^j},L\}.
\]
By \(j=\lceil\log_2(\log D/\log(4/3))\rceil\) there are at most \(L\) survivors. The conditional probability that one survives another pass is then at most \(L^2/D\). Together the bounds place the disappearance of pure ancestry at \(\log_2\log n+O(1)\) passes with probability tending to one. Signed cancellations between mixed leaves could still give pure *physical* columns afterwards. The argument also permits the public test to find another valid pair of cube lines.

## Exact finite ancestry probabilities

There is an order-independent transition kernel on the number of clean labels. Start a pass with \(s\) clean targets. If \(\ell\) of them have lost purity so far, precisely \(s-\ell\) columns are clean. Every as-yet-unvisited initial clean target is still clean. At its visit the chance of selecting a different currently clean donor is \((s-\ell-1)/(D-1)\); the chance of losing purity is \((D-s+\ell)/(D-1)\). Visits to the other targets never change the number of clean columns. Starting with \(\ell=0\), apply this recurrence \(s\) times; the next pass starts with \(s-\ell\). This prices the event of at least one clean column exactly under the stated donor law. It has no dependence on the particular lattice.

At \(n=512,D=1024\), the probabilities of at least one purely ancestral second-lane column after two, three and four passes are respectively \(0.999999063975\ldots\), \(0.144506029073\ldots\), and **\(0.0000186686922711170\ldots\)**. At four passes a certified interval is
\[
 \frac{23665378962957576985839382}{2^{100}}
 \ \le\Pr(s_4>0)\le\
 \frac{23665378962957576985839382+3443136}{2^{100}} .
\]
For reproducibility, the following exact-integer algorithm rounds both outgoing masses down in units of \(2^{-100}\). Every recorded mass remains a lower bound. The final unassigned mass bounds the uncertainty on any event.

~~~python
from collections import defaultdict

n, D, ticks = 512, 1024, 1 << 100
dist = {n: ticks}
for turn in range(1, 5):
    following = defaultdict(int)
    for s, initial in dist.items():
        counts = {0: initial}
        for _ in range(s):
            updated = defaultdict(int)
            for lost, weight in counts.items():
                keep = weight * (s-lost-1) // (D-1)
                lose = weight * (D-s+lost) // (D-1)
                if keep:
                    updated[lost] += keep
                if lose:
                    updated[lost+1] += lose
            counts = updated
        for lost, weight in counts.items():
            following[s-lost] += weight
    dist = following
    lo = sum(v for s, v in dist.items() if s)
    print(turn, lo, ticks-sum(dist.values()))
~~~

An independent exhaustive check at \(D=4,s=2\) directly updated all \(3^4\) donor assignments for each of the \(4!\) orders. Every order gave counts \(54,18,9\) for zero, one and two clean survivors, as predicted by the kernel. At degree 512 the four-pass ancestry mechanism is rare, despite its fixed-pass asymptotic success. The probability above is a lower bound on successful marked raw-column acquisition. A mixed tree can cancel to a pure physical column, and oblique lines may pass the public tests. Rounded Gram–Schmidt columns in the separate holdout have different expression trees altogether.

## Sparse inverse coordinates in an arbitrary predetermined order

Fix an entire pass order independently of its donors, possibly after observing previous passes. The coordinate vector \(w\) of a designated original second-lane axis undergoes inverse elementary updates \(I-\sigma E_{ji}\) in chronological order. An atom starting at target \(i\) can create a child at its donor \(j\) when \(i\) is visited. Further children on this path require strictly increasing visit times. The parent remains; its target is visited only once. In a pass where \(i\) has chronological rank \(r\), the expected number of length-\(k\) paths for \(k\ge1\) is exactly
\[
 \binom{D-r}{k-1}(D-1)^{-(k-1)} .
\]
Indeed choose \(k-1\) intermediate later targets in their prescribed order and an arbitrary final donor distinct from its immediate predecessor. The \(k\) edge draws use distinct targets and have probability \((D-1)^{-k}\). A final donor may repeat an earlier vertex, which is counted as a terminal path of that length. Thus the expected number of terms including the original is \(1+(1+1/(D-1))^{D-r}\le1+e\). The one-norm is at most this count even when terms coincide or cancel. Decomposing any starting vector into signed atoms and conditioning on earlier passes gives
\[
 \mathbb E\,\|S_h^{-1}e_i\|_1\le(1+e)^h .
\]
No shuffle is needed for this bound. The sharper \(e^h\) in the primary theorem uses a uniform shuffle at every pass. An order chosen during a pass after seeing current edges can favor subsequent vertices of a particular path; the fixed-order counting here does not establish the inverse bound for such orders.

Enumerating the written coefficient ball of one-norm \(K_0=\lceil4^h\log_2(D+1)\rceil\) includes this axis with probability at least \(1-1/\log_2(D+1)\). For \(h=O(\log\log D)\) this is a quasipolynomial menu. Saturating each candidate's scalar line and its orthogonal complement, testing both against the same scaled marked cube by constructive Lenstra–Silverberg, and verifying the recovered rotations prices all trials and the final complete shell in \(D^{O(K_0+M^2)}\operatorname{poly}(\beta,\log M,\log(K_0+1))\) for a supplied \(M\ge m\). A pure second-lane word passes because both lattice intersections are \(mR\) and the graph slope is invertible modulo \(m\). A passing certificate supplies \(D\) mutually orthogonal primal words of squared energy \(t\le M\). Integrality gives integer readings on this frame; the complete search through \(\sum b_i^2\le t^2\) includes every shortest word and verifies membership even for another passing chart. An unmarked Gram-only procedure would need a separate mechanism to supply the scalar action. [Public line test](../../SHUFFLED_SHEAR_GRAPH_SVP.md#the-public-line-test) · [Gram-only four-pass benchmark protocol](rounded-gs-scramble-holdout/PROTOCOL.md)

The primary note's deferred-exposure argument for shuffled orders also checks. Only relative order of disjoint fresh pairs is disclosed within each pass; each valid disjoint comparison supplies an independent fair bit. Its separate deterministic one-pass one-norm-three proof covers even adversarial donors. In inverse coordinates, a blue axis with an earlier donor has one-norm at most two. A later blue donor, or a shared later red donor for two blue targets, supplies a pure single column or a signed pair by cancellation. Otherwise the \(n\) blue targets have distinct later red donors; the final target must be red and has a matched blue predecessor, producing a pure word of one-norm at most three.

The holdouts scramble the same underlying lattice and the original heuristic reads only its Gram. Their outcomes do not estimate the high-dimensional probability for this marked decoder. Returning a verified shell or reporting failure at the priced cap is a guarantee for a randomized **input distribution**. An exceptional probability \(e^{-c_h n}\) followed by an exact fallback costing \(e^{C n}\) may cost \(e^{(C-c_h)n}\) in expectation. The inverse-coordinate Markov bound has a still larger exceptional probability. Neither result by itself establishes a zero-error polynomial or quasipolynomial expected running time on this presentation distribution. A failed search on a specific presented input also cannot simply retry the same deterministic list and treat it as a fresh random scramble.

## Always correct with polynomial expected cost for fixed passes and modulus

The preceding expected-time difficulty can be resolved with an exact search in supports of increasing size and a stronger inverse-support tail. Fix \(h\) and a constant cap \(M\ge m\). Each pass order is specified before its donors are revealed; it may use information from earlier passes. The algorithm is deterministic and verifies the complete shortest shell on **every** presentation of the promised marked graph. It has polynomial expected bit cost over the random shears. This improvement uses the interaction of two bounds on this same distribution.

**Inverse-support tail.** Fix one original second-lane axis and let \(K_j\) be the number of nonzero written coefficients after \(j\) inverse passes, so \(K_0=1\). For every fixed \(j,\epsilon,A>0\),
\[
 \Pr(K_j>\epsilon D)\le e^{-AD}\qquad\text{for all sufficiently large }D. \tag{1}
\]
Here \(j\) is integral. To prove it, partition a pass order into \(B\) consecutive bins of size at most \(\lceil D/B\rceil\). Conditional on the order and preceding passes, let \(W\) count targets whose donor belongs to the same bin. These \(D\) indicators are independent, each of mean at most \(2/B\) for all sufficiently large \(D\). If \(k\) coordinates are initially occupied, every possibly occupied output coordinate lies in the union of at most \(k\) inverse donor paths described above. Along each path, every intermediate donor occurs later in the visit order. At most \(B-1\) such intermediate edges go to a new bin; allow one arbitrary terminal donor and the starting point. The number of distinct new vertices contributed by all within-bin edges is at most \(W\): if paths visit the same edge they add its endpoint only once. Consequently
\[
 K_j\le(B+2)K_{j-1}+W .
\]
With \(\delta=\epsilon/2\), a Chernoff bound yields \(\Pr(W\ge\delta D)\le (2e/(\delta B))^{\delta D}\) when \(2/B<\delta<1\). It suffices to consider \(0<\epsilon<1\). Choose the constant \(B\) so large that this is at most \(e^{-(A+1)D}\). Apply induction at the preceding pass with the fixed threshold \(\epsilon/[2(B+2)]\) and exponent \(A+1\). A union bound proves (1). The constants can grow rapidly with \(j,\epsilon^{-1},A\); the algorithm neither computes them nor uses them to stop.

**Exact search in a support.** After the raw-column line tests, visit coordinate subsets \(I\) by increasing size \(k\), and list all nonzero points of squared energy at most \(M\) in the integer span \(L_I\) of their written basis columns. Apply the verified marked line test to each, stopping when its frame yields the full shell. The chosen native axis has energy \(m\), so the algorithm finishes by depth \(K_h\) even for arbitrary donors.

Here is a deterministic implementation of the required small-ball list. Integrality gives \(\lambda_1(L_I)\ge1\) in length units. Choose the integer \(q=\lfloor2\sqrt M\rfloor+1\). Distinct words in a given class modulo \(qL_I\) have distance at least \(q>2\sqrt M\), so at most one qualifies. For each of the \(q^k\) residues represented by \(r\), solve exact CVP in \(qL_I\) at target \(-r\) and check the norm of the resulting translated point. This costs \(2^{O_M(k)}\operatorname{poly}(\beta,D)\) including failed residues and line tests on the survivors. To use a rational Euclidean basis as input to deterministic CVP, compute a rational \(LDL^T\) factorization of the restricted Gram. Each positive diagonal \(a/b\) is a sum of polynomially many rational squares: express \(ab\) in binary, write each even power of two as a square and each odd power as twice a square, then divide the square roots by \(b\). The Euclidean realization has rank \(k\), polynomial ambient dimension and polynomial bit length by principal-minor bounds. Only the rank occurs in the exponential CVP factor. The final orthogonal-frame enumeration costs \(D^{O(M^2)}\operatorname{poly}(\beta)\) and is performed once. [Micciancio–Voulgaris, deterministic exact CVP](https://epubs.siam.org/doi/10.1137/100811970)

**Expectation.** Let \(F\) denote failure of every inexpensive raw-column test. The ancestry bound gives \(\Pr(F)\le e^{-c_hD}\) for a constant \(c_h>0\) and all sufficiently large \(D\). Choose \(C_M\ge1\) so all support work through depth \(k\) is bounded by a common polynomial times \(\sum_{i\le k}\binom Di C_M^i\). The common polynomial \(P\) also includes the initial tests and the terminal frame enumeration. Through depth \(\epsilon D\), for \(0<\epsilon<1/2\), the sum is at most \(e^{D(H(\epsilon)+\epsilon\log C_M)}\), with binary entropy in natural logs. At all depths it is at most \((1+C_M)^D\). Thus
\[
 \mathbb E[\mathrm{work}]\le P\left[1+
 e^{D(H(\epsilon)+\epsilon\log C_M)}\Pr(F)+
 (1+C_M)^D\Pr(K_h>\epsilon D)\right].
\]
Choose \(\epsilon\) small enough that \(H(\epsilon)+\epsilon\log C_M<c_h/2\), then apply (1) with \(A>\log(1+C_M)\). No independence between \(F\) and \(K_h\) is used. This proves the expected bound; the general worst-case cap remains single exponential. For uniform treatment of the written bits, in \(hD\) unit additions both the change matrix and its inverse have entries of at most \(O(hD)\) bits. Conjugating the systematic Gram and marking, or recovering them by the inverse change, increases written lengths by at most a polynomial in \(D,h\) and their input lengths. The polynomial factor can therefore use a common bound over the entire presentation distribution of any fixed base graph and lift. This expected-time argument does not assert uniformity when \(h\) or \(M\) grows.

## Uniform modulus dependence for a fixed number of tracks

The [multitrack theorem](../../MULTITRACK_SHEAR_EXPECTED_SVP.md) replaces the modulus-dependent \(C_M\) above. Write \(s,t\) for the top and bottom track counts, \(r=s+t,\ D=rn\), and assume the graph \(y=Fx\bmod mR^t\) has integral Gram for the stated coefficient metric divided by \(m\). Keep \(r\) and the number \(h\) of passes fixed. The following checks give
\[
 D^{O(mt+m^2+r)}\operatorname{poly}(\beta,\log(m+1))
\]
in expectation, allowing \(m\) to grow. In particular \(m=\operatorname{polylog}D\) gives expected quasipolynomial cost; \(m^2=O(\log D)\) gives \(D^{O(\log D)}\). The input consists of the Gram and scalar marking on the specified random presentations.

**Listing cost on every support.** On a coordinate support of size \(j\), compute all signed Voronoi facet vectors for its positive definite restricted lattice in \(C^j\operatorname{poly}(D,\beta,\log(m+1))\) bit operations, for an absolute \(C\). The same method applies to an induced positive definite quotient of rank at most \(j\). To list a centered closed ball, start at zero and add every signed facet vector, retaining the points inside. If a nonzero lattice word \(x\) satisfied all the closed facet inequalities of the Voronoi cell of zero, zero would be one of its closest lattice points, whereas \(x\) is closer. Some facet vector \(v\) therefore has strict descent \(\|x-v\|^2<\|x\|^2\). Every ball point is reached by reversing such a descent. Charge all rejected neighbors as well, at most the number of signed facets per visited word. Rational Gram realization and target-coordinate bit lengths follow as above. [Micciancio–Voulgaris](https://epubs.siam.org/doi/10.1137/100811970)

Integral pairings bound the number of words at any squared grade \(1\le \ell\le m\) by \((D+1)^{2\ell}\) using the cardinal polynomials of degree \(2\ell\). Thus each restricted bottom ball has size \(D^{O(m)}\). After exact deduplication across supports, the **entire** bottom pool still has size at most \(m(D+1)^{2m}\), because it is contained in the original ball. At most \(D^{O(mt)}\) tuples of \(t\) scalar orbits are tried at any depth. Orthogonality rejection costs polynomial time. Each surviving tuple invokes every restricted projected search through that depth, including on false tuples. Distinct units up to sign in an integral positive lattice are mutually orthogonal; every such unit list has at most \(2D\) words. These are separate factors multiplying \(\sum_{j\le k}\binom Dj C^j\). Raising that sum to power \(t\), or using the single-modulus residue algorithm above with a growing base \(C_m\), would not justify the uniform expectation. Repeating smaller supports and all tuples at successive depths adds at most another factor \(D\). The final integer ball through squared reading norm \(m^2\) is searched once, in \(D^{O(m^2)}\) time.

**Coverage of the projected unit.** For any surviving orbit tuple \(Z\) with \(Z^TGZ=mI_{tn}\), the form \(P=mG-(GZ)(GZ)^T\) is integral positive semidefinite. On a support, the kernel of its restricted form is exactly the intersection with the global radical, by positive semidefiniteness. Quotient the written coordinate subgroup by this primitive kernel to obtain its actual image. This retains a written lift for every recovered unit. Arbitrarily saturating the image in the full quotient could lose that support guarantee. The integral map \(w\mapsto mw-Z(Z^TGw)\) kills the radical, commutes with the scalar action, and its Gram on lifts is \(mP\). On the actual bottom tuple the quotient is the surjective map \((x,y)\mapsto x\) with metric \(q_0(x)\). Hence a systematic top generator of arbitrarily large original energy still projects to a unit. Its support ensures that this unit *belongs to the searched image*, without any upper bound on the energy of its initial lift. All matrix computations and lifts have polynomial bit length by integer normal forms and principal-minor bounds, and each restricted form is calculated directly from the original input and the one tuple.

Designate one original unrotated generator per track and let \(K\) be the maximum of their \(r\) inverse support sizes. By depth \(K\), the genuine bottom axes occur in the pool and all genuine top units occur in their restricted images; their rotations supply the full frame. A frame passing the original Gram identity gives the entire signed shortest shell on any tuple. The no-raw-certificate probability is at most \(e^{-c_{r,h}D}\) by treating each original track as the initially pure color of size \(n\) and union bounding over \(r\); the probability is independent of \(m,F\). Also, (1) gives \(\Pr(K>\epsilon D)\le r e^{-AD}\), without independence across designated supports. Put the bottom output counts, all tuple costs and terminal search into a common \(D^{O(mt+m^2+r)}\operatorname{poly}(\beta,\log(m+1))\) prefactor. After division by it, the entropy/tail expectation argument above now uses the **absolute** \(C\) from Voronoi listing. The constants \(\epsilon,A\) are chosen from \(r,h,C\) alone. This is the needed uniformity in \(m\). The proof gives no uniform expected-time bound of this form when \(r\) or \(h\) grows.

**Which parameters must be known?** Even an upper bound on the hidden modulus, the split, and the pass count can be dispensed with at the same asymptotic cost. The irreducible dyadic marking supplies \(n=\deg\operatorname{minpoly}(J)\) and \(r=D/n\). All positive answers for guessed \(m'\ge2\) and splits must give \(W^TGW=m'I_D\); this exact certificate suffices to solve the original lattice irrespective of the guess. One deterministic schedule restarts trials in stages \(a=1,2,\ldots\). For \(2\le m'\le a+1\), allocate \(2^{a+1-m'}\) bit steps to each split. Stop at the first verified shell. The total allocation at stage \(a\) is at most \(r2^a\). If the actual trial takes \(T\) steps, it finishes by \(a=\lceil\log_2(T+1)\rceil+m\), giving \(O(r2^m(T+1))\) work up to ordinary timing and input-access overhead. Timers can be maintained at polynomial cost in \(\log T+m\), uniformly bounded here by a polynomial in \(D,m,\beta\) from the full search cap. This overhead and \(2^m\) are absorbed in the claimed prefactor; the expectation does not require any higher runtime moment. For \(t>s\), the determinant identity \(\det G=m^{(t-s)n}\) also restricts guesses to integral roots. Balanced graphs have determinant one for every admissible modulus.

An independent run of the rectangular degree-two replay recovered two bottom orbits at support size three. The top unit had a written lift of original energy 113. The verified frame gave all 68 nonzero words through grade three and the four minimizers of grade one. The only tested tuple passed; the general failed-tuple accounting above comes from the proof. [Replay and certificate](../../../code/research-audits/multitrack-shear-fallback/result.txt)
