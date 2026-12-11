# Recovering unpinned split-window minima from one Galois quotient

Let \(R=\mathbb Z[\zeta_{2n}]\) have dyadic degree \(n\) and squared coefficient norm \(q(x)=\operatorname{Tr}(x\bar x)/n\). A canonical unitary ideal \(U\) satisfies \(U\bar U=R\). For a fixed dyadic \(m\) and all sufficiently large \(n\), there are \(\exp(\Theta_m(n\log\log n/\log n))\) distinct nonprincipal ordinary classes in which one can certify the complete first shell of **every canonical unitary representative**, including bare split-prime twists \(P/\bar P\) of any written height. The squared minima are \(\Theta_m(\sqrt{n/\log n})\). The bounded-error, amplified quantum cost is \(2^{O_m(\log^2 n)}\operatorname{poly}(\beta)\) for original written length \(\beta\). No transport congruence, first-word residue or mask is needed.

The lower ideal and the consecutive evaluation argument come from the switch-shell construction. The arbitrary-center norm-one phase list is applied to the quotient of the input by a full-generator conjugate. A long half-orbit for that generator keeps the discrepancy at this quotient small even when the winning line is far from every polarized extended ideal on the line. [Consecutive checks and optional switches](../../VANDERMONDE_SWITCH_SHELLS.md) · [The common lower ideal](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md) · [Arbitrary-center phase list](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

## A comparison generated from the input

Write \(F=\mathbb Q(\eta)\), \(\eta=\zeta^e\), \(e=n/m\), with standard \(m\ge2\). The automorphism \(\sigma(\zeta)=\zeta^{1+2m}\) generates \(\operatorname{Gal}(K/F)\) by the dyadic valuation of \((1+2m)^{2^j}-1\). Form the written ideal \(V=U/\sigma U\). For fixed rational \(1<T<\sqrt2\) the phase algorithm lists every \(b\) satisfying \(b\bar b=1\) and
\[
       H_V(b)=\sum_{\mathfrak p}|v_{\mathfrak p}(b)-v_{\mathfrak p}(V)|
                                      \log N\mathfrak p\le n\log T .
\]
For every returned value solve \(y=b\sigma y\) by rational linear algebra. Its nonzero solutions, if present, span one \(F\)-line. Intersect the line with the original \(U\) by HNF and solve ordinary SVP in dimension \(m\). Closest representatives modulo three retain every tied section minimum. The quoted cost includes all false phases and lines. An exact full-generator ratio after an enumerated ideal correction was used previously. Here the unknown valuation errors are searched as part of the phase computation. [Earlier exact generator calculation](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md) · [Phase-list height and bit complexity](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

Suppose \(U=tI\), \(t\bar t=1\), and the first orbits of \(I\) all meet \(F\). If the weighted sum of absolute valuations of \(I/\sigma I\) is at most \(n\log T\), then \(b=t/\sigma t\) occurs. Its line is \(tF\). Closing the tied cheapest section words under signed root rotations recovers the entire original first shell. A posterior certificate for the family is given below.

## Dense models with protected additive windows

Fix sufficiently large dyadic \(m\). Put \(c_m=1/(100m^2)\), \(s_n=\lceil\log_2(2n)\rceil\) and \(X=(c_m\sqrt{n/s_n})^{m/4}\). For a split prime \(p_0\in[X,2X]\) choose an order-\(2n\) element \(\omega\bmod p_0\); put \(\beta_0=\omega^e,\ \theta=\omega^{2m}\). The effective progression estimate in the split-window note supplies at least one such prime when \(m/8\) exceeds its absolute exponent. Prime and root scans and interval comparisons cost \(n^{O_m(1)}\). Write
\[
 D=(p_0,\eta-\beta_0)(p_0,\eta-\beta_0^{-1})\subset O_F,\qquad
 u=p_0^{4/m},\quad E=\mu(D),\quad L=\lceil Eu\rceil .
\]
The two primes are distinct. AM–GM and a coefficient-box collision give \(u\le E\le4mu\). Compute \(E,\operatorname{Min}(D)\) by fixed-dimensional integer lattice algorithms. Here \(L=\Theta_m(n/\log n)=o(e)\). Label the fibers of the two lower roots by \(\omega^{\pm1}\theta^i\), \(i\bmod e\). Conjugation exchanges the signs and negates the additive index.

On the sign-plus fiber let \(O\) be the first \(e/2\) places of the orbit of its index-zero place under successive powers of \(\sigma\), using its actual action on ideals. Take
\[
        S_+^0=(O\setminus\{-L,\ldots,-1\})\cup\{1,\ldots,E\}.
\]
The optional pool consists of sign-plus indices outside \(S_+^0\) and outside \(\{-L,\ldots,-1\}\). Choose any subset \(W\) of at most \(L\) pool indices. The selected places \(S\) are \(S_+^0\cup W\) on the sign-plus fiber and just \(1,\ldots,E\) on the sign-minus fiber. Use the same letter for their product ideal and set \(I=S/\bar S\). For large \(n\), \(2L<e\). The sets \(S,\bar S\) are disjoint, \(I\) is unitary and \(DR\subset I\subset D^{-1}R\).

Write \(x=\sum_{j<e}\zeta^j x_j\in I\), with \(x_j\in D^{-1}\). The sum of the block grades is \(q(x)\), and any nonzero block costs at least \(1/u\). Through grade \(E\) there are at most \(L\) occupied blocks. The integral numerator \(p_0x\) vanishes at all roots modulo \(p_0\) except possibly in \(\bar S\). On **both** fibers it vanishes at the consecutive positions \(1,\ldots,L\). On the sign-plus fiber its only possible poles correspond to \(-1,\ldots,-E\). On the sign-minus fiber the removed negative interval on the positive side supplies the \(L\) consecutive zeros. On either fiber the evaluations are a sum of at most \(L\) geometric progressions with distinct ratios \(\theta^j\) indexed by occupied blocks. The Vandermonde matrix forces these evaluations to vanish everywhere. Thus \(p_0x\in p_0R\) and \(x\) is integral. With at most \(E\) integral occupied blocks, the \(E\) positive checks on both fibers now give \(x_j\in D\) by the same argument. Conversely \(DR\subset I\), so
\[
       \mu(I)=E,\qquad
       \operatorname{Min}(I)=\{\zeta^jz:0\le j<e,\ z\in\operatorname{Min}(D)\}.
\]
Also \(I\cap F=D\). A lower-field pole would propagate to its entire split fiber, only a proper subset of which allows poles, and an integral lower element must vanish at both specified lower primes. [Previous integrality and shell argument](../../VANDERMONDE_SWITCH_SHELLS.md)

## Generator variation, certification and class count

The original sign-plus half-orbit changes at only two positions under \(\sigma\). At most \(2L+E\) positions were modified, including all optional entries. The sign-minus interval contributes at most \(2E\) to \(|S\triangle\sigma S|\). Taking the conjugate quotient costs at most a further factor two. Thus
\[
 \sum_{\mathfrak p}|v_{\mathfrak p}(I/\sigma I)|\log N\mathfrak p
       \le(4+8L+8E)\log p_0\le20L\log p_0.
\]
For large \(n\), \(u\le2c_m\sqrt{n/s_n}\), \(L\le16m c_m^2 n/s_n+1\), and \(\log p_0\le(m/4)\log n\). These bounds give \(20L\log p_0<n\log(6/5)\) and \(2L\log_2p_0<n/4\). Use the fixed margin \(T=6/5\).

The optional pool has \(\Theta(e)\) members. Its subsets of size \(L\) alone number \(\exp(\Theta_m(n\log\log n/\log n))\). Distinct masks give a nontrivial unitary quotient of denominator norm at most \(p_0^{2L}\). If principal, this quotient has a norm-one generator, since totally positive units in the real dyadic field are squares. Its grade would be one and its nontrivial denominator would have binary logarithm below \(n/4\), contradicting the sharp denominator-energy bound. Each individual class is nonprincipal as well: a principal unitary ideal has such a generator and minimum one, while \(E>1\). In fact \([I]\ne[\sigma I]\): its nontrivial quotient (the positive fiber is neither empty nor full) has denominator logarithm at most \(10L\log p_0\), also below \((n/4)\log 2\) by the displayed calibration. [Sharp denominator bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Positive-unit normalization](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer)

Every unitary \(U\) in one of these ordinary classes is \(tI\) with \(t\bar t=1\) by the same normalization. The phase search recovers the true line \(z_0F=tF\). To certify it without knowing the mask, compute \(A_0=(z_0^{-1}U)\cap F\) and check \(z_0\bar z_0\in F\). On the desired line, \(A_0=(t/z_0)D\). For each model \(p_0,\omega\) in the polynomial scan, use prescribed generation over \(F\) on
\[
                 (v)=A_0/D,\qquad v\bar v=1/(z_0\bar z_0).
\]
The true solution \(v=t/z_0\) occurs up to a root in \(F\); those roots preserve \(I\) as an ideal. Verify the candidate \(t'=z_0v\), and the full ideal \(I'=(t')^{-1}U\), by extracting its orders at all split model sites, testing the prescribed windows and optional pool, and comparing \(I'\) by HNF with the exact ideal built from those choices. All such comparisons use polynomially many bits even for a failed phase. A hit certifies the isometry and returns \(t'\operatorname{Min}(I')\). A bare split prime can be generated in each class by the ordinary class sampler on \(S\), without a restriction on its dyadic transport; the expected classical cost is polynomial per chosen mask. On arbitrary inputs an exhausted verification bank reports no such model. [Deterministic prescribed generator](https://arxiv.org/pdf/1706.07373#page=2) · [Unpinned split-prime sampler](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

For the particular winning line \(tF\), the distance from \(U\) to **any** ideal \(t A R\) with \(A\) in \(F\) has logarithm \(\Omega_m(n\log p_0)\): on the sign-plus fiber, \(e/2+O(L)\) valuations of \(I\) are \(+1\), and \(e/2+O(L)\) are at most zero. An extended ideal supplies one common order. Also the top relative involution \(\tau=\sigma^{e/2}\) interchanges the baseline half-orbit and its complement, so the direct \(\tau\)-quotient discrepancy for the same line is \(\Omega_m(n\log p_0)\). Therefore the fixed-radius centered interval test and its first involution contrast need not reach this aligning line. Other lines and methods remain possible. The full-generator phase theorem here continues to require its measured discrepancy or a checked model. [Distance to a polarized extension](DISTANCE_TO_A_POLARIZED_SUBFIELD_EXTENSION.md)

A smaller linear lower bound holds uniformly over *all* polarized gauges. Write \(H(J)=\sum_{\mathfrak p}|v_{\mathfrak p}J|\log N\mathfrak p\) for fractional ideals, \(K_0=H(I/\sigma I)\), and \(U=c A R\,M\) with \(c\bar c\in F\). The element \(g=(c/t)/\sigma(c/t)\) has norm one and \(2\log N\operatorname{den}(g)=H((g))\le K_0+2H(M)\). If this upper bound is less than \((n/2)\log 2\), the sharp denominator theorem forces \(g\) to be a root of unity. Then \((c/t)\) has orders invariant under \(\sigma\), so the same half-fiber count forces \(H(M)=\Omega_m(n\log p_0)\), a contradiction for large \(n\). Thus \(H(M)\ge(n/4)\log2-K_0/2=\Omega(n)\) for every polarized gauge on this family. This latter inequality makes no claim of a superlinear lower bound away from the original line. This refinement came from the independent review of the construction.
