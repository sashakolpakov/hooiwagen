# A tower search from partial prime divisibility

One binary form can use all the prime divisibility tests in a window even when only an unknown subset holds. At every line returned by that form, two child windows suffice to preserve the guarantee. In particular the search pays for neither all subsets of primes nor all their assignments to the levels of the tower.

## What the search guarantees

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(R=O_K\), and let \(L\) be a rank-one \(R\)-lattice with an integral positive root-invariant metric \(q\). Write \(g(L)=\operatorname{covol}(L)^{2/n}\). For \(0\ne x\in L\) define the integral ideal \(\mathfrak a_L(x)=(Rx)L^{-1}\) in any common fractional-ideal chart. This ideal is independent of the chart.

A window lists distinct pairs \((\mathfrak P,h)\), where \(h\) is a positive integer. The pair tests whether \(v_{\mathfrak P}\mathfrak a_L(x)\ge h\). An ideal \(T\) gives the layers \(1,\ldots,v_{\mathfrak P}T\) at each prime dividing \(T\). We also allow gaps. Primes may have any splitting type. The heights in an explicit window are charged up to the size of the corresponding written prime powers.

Choose an integer \(d\ge1\) and a weight \(t_{\mathfrak P,h}\in\{0,\ldots,d\}\) for each layer. Define
\[
 S_L(x)=\sum_{\mathfrak P,h}\log N\mathfrak P\left(
       \frac{2t_{\mathfrak P,h}}{d}\,{\bf1}_{v_{\mathfrak P}\mathfrak a_L(x)\ge h}
       -\frac{t_{\mathfrak P,h}(t_{\mathfrak P,h}+1)}{d(d+1)}
                                                 \right).                 \tag{1}
\]
Fix a rational \(1<c<\sqrt e\). One can choose \(d=O_c(\log(n+2))\) so that the following holds. With input cap \(B\), a bounded-error quantum algorithm returns an original nonzero vector of energy at most \(q(x)\) if there is an \(x\) satisfying
\[
          q(x)\le B,\qquad q(x)\le c\,g(L)\exp(2S_L(x)/n).               \tag{2}
\]
Its total cost, including unsuccessful branches, is quasipolynomial in the written input. Taking \(B\) from a nonzero input basis vector suffices for exact SVP if one minimum satisfies (2). The algorithm needs neither that minimum nor its list of matched layers. For a family of windows computed from the input, add the construction cost and the costs of the individual searches. A successful search outside the promise still returns an original vector whose energy can be checked.

## A form imposing all the local tests

Write \(F=\mathbb Q(\zeta_{2n}^2)\), \(O=O_F\), \(m=n/2\), \(D=m(d+1)\). The \(O\)-module \(L\) is projective of rank two. Use the integral coefficient lattice \(M_0=\operatorname{Sym}^d(L^\vee)\) of homogeneous binary forms with the averaged Bombieri metric. If \(A_d=(\prod_{j=0}^d {d\choose j})^{1/(d+1)}\), the determinant and evaluation identities give
\[
 \operatorname{nd}(M_0)^2=g(L)^{-d}/A_d,\qquad
 |N_{F/\mathbb Q}P(x)|^{2/m}\le\|P\|^2q(x)^d.                          \tag{3}
\]
These statements and the finite-rank approximate short-form call apply to nonfree \(L\). [Binary form construction and the pinned subroutine](BINARY_FORM_DESCENT.md)

For a prime \(\mathfrak q\) of \(O\) below the window, choose local coordinates \(U,V\) on \(L\) by locally trivializing its rank-one ideal over the upper ring. Use the following requests.

| Behavior above \(\mathfrak q\) | Coordinate requested by an upper layer of height \(h\) |
| --- | --- |
| Split | \(U\) at the first upper prime, \(V\) at the second |
| Inert | Both \(U\) and \(V\) |
| Ramified | \(U\) at odd \(h\), \(V\) at even \(h\) |

In the split case use the two factors of the completed upper algebra. In the inert case the unramified extension has an integral basis of rank two, so divisibility by \(\mathfrak P^h\) means both coordinates are divisible by \(\mathfrak q^h\). In the ramified case write the coordinate relative to a local ideal generator as \(u+\pi v\) in the basis \(1,\pi\), where \(\pi=1-\zeta_{2n}\) is the upper uniformizer. The valuation is \(\min(2v_{\mathfrak q}(u),1+2v_{\mathfrak q}(v))\), since the terms have different parity of valuation. In every case the number of matched requests for a coordinate is at most its valuation, including for a list with gaps.

For the coefficient of \(U^j V^{d-j}\), impose \(\mathfrak q\)-adic divisibility with exponent
\[
         \sum_{U\ {\rm requests}}(t-j)_+
         +\sum_{V\ {\rm requests}}(t-(d-j))_+ .
\]
Here each request uses its own weight \(t\). These linear constraints define a full lattice \(M\subseteq M_0\). A single request costs \(t(t+1)/2\) in the sum of coefficient exponents over \(j\). An inert layer generates two requests, which accounts for \(N\mathfrak P=(N\mathfrak q)^2\). Consequently
\[
       \log[M_0:M]=\tfrac12\sum_{\mathfrak P,h}t(t+1)\log N\mathfrak P. \tag{4}
\]
For \(P\in M\) with \(P(x)\ne0\), every matched request gets its missing valuation from the evaluated coordinate. For instance the coefficient contributes \((t-j)_+\) and one unit of \(U\)-valuation contributes \(j\). This works termwise for every monomial and every matched request simultaneously. Therefore
\[
       \log|N_{F/\mathbb Q}P(x)|
            \ge\sum_{\mathfrak P,h}t\,{\bf1}_{\rm matched}\log N\mathfrak P .
                                                                         \tag{5}
\]
In particular the same \(P\) tests different match patterns on different words.

Obtain \(0\ne P\in M\) with \(\|P\|\le16D\,\operatorname{nd}(M)\) by Theorem B(b). The index in (4) multiplies the squared normalized determinant by \([M_0:M]^{2/D}\). Combining (3)–(5), a nonzero \(P(x)\) under (2) would imply \(1\le (16D)^2 c^d/A_d\). Choose \(d\) with the right-hand side strictly less than one at the initial degree. The same \(d\) then works at all smaller degrees. The bound \(A_d\ge e^{d/2}/(e^2(d+1))\) gives the stated logarithmic choice. Thus every qualifying \(x\) lies on one of the at most \(d\) rational \(F\)-lines obtained by factoring \(P\), including a possible root at infinity. All quantities involving the hidden match pattern were used only in the proof.

## Two window choices suffice at each child

For every returned line \(V\), form the saturated original child \(C=L\cap V\) and the integral upper ideal \(\mathfrak b=(RC)L^{-1}\). Put \(r_{\mathfrak P}=v_{\mathfrak P}\mathfrak b\). For every \(0\ne x\in C\),
\[
 \mathfrak a_L(x)=\mathfrak b\,(\mathfrak a_C(x)R),\qquad
 v_{\mathfrak P}\mathfrak a_L(x)=r_{\mathfrak P}
      +e_{\mathfrak P/\mathfrak q}\,v_{\mathfrak q}\mathfrak a_C(x).    \tag{6}
\]
To see the ideal identity, express \(C=cJ\) with \(J\) a fractional \(O\)-ideal on the line and write \(x=cu\). Then \(\mathfrak a_C(x)=uJ^{-1}\). Existence of this description suffices and computing a principal generator for \(J\) is unnecessary.

Every layer \(h\le r_{\mathfrak P}\) matches every nonzero child word. Remove those layers. Their score \(s_0\) is at most \(\log N\mathfrak b\), because each matched reward including its penalty is at most one times \(\log N\mathfrak P\). The original metric pays for this removal:
\[
                    g(C)\ge g(\mathfrak b L)
                          =g(L)(N\mathfrak b)^{2/n}.                    \tag{7}
\]
Here \(RC=C+\zeta_{2n}C\) is a direct sum of integer groups, since the two rational subspaces are independent over \(F\). The two summands have equal covolume in their respective spans. The Gram determinant inequality gives \(\operatorname{covol}(RC)\le\operatorname{covol}(C)^2\), which proves (7).

Build two complete windows on \(C\) as follows. Retain the weight \(t\) of each remaining layer and put \(k=h-r_{\mathfrak P}>0\).

| Behavior above \(\mathfrak q\) | Assignment of the residual layers |
| --- | --- |
| Split | Put the first upper list at heights \(k\) in window 0 and the second in window 1 |
| Inert | Put the same list at heights \(k\) in both windows |
| Ramified | Send odd \(k\) to window 0 and even \(k\) to window 1, at height \(\lceil k/2\rceil\) |

Choose the ordering of split primes independently of the target, once per prime. Each resulting window still has distinct prime-height pairs. By (6) the match tests agree with the old ones after assignment. The norm weights agree as well. If \(S_0,S_1\) denote the two child scores, then
\[
                 s_0+S_0(x)+S_1(x)=S_L(x)\qquad(0\ne x\in C).           \tag{8}
\]
This identity includes unmatched penalties. By (7) and (8) at least one of the two choices satisfies
\[
          g(C)\exp(2S_i(x)/m)\ \ge\ g(L)\exp(2S_L(x)/n).
\]
The search tries both. The original energy \(q(x)\) is unchanged, so (2) survives down at least one path to a degree-two leaf. Exact two-dimensional SVP in that leaf returns a word no longer than \(x\).

## Cost of the whole search

There are at most \((2d)^{O(\log n)}\) nodes, including lines or windows that contain no improving vector. The auxiliary ring rank per call is \(d+1\). The released runtime, the construction of the unconstrained form lattice and the rational Gram computation are quasipolynomial at this rank. Impose the local conditions by linear algebra modulo prime powers and integer HNF. In the split case the two coordinates need only be computed to the largest imposed precision and follow from CRT on the two upper powers. An ideal generator modulo each local maximal ideal suffices to trivialize it to the required precision using ideal arithmetic. The index in (4) bounds the extra basis bit length. If a window is specified by ideals, include the cost of finding prime supports. In this cyclotomic setting quantum integer factorization, finite-field polynomial factorization and ideal operations suffice.

The degree and heights of child layers decrease or stay fixed. Each child carries at most as many layers as its parent. Discard \(C\) when \(g(C)>B\), since a rank-one lower-field ideal lattice satisfies \(q(x)\ge g(C)\) for every \(0\ne x\in C\) by the arithmetic–geometric mean inequality. In every retained child the integral Gram determinant is at most \(B^m\). LLL basis refresh and the inverse original Gram bound the bit lengths of all retained bases in the original coordinates directly in terms of the original input, just as in the unweighted descent. The bound applies also on paths that miss every minimum. Split the subroutine failure budget over the node cap. The local tests can use exact rational metrics and integer inequalities. [Cost and basis refresh](BINARY_FORM_DESCENT.md#descent-and-total-running-time)

## Windows made from several input ideals

Partition distinct layers into \(k\) nonempty groups. They can come from several seed ideals, with shared layers counted once. Write \(s_i\) for the total log norm of the layers in group \(i\), and \(a_i(x)\) for the matched log norm. For a single ideal \(T\) with consecutive layers these are \(\log NT\) and \(\log N(\mathfrak a_L(x)+T)\). For fixed \(1<c_0<c_1<\sqrt e\), the following sufficient condition for exact SVP involves only the initial unknown overlaps:
\[
          \mu\le c_0\,g(L)
                 \exp\!\left(\frac2n\sum_{i=1}^k\frac{a_i(f)^2}{s_i}\right)
          \quad\hbox{for some minimum }f.                               \tag{9}
\]
Assign a common weight to each group and try all \((d+1)^k\) weight vectors at the root. No further weight search is needed in descendants. This remains quasipolynomial for \(k=\operatorname{polylog}\) of the input length, with any number of primes in each group.

Indeed, for \(a=a_i(f)\), \(s=s_i\), choose in the proof \(t=\lfloor da/s\rfloor\). The gap between \(a^2/s\) and the group's score is
\[
         s(a/s-t/d)^2+\frac{s(t/d)(1-t/d)}{d+1}\le \frac{2a}{d}.
\]
Distinctness of the layers gives \(\sum_i a_i(f)\le\log N\mathfrak a_L(f)\le(n/2)\log(\mu/g(L))\), using the determinant of \(Rf\) and the arithmetic–geometric mean. Hermite's bound gives \(\mu/g(L)\le n\). Taking \(d\) large enough that \(2\log(n)/d\le\log(c_1/c_0)\) converts (9) into (2) with \(c=c_1\) and still permits \(d=O_{c_0,c_1}(\log(n+2))\).

## Partial predictions at individual tower edges

There is a second way to use the same forms. It allows the predictions for an edge to describe the direction alone. This can cover a minimum even if its total ratio \(\mu/g(Rf)\) is too large for (2).

For an integral upper ideal \(A\) define a lower ideal \(A'\) by
\[
 v_{\mathfrak q}A'=\min_{\mathfrak P\mid\mathfrak q}
               \left\lfloor v_{\mathfrak P}A/e_{\mathfrak P/\mathfrak q}\right\rfloor,
 \qquad A_{\rm dir}=A/(A'R).
\]
If \(A=\mathfrak a_L(f)\), the true line is \(Ff\) and \(C=L\cap Ff=f(A^{-1}\cap F)\). Consequently \(A'=\mathfrak a_C(f)\) and \(A_{\rm dir}=\mathfrak b=(RC)L^{-1}\). In particular the entire sequence of these directional ideals for a proposed cofactor can be computed at the root, independently of which branches the search later follows.

In (1) use \(v_{\mathfrak P}\mathfrak b\) as the truth at this edge and call the result \(S(\mathfrak b)\). Then the same form \(P\) contains **every** rational line satisfying
\[
             g(C)/g(L)\le c\exp(2S(\mathfrak b)/n).                     \tag{10}
\]
Indeed, at each lower prime divide the local coordinates of \(f\) by a generator of \(A'\) locally. The normalized coordinates belong to the localized \(L\) and their upper valuations are \(v_{\mathfrak P}\mathfrak b\). Homogeneity supplies a factor \((A')^d\) in \(P(f)\) in addition to (5) with the directional matches. At infinity use the product of the local squared lengths of \(f\) before taking their arithmetic mean. Its geometric mean is \(g(C)(NA')^{2/m}\) by the determinant of \(Of\). The powers of \(NA'\) cancel. Equations (3)–(5) now give (10).

For a rank-one ambient metric write \(q(f)=\operatorname{Tr}(\alpha f\bar f)/n\). On passing from the current field \(K_j\) to \(K_{j+1}\), let \(\delta_j\) be the geometric mean of the new paired embedding energies of \(f\) divided by the geometric mean of the old energies. At deeper levels use the normalized relative traces of the initial \(\alpha f\bar f\). Then \(g(C)/g(L)=\delta_j(N\mathfrak b)^{2/n_j}\), where \(n_j=[K_j:\mathbb Q]\). Write \(b_{\mathfrak P,h}={\bf1}_{h\le v_{\mathfrak P}\mathfrak b}\) and \(z_{\mathfrak P,h}=t_{\mathfrak P,h}/d\), extended by zero off the window. Define the finite sum
\[
 E_j=\sum_{\mathfrak P,h}\log N\mathfrak P
          \left((b_{\mathfrak P,h}-z_{\mathfrak P,h})^2+
                         \frac{z_{\mathfrak P,h}(1-z_{\mathfrak P,h})}{d+1}\right).
\]
It equals \(\log N\mathfrak b-S(\mathfrak b)\). Thus one precomputed window at each level succeeds if
\[
                  \delta_j \exp(2E_j/n_j)\le c
                  \quad\text{at every level for one minimum}.           \tag{11}
\]
For this version only one window per level is needed. Form and factor the polynomial using that level's predictions at every visited node and recurse on the original intersections. One can also try different members of an input menu at different levels. A quasipolynomial number of choices at each of \(O(\log n)\) levels still costs quasipolynomial time in total for a fixed quasipolynomial bound.

For instance, take many seed ideals, compute the directional layers of each at every level, and round the fraction of seeds containing each layer to a multiple of \(1/d\). A factor common to all seeds gets full weight and a factor present in just a few gets a smaller weight. Formula (11) states precisely the required accuracy on the unknown minimum. It makes no distributional assumption linking that minimum to the chosen seeds.

## What a window can certify

At \(n=128,\ p=5233184513,\ \omega=3567123032\), the input menu takes prime windows from the nonminimal LLL rows at the odd reindexings of \(\omega\). An energy-eight row supplies the trial cap seven. At reindexing 89, row 125 has energy ten. For this row \(g\), set \(T=(Rg)P^{-1}\). An energy-seven word \(f\) has \(T=\mathfrak a_P(f)(1-\zeta)R\). With \(t=d\) on all layers, (1) gives \(S_P(f)=\log(N\mathfrak a_P(f)/2)\). The sufficient test at \(c=8/5\) is exactly
\[
                      2\cdot35^{64}<8^{64}|Nf|.
\]
The replay reconstructs the two LLL bases, checks this inequality with integers and independently excludes energies through six. It finds \(f\) in the verification step by trying signed binomial divisions of the energy-ten row. The same reindexed basis also contains a minimum. This fixture verifies that a strictly nonminimal seed can pay for every descendant using its full window, including a spurious dyadic layer. It measures neither runtime of the high-degree form routine nor an advantage over the two simpler searches on this input. [Degree-128 replay](../code/experiments/weighted_divisor_anchor.py)

There is an absolute ceiling on (2) through the score alone: \(S_L(f)\le\log N\mathfrak a_L(f)\) for every choice of distinct layers and weights. In particular (2) requires \(\mu/g(Rf)\le c\) for at least one minimum. At \(n=64,\ p=78977,\ \omega=51892\) all shortest words are signed rotations of \(1+X+X^4-X^{46}\). Their energy is four and their absolute field norm is \(2\cdot257^2p\). Thus \(\mu/g(Rf)>19/10>\sqrt e\). No selection of windows makes (2) certify that input. The same field admits a different sufficient cut. Trying the dyadic prime together with each unordered pair above 257 includes the cofactor of this minimum among 2,080 choices. On that choice all successive ratios \(g(fO_{n/2})/g(fR)\) and their lower-field counterparts are below \(13/8\). The intrinsic line test on the guided ideals therefore gives exact descent. [Degree-64 certificate](../code/experiments/divisor_edge_certificate.py) · [Per-edge guide theorem](TOWER_PANEL_TRANSFER.md)

On this same degree-64 input, rows 27 and 59 of the native reduced basis both have energy five and together generate \(P\). Their cofactor norms are \(10437828481\) and \(1088156161\). They are coprime to one another and both are coprime to \(2\cdot257^2\). Thus even all Galois conjugates of both seed ideals have zero matched log norm at every minimum. Generating the original ideal with short vectors is insufficient to prove the needed overlap. The degree-64 replay checks these gcds directly.

There is a productive next operation on exactly these failed seeds \(a,b\). For \(\sigma(\zeta)=\zeta^3\), factor the norm of \(a\sigma(b)-b\sigma(a)\). It contains 257. Testing the rotations of \(b\) against \(a\) then yields a combination of energy six vanishing at both winning primes over 257. The original LLL basis already has an energy-four row. This calculation establishes that combining two generators can acquire a missing prime even when the entire Galois orbits of their individual norms miss it. The minor theorem explains when a prime at multiple places must be found. An isolated degree-one place need not appear in such a minor. [Input-only determinant search](ORBIT_MINOR_PANELS.md) · [Simultaneous tower pricing over seed spaces](CONTINUOUS_IDEAL_GUIDES.md)

A separate degree-four experiment performs the form step itself. Over the Gaussian field it constructs the coefficient lattice, verifies its index 17, obtains an auxiliary form by exact finite-dimensional search, factors it and minimizes on the resulting lines. At degree eight in the form variables the five child minima are 6, 5, 7, 6 and 5. A direct search in the original four coordinates checks the minimum five and all eight attaining vectors. [Weighted form replay](../code/experiments/weighted_binary_form.py)

The open coverage question is whether, on every input, an affordable family reaches a minimum by (2), by (11), or by a cut with a comparably bounded search tree. The degree-64 calculation distinguishes failure of the score from failure of the tower itself.
