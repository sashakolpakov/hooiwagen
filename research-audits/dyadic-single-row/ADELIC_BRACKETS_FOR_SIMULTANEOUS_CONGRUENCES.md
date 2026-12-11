# List recovery for simultaneous congruences on short marked lattice vectors

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) of dyadic degree \(n\), \(R=O_K\), and let \(L\) have fixed ring rank \(r\) and a positive invariant Gram. Use normalized trace for physical squared energy \(q\). Write \(g(P)=\operatorname{covol}(P)^{2/\dim_{\mathbb R}P}\) and \(s_1(L)\) for the least squared canonical determinant scale. Here \(g(R)=1\). We use the bounded-error expected quantum canonical-filtration algorithm of the [projective bracket theorem](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md). Final membership, grade and agreement tests are exact.

At a completely split prime of polynomial numerical size, suppose the reductions of some shortest vector use at most \(d\) distinct symbols in specified local frames, on any fixed positive fraction of the places. For fixed \(r,d\) the algorithm below finds a shortest vector without knowing its symbols, its exceptional places or its minimum. It works through the full ordinary Hermite bound. The native counterfamily at the end tests this promise on polynomial-bit graphs.

Interpolation with partial agreement has precedent in [Cohn and Heninger's ideal root finding](https://arxiv.org/abs/1008.1284). The [joint value-module audit](../global-unconditional-audit-2026-12-06/Q_ORDERING_JOINT_E_VALUE_MODULES.md) treats local integer-valued polynomials. Here formal integrality on projective discs and simultaneous divisibility of a determinant product give a first-slope estimate on every remaining projective component.

## Finite places in the bracket estimate

In a saturated rank-\(t\) span \(P\), \(t\ge2\), take distinct specified prime ideals \(p\), precisions \(e_p\ge1\), and nonempty finite sets \(\mathcal D_p\) of projective directions in \(P/p^{e_p}P\). A direction is the free line of a primitive vector over the local quotient ring. Write \(q_p=Np\). Charge \(e_p\log q_p\) bits for precision. In each local basis lift every center integrally, normalizing its first unit coordinate to one. This pivot depends only on its mod-\(p\) direction.

For \(S_k=\operatorname{Sym}^k(P^\vee)\) define \(A_k\) to equal \(S_k\) at unspecified places. At \(p\) take the homogeneous degree-\(k\) polynomials for which all coefficients of \(f(v+\pi^{e_p}U)\) are integral for every listed lift. Here \(\pi\) is a local uniformizer and \(U\) has \(t\) formal entries. Changing lifts translates \(U\) integrally. Unit rescalings and local basis changes preserve this condition by homogeneity and invertible substitutions. The degree-\(k\) terms in \(U\) give
\[
 S_{k,p}\subseteq A_{k,p}\subseteq p^{-ke_p}S_{k,p}.
\]
The dual of the local span of the coefficient functionals is \(A_{k,p}\). Use the displayed denominator bound and HNF to impose the finite linear congruences on the bounded global superlattice. A uniformizer can be obtained from an ordinary basis of \(p\) outside \(p^2\). Cleared jet matrices only require truncated local arithmetic, for example through \(p^{2ke_p+1}\) in integral local frames. This is polynomial work for fixed \(k,t\) in field degree, list sizes and written precisions. An unfactored composite modulus would require acquiring or charging its prime-ideal data.

Fix \(N>t\), \(D=\binom Nt\), \(d_0=\binom{N-1}{t-1}\), \(k=hd_0\) for an integer \(h\ge1\). Given \(N\) listed directions with repetitions, let \(\nu_{j,J}\) count distinct projective prefixes modulo \(p^j\) among slots in \(J\). Put
\[
 E_p=\min_{\mathcal D_p^N}\sum_{|J|=t}\sum_{j=1}^{e_p}(t-\nu_{j,J}),\qquad \eta_p=E_p/D.                \tag{1}
\]
Make a tree of the distinct prefixes. If \(a_C\) slots pass through node \(C\), exactly \(D-\binom{N-a_C}{t}\) of the subsets meet it. Subtract from \(e_ptD\) the maximum sum of these counts over all nonroot nodes, root occupancy \(N\), and child occupancies adding to the parent's. Leaf occupancies range from zero to \(N\). Combining two child tables costs \(O(N^2)\), giving the exact minimum in (1) in \(O(N^2)\) operations per edge. This calculation needs no assignments across places.

For each \(J\) the determinant of its columns \(v_i+\pi^{e_p}U_i\) has all formal coefficients divisible by \(p^{\sum_j(t-\nu_{j,J})}\). Cluster columns by successively shorter common prefixes. Connect representatives of the children at their last common prefix, joining distinct mod-\(p\) groups at depth zero. Exactly \(t-\nu_{j,J}\) edges have weight at least \(j\). Subtract each parent column from its child in leaf-first order. With a common unit pivot in each mod-\(p\) group these differences have the stated coefficientwise divisibility, including for repeated centers.

Let \(Y\subset\mathbb P(KP)\) be geometrically integral, spanning, and of positive dimension. Form \(M_k=A_k/(A_k\cap I(Y)_k)\) with the usual quotient Bombieri metric. For the product \(F\) of all \(D\) determinants, the preceding divisibility gives a nonzero integral map
\[
 (\det P)^{-hD}\prod_p p^{-hE_p}\longrightarrow M_k^{\otimes N}.
\]
Indeed every tensor of local Taylor functionals evaluates \(F^h\) to a multiple of \(\pi^{hE_p}\); they span the full dual of \(A_{k,p}^{\otimes N}\). Impose this on the full polynomial space before quotienting. The image over the field stays nonzero since every bracket is nonzero somewhere on the integral variety \(Y^N\). At infinity its squared operator norm is at most \(b_k^N A_{t,N}^{hD}\), where \(b_k=\binom{k+t-1}{t-1}\) and \(A_{t,N}\le1\) is the maximal geometric mean of squared determinants of the \(t\)-subsets of \(N\) unit complex vectors. The [complex bracket proof](PROJECTIVE_BRACKETS_ON_EVERY_COMPONENT.md#an-integral-determinant-product) is unchanged. The tensor-line estimate gives
\[
 s_1(M_k)^{1/k}\,g(P)\ \le\ b_k^{1/k} A_{t,N}^{1/t}\prod_p q_p^{-2\eta_p/(nt)}.                  \tag{2}
\]
Indeed \(Nk=thD\), and \(p^{-hE_p}\) contributes \(q_p^{-2hE_p/n}\) to the squared scale of the source line. Replacing \(b_k\) by \(b_k^2\) also works using the weaker iterated tensor bound. [Gaudron and Rémond, Corollary 5.5](https://lmbp.uca.fr/~gaudron/art10.pdf)

## Partial agreement and recovery of actual words

Let a candidate line have primitive local direction \(z_p\) and let \(m_p\) be the greatest depth through which it agrees with some center, with zero for a miss already modulo \(p\). Put \(T=\prod_p q_p^{e_p-m_p}\). At each matched prefix normalize both directions in the shared unit chart. Substituting \((z_p-v)/\pi^{e_p}\) in an integral jet gives valuation loss at most \(k(e_p-m_p)\). At depth zero the global denominator bound gives the same estimate. For any \(0\ne w\) on that line in \(P\), put \(\mathfrak a=P^\vee(w)\). Evaluation of \(M_k\) at \(w\) lands in \(\mathfrak a^k\prod_p p^{-k(e_p-m_p)}\), while its squared operator norm at embedding \(\sigma\) is at most \(H_\sigma(w)^k\). Here \(H_\sigma(w)\) is the local squared Hermitian length, with geometric mean \((N\mathfrak a)^{2/n}g(P\cap Kw)\).

In particular, if \(g(P\cap Kw)\le B_0\) and \(T\le T_0\), a sufficient strict cutoff is
\[
       B_0\, T_0^{2/n}\, s_1(M_k)^{1/k}<1 .                       \tag{3}
\]
A nonzero evaluation of the first semistable term would admit a unary quotient with squared scale at most \(s_1(M_k)\). Its image in the indicated ideal has scale at least \((N\mathfrak a)^{2k/n}T^{-2k/n}\). The operator norm and the geometric mean identity contradict (3). A nonzero class in this term therefore gives a polynomial vanishing on every sought line, whose restriction to \(Y\) is nonzero. [Canonical evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Intersect and take reduced components over \(K\). On a \(K\)-irreducible component with several geometric components all \(K\)-points are singular, so pass to the singular locus. Both operations lower the dimension. When its span decreases to \(P'\), saturate in the original lattice. Locally choose a retraction onto this direct summand by basis extension. Project the original centers, retain just primitive projections, and normalize. If every projection is nonprimitive at a place, use one arbitrary primitive center in the smaller span. A target in the summand primitive there is primitive in the original span. Every original match to positive depth projects to a primitive match through at least that depth; nonprimitive projections had no such match with a target in this span. Depth-zero misses still satisfy the original error budget. In particular this procedure also works when full-depth intersection of every original disc with the child would be empty. Computations can start afresh from original coordinates in every span.

An algorithm for specified lists and cap applies (3) in each positive-dimensional component, reporting an unresolved component if this test fails. When it passes throughout, dimension descent produces a bounded list of field lines. Each cut uses the actual quotient metric. Constant \(t,N,h\) bound all algebraic degrees and the number of branches independently of the number of places or assignments. Forming all component equations, local frames, and HNF projections has polynomial bit cost at these degrees. Canonical filtration on bounded ring rank gives total \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\), with fixed parameters in the constants and all lists in \(\beta\). A projective line alone can still contain a hard unary search at a large physical cap.

For actual words \(x\in L\) with affine cap \(q(x-y)\le B\), use the tagged lattice \(L\oplus R\) with local form \(H(x-zy)+\lambda |z|^2\) for the fixed target \(y\) and \(\lambda>0\). Encode each local absolute symbol \(a\) as \([a:1]\). The line of \((x,1)\) has scale at most \(B+\lambda\); its tag-one representative is unique. In any rank-\(t\) span with a nonzero tag, the pure kernel and integral tag image give \(g(P)^t\ge s_1(L)^{t-1}\lambda\). A span with zero tag is discarded. At a zero-dimensional \(K\)-point solve the linear condition tag one, then check the original lattice, physical cap and original local tests. Thus the output includes every matching physical word even at a high radius whenever the cutoff succeeds throughout. Every failure and every empty child is charged.

## An input-only promise at the ordinary shortest-vector radius

Take \(y=0\), and compute a rational power of two \(\lambda\) with \(s_1(L)\le\lambda\le2s_1(L)\) from the canonical filtration. Use \(B=rn\lambda\). The ordinary Hermite bound on the first term of real dimension at most \(rn\) gives \(\mu(L)\le rn\,s_1(L)\le B\). Consequently \((B+\lambda)/g(P)\le 2(rn+1)\) on every tagged span. Given a split rational prime \(\ell\), choose written or deterministically computed local frames of \(L/pL\simeq\mathbb F_\ell^r\) at the \(n\) primes \(p\mid\ell\). The statement concerns these frames; a frame can be computed even when \(L\) is nonfree.

Fix an alphabet bound \(d\ge1\), choose \(N>\max(r+1,2d)\), and take, for example, \(h=1\) in every rank \(2\le t\le r+1\). Write \(C_r(d)\) for the maximum of \(b_k^{2/k}\) over these ranks and degrees. Choose
\[
 \epsilon\le\frac{1}{4d(r+1)},\qquad
 \ell^{1/(2d(r+1))}>2 C_r(d)(rn+1).                             \tag{4}
\]
Such a completely split prime of polynomial numerical size can be found deterministically. Take a power of two \(M\) divisible by \(2n\) and larger than the required lower bound on \(\ell\). Search for the first prime congruent to 1 modulo \(M\). Linnik's bound puts it below \(M^{O(1)}\); trial primality tests and finding a primitive \(2n\)-th root by scanning \(\mathbb F_\ell\) are polynomial here. The \(n\) odd powers give all local factors. This construction prices failures as well as the successful prime. [Effective least-prime bound used in the phase algorithm](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

Enumerate all sets of at most \(d\) symbols of \(\mathbb F_\ell^r\) (at most \((1+\ell^r)^d\) trials). Supply that same set to all \(n\) places and allow \(\lfloor\epsilon n\rfloor\) misses. In a smaller span each projected menu still has at most \(d\) entries. For any assignment of the \(N\) slots, the probability that two distinct uniformly selected slots agree is at least \((N-d)/(d(N-1))\ge1/(2d)\), by Cauchy–Schwarz on the occupancies. In a uniform \(t\)-subset the number \(t-\nu\) is at least the indicator of a collision between a uniformly chosen pair inside it. Thus \(\eta_p\ge1/(2d)\) in *every* positive-dimensional span, and \(T_0\le\ell^{\epsilon n}\). Equations (2) and (3) now use the net gain
\[
                  \ell^{1/(dt)-2\epsilon}\ \ge\ \ell^{1/(2d(r+1))}.
\]
Condition (4) proves that every required cut succeeds. Enumerate the returned nonzero words, verify them, and take the cheapest. **If one global minimum uses at most \(d\) symbols outside those exceptions, the result is a global minimum.** More generally the procedure lists every word through \(B\) with that alphabet property. Its correctness under the promise does not require knowing which places match, or whether other minimum orbits meet the promise. With the stated success probability, an empty output certifies absence of matching nonzero words through this cap.

The same proof works for different lists at different places, provided each contains at most \(d\) symbols. They may come from a quasipolynomial family computed from the input with its full Gram. For example, take up to \(d\) vector polynomials in the specified \(2n\)-th root modulo \(\ell\), each of degree at most \(j\). Enumerating their coefficients costs \(\ell^{rd(j+1)}\); \(j=O(\log n)\) retains the stated complexity. The adversarial choice of which polynomial supplies the symbol can vary by place. All these prices include the enumeration of candidate predictors. This result does not require factoring the ideals generated by words.

## Fewer correct predictions suffice

For \(e_p=1\) at all places above one split prime, fix **any** agreement fraction \(0<\delta\le1\). At every such place replace \(A_{k,p}\) by \(A_{k,p}\cap p^{-u}S_{k,p}\), \(0\le u\le k\). This trades some bracket divisibility for a smaller denominator at a missed place. The new local dual is generated by the old dual and \(p^u S_{k,p}^{\vee}\), by duality of intersection over a DVR. Each generator tensor evaluating \(F^h\) extracts coefficients at listed centers in some \(m\) slots. The remaining \(N-m\) slots extract ordinary coefficients and contribute \(u(N-m)\) to its valuation. Two centered slots agreeing modulo \(p\) make the determinant on any subset containing both divisible by \(p\), independently of the other formal columns.

Choose a uniform \(t\)-subset and then two distinct ordered slots in it. The probability that both slots are centered and agree is at least \(\max(0,m(m-d))/(dN(N-1))\), by the occupancies of at most \(d\) centers. The fraction of subsets with a collision is at least this probability. All generator tensors gain at least the minimum \(W\) over \(0\le m\le N\) of
\[
             u(N-m)+hD\frac{\max(0,m(m-d))}{dN(N-1)} .
\]
Round this lower bound up to impose an integral level. With \(f=m/N\), \(\rho=u/k\) and \(Nk=thD\),
\[
 \frac{W}{Nk}\ge\min_{0\le f\le1}
       \left[\rho(1-f)+\frac{f^2}{td}\right]-\frac1{t(N-1)}.       \tag{5}
\]
Indeed the raw collision fraction differs from \(f^2/d\) by \((f^2/d-f)/(N-1)\). The proof of (2) now gives the squared-scale gain \(\ell^{2W/(Nk)}\) over all \(n\) places. A missed place costs at most \(u\) in the evaluation valuation, so the total squared-scale loss is at most \(\ell^{2\rho(1-\delta)}\).

Take \(\rho_*=2\delta/(td)\le1\). The minimum of \(\rho_*(\delta-f)+f^2/(td)\) is attained at \(f=\delta\) with value \(\delta^2/(td)\). Choose fixed \(N>\max(t,2d)\) and \(h\) with \(1/[t(N-1)]+1/k\le\delta^2/(2td)\), and put \(u=\lfloor k\rho_*\rfloor\). Rounding changes the expression by at most \(1/k\). After accounting for errors the net squared-scale gain is at least \(\ell^{\delta^2/(td)}\). Take these parameters in each rank, \(C=\max_t b_k^{2/k}\), and choose the polynomial-size split prime so that
\[
                       \ell^{\delta^2/((r+1)d)}>2C(rn+1).          \tag{6}
\]
Then the construction passes the strict test in every positive-dimensional tagged span, using the clipped denominator bound in (3). Retractions preserve at least the original \(\lceil\delta n\rceil\) agreements without increasing list size. Thus one shortest vector agreeing on **any fixed positive fraction** of the places suffices, even with arbitrary incorrect predictions elsewhere. Unknown common alphabets and the polynomial predictors above are included. The constants in the runtime and polynomial prime search depend on the fixed \(r,d,\delta\).

## A native test of predictor acquisition

Consider \(R=\mathbb Z[X]/(X^n+1)\), \(Q=n^2\), and \(y=Hx\bmod QR\) in the ordinary two-track coefficient metric. Fix \(H\bmod4R\) and draw its higher digits uniformly. In \(B_*=2nQ<Q^2\) for large \(n\), every nonzero word has nonzero first arm. For each *fixed* first arm of squared norm \(\le B_*\), the probability that any compatible second arm gives a word through \(B_*\) is at most \((C_0/\sqrt n)^n\) with absolute \(C_0\). Indeed let \(D_x\) be the largest power of two dividing every coefficient of \(x\), and set \(b=Q/D_x\). Then \(D_x\le\sqrt{B_*}\), \(y\in D_xR\), and for any proposed \(y/D_x\) the chance of compatibility is at most \((8/b)^n\) by the [valuation incidence bound](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md#a-dimension-and-degree-estimate). The number of integer \(n\)-vectors of length \(\le\sqrt{2nQ}/D_x\) is at most \([C_1(1+\sqrt Q/D_x)]^n\), by thickening with disjoint unit cubes and the ball volume. The product is \([8C_1(D_x/Q+1/\sqrt Q)]^n\le(C_0/\sqrt n)^n\).

For a split \(\ell\) with \(\ell^\delta>2\sqrt{B_*}\), take any preassigned table of at most \(d\) suggestions for the first arm in the physical power-basis evaluation frames. Choose \(s=\lceil\delta n\rceil\) places and one letter at each. At most one first arm through \(B_*\) has those values. Otherwise a nonzero difference \(z\) belongs to the product ideal of norm \(\ell^s\). Parseval and AM–GM give \(q_0(z)^{n/2}\ge |N_{K/\mathbb Q}(z)|\ge\ell^s\), whereas \(\sqrt{q_0(z)}\le2\sqrt{B_*}\). A table therefore admits at most \(\binom ns d^s\) first arms even with totally free residues elsewhere.

For \(V\) such tables the probability of any nonzero word through \(2nQ\) agreeing with some table on \(\delta n\) places is bounded by
\[
                    V\binom ns d^s(C_0/\sqrt n)^n.                 \tag{7}
\]
The tables, primes and first-arm frames must be fixed independently of the higher digits of \(H\), or selected adaptively from such a prior bank. For \(\log V=O(\log^2 n)\) and fixed \(d,\delta\) the upper bound is \(n^{-n/2+o(n)}\). This includes enumerating every candidate small alphabet and the stated bounded-degree predictor coefficients. The systematic native frame \((x,(y-Hx)/Q)\) retains this physical first coordinate even when its second coordinate depends on \(H\). Minkowski's bound ensures a minimum occurs through \(B_*\). The [native minimum estimate](NATIVE_GRAPH_HALF_PROJECTIONS.md) also gives \(\mu>nQ/(\pi e)\) with high probability over a fixed unit prefix such as \(1+2X\bmod4\). Hence these failures occur on high-ratio inputs.

A complementary check uses unrestricted local data. At odd \(p\), \(2n\mid q_p-1\), since reduction preserves the order of a prime-to-residue-characteristic root of unity. With \(N\) fixed and \(n\) large one can assign all slots distinct mod-\(p\) directions from the full list, giving \(E_p=0\). At the unique dyadic prime sample uniform directions through depth \(e\). At depth \(j\) there are \(M_j=(2^t-1)2^{(j-1)(t-1)}\) prefixes of equal probability. The deficiency \(t-\nu\) is at most the number of colliding pairs, giving \(\eta_p\le\binom{t}{2}\sum_{j=1}^e1/M_j=O_t(1)\) at every precision. Thus the dyadic prefix factor in (2) is at most \(2^{O_t(1/n)}\).

The interpolation uses the full Gram to price each component. The outstanding general step is obtaining predictors from that Gram which cover a minimum on enough places, or finding another way to select the minimum. Formula (7) rules out coverage by a fixed quasipolynomial bank of predictions in the physical input frame.

## Acquiring lists by propagating local information from the Gram

The predictor condition can also be tested using priced necessary relations among local residues. For example, an input-computed first filtration term on conjugate coordinates supplies equations when its evaluation norm test succeeds. Normalize these equations in the local frames and reduce them at the split places. This gives explicit relations on a bounded number of sites. Their validity for all words through the cap is required for a completeness certificate. [Construction of necessary relations](FUNCTIONAL_DEPENDENCIES_AT_SPLIT_AND_RAMIFIED_PLACES.md#one-completely-split-prime)

Enumerate all subsets of at most \(c\) seed sites and their possible absolute values in \(\mathbb F_\ell^r\). For each assignment start every other domain at the full alphabet. On each relation replace any domain by its intersection with the projection of the tuples consistent with the current domains. An empty domain rejects that seed assignment. Iterate to stabilization; each strict change deletes a value, so at most \(n\ell^r\) strict changes occur. At arity at most \(a\), the full cost for a polynomial number of relations, inclusive of false assignments, is \((n\ell^r)^{O(c+1)}\ell^{O(ra)}\operatorname{poly}(\beta)\) before the bracket calls. If the domains have at most \(d\) elements on at least \(\lceil\delta n\rceil\) sites, take their lists, use any singleton on the remaining sites, and run the clipped decoder. On the assignment of a true word every deletion is sound. If a single seed set gives this coverage or rejection on every assignment, the union of decoded words is the complete physical ball. An unresolved assignment can be reported explicitly. If only the assignment of a minimum passes, taking the cheapest verified nonzero result still works under that weaker promise. No complete local consistency test is needed for these implications. For polynomial numerical \(\ell\), \(a,c=O(\log n)\) and fixed \(r,d,\delta\), the total is quasipolynomial.

The same procedure can use a *function* of a site's letter as its domain when the induced relation is available: compute the image of every table, propagate image values, then take all preimages of the surviving values. Count actual preimage sizes before invoking (6). For instance a determined \(m\)-th power has at most \(m\) scalar preimages for \(m>0\), with zero included when appropriate. Distinct places can make different root choices. A single-valued rule on these powers on just one large Galois orbit can thus suffice even when the full-letter continuation branches at every step. For a condition involving only complex conjugation, however, the place orbits of a split prime have size two: pinning \(c\) sites in disjoint pairs can constrain at most \(2c\) sites if each other pair has full single-site projections. Positive-fraction coverage in that model requires linearly many seeds. The intrinsic-direction test gives a second limitation on automatic acquisition. [Intrinsic slope filters](INTRINSIC_SLOPE_FILTERS_FOR_PROJECTIVE_CRT.md)

A size check clarifies the gain from this propagation. In the ordinary ball of \(L\) through \(B\), if two distinct words agree at \(j\) split places then their nonzero difference lies in \(JL\), \(NJ=\ell^j\). Every saturated field subspace's determinant scale is multiplied by \((NJ)^{2/n}\) under this ideal multiplication, as follows from localization and its rank. The squared norm of the difference is at least \(s_1(L)\ell^{2j/n}\). Thus \(j/n\le\theta=\log_\ell(2\sqrt{B/s_1(L)})\). For a fixed table of \(d\) letters per site, select exactly \(s\) hits for each of \(M\) matching words and put \(\delta'=s/n\). Counting colliding pairs in the \(nd\) possible site/letter buckets bounds \(M^2\delta'^2/d-M\delta'\le\theta M(M-1)\). Hence if \(\delta'^2/d>\theta\),
\[
                  M\le\frac{\delta'-\theta}{\delta'^2/d-\theta}.
\]
The count alone gives no procedure for finding the \(M\) words. The clipped interpolation constructs them. This distinction is important when the total number of possible assignments to the inferred local domains is exponential.

## Whole local sublattices as alternatives

There is also a finite-content calculation that avoids tabulating all the letters on an affine or projective hyperplane. In local coordinates let a menu consist of full sublattices \(T_a\subset P_p\), specified by bases \(B_a\). For example, lift a linear subspace modulo \(p^e\) to its full inverse image, using the tag for affine constraints. Set
\[
 A_{k,p}=\bigcap_a\operatorname{Sym}^k(T_a^\vee)
                   \ \cap\ p^{-u_p}S_{k,p}.
\]
The last intersection is optional. For a point-disc centered at \(v\), take \(T_a=R_pv+p^eP_p\). Its ordinary symmetric dual is exactly the coefficient-integral jet module of that disc: use a basis beginning with \(v\), set its coordinate to one, and substitute \(\pi^e U\) in all transverse coordinates. Each transverse monomial isolates one coefficient by homogeneity.

Include the option \(0\) with \(B_0=I\) only when clipping is used. For an assignment \(a_1,\ldots,a_N\) and a subset \(J\), let \(m_J\) be the minimum valuation of the \(t\)-by-\(t\) determinants obtained by taking one basis column from each \(B_{a_i}\), \(i\in J\). Then the maximal common divisibility of \(F^h\), measured in the full local tensor coefficient lattice before its quotient by \(I(Y)\), is exactly
\[
 W_p=\min_{a_1,\ldots,a_N}
       \left(u_p\#\{i:a_i=0\}+h\sum_{|J|=t} m_J\right).          \tag{8}
\]
Indeed the dual is a sum of the respective dual coefficient modules. In a tensor of their generators, choose a local basis for every selected summand. Slot \(i\) then reads coefficients after substitution \(X_i=B_{a_i}U_i\), with an additional factor \(\pi^{u_p}\) for option zero. The coefficients of the single determinant on \(J\) are its mixed column minors, since its slots have independent formal variables. Content valuation adds under polynomial products over a DVR, by reducing primitive factors modulo \(p\). The minimum valuation of the resulting coefficients is attained on a tuple of coefficient extractions. Taking the minimum over all assignments proves both inequalities in (8). Fixed \(N,t,h\) give polynomial cost in the number of written alternatives and in their binary matrices, with no enumeration of the residue-field points inside the subspaces. A zero determinant has valuation \(+\infty\); full lattice rank ensures some mixed determinant is nonzero.

Use (2) with the finite factor \(\prod_p q_p^{-2W_p/(nNk)}\). At an actual primitive generator \(z_p\), let \(b_a\) be the least nonnegative integer with \(\pi^{b_a}z_p\in T_a\). The evaluation loss at that place is at most \(\min(u_p,k\min_a b_a)\), omitting \(u_p\) if unclipped. On a smaller saturated span \(P'\) one can use \(T_a\cap P'_p\) directly. For vectors in the child each \(b_a\) is preserved, while its bracket gain can be recomputed from the new bases. Large allowed subspaces may fill the child, so one must pay for that branch or prove its new cutoff. Rank-one tagged leaves are read exactly.

In particular, with just one alternative at every place and without clipping, the global coefficient lattice is precisely \(\operatorname{Sym}^k(T^\vee)\) for the lattice \(T\) obtained by imposing all the sublattice conditions. Formula (8) at \(p\) becomes \(hD\,v_p(\det B_1)\). Its contribution changes \(g(P)\) in (2) to \(g(T)\), using \([P:T]=\prod_p q_p^{v_p(\det B_1)}\). Consequently reintroducing the original linear graph congruences as new finite-place information in this construction just reconstructs the ordinary bracket calculation on the graph lattice. This identifies exactly where a proposed use of the native modulus would count its index twice.

## Predictors computed from the finite Gram matrices

High-minimum native graphs admit a marked Gram presentation agreeing with that of the identity graph through any prescribed finite precision. At every prescribed odd prime the first coordinate still reduces to the original physical first arm.

Take \(Q=n^2\), \(H\) uniform above \(1\bmod16R\). For a small absolute \(c>0\) the graph has \(\mu>cnQ\) with probability \(1-\exp(-\Omega(n))\). At cap \(cnQ\), stratum \(D_x\) as in (7), the number of reduced pairs of norm at most \(\sqrt{cnQ}/D_x\) is bounded by \([C_2(1+\sqrt{cQ}/D_x)]^{2n}\) by disjoint-cube volume. Each pair whose first arm after division is outside \(2R\) has incidence probability at most \((32D_x/Q)^n\) using prefix 16 in the valuation bound. Since \(D_x\le\sqrt{cnQ}\), the product is at most
\[
 [32C_2^2(D_x/Q+2\sqrt{c/Q}+c/D_x)]^n\le[32C_2^2(c+o(1))]^n .
\]
Choose \(c\) so the base is below \(1/2\) and sum over \(O(\log n)\) strata. The fixed-first-arm estimate at the larger cap \(2nQ\) also holds with an adjusted absolute constant. The identity graph has squared minimum 2.

Write \(C_h=\left(\begin{smallmatrix}1&0\\h&Q\end{smallmatrix}\right)\), \(G_h=C_h^*C_h\) in Hermitian notation. The ordinary Gram follows by coefficient representation. Given any modulus \(2^aD_0\), \(D_0\) odd, we can construct \(U\in\mathrm{SL}_2(R)\) with
\[
 U^*G_HU\equiv G_1\bmod 2^aD_0R,\qquad C_H U\equiv C_1\bmod D_0R .
\]
This presents the original physical graph with its same squared minimum and determinant scale \(Q\). Multiplication by the root of unity has the same ordinary matrix throughout.

In the dyadic completion take the real unit \(v\) with \(v^2=(1+H\bar H)/2=1+8b\) and \(v=1\bmod4\). Compute \(v=1+4z\) by lifting \(z+2z^2=b\), whose derivative is a unit. Use
\[
 U_2=\begin{pmatrix}1/v & Q(1-\bar H)/(2v)\\0&v\end{pmatrix},
 \qquad U_o=\begin{pmatrix}1&0\\\frac{1-H}{Q}&1\end{pmatrix}.
\]
The first is integral over the dyadic ring, has determinant one and satisfies \(U_2^*G_H U_2=G_1\) by multiplication. The second satisfies \(C_H U_o=C_1\) and is integral at all odd places. At infinity the two field bases also express an isometry. Thus the marked Hermitian genus is the same.

Reduce the matrices modulo \(2^a\) and \(D_0\) respectively. The dyadic upper triangular matrix is a product of a shear and a unit diagonal, itself a bounded product of elementary shears. Indeed \(E_{12}(t)E_{21}(-t^{-1})E_{12}(t)\) times the inverse of that word at \(t=1\) gives \(\operatorname{diag}(t,t^{-1})\). Lift each dyadic shear parameter to \(R\) with residue zero modulo \(D_0\). Append the odd shear lifted with residue zero modulo \(2^a\), omitting a trivial modulus. This gives the claimed integral \(U\) in polynomial bit time in \(n,a,\log D_0,\log Q\), without factoring \(D_0\). Both Grams have ordinary content two. To compare primitive Grams after dividing by two, construct at one extra dyadic bit.

In particular \(D_0\) may include every odd prime up to a fixed polynomial in \(n\), each to a prescribed polynomial bit precision, while \(\log D_0=\operatorname{poly}(n)\). For any predeclared procedure, a quasipolynomial bank of predictor tables obtained only from those Gram residues, the fixed mark and common precision metadata is independent of the hidden \(H\). At every split prime in \(D_0\) a named symbol in an absolute local frame constructed from those data determines a predicted first physical coordinate, since \(C_HU=C_1\bmod D_0\). Thus (7) applies even to adaptive joint queries to all these finite Gram data. The high input and the identity graph can have squared minima separated by a factor \(\Omega(n^3)\) with identical answers to those queries. The precision schedule is prescribed before constructing the input. Choosing a new modulus using the full integer entries or reducing the basis in the Archimedean metric is outside the comparison. Local marked isometries also enter the [scalar graph compiler](../../SCALAR_GRAPH_FRAME_INDEX.md). The local transport is related to the [fixed-five construction](FIXED_FIVE_UNITARY_TRANSPORT.md); here the presentation also fixes the first physical arm at the odd prediction places.

As a finite arithmetic check, take \(n=8,\ Q=64,\ H=1+16X+32X^3-16X^5,\ a=15,\ D_0=17\cdot97\). Using the dyadic unit diagonal decomposition above and the odd shear, exact negacyclic polynomial arithmetic gave determinant one, \(C_HU=C_1\bmod1649\), and equality of every Gram entry modulo \(54{,}034{,}432\). This checks the basis change and its two different congruences; the minimum separation follows from the asymptotic incidence proof.

## Recovering a bounded recurrence without knowing any local symbols

There is a full-Gram source of coordinates for a different structural promise. Compute the square, integral, equivariant reading frame on the retained canonical prefix at the input-derived incumbent. It sends every shortest vector to \(r'\le r\) elements \(z_i\in R\), is rationally injective on that prefix, and bounds their coefficient norms by a numerical polynomial in \(rn\). Cauchy–Schwarz gives a common polynomial house bound \(U\) (the house is the maximum absolute value over complex embeddings). Any written frame and valid bound through a cap can be used in its place. [Frame construction](../../TIGHT_ORBIT_READINGS.md) · [Prefix and physical inverse](../../PRIMITIVE_PAIRED_FRAMES.md)

Let \(\sigma(\zeta)=\zeta^5\), of order \(n/2\) and fixed field \(\mathbb Q(i)\) for \(n\ge4\). Fix \(k\ge1\). For a single integral lane \(z\) consider \(\Delta=\det[\sigma^{i+j}z]_{0\le i,j\le k}\). If this matrix is singular modulo at least \(\delta n\) primes above a completely split \(\ell\), then either \(\Delta=0\) or \(|N\Delta|\ge\ell^{\delta n}\). Hadamard gives \(|N\Delta|\le(\sqrt{k+1}\,U)^{(k+1)n}\). Thus \(\ell^\delta>(\sqrt{k+1}\,U)^{k+1}\) forces an exact zero. This hypothesis permits different local recurrence coefficients and different sets of places for every lane.

The difference determinant vanishes exactly when \(z,\sigma z,\ldots,\sigma^k z\) are dependent over the fixed field. This is the Casoratian criterion: divide each row by the corresponding conjugate of a nonzero last column, subtract consecutive rows and induct on the number of columns, using \(\ker(\sigma-1)=\mathbb Q(i)\). See the [folded physical-word relation search](UNKNOWN_FOLDED_WORD_RELATIONS.md#eliminating-the-unknown-coefficients) and its [modular cost audit](FOLDED_MODULAR_COST_AUDIT.md). A relation of least degree gives a \(\sigma\)-invariant span of the full orbit of dimension at most \(k\); this includes \(z=0\). On this span \(\sigma\) has finite dyadic order and is diagonalizable. Each eigenvalue of order \(2^a\) has degree at least \(\varphi(2^a)/2\) over \(\mathbb Q(i)\), hence \(2^a\le4k\). Put \(l=\min(n/2,2^{\lfloor\log_2(4k)\rfloor})\). Every such \(z\) belongs to the same explicitly computable field \(E=\operatorname{Fix}(\sigma^l)\), of ordinary degree at most \(8k\).

Intersect the prefix integrally with the inverse image of \(E^{r'}\) under the reading frame. This is a homogeneous lattice of ordinary dimension at most \(8kr\). Solve its nonzero shortest-vector problem in the original metric by a deterministic single-exponential ordinary SVP algorithm, discarding a zero section. One may also try independent signed-root multipliers on the lanes before applying this test, at most \((2n)^r\) trials. If some minimum meets the stated local rank condition on all lanes after a tried shift, the cheapest returned word is an original minimum. The algorithm itself need not find the prime, the sites, their values, or the recurrences. For \(k=O(\log^2 n)\) its time including frame acquisition is \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\). A missing low-dimensional section containing a minimum remains a genuine coverage issue. This corollary explains one case where global acquisition can replace prediction of local letters altogether.
