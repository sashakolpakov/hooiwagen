# Exact joint occupancy of local product rays on a guarded compiler

Alexander Kolpakov

On the unary one-delay compiler the first arm is much shorter than its dyadic modulus. This permits an exact joint search for a collection of local product conditions. The cost depends on a finite group index computed **before** searching, at a modulus just above twice the squared first-arm cap. One qualifying ray need not prescribe a product value. Several readings may reduce the joint index even when their separate indices are large.

## Physical and local data

Use the dyadic field \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(\pi=1-\zeta_{2n}\), \(G=\operatorname{Gal}(K/\mathbb Q)\), and \(Q=2^b\). Normalize \(v(\pi)=1\), set \(e=nb\), and use \(q_0\) for squared coefficient norm. The guard provides a known integral numerator ideal \(N\), an exact rational field multiplier \(V\) integral at two, and a physical incumbent \(L\). The graph words through \(L\) are exactly the pairs \((x,Vx)\) with \(x\in N\) and \(q(x)=q_0(x)+q_0(Vx)\le L\). All have \(q_0(x)\le B_x\). In the one-delay construction with odd denominator \(m\), take \(B_x=2m^2\): the published upper and lower metric comparisons give \(q_0(x)\le m^2[1+(D+K_0)^2]/[1+(D-K_0)^2]<2m^2\), where \(K_0\) is its operator bound. The rational multiplier and numerator are recoverable from the compiler output. [One-delay compiler and recovery](ONE_DELAY_DYADIC_FIRST_MINIMUM.md)

Choose the least power of two \(P>\max(16,2B_x)\); the compiler already has \(P\le Q\). An affordable nonzero first arm has \(a=v(x)<v(P)\), since the norm bound gives \(q_0(x)\ge2^{2a/n}\). Put \(T=e-a\), \(t=v(P)-a>0\) and \(u=x/\pi^a\). For each valuation the supplied conditions have the form
\[
             \chi_{D_i}(u)\in c_i S_{i,T},\qquad
 \chi_D(u)=\prod_{\sigma\in G}\sigma(u)^{D_\sigma}.
\]
Here \(U_j=(\widehat R/\pi^j)^\times\), \(S_{i,j}\) is the image in \(U_j\) of the local units of a supplied subfield \(E_i\), and \(c_i\in U_T\). The centers can depend on \(a\). A failed valuation test gives an empty branch. A separately homogeneous polynomial in the pairs \((\sigma x,\sigma y)\) gives this test by evaluating its unit part at the graph direction and removing the known powers of \(\pi\); the exponents are the slot multidegrees. Ratios of such unit readings allow signed exponents. The physical numerator metric is used throughout. [Exact normalization and admissible ray data](HOLOMORPHIC_PRODUCT_RAYS_IN_A_DYADIC_GRAPH.md)

## Computing the number of joint branches

Let \(E=\bigcap_i E_i\), \(d=[E:\mathbb Q]\), and write \(S_j\) for its unit image. Every subfield is Galois-stable. Solve the simultaneous finite-group equations for one \(u_0\) or establish inconsistency. The homogeneous kernel and its earlier image give the integer
\[
 M=\bigcap_i \chi_{D_i}^{-1}(S_{i,T})\subseteq U_T,\qquad
 \kappa_a=[\operatorname{im}(M\longrightarrow U_t):S_t].
 \tag{1}
\]
The index exists because \(S_T\subseteq M\) and \(S_T\twoheadrightarrow S_t\).

These operations take deterministic polynomial bit time, including computation of \(\kappa_a\) in binary. Use generators \(1+\pi^j\), \(1\le j<T\). Stripping successively the binary leading digits gives a unique expansion with exponents zero or one. Express each generator's square in later generators to obtain a triangular abelian presentation of determinant \(2^{T-1}=|U_T|\). Use the same procedure in each local subfield with its uniformizer and its required precision \(\lceil T[E_i:\mathbb Q]/n\rceil\); express the resulting generators in the ambient presentation. Finite Galois actions and signed binary powers are computable there. Integer normal forms now give the joint coset, kernel, reductions, and a Smith presentation of (1) with lifts of its generators. Enumerating its \(\kappa_a\) elements is charged separately. The trivial group at precision one needs no generators. [Related unit-group lifting in a native graph](JOINT_MULTIPLICATIVE_EXPONENTS_ON_A_DYADIC_GRAPH.md)

For each quotient representative \(r\) the associated earlier family is exactly
\[
                x\in \pi^a u_0r\,(1+\lambda\widehat O_E)\pmod{PR},
                \tag{2}
\]
where \(\lambda\) is an \(E\)-uniformizer. The local units are this additive affine coset because the residue field is binary. Integral representatives of \(u_0r\) and an ordinary basis of \(O_E\) express (2) using at most \(d\) generators. The disjoint union of these families is the full projection of the fine local conditions, before imposing the physical constraints.

## Why the cheapest representative decides exact fine occupancy

Intersect (2) with \(N\) and the exact valuation coset \(\pi^a+\pi^{a+1}R\). Find a least-cost physical word in this branch with \(q_0(x)\le B_x\) and \(q(x)\le L\), or establish emptiness. Build the affine hulls of the affordable coordinate prefixes using the first-arm cap \(B_x\) and the projections of the original affine lattice. Their difference minors of order \(h>d\) are divisible by \(P^{h-d}\), since their differences modulo \(P\) have at most \(d\) generators. The cited prefix algorithm therefore works in dimension at most \(4d+1\) with \(B_x/P<1\). At the last stage impose the full positive rational form \(q\) and minimize it by bounded convex integer optimization and binary search. The affine hull equations are computed from actual bounded integer witnesses. [Bit complexity of the prefix search](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

If \(x,x'\) are any two affordable members of this coarse branch, for every \(\sigma\in\operatorname{Gal}(K/E)\) equation (2) gives
\[
                   x\sigma(x')-x'\sigma(x)\in PR .
\]
Indeed the two scalar residues multiplying \(\pi^a u_0r\) belong to the fixed subfield. Each coefficient of the difference has absolute value at most \(2\sqrt{q_0(x)q_0(x')}\le2B_x<P\) by Cauchy–Schwarz for negacyclic convolution. The difference is zero. All these nonzero first arms lie on **one actual \(E\)-line**. Their pairwise ratios are dyadic \(E\)-units because their valuations agree. Multiplying \(u\) by such a unit preserves every full-precision predicate. Test the least word once: if it fails, no affordable word in the branch meets the fine predicates; if it passes, it minimizes their conjunction there. Output the least passing word or certify that the stated local restrictions have no word through \(L\).

Including all rejections, the bit cost is
\[
 (d+2)^{O(d+1)}\operatorname{poly}(\beta)
             \sum_{a<v(P)}(1+\kappa_a),
 \tag{3}
\]
with \(\kappa_a=0\) on inconsistent branches. Here \(\beta\) includes all written rays, the compiler, and the cost of evaluating their normalized data at that precision. A bank of alternative tuples pays the sum of (3) over its tuples. Coverage of one graph minimum suffices for unrestricted minimum recovery on that input.

There is a converse comparison for acquisition. Record \(Ex\) for each occupied passing class: the resulting list of at most \(\sum_a\kappa_a\) explicit field lines contains every locally covered winner, at the same cost. Conversely, a supplied line \(zE\) containing a winning first arm gives the reading \(F(x,y)=x\) with center \(z\) and \(\kappa_a=1\) on each consistent valuation. If an ordinary product is required, use \(F=x(y+cx)\) with \(V+c\) a dyadic unit and center \((V+c)z^2\); it has the certificate below with \(v=1\). Thus an input-only supplier of local ray banks with quasipolynomial total cost (3) yields a supplier of small-subfield lines at that cost, and conversely a quasipolynomial list of such lines gives a bank. Both comparisons require coverage of a graph minimum.

## A group-ring certificate and the price of additional precision

Put \(J=\operatorname{Gal}(K/E)\), \(J_i=\operatorname{Gal}(K/E_i)\), and let \(\mathcal A\subset\mathbb Z[G]\) be the ideal generated by \((\tau-1)D_i\) for generators \(\tau\) of each \(J_i\). Every operator in \(\mathcal A\) takes every \(r\in M\) to one in \(U_T\). For each generator \(\sigma\) of \(J\), test
\[
                   2^v(\sigma-1)\in
                   \mathcal A+2^T\mathbb Z[G].                         \tag{4}
\]
This is ordinary integer linear algebra on the regular representation. There are at most two generators for \(J\). The modulus \(2^T\) in (4) suffices since \(|U_T|=2^{T-1}\). One may also perform an input-only, precision-independent test: form the lattice spanned by all Galois translates of the displayed generators of \(\mathcal A\). If its rational span contains every \(\sigma-1\), the Smith form gives their finite orders modulo that lattice. Let \(v\) be the largest binary valuation of those orders. Their odd factors are invertible modulo \(2^T\), so (4) holds for every \(T\). All order bit lengths are bounded by the input minors; the number \(v\) of extra binary digits is polynomial in the written input. The test also works at a single named precision without the rational span hypothesis.

A finite check illustrates why (1) uses the intersection. In \(K=\mathbb Q(\zeta_8)\), an exhaustive scan of the 32,768 units modulo 16 tested \(u^2\) in the Gaussian-unit image and \(u\bar u^2\) in the real-subfield unit image. The two tests accepted 1,024 and 128 units, respectively; 16 passed both. Modulo 8 the separate images had indices 16 and 8 **over the common rational units**, while their joint projected image had index one. At full precision the joint index was two. The check uses coefficient multiplication and exact residue membership and concerns the finite groups, independently of the physical cap.

Suppose \(T>2vn\) and \(T-t\ge(v+2)n\). Under (4),
\[
                             \kappa_a\le(2n)^2.                         \tag{5}
\]
For \(r\in M\), lift it to a local unit and let \(z=\sigma(r)/r\). Then \(z^{2^v}=1\bmod\pi^T\). At this lift the derivative of \(Z^{2^v}-1\) has valuation \(vn\), so Hensel gives an actual root congruent to \(z\bmod\pi^{T-vn}\). The completion contains at most \(2n\) such roots: the next dyadic cyclotomic extension has twice its degree. Since distinct roots differ at valuation at most \(n\), the choice is unique at this precision for \(v\ge1\); for \(v=0\) the root is one.

Representatives with the same tuple of roots have ratio \(w\) fixed by every generator of \(J\) modulo \(\pi^{T-vn}\). Let \(q=2^{\lfloor(T-vn)/n\rfloor}\). On the power-basis coefficients the action of \(J\) is by signed permutations. On an orbit admitting consistent signs, a fixed residue modulo \(q\) has an integral fixed lift on that orbit. On any other orbit a return with negative sign forces all its coefficients to vanish modulo \(q/2\). Thus \(w\bmod(q/2)\) is the image of an element of \(O_E\), and this element is a dyadic unit at the precision used. Since \(n(\lfloor(T-vn)/n\rfloor-1)\ge t\), the two representatives are equal modulo \(S_t\). Counting root tuples gives (5). No torsion tuple or high-precision unit class has to be guessed to compute (1).

For the rational certificate, the compiler may increase its public dyadic modulus so that
\[
               Q\ge4P\,2^v,\qquad Q>2^{2v}\sqrt{B_x}.
\]
These conditions give both precision inequalities for every affordable valuation. Recompute \(H=V\bmod Q\), retaining the exact \(N,V,L\) and metric. The guard still eliminates all extra words through \(L\), so the physical first shell is unchanged. The extra bit length is polynomial and (3) is then quasipolynomial at \(d=O(\log n)\). This recompilation applies to the known guarded source and its exact rational presentation. A **global** winning-ray identity survives recompilation if the reading and ray are kept fixed. A purely local promise at the old modulus generally does not transfer: (3) on the original modulus uses its own measured indices. For an unknown or precision-dependent ray, acquisition and coverage at the chosen precision must still be paid.

## Coupled readings on several input tracks

At fixed track rank \(r\), the same guard gives a known module \(N\subset R^r\) and a matrix \(V\in K^{r\times r}\) with \(y=Vx\) throughout the incumbent cap. Use \(B_x=2m^2\) for the **sum** of first-arm grades, by the same operator comparison. Try each nonempty support \(I\subseteq\{1,\dots,r\}\). Put the other tracks exactly equal to zero and choose \(0\le a_j<v(P)\) for \(j\in I\). Before normalization, evaluate each reading's specified rule for zero factors: an ordinary monomial with a positive exponent on a zero track is zero, and a negative power there is undefined. Reject an incompatible target or remove an identically satisfied predicate on that support. A zero test with no unit restriction imposes no kernel condition.

Write \(u_j=x_j/\pi^{a_j}\). The remaining coupled unit tests have the form
\[
         \prod_{j\in I}\chi_{D_{ij}}(u_j)\in c_i S_{i,T_i}
                       \pmod{\pi^{T_i}},\qquad T_i\ge1.
\]
The centers and precisions may depend on the stratum. Set \(t_j=v(P)-a_j\) and \(T=\max(\{t_j\}\cup\{T_i\})\). In \(U_T^{I}\) use one Smith system to compute a feasible coset \(u_0 M\) of the joint kernel, including each reduction to \(U_{T_i}\). Project \(M\) to \(C=\prod_{j\in I}U_{t_j}\). The denominator for the measured index is the image \(S_{\rm diag}\subset C\) of **one common** local \(E\)-unit, where \(E=\bigcap_i E_i\) (take \(E=K\) when there are no tests). That diagonal image belongs to the projected kernel, since every conjugate preserves each subfield. One may also prescribe an exact finite unit value or a coset of any explicitly presented subgroup. In that case supply \(E\) and check by Smith form that the full common \(E\)-unit action lies in the fine kernel. For instance an exact coordinate ratio is invariant under every common scalar. In all cases put
\[
                   \kappa_{I,a}=[\operatorname{im}(M\to C):S_{\rm diag}].
\]
Each quotient class has first-arm residues \(x_j\equiv c'_j t\bmod P\) for all \(j\in I\), with known integral \(c'_j\) and the *same* \(t\in1+\lambda\widehat O_E\). Across the entire vector this is one affine family of at most \(d=[E:\mathbb Q]\) ordinary generators. Include all exact zero tracks and valuation cosets in the original numerator lattice during the prefix search.

For any two affordable members \(x,x'\), every \(i,j\in I\) and \(\sigma\in J\) give
\[
           x_i\sigma(x'_j)-x'_i\sigma(x_j)\in PR.
\]
Each coefficient has absolute value at most \(2B_x<P\), so all these expressions vanish. With \(\sigma=1\) their vanishing makes \(x,x'\) proportional over \(K\). Using any nonzero pivot with \(i=j\) shows that the common ratio belongs to \(E\). Its dyadic valuation is zero. This proves that one cheapest honest word decides simultaneous fine occupancy for the whole branch, as before. In (3) replace the sum by \(\sum_{I,a}(1+\kappa_{I,a})\) and use the corresponding \(d\) on each stratum. There are fewer than \((1+v(P))^r\) nonzero strata. Complexity is polynomial in the actual finite digit counts and the written evaluation data; a binary encoding of a precision exponent alone need not pay for materializing its residues.

A sufficient certificate uses the row module generated by the Galois translates of \((\tau-1)(D_{ij})_{j\in I}\), for subfield-ray tests and generators \(\tau\) of \(J_i\). For an exact target include the translates of the row \((D_{ij})_{j\in I}\) itself. Fix a pivot \(j_0\). Test whether this module modulo \(2^{T_*}\), \(T_*=\min_i T_i\), contains \(2^v(e_j-e_{j_0})\) for \(j\ne j_0\) and \(2^v(\sigma-1)e_{j_0}\) for generators \(\sigma\) of \(J\). Rational containment and saturation give the same precision-independent test as (4). At \(T_*>2vn\) and \(T_*-\max_jt_j\ge(v+2)n\), the proof of (5) gives \(\kappa_{I,a}\le(2n)^{|I|+1}\). Indeed take root readings of \(r_j/r_{j_0}\) and \(\sigma(r_{j_0})/r_{j_0}\) for \(r\in M\). Matching tuples force the quotient of two pivot units to equal an \(E\)-unit at the required earlier precisions; all other coordinate quotients agree there with that same unit. If a supplied test has fixed low precision, increasing the graph modulus alone does not increase \(T_*\).

For subfield-unit targets alone, this common-line certificate cannot bound relative coordinates on two different primary tracks. The coefficient sum in each group-ring coordinate of every row generator is zero, whereas \(e_j-e_{j_0}\) has nonzero coordinate sums. All independent \(E\)-unit scalings preserve the fine tests. Already the independent rational units give
\[
 \kappa_{I,a}\ \ge \frac{\prod_{j\in I}2^{\lceil t_j/n\rceil-1}}
 {\max_{j\in I}2^{\lceil t_j/n\rceil-1}}
 \ \ge\ (P/(2\sqrt{B_x}))^{|I|-1}
\]
on nonempty tests at affordable valuations. Indeed a diagonal unit which is rational modulo every track precision agrees with one rational unit simultaneously, by choosing the rational residue at the greatest precision. The last inequality uses \(2^{a_j/n}\le\sqrt{B_x}\).

For a cheaper physical search divide the projected kernel by \(\prod_{j\in I}S_{t_j}\). Each resulting class has at most \(d|I|\) additive generators. On each primary coordinate the affordable members differ by a dyadic \(E\)-unit, by the \(i=j\) minors. Independent scalings preserve the fine tests, so the cheapest honest word still decides the class, including when its physical metric couples tracks. Testing \(2^v(\sigma-1)e_j\) for all \(j\) instead gives a sufficient certificate for this product quotient. Under the two precision inequalities the separate root tuples bound its index by \((2n)^{2|I|}\).

One may include a fixed number of auxiliary linear forms \(w_l=L_l x\), including individual rows of the mixed matrix \(V\), in the monomials. Clear known denominators and adjust the valuation and center accordingly. Stratify their exact zeros and valuations. For an integral nonzero form, \(v(w_l)\le(n/2)\log_2(\|L_l\|_{\rm op}^2 B_x)\) by the norm bound; any explicit larger operator bound suffices. Introduce their normalized units as extra variables in the finite Smith system, and project only onto the primary coordinates \(C\) when computing the ambiguity. This relaxation need not express the additive relations \(w_l=L_lx\) in the unit group. The original optimizer uses \(x\in N\) and the true form \(q\). Once it returns a word in the coarse class, check all actual auxiliary zeros, valuations and product readings on that word. Every other affordable word in the class multiplies **all** actual linear forms by the same dyadic \(E\)-unit, so one check still decides the branch. Redundant auxiliary unit variables can enlarge the computed ambiguity. Counts of their strata and all resulting indices enter (3). Adding a multiple of an exact guard equation \(y-Vx\) to a physical linear factor leaves its pullback to \(N\) unchanged, so it supplies no independent reading. Genuine mixed factors need their own normalized unit test and a paid covering bank.

Alternatively, keep every actual nonzero auxiliary form as its own coordinate. For each primary or auxiliary coordinate \(w_j\) use a valid bound \(B_j\ge q_0(w_j)\) and a dyadic \(P_j>\max(16,2B_j)\). Only polynomially many bits are needed to write these cutoffs. On a nonzero stratum take \(t_j=v(P_j)-a_j\) and take the common presentation precision at least \(\max_j t_j\) and every named fine precision. Project the full kernel to the product of these coordinate groups, retaining the auxiliary coordinates. Divide by the **independent** unit images \(\prod_j S_{t_j}\) if their independent action belongs to the full fine kernel. This is automatic for monomials with subfield-unit targets, since the multiplicative calculation treats the individual form values as variables. It does not assert that independently rescaling forms preserves the original linear equations.

For each product class run the unary prefix search separately in every nonzero coordinate, with its own cap \(B_j\) and its specified coarse family and valuation. A missing coordinate empties the branch. Any returned coordinate \(z_j\) identifies the entire sector of affordable possibilities as a subset of \(E z_j\), by the same coefficient-minor argument. Now impose all these rational linear spaces, the exact original identities \(w_j=L_jx\), the zero coordinates, and the actual coarse residue lattices. The latter retain the exact valuations. The constraint lattice in the primary variables has ordinary rank at most \(d|I|\), since every nonzero primary track is on its stated line. Optimize the true physical quadratic form there subject to all caps, including the original first-arm and augmented caps. For any two feasible points the ratio in each nonzero recorded coordinate is an \(E\)-unit. The product of these independent units lies in the fine kernel. Testing the cheapest tuple therefore decides fine occupancy even if no independently chosen coordinate witnesses satisfy the exact linear equations together.

For \(s'\) nonzero recorded coordinates, each class costs at most \([s'(d+2)^{O(d+1)}+(d|I|+2)^{O(d|I|+1)}]\operatorname{poly}(\beta)\). Sum this over the actual index and include preprocessing and unsuccessful strata. A coarse cutoff higher than a named fine precision is permitted, by computing the preimage in the higher unit group. It gives no new fine condition. A public recompilation can increase a fine precision only under the coverage conditions above. With exact coupled targets the product action may fail. One can still partition coordinates into groups, test independent common scalings of these groups in the fine kernel, and pay the corresponding quotient. Mixed minors within each group recover a common scalar if one uses a shared coarse modulus exceeding twice the largest coordinate cap in that group. The common-diagonal search is always available when its fine stabilizer test passes.

There is a quantitative distinction between an identity valid on the whole guarded module and a promise confined to a first shell. Suppose a finite bank of such branches covers every input of \(N\), with effective fields of degree at most \(d_*\) on the branches considered. On the all-unit primary stratum \(a_j=0\) there are exactly \((P^n/2)^r\) possible residue tuples. All occur because \(mR^r\subseteq N\) and \(m\) is odd. Each ambiguity class covers at most \(P^{d_*}/2\) tuples, since a single local \(E\)-unit supplies its parameter. In the absence of auxiliary forms the sum of the measured indices across the bank is therefore at least \(P^{rn-d_*}/2^{r-1}\).

With \(s\) distinct nonzero integral auxiliary rows across the bank, set \(k=r+\lceil\log_2(2\max(1,s))\rceil\) and \(b_l=\min_j v_\pi(L_{lj})\). For additive Haar-uniform \(x\) in the full local module, \(L_lx\) is uniform on \(\pi^{b_l}\widehat R\). Conditioning on all \(r\) input units multiplies a probability by at most \(2^r\). Thus at least half of primitive inputs have \(v_\pi(L_lx)<b_l+k\) for every \(l\). These finite cylinders are reached by \(N\); their projection occupies at least half the coarse primary tuples. If \(k\le(n/2)\log_2 B_x\), all these auxiliary valuations occur **within the numerical range tested** above, since \(\|L_l\|_{\rm op}^2\ge2^{2b_l/n}\) by applying the field norm to a nonzero coefficient of valuation \(b_l\). Consequently the sum of measured indices on the tested strata is at least \(P^{rn-d_*}/2^r\). This counts costs in the common-diagonal coarse-class algorithm for banks guaranteed by identities on the whole module. For the independent-coordinate solver the same argument gives \(P^{r(n-d_*)}/2\) in the presence of auxiliaries, or \(P^{r(n-d_*)}\) without them: each enumerated joint class has at most \((P^{d_*}/2)^r\) simultaneous coarse primary tuples, taking the same \(P\) on primary coordinates. Some residues used to prove the bound may have only expensive physical representatives. It leaves open the acquisition of a bank guaranteed to cover just one true minimum.

## What norm-one multiplication supplies

Multiplying an output by a known norm-one scalar translates its target coset and leaves the homogeneous ambiguity (1) unchanged. For the exponent operator \(1-\mathrm{conj}\), the output itself has norm one for all inputs. All local units of the real field \(K^+\) are in its kernel. Their image in \(U_t\) has size \(2^{\lceil t/2\rceil-1}\), while an \(E\)-unit image has size \(2^{\lceil td/n\rceil-1}\). Consequently any nonempty single test of this type has \(\kappa_a\ge 2^{\lceil t/2\rceil-\lceil td/n\rceil}\). Other jointly imposed tests can reduce this index.

Even an arbitrary norm-one twist need not put a true squared first arm in a small subfield. For even \(s\ge8\) take \(m=s^n+1\), \(w=m/(s-X)\) and the cyclic numerator \(N=wR\). Its index in \(R\) is \(m^{n-1}\); it is the required common-parameter numerator since its generator has geometric coefficient residues with unit step and multiplication by \(X\) reduces to multiplication by \(s\) on that residue line. The singular-value bounds \(m/(s+1)\le |\gamma w|\le m/(s-1)\) for embeddings \(\gamma\), with \((s+1)/(s-1)<\sqrt2\), force every coefficient-metric minimum of \(N\) to be \(w\) times a root. The compiler retains this single signed rotation orbit. Its Hermitian value
\[
 w\bar w=\frac{m^2}{s^2+1-s(X+X^{-1})}
\]
generates \(K^+\); its square generates the same field by total positivity. If \(g\bar g=1\) and \(gx^2\in E\) for any of these winners, conjugating and multiplying forces \((w\bar w)^2\in E\), so \(d\ge n/2\). The same conclusion holds for a dyadic-local ray through one at precision \(Q>2nB_x^2\): \(x\) is a dyadic unit, and the congruence would make \((w\bar w)^2\) fixed modulo \(Q\) by every member of \(J\). Each coefficient of the difference of two such conjugates has magnitude at most \(2nB_x^2\) by convolution and Cauchy–Schwarz, so local invariance implies global invariance. This example concerns the specified ray and all unitary twists. A new center depending on a genuine winning word can change the conclusion. [Global twists and their certified completion](EXACT_LOCAL_ARM_PROFILES_AND_UNITARY_TWISTS.md)
