# Exact integer affine hulls of lattice points in a ball

Alexander Kolpakov

An affine lattice of rank \(m\) needs at most \(2^m\) closest-point computations to generate the integer affine hull of every point in a closed Euclidean ball. Applied to coordinate prefixes, this gives an exact minimum algorithm whose exponential cost depends on the largest affordable prefix dimension. On a dyadic graph it permits quasipolynomially many supplied phase supports with \(O(\log^2 D)\) scalar readings per feature, even when their best combination puts only \(2^{-O(\log^3 D)}\) of its mass on shortest words at \(Q=D^2\).

The homogeneous relevant-vector proof uses midpoint descent to span all short vectors. The previous affine residue algorithm acquired its real hull by convex integer feasibility. Keeping one closest point per parity class gives an integral statement for affine balls and a singly exponential dimension bound for the prefix search. [Homogeneous midpoint argument](../original-target-2026-12-05/continuation/SPECTRAL_EXCESS_SUBEXPONENTIAL.md) · [Previous affine residue algorithm](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

## One closest point per parity

Let \(C=a+\Lambda\) have rank \(m\), let \(u\) be a center, and put \(X=\{x\in C:\|x-u\|^2\le B\}\). For each class of \(C\) modulo \(2\Lambda\), select one closest point to \(u\). Keep the set \(T\) of selected points through \(B\). Then \(T\) is empty exactly when \(X\) is empty. Otherwise
\[
                       \operatorname{aff}_{\mathbb Z}(T)
                       =\operatorname{aff}_{\mathbb Z}(X).
\]
Integer affine combinations have integer coefficients summing to one. For \(v\in X\) let \(c\) be its selected point. If \(v\ne c\), the midpoint \(w=(v+c)/2\) lies in \(C\) and satisfies
\[
          \|w-u\|^2=\tfrac12(\|v-u\|^2+\|c-u\|^2)-\tfrac14\|v-c\|^2
                    <\|v-u\|^2 .
\]
Induct on the finitely many distances in the ball and use \(v=2w-c\). This includes ties. Rational inputs admit deterministic \(2^{O(m)}\operatorname{poly}(\beta)\) bit time for all parity classes together. Here \(\beta\) includes the written affine constraints, metric data and cap. One may compute CVP in the lattice's span, subtracting the squared perpendicular distance. [Micciancio and Voulgaris, deterministic exact CVP](https://doi.org/10.1137/100811970)

## Simultaneous polynomial values through the physical cap

Let \(F:C\to A\) take values in an abelian group. Suppose the \((d+1)\)-st finite difference of \(j\mapsto F(c+jz)\) vanishes for every \(c\in C,\ z\in\Lambda\), where \(d\ge0\). This includes tuples of ordinary degree-\(d\) polynomials and reductions of their values modulo additive subgroups. Put \(a_d=d+1\) and choose one closest point per class modulo \(a_d\Lambda\). For every cap at this center, the affordable representatives give **exactly the integer affine hull of all affordable values** in \(A\). Each representative is an actual word in the original affine lattice. This works simultaneously for all such maps \(F\).

For any affordable \(v\) and its representative \(c\ne v\), put \(z=(v-c)/a_d\). Every \(c+jz,\ 0<j<a_d\), is integral and strictly cheaper than \(v\). The identity
\[
     \sum_{j=0}^{a_d}(-1)^{a_d-j}\binom{a_d}{j}F(c+jz)=0
\]
expresses \(F(v)\) as an integer affine combination of the preceding values. Induction gives the stated equality even with torsion in \(A\). The \(a_d^m\) representatives take \(a_d^m 2^{O(m)}\operatorname{poly}(\beta)\) bit operations. Evaluation of written maps and normal forms for their value group must be charged separately. The same physical list also prices the first original word with \(F(v)\) outside any specified subgroup coset. At the minimum eligible cap some retained value must be outside that coset, because a coset is closed under integer affine combinations. This gives a physical cap version of the earlier integral simplex interpolation test. [Joint frame acquisition by interpolation](JOINT_FRAME_ACQUISITION_BY_INTERPOLATION.md)

To return all tied eligible minima, use \(d+2\) in place of \(a_d\). If an eligible minimizer \(v\) differed from its closest representative, the \(d+1\) interior points would all be strictly cheaper and inside the forbidden value coset. Vanishing finite differences on these consecutive points modulo the subgroup force the endpoint value into that coset as well. For a separate physical zero exclusion one may use \(2(d+1)+1\) instead. Among its \(2(d+1)\) interior points at most one is zero, leaving a run of at least \(d+1\) consecutive points when an endpoint differs from its representative. The recurrence has unit end coefficients, so a constant residue on that run propagates in both directions. These final tests may be applied after the ungated affordable prefix construction below.

## Avoiding several polynomial value cosets

For each test \(i\), require \(F_i(v)\notin b_i+H_i\) in an abelian group \(A_i\). Assume degree at most \(d_i\) on arithmetic progressions in the preceding finite-difference sense. Put \(a=\sum_i d_i\) and \(M=2^a\). Among the closest representatives of \(C\bmod M\Lambda\) there is a cheapest eligible word whenever one exists. Modulo \((M+1)\Lambda\) the representatives contain every tied eligible minimum. Direct evaluation of the written predicates on the representatives then solves the constrained problem. Its rank-\(m\) cost is \(2^{O((1+a)m)}\) times polynomial written-bit and predicate-evaluation costs. A physical zero exclusion is an additional degree-one test with the identity map and subgroup \(\{0\}\).

Here is the univariate argument for arbitrary subgroup indices. On an arithmetic progression parameterized by the integer \(j\), fix an eligible endpoint \(j_*\). The bad positions of test \(i\) lie in a union of at most \(d_i\) congruence classes of integers that all omit \(j_*\). To see this, reduce \(F_i(j)-b_i\) modulo \(H_i\). The whole sequence belongs to the finitely generated abelian subgroup generated by its initial Newton differences through order \(d_i\), since the Newton expansion in \(\binom{j}{l}\) holds over abelian groups. Some homomorphism from this subgroup to a finite cyclic prime-power group \(\mathbb Z/p^u\) separates the nonzero endpoint from zero. For a nonzero free coordinate one can reduce modulo a suitable prime. Lift the scalar Newton coefficients to integers and clear \(d_i!\) to obtain an integral polynomial \(T\) of degree at most \(d_i\). At every bad integer \(j\),
\[
               v_p(T(j))\ \ge\ u+v_p(d_i!)\ >\ v_p(T(j_*)).
\]
If \(T\) is constant there are no bad positions. Otherwise factor it over an algebraic closure of \(\mathbb Q_p\). The increase of the total valuation forces \(v_p(j-\alpha)>v_p(j_*-\alpha)\) for at least one root \(\alpha\), including when \(T(j)=0\). For each root that open ball either misses \(\mathbb Z\) or meets it in one congruence class omitting \(j_*\), by the ultrametric inequality and the integral valuations of rational integer differences. This proves the asserted cover. The solver needs neither these local roots nor any separating homomorphism.

The union of \(a\) congruence classes omitting \(j_*\) cannot cover \(2^a\) consecutive integers. For a class \(b\bmod l\), the function \(1-\exp(2\pi i(j-b)/l)\) vanishes precisely on the class. Multiply the factors of this form. After combining equal frequencies, the product has at most \(2^a\) distinct exponential terms and is nonzero at \(j_*\). An invertible Vandermonde matrix excludes a zero run of that length. This is the interval covering theorem of Crittenden and Vanden Eynden. [Balister et al., covering intervals with arithmetic progressions](https://par.nsf.gov/servlets/purl/10165575)

Now let an eligible minimum \(v\) lie in the class of a cheapest representative \(c\). In the modulus-\(M\) search, if \(c\ne v\), the \(M-1\) interior points of their integral segment are strictly cheaper and hence forbidden. If \(c\) is also forbidden then \(M\) consecutive positions are covered while the endpoint is omitted, a contradiction. Thus \(c\) is eligible and attains the optimum. With modulus \(M+1\), the \(M\) interior points already contradict that cover if \(c\ne v\). This proof includes the case \(a=0\). For degree one it applies directly to arbitrary affine lattice cosets. A single nonlinear test can need more than the two parity representatives. On \(\mathbb Z\) with center \(1/2\), forbid \(\binom j2=0\bmod2\). The two parity leaders \(0,1\) both fail, and \(-1,2\) are the actual minimizers.

**Exact cost of representing a scalar equality.** Suppose a conjunction of the preceding exclusions on the whole integer line accepts exactly \(j\equiv0\bmod l\), where \(l\ge2\). Then the minimum possible total degree, even allowing arbitrary abelian value groups, is
\[
                              \sum_{p\mid l} v_p(l)(p-1).
\]
Use the root-ball majorants at the accepted endpoint zero. Each majorant is a single nonzero residue modulo a power of one prime \(p\). It fixes both \(v_p(j)\) and the first nonzero base-\(p\) digit of \(j\). For each \(p\mid l\), each \(0\le h<v_p(l)\), and each \(1\le c<p\), use the Chinese remainder theorem to choose \(j\equiv c p^h\bmod p^{h+1}\) divisible by the steps of all majorants belonging to other primes. This \(j\) is forbidden and must meet a \(p\)-majorant for precisely this pair \((h,c)\). All the pairs therefore require distinct majorants. The linear exclusions \(j\not\equiv c p^h\bmod p^{h+1}\) attain the bound. Translations give the same result for every single allowed residue. On a finite interval the elementary \(2^a\) bound still applies, while the prime-by-prime sum uses integer witnesses that can exceed the interval. [Earlier linear tests at prime and dyadic modulus](PRODUCT_BLOCK_FORBIDDEN_COSET_AUDIT.md#exact-equality-cannot-always-be-compressed-into-few-exclusions)

## Acquiring an eligible support on product blocks

Suppose the input itself is a product of \(u\) written affine lattice blocks of rank at most \(b_*\), with a sum of positive Euclidean squared block costs. Impose several value-coset exclusions as above. Assume the quotients are vector spaces over a common field, or their relevant value groups embed additively in such spaces. In the latter case require those embeddings to be injective. A single test can instead have an arbitrary abelian quotient. In this paragraph each map has **mixed** additive degree at most \(d_i\), so all \((d_i+1)\)-fold differences in possibly different directions vanish. A cheapest eligible tuple, when one exists, changes at most \(a=\sum_i d_i\) blocks from any fixed tuple of individual nearest points.

Choose an eligible optimum with the fewest changed blocks. Restore any nonempty subset of its changes to their baseline values. The cost weakly decreases, so every such tuple is ineligible by the choice of optimum. On the Boolean cube of all changes the full vertex is therefore the only eligible point. With one abelian-valued test, an alternating mixed difference of order greater than its degree vanishes. If the full vertex were the sole nonzero value modulo the forbidden coset, this difference would equal its nonzero residue. For several common-field tests, translate and reduce the values modulo each forbidden subgroup and take their tensor product over the field. The tensor is nonzero exactly when every test passes. The finite-difference product rule bounds its mixed degree by \(a\), as translation preserves degree. The same Boolean difference at the full vertex now proves the bound. This argument covers small characteristic.

Compute the block baselines by CVP. Enumerate all sets of at most \(a\) changed blocks, fix their complement at baseline, and optimize the actual tests on the corresponding affine product. For one abelian test use the degree-\(a\) representative theorem. For the common-field tests apply the same theorem to the tensor, evaluating eligibility on the original maps without constructing tensor coordinates. The resulting bound, including empty choices, is
\[
       \left(u\,2^{O(b_*)}
          + \sum_{j=0}^{\min(u,a)}
                  \binom uj\, [2(a+1)]^{O(jb_*)}\right)
         \operatorname{poly}(\beta)
\]
when predicate evaluation costs polynomial bit time on the produced words. This finds one optimum. Ties in the individual block costs can also yield optima of larger support. With a separate physical zero exclusion at most \(a+1\) changed blocks suffice over any of the stated value groups. Take a nonzero eligible optimum with fewest changes. If an unchanged block is nonzero, every reversion is still nonzero and the original bound applies. Otherwise fix one changed nonzero block and apply the Boolean difference to the remaining changes. Enumerate supports up to \(a+1\) and use the separate-zero modulus \(2(a+1)+1\) on each. [Earlier support bound for general affine coset exclusions](PRODUCT_BLOCK_FORBIDDEN_COSET_AUDIT.md)

There is a limitation on using such tests to acquire a support on the original graph. Suppose a test or common-field conjunction in the written physical coefficient coordinates accepts a shortest graph word of support \(s_0\) and rejects every cheaper nonzero physical tuple outside the graph. Keep one occupied coordinate and independently delete any subset of the other \(s_0-1\) occupied coordinates. Every proper vertex is nonzero, costs less and lies outside the graph. The same Boolean difference forces total mixed degree at least \(s_0-1\). This holds even for tests chosen using the entire graph and for a branch allowed to miss all other winners. On the native \(Q=D^2\) family, with probability tending to one each arm of each shortest word has more than \(D/16\) occupied coordinates. The conclusion concerns tests that enforce membership at all cheaper nonzero tuples. A search may instead admit and process false candidates. [Physical support estimate](SIGNED_CHARACTER_SEARCH_COST.md)

## Recovering an affordable minimum

Consider an integral affine lattice \(C\subseteq\mathbb Z^N\) given by an offset and basis or by linear equations and congruences. Use the physical coefficient norm and center zero. Write \(P_i\) for projection onto the first \(i\) coordinates and \(X_i=P_i C\cap\{\|z\|^2\le B\}\). A prefix point has an integral completion of possibly higher energy. Let \(w\) be the largest real affine dimension of the nonempty \(X_i\), including the zero-dimensional initial prefix. There is a deterministic algorithm taking \(2^{O(w+1)}\operatorname{poly}(\beta)\) bit operations to recover a least nonzero word through \(B\), or certify emptiness. It discovers the prefix dimensions as it runs. An empty original lattice is detected by normal forms.

Carry \(F_{i-1}=\operatorname{aff}_{\mathbb Z}X_{i-1}\). Compute the original projection \(P_i C\) and intersect it with \(F_{i-1}\times\mathbb Z\). The intersection has rank at most \(w+1\), and its points through \(B\) are exactly \(X_i\), since deleting the last coordinate decreases squared norm. Apply the parity algorithm and build \(F_i\) from its retained representatives. An empty step certifies emptiness at the final cap. All fine congruences enter through the original projection at every step.

Every retained point has integral coordinates of magnitude at most \(\sqrt B\). Use one point as a fresh offset and take a Hermite basis for the group of representative differences. The minor bounds on these bounded generators give entry bit lengths polynomial in \(N\) and \(\log(2+B)\), independently of previous steps. There are at most \(2^{w+1}\) representatives per step, so polynomial work in their number fits the total.

Keep zero in every prefix ball. At the final step choose the cheapest retained nonzero representative. If the final affine intersection contains zero it is a lattice. A shortest nonzero vector cannot belong to twice that lattice, since halving would be strictly cheaper. Its representative in a nonzero parity class therefore attains the nonzero minimum. In a coset omitting zero every representative is already nonzero. All minimizing ties can also be returned within the same time. In a coset omitting zero, two distinct minima in one parity class would have a cheaper midpoint. In the homogeneous case enumerate modulo three times the final lattice. Two shortest vectors in the same class differ by three times a lattice vector of length at most two thirds of the shortest length, hence coincide. One closest point per class suffices.

## Coarse supports at arbitrary binary height

Suppose the direction of \(C\bmod q\) is contained in a subgroup generated by \(k\) elements for an integer \(q\ge2\). Each prefix difference matrix has the form \(UV+qE\) over the integers with \(U\) having \(k\) columns. For \(j>k\), every \(j\)-rowed minor is divisible by \(q^{j-k}\) by multilinearity. At affine dimension \(j\) choose an affordable anchor and \(j\) independent differences of affordable words. Some minor is nonzero and Hadamard bounds it by \((2\sqrt B)^j\). Thus for \(B\ge1,\ q>2\sqrt B\),
\[
             w\le\min\!\left(N,\left\lfloor
                \frac{k\log q}{\log(q/(2\sqrt B))}
                              \right\rfloor\right).
\]
For \(j\le k\) the bound already holds. At \(q^3\ge16 B^2\) this gives \(w\le4k\) and time \(2^{O(k+1)}\operatorname{poly}(\beta)\). More generally, \(\log(q/(2\sqrt B))\ge\delta\log q>0\) gives time \(2^{O(1+k/\delta)}\operatorname{poly}(\beta)\). These guarantees include the work on every rejected family and use only the binary length of the modulus.

For a systematic graph \(y=Hx\bmod Q\), a restriction on \(x\bmod q\), \(q\mid Q\), with offset \(a\) and generators \(U\) gives the coarse pair offset \((a,Ha)\) and generators \((U,HU)\). Compute the actual constrained fine graph by normal forms. At cap \(B=2DQ\) in two arms of dimension \(D\), the \(w\le4k\) condition for \(q=Q/2^h\) is \(Q\ge64D^2\,2^{3h}\).

## Concentration needed from a phase bank

Use the graph, nonzero labels, and supplied list of \(p\) affine supports from the polynomial-phase support theorem. On each support permit a phase of additive degree at most \(d\) multiplied by an arbitrary function of \(t\) scalar affine readings. Let \(M=p/\epsilon\) if a linear combination puts a fraction at least \(\epsilon>0\) of its nonzero-label squared mass on shortest labels. Use \(M=2p\) if such a combination has a positive first-grade shell test. For \(s\ge1\) set \(h=2s+d-2\) for \(d\ge2\), and \(h=s\) for \(d=0,1\). When \(q=Q/2^h\ge4\sqrt B\), the theorem yields a support whose projection contains a shortest label and whose projected generator rank is at most \(t+\lfloor\log_2(M)/s\rfloor\). The rank conclusion allows exact cancellation among the features. [Polynomial phases and local readings](POLYNOMIAL_PHASE_SUPPORTS_AT_THE_FIRST_MINIMUM.md)

Fix \(\eta>0,\ Q=2^b\ge D^{1+\eta}\) and \(Q\ge64D\). Write \(g=b-\log_2(2D)\). For sufficiently large \(D\) choose \(s=\lfloor g/16\rfloor\) and allow \(d\le g/8\). Then \(h\le g/4\) and
\[
            \log_2(q/(2\sqrt B))=g/2-h-1\ge g/4-1 .
\]
In particular \(q\ge4\sqrt B\), and \(\log q/\log(q/(2\sqrt B))=O_\eta(1)\), since \(g\) is at least a fixed positive fraction of \(b\). Compute each projected support, optimize every one within the rank cutoff, and compare the physical fine graph words. The combined deterministic bit cost is
\[
             p\,2^{O_\eta(1+t+\log_2(M)/g)}\operatorname{poly}(\beta).
\]
The finitely many smaller dimensions for fixed \(\eta\) admit direct exact SVP. An upper bound on \(d\) can be used when selecting \(h\), since further reduction preserves the winning label and can only decrease the generator rank. Floor choices here can be made with integer powers and comparisons.

Consequently \(p\le2^{O(\log^2 D)},\ t=O(\log^2 D)\), and \(\log_2(1/\epsilon)=O(g\log^2 D)\) suffice for strict quasipolynomial time. For polynomial \(p\), the bounds \(t=O(\log D)\) and \(\log_2(1/\epsilon)=O(g\log D)\) give polynomial bit time. The procedure uses support normal forms and parameter bounds. It never estimates the possibly tiny mass. On unrestricted inputs, a construction of supports with this coverage is still required.

## What a proper projected integer affine hull reveals

Let \(M\) be a full lattice in a positive-dimensional Euclidean space with covering radius \(\rho(M)\). Every translate of \(2M\) meets every closed ball of radius \(2\rho(M)\). In a translate of \(M\), such a ball therefore contains a closest representative of every parity class. Together these representatives generate the whole translate by the midpoint proof, applied on a sufficiently large ball for each point in turn. At a given center, sorting the \(2^{\operatorname{rank} M}\) representatives by squared distance and updating the integer hull also gives the exact first radius at which the whole translate is generated.

Let \(L\) be an integral unimodular lattice of squared minimum \(\mu\), let \(S\subseteq L\) have finite index, and let \(e\) be the exponent of \(L/S\). For any rational \(j\)-plane \(W\) in the lattice space, \(j\ge1\), orthogonal projection gives \(M=P_WS\) with \(M^\#=W\cap S^\#\). Since \(eL\subseteq S\), one has \(eM^\#\subseteq L^\#=L\) and \(\lambda_1(M^\#)\ge\sqrt\mu/e\). Euclidean transference gives \(2\rho(M)\lambda_1(M^\#)\le j\). Thus every projected affine coset has full integer affine hull in every ball in \(W\) of radius \(R\ge ej/\sqrt\mu\). Projection precedes the radius test. [Banaszczyk's transference bound](https://doi.org/10.1007/BF01445125)

Conversely, suppose a named projection has an empty ball or a proper integer affine hull at some \(R>0\). Then \(R<2\rho(M)\), and a shortest nonzero \(y\in M^\#\) gives a homogeneous word \(ey\in L\) of squared length strictly less than \((ej/R)^2\). Computing it costs \(2^{O(j)}\operatorname{poly}(\beta)\). It can lie outside the tested affine coset. For \(e\) fixed, \(R=\sqrt\mu/2\) and \(\mu\) proportional to the ordinary dimension, the projected hull remains full on every rational plane through dimension \(\lfloor\mu/(2e)\rfloor\). This applies even to a nonzero coset inside \(L\) with no affordable global word. Such canonical unimodular inputs exist in the dyadic unary problem. [High-minimum ideals](../../IDEAL_CLASS_MINIMUM.md) · [Related projected sphere moments](SPHERICAL_PROJECTION_PRICING.md)

For this computation one may replace \(e\) by the exponent \(e_W\) of \(P_WL/M\), obtained by Smith normal form. Indeed \(e_WM^\#\subseteq (P_WL)^\#=L\cap W\). At a written incumbent grade \(U>0\), a proper hull at \(R=e_Wj/\sqrt U\) yields a strictly cheaper source word. If \(R\ge e_Wj/\sqrt{\mu+1}\), integrality of the source metric makes any word obtained from a proper hull at that radius a shortest word. The last implication depends on finding a plane with a proper hull.
