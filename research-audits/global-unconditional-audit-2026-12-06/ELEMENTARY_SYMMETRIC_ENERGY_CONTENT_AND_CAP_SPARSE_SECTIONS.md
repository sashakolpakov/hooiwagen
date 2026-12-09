# Elementary-symmetric energy content and certified sparse original sections

Analytical note, 9 December 2026. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS. The scalar Newton acquisition and exact terminal lattice algorithms are credited below. The new composition is a computed sufficient cap-sparsity certificate, with no assertion that a frame or a portfolio always passes.

## 1. Actual source, acquired frame, and strict gate

Write the original lattice in its supplied ordinary basis as L=Z^D, with rational positive definite Gram G and q(x)=x^T Gx. All output vectors are retained in these original coordinates. Acquire a nonzero original word v0 and put B=q(v0)>0, so the true squared minimum mu is at most B. Choosing the least-energy supplied basis vector is a polynomial-cost default; no first word or minimum is supplied. The written source height beta includes the original Gram, basis interfaces, and the bit heights of the explicitly acquired frame below.

Acquire a rational G-orthogonal direct sum Q^D=V_1 direct-sum ... direct-sum V_t of nonzero subspaces, with dim V_j<=b. Its rational projectors P_j are checked exactly: P_j^2=P_j, P_iP_j=0 for i!=j, sum_j P_j=Id, and P_j^T G=G P_j. Ordinary rational Gram--Schmidt on the original basis gives a polynomial-bit line decomposition without square roots; grouping those lines gives another paid frame. Other input-dependent frames are permitted only with their acquisition and written heights charged. No assumption P_j L subset L is made.

Fix a numerical integer 1<=s<t and write k=s+1. Define q_j(x)=q(P_j x), so q_j>=0 and sum_j q_j=q. Let e_k be the k-th elementary symmetric polynomial and put

    E_s(x)=e_k(q_1(x),...,q_t(x)),
    delta_s Z=span_Z{E_s(x):x in L},
    U_s=binomial(t,k)(B/t)^k.                              (1)

The value group in (1) has a positive rational generator delta_s. Section 2 acquires it exactly. The passing gate is the strict rational comparison U_s<delta_s. Equality is rejected. A passing gate forces every original word of energy at most B into at most s blocks. It therefore covers every original minimum, without assuming the cap contains only one word or that any particular section is occupied.

## 2. Exact value content from a numerical-degree Newton simplex

Choose a positive integer Q clearing every monomial coefficient of all rational quadratic forms q_j, for example by clearing the entries of their symmetric matrices. Then P(x)=Q^k E_s(x) is an integer-coefficient polynomial of total degree 2k. The full evaluation set and its cost are

    T_(2k)={u in Z_(>=0)^D:sum_i u_i<=2k},
    N=|T_(2k)|=binomial(D+2k,2k),
    g=gcd{Q^k E_s(u):u in T_(2k)},   delta_s=g/Q^k.          (2)

At each node, compute the t rational q_j(u), then compute e_k by the downward recurrence c_r<-c_r+q_j(u)c_(r-1), starting c_0=1 and c_r=0 for r>0. This takes O(tk) additional rational operations per node; no expansion of E_s into all degree-2k monomials is required. Clearing Q and exact gcd computation require no integer factorization.

For completeness, the multivariate Newton formula is P(x)=sum_(|alpha|<=2k) Delta^alpha P(0) product_i binomial(x_i,alpha_i). Every difference uses only values at nodes u<=alpha in T_(2k), and every displayed binomial is an integer for all integer x_i, including negative x_i. Consequently every P(x), x in Z^D, is an integer combination of the sampled values. The reverse inclusion is immediate. This proves the equality of value ideals and (2), not merely integer-valuedness on a calibration set. The polynomial E_s is nonzero: choose a real vector with a nonzero component in each nonzero block. Thus unisolvence makes at least one sampled value nonzero and g>0.

The matrices Q, P_j and all sampled values have bit heights polynomial in D,t,k and beta, with a fixed exponent on beta. In particular the product/recurrence raises heights at most linearly in k up to polynomial dimension factors. The complete content acquisition has cost polynomial in N,D,t,k and beta. Since k<=t<=D, this is D^{O(s)} beta^{O(1)}, with numerical s charged and with the beta exponent independent of s. The calculation is a scalar specialization of the full Newton value-module acquisition credited in Section 6.

## 3. Sharp real cap bound and exact support conclusion

For nonnegative a_1,...,a_t with sum a_j<=B, one has

    e_k(a_1,...,a_t)<=binomial(t,k)(B/t)^k=U_s.             (3)

Here is an elementary proof including boundary points. A positive maximum exists on the compact simplex; homogeneity forces its sum to equal B. Among the maximizing points choose one minimizing sum a_j^2. If two coordinates a,b differ, keeping their sum fixed expresses e_k as a term independent of them, plus (a+b)e_(k-1)(others), plus ab e_(k-2)(others). Averaging a,b cannot decrease the objective, since e_(k-2)(others)>=0. It either contradicts maximality or preserves the maximum and strictly decreases sum a_j^2. Thus all coordinates are B/t, which proves (3). The maximum is attained on the real q-ball because all blocks are nonzero and orthogonal, so arbitrary nonnegative component energies can be realized by scaling one vector in each block.

For x in L with q(x)<=B, a passing gate gives 0<=E_s(x)/delta_s<1. This is an integer by (1), so it is zero. A sum of products of nonnegative q_j is zero exactly when at most k-1=s entries are positive. Positive definiteness makes q_j(x)=0 equivalent to P_jx=0. Hence

    {x in L:q(x)<=B} subset union_(|S|<=s) (L intersect W_S),
    W_S=direct-sum_(j in S) V_j.                          (4)

This is an actual original-source cover. A common positive rescaling of G and B multiplies delta_s and U_s by the same k-th power, so the gate cannot be created by merely rescaling the metric.

## 4. Original section acquisition, exact completion, and all costs

For every nonempty S with |S|<=s, form P_S=sum_(j in S) P_j and acquire

    M_S=L intersect W_S=ker_Z(Id-P_S),   rank M_S<=bs.     (5)

Clear the rational matrix denominators and use integer normal forms to obtain an actual basis in the original coordinates. This is a saturated section of L; it is not the projected module P_S L. Rational projectors can have nonintegral images, which are never substituted for M_S. Restrict the original Gram to the acquired basis and solve exact SVP in that rank. Zero-dimensional sections are skipped. Retain and compare the energies of the actual returned original words. By (4), at least one section contains an original minimum, and no section can have a shorter word than the original minimum. Thus a passing gate followed by these searches returns an original minimum.

If all shortest words are requested, their enumeration has the same single-exponential rank scale. In each section whose squared minimum equals the final mu, enumerate the 3^(rank M_S) residue classes modulo 3M_S and solve exact CVP to obtain the least-energy vector of each class. Retain energy mu and deduplicate in original coordinates. Distinct shortest vectors cannot share a class: their distance is at most 2sqrt(mu), whereas a nonzero vector in 3M_S has norm at least 3sqrt(mu). Thus no shortest vector is lost by taking one exact closest point per class. This procedure also charges empty, zero, overcap and duplicate outcomes.

Exact SVP and CVP in rank d have deterministic 2^{O(d)} times polynomial written-bit cost by the Voronoi-cell algorithms of [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf). They can use exact rational inner products from the restricted Gram; an irrational Cholesky basis is not an extra input. Section equations, integer normal forms, and Gram restrictions are computed directly from the original rational data, so their bit heights remain polynomial with a fixed exponent on beta. There are at most (t+1)^s nonempty sections. Including content acquisition, one frame therefore costs

    D^{O(s)} beta^{O(1)}
       + (t+1)^s 2^{O(bs)} beta^{O(1)},                  (6)

in addition to its explicitly charged acquisition and the initial incumbent. In particular s=O(log D) and bs=O(log^2 D) give exp(O(log^2 D)) beta^{O(1)}. The terminal exact solver acts only in dimension at most bs; no quasipolynomial-dimensional generic lattice solver is hidden in (6).

An input-derived portfolio is allowed: acquire each of its finitely many frames, validate the projectors, and compute every tested numerical-s content and gate. All failed frames, failed s choices and their evaluations count. One passing gate suffices for the exact original solution above. If none passes, the result is a miss, not an assertion about the original minimum. For M frames, multiply the corresponding costs by their charged count or sum their individual costs. A quasipolynomial count preserves the displayed regime only when frame acquisition and heights are themselves bounded in the original input with the fixed height exponent. Neither an unknown successful frame nor an unpriced choice of projectors is supplied by this theorem.

## 5. An acquired positive control with nonintegral projectors

Let n>=16 be a power of two, let e_0,...,e_(n-1) be the coefficient basis of R=Z[zeta_(2n)], and let f=sum_j e_j. In that chart take I=2Z^n+Zf, with original coefficient energy q0(z)=sum_j z_j^2. Its words have either all coefficients even or all coefficients odd. It is the unary ideal (1-zeta)^(n-1)R: f=2/(1-zeta), 2R=(1-zeta)^nR up to a unit, and zeta f=f-2. A supplied basis 2e_0,...,2e_(n-2),f is a genuine basis of I. Rational Gram--Schmidt on this basis gives the coordinate-axis subspaces, so this frame is acquired without a shortest-word oracle. The projectors are not integral on I, since P_j f=e_j is not in I.

Take the available incumbent 2e_0, so B=4, and set s=1. Then E_1(z)=sum_(i<j) z_i^2 z_j^2 has exact value content delta_1=8. On even words every summand is divisible by 16. On odd words each odd square is 1 modulo 8, and binomial(n,2) is divisible by 8. Thus all values are divisible by 8. Values include E_1(2e_i+2e_j)=16, while E_1(f+2e_i)-E_1(f)=8(n-1); because n-1 is odd, these values force the gcd to be exactly 8. The sharp real cap bound is

    U_1=binomial(n,2)(4/n)^2=8(1-1/n)<delta_1=8.          (7)

The computed gate therefore covers every capped original word by the coordinate-axis sections, whose nonzero shortest words are exactly +/-2e_j. It proves mu=4 and recovers all ties. Equivalently E_1/8=(q0^2-sum_j z_j^4)/16 is the passing joint quartic relation in the separate code97 control. The source chart, Gram, basis and incumbent are all verified input data in this example; the minimum is a conclusion. Transporting an acquired frame transports the theorem, but no assertion says default Gram--Schmidt finds these axes from an arbitrary hidden basis. Nor does this example prove success on arbitrary or growing-minimum inputs.

## 6. Prior credit and exact scope

The full [integer-valued polynomial image acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md) note, SHA256 2b9d0ecbc4e85f5da869db9f8bff9ea63d30ca63af56393158e4fd9339f12c3e, already supplies the total-degree Newton simplex and its complete cost. Section 2 inherits its scalar value-gcd specialization. [Compact tensor Gram and composition](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md), SHA256 7c343bfbb79e93675523466e0543d700a8913d2c693d6a89b28599cf69486097, gives positive energy-piece composition using supplied PSD floors; it does not supply the content gate here. [Sparse-energy SA bound](SPARSE_ENERGY_SA_BOUND.md), SHA256 d51906cc0a6af0e8aa9015b324f17e13d0d617c5d4fa77951c166d90a28ae532, controls Boolean support at a numerical-energy-dependent degree, a different scope. These three notes were read in full before this draft. Targeted prior searches did not find this exact elementary-symmetric/content composition; no exhaustive novelty claim is made.

The companion [code-separated tensor control](CODE_SEPARATED_TENSOR_BLOCKS_AND_ORIGINAL_ENERGY_CAPTURE.md), REVIEWED PRIVATE VERSION SHA256 1625232d301e6f818409c5e09e22e90ee05066ed8873e6b2df07a8877cf46591, contains the quartic example and the distinctions between supported tensor metrics, physical projection, and coefficient quotient metrics. This note adds the general computed content certificate, its actual original-section completion, and the paid frame-portfolio interface. It assumes neither integral projectors nor a supplied support, and proves no universal passing-frame, first-word coverage, tensor selection, or unrestricted lattice algorithm.

Full analytical coverage through (7), Sections 1--6. All-four FULL private saved-copy analytical reviews: PASS; all-four FULL final repository-copy and exact README reviews: PASS. No mathematical execution accompanies this note.
