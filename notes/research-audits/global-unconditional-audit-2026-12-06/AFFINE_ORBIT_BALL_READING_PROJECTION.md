# Exact low-reading geometry of all affine-orbit comparisons

Research audit, 2026-12-09. Root proposed the path-obstacle projection and requested the fixed-radius chart interface; Socratic peer supplies the contact arrangement, exact surjectivity and costs below. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used.

## 1. The reference and the stated operation

Let n>=4 be dyadic, q0(z)=sum_(j=0)^(n-1) z_j^2 on R^n, Tz=Xz+1 for X^n=-1, and b=(1,...,1)/2. The prefix/suffix comparison calculation in [AFFINE_ORBIT_ORIENTATION_VALUE_SCOPE](AFFINE_ORBIT_ORIENTATION_VALUE_SCOPE.md) gives the CLOSED real region O={z:q0(z)<=q0(T^jz) for every j}. It is defined by every length-j prefix and suffix sum being <=j/2, 1<=j<=n. No integrality or occupied coset is imposed in this geometric reference.

Write m=z-b, r=-sum_j m_j and h_j=-sum_(i<j)m_i. The comparisons are equivalent to

    h_0=0, h_n=r>=0, 0<=h_j<=r (0<j<n),
    m_j=h_j-h_(j+1).                                      (1)

Thus O=b+K for the closed cone K described by(1). Its slice K_r is compact for fixed r, and K_0={0}. Supply a rank-d linear reading map L:R^n->R^d and a rational B>0. Affine reading constants may be restored afterward. Coefficients of L are rational or lie in ONE written totally real field F with a specified embedding; its degree, representation and exact sign arithmetic are charged. Set X_B=O intersect {q0<=B}. For d=0 the nonempty reading image is a singleton; below d>=1.

The operation acquires n^{O(d+1)} chamber-closure affine charts in d+1 real parameters, with linear guards, the separate strict guard r>0, and one quadratic ball guard, whose reading images union EXACTLY to L(X_B). Original-height dependence has a fixed polynomial exponent. This is a through-BALL theorem: it does not automatically give L(O intersect {q0=B}) or retain q0 as another output. Section5 gives a separately acquired sufficient gate for that upgrade. B=0 is the direct point z=0; B<0 is empty.

## 2. The fixed-r projection and its finite contact tests

For lambda in R^d and r>0 put w=L^T lambda-b. Projection of L^T lambda onto O_r=b+K_r is equivalent to the strictly convex box problem

    minimize sum_j (h_j-h_(j+1)-w_j)^2
    subject to h_0=0, h_n=r, 0<=h_j<=r.                    (2)

The minimizer is unique: the map from the n-1 free h-coordinates to their n consecutive differences is injective. Define s_j=sum_(i<j)w_i and u_j=h_j+s_j. The objective becomes sum_j(u_j-u_(j+1))^2. Between consecutive contact indices i<j, with h_i=epsilon r and h_j=eta r for epsilon,eta in {0,1}, the free coordinates obey

    u_k=((j-k)(s_i+epsilon r)+(k-i)(s_j+eta r))/(j-i),
    h_k=u_k-s_k,                         i<k<j.           (3)

The endpoints have the mandatory labels (0,0) and (n,1). Formula(3) is affine in (lambda,r). For every ordered triple i<k<j and endpoint labels, include the two interval tests h_k>=0 and r-h_k>=0. There are O(n^3) affine tests. For every contact triple i<k<j and three labels, also include

    d_(i,k,j)=(u_k-u_i)/(k-i)-(u_j-u_k)/(j-k).             (4)

At the contact k, the derivative of half the objective is d_(i,k,j). KKT therefore requires d_(i,k,j)>=0 at a lower contact h_k=0, and <=0 at an upper contact h_k=r. These are another O(n^3) affine tests. Include r itself. Constant tests keep their exact signs and identically zero tests hold as equalities. All other zero sets form an arrangement of M=O(n^3) affine hyperplanes in k=d+1 parameters.

On an open full-dimensional chamber in r>0 all test signs are fixed. A valid contact pattern is acquired WITHOUT enumerating the 2^(n-1) subsets. Use a directed acyclic graph whose states are consecutive contact pairs (i,j,epsilon,eta). A segment is allowed when all its internal tests from(3) pass. A transition from (i,k,epsilon,eta) to (k,j,eta,theta) is allowed when the second segment passes and the contact test(4) has the sign required by eta. Start at index0,label0 and end at n,label1; the direct segment0,n is included. There are O(n^2) states and O(n^3) transitions. Precomputing all segment tests also takes O(n^3) sign operations.

The true minimizer supplies a path by listing its boundary contacts; every remaining internal coordinate has zero derivative and hence(3). Conversely every accepted path is box-feasible and satisfies all KKT conditions; internal coordinates that happen to touch a boundary but are not listed have zero derivative, which is permitted. It is therefore the unique minimizer. A path yields an affine map z_C(lambda,r)=b+(h_j-h_(j+1))_j on its chamber C.

Use the CLOSURES of these full-dimensional chambers, retaining r>0. All segment and KKT conditions are nonstrict, so the same affine formula remains a valid unique minimizer at every boundary parameter. Every point with r>0 lies in at least one such closure. Overlapping chart values agree by uniqueness. Zero multipliers, extra contacts and coincident test hyperplanes cause no missing boundary case. The r=0 case is separate: its unique point is z=b, of energy n/4.

## 3. Exact arrangement acquisition and original heights

The elementary insertion recurrence bounds the number of full-dimensional chambers of M hyperplanes in R^k by sum_(j=0)^k binom(M,j)=M^{O(k)}. Incrementally maintain their strict sign descriptions and split each by the next hyperplane, retaining nonempty open pieces with r>0. Here is a bounded exact feasibility procedure, so no uncharged numerical sample radius is needed. Homogenize an affine test a.x+c by a.x+c t. In variables (x,t,delta), impose the required signed forms >=delta, t>=delta, delta>=0 and |x_i|,|t|,delta<=1. A strict chamber is nonempty exactly when the maximum of delta on this compact polytope is positive. A positive optimum occurs at a vertex. Enumerate sets of k+2 active constraints, solve each nonsingular system, and test all inequalities. The price is M^{O(k)} field operations, even after all insertion steps and chambers are charged. Divide a positive-vertex x by t to obtain an actual chamber sample.

Every matrix entry is in the SAME field F. Prefix sums, interval denominators <=n, determinants, divisions and Cramer solutions stay in F; they do not form a compositum of one new field per contact or parameter. If beta is ORIGINAL written input height, determinant and inverse heights are polynomial in n,d,[F:Q],beta. Exact signs at the specified embedding have the standard polynomial field/root-separation cost. Thus all samples, chamber guards and affine chart entries have fixed polynomial original-height bounds, and the complete acquisition costs

    n^{O(d+1)} poly(n,d,[F:Q]) (beta+1)^C                (5)

for an absolute C. Formula(5) charges the original field representation and isolating data. Independently repeat the construction at each conjugate place when required; there are [F:Q] copies, and each chart coefficient is still represented in F. The arrangement may differ by place. No claimed common sign pattern is needed.

## 4. Why the charts cover exactly the ball's reading image

Every chart point is in O_r by its KKT construction. Filtering it by q0(z_C)<=B therefore gives only readings in L(X_B). For the reverse inclusion take any z in X_B, with r and y=Lz. If r=0 it is b. If r>0 minimize q0 on the nonempty compact polyhedron O_r intersect {Lz'=y}, obtaining its unique minimizer z*. Its energy is <=q0(z)<=B. Polyhedral KKT supplies an equality multiplier lambda and the active box normal: equivalently z* minimizes ||z'-L^T lambda||^2 over O_r. No Slater assumption is required; this is the normal-cone formula for polyhedral constraints, or directly Farkas' alternative applied to feasible directions. A harmless factor2 is absorbed into lambda.

Consequently z*=z_C(lambda,r) for a closed chart from Section2. It has the original reading y. This proves the exact set identity

    L(X_B)=union_C {Lz_C(lambda,r):
               (lambda,r) in closure(C), r>0,
               q0(z_C(lambda,r))<=B},                    (6)

with the additional singleton Lb when B>=n/4. Lambda need not have a bounded preimage: only the projected outputs matter, and they form the compact set L(X_B). Strict inequalities on all chart outputs are therefore equivalent to a strict maximum on this compact image. In particular unbounded multiplier parameters do not replace a closed physical domain by an open limiting domain.

## 5. An optional input-acquired exact-sphere gate

Test whether K intersect ker L contains a nonzero vector d. Every nonzero d in K has r(d)>0 by(1), so normalize r(d)=1. The test is the bounded linear feasibility problem h_0=0,h_n=1,0<=h_j<=1 and L(h_j-h_(j+1))_j=0. Standard exact linear programming acquires a witness, or proves none exists, in polynomial bit time for rational input. For the common-field version, [Adler--Beling, Polynomial Algorithms for Linear Programming over the Algebraic Numbers, STOC1992](https://adler.ieor.berkeley.edu/ilans_pubs/lp_algebraic_stoc_1992.pdf), Theorem3.1 and Section5, give polynomial dimension, containing-field-degree and written-height cost, including exact algebraic witness recovery. Those passages were independently opened and read. There is no norm minimization or occupied-coset oracle. All returned witness heights obey the original-height convention.

If this gate passes, then for every z in O, z+t d remains in O with the same readings for all t>=0. Its energy is continuous and tends to infinity. Hence any z with q0(z)<=B has a same-reading point of energy exactly B. Together with the trivial reverse inclusion this gives

    L(O intersect {q0=B})=L(X_B).                         (7)

For banks polynomial in the readings and q0, one may now substitute q0=B in the GEOMETRIC comparison. Original arithmetic lifts and integrality at the declared grade must still be supplied separately. The gate is not automatic. For Lz=sum_j z_j it fails, since Ld=-r(d)<0 for nonzero d in K. The reading Lb=n/2 has only the point b in O; for B>n/4 it belongs to the ball image but not the sphere image. This also shows why(6) alone cannot justify a sphere or joint-energy claim.

There is an explicit positive case for PURE Galois/Fourier readings. Let their real row span consist of selected conjugate pairs of antiperiodic Fourier modes zeta^n=-1, of real rank f<n/2, and let P be its orthogonal projector. Equal Fourier coordinate magnitudes give P_00=f/n and |P_j0|<=f/n. Set delta=-(e_0-Pe_0)/(2(1-f/n)). Then delta_0=-1/2, delta is orthogonal to every selected real mode, and |delta_j|<=f/(2(n-f))<1/2 for j>0. Put h_0=0,h_n=1,h_j=1/2+delta_j for 0<j<n and d_j=h_j-h_(j+1). All internal h_j lie STRICTLY between0 and1, so d is an interior vector of K. At every selected zeta, direct antiperiodic summation gives

    sum_j d_j zeta^j=(zeta-1)zeta^(-1)
                      [sum_(j=1)^(n-1)delta_j zeta^j-1/2]=0. (8)

The bracket is zero because sum_(j=0)^(n-1)delta_j zeta^j=0 and delta_0=-1/2. The projector and witness are exactly acquired in the common cyclotomic real field with polynomial bit cost. In particular at most four real Fourier readings have this gate for n>8. An additional arbitrary reading such as sum_j z_j can destroy it. This proposition has no extra exact-score slice; such a slice must itself be included in the kernel constraints before asserting recession.

## 6. Consequence for a written ordinary coefficient bank and scope

Supply v written polynomials g_j, proved integral on the actual arithmetic source, which at every relevant embedding depend polynomially ONLY on the d readings, of numerical reading degree <=T. Charge their actual expanded reading representations; dense conversion can cost (T+1)^{O(d)}. Use the common F conjugation interface, with values in F(i). On X_B, the exact criterion max_sigma max_z |sigma(sum a_j g_j)(z)|^2<1 has the same convex coefficient-body property as [DIRECT_SHARP_INTEGER_BANK_RELATION_ACQUISITION](DIRECT_SHARP_INTEGER_BANK_RELATION_ACQUISITION.md).

Its exact formula is a conjunction over embeddings and chamber-closure charts of their guarded implications, with universally quantified (theta,lambda,r), at most d+2 real variables: theta represents the ONE primitive field element, and the guard m_theta(theta)=0 TOGETHER WITH its rational embedding isolating interval selects that place and its chart collection. The other guards are the chart's linear inequalities, r>0 and q0(z_C)<=B. The consequent is the squared modulus <1. Include the separate r=0 point where appropriate. All complete predicates are cleared by positive rational denominators. Parameters for different embeddings/charts use the SAME universal block, not one independent block per chart.

The ordinary identity quotient and coefficient box are also acquired. X_B contains a full real ball about0 of rational radius rho=min(1/4,B/(4(B+1)))>0: every prefix/suffix sum is <=rho sqrt(j)<=j/2 and rho^2<=B. A polynomial identity on X_B is therefore a global physical identity. The exact embedding-average ball Gram is rational and positive after taking the saturated ORDINARY integer identity kernel and retaining actual quotient lifts. For the normalized exp(-q0) Gaussian the real readings have covariance LL^T/2; extract moments from the degree<=2T truncation of its d-variable quadratic exponential. A physical homogeneous component of degree2k receives the normalized ball factor rho^(2k) Gamma(n/2+1)/Gamma(n/2+k+1), a rational radial product; odd components integrate to zero. This gives (T+1)^{O(d)} explicit cost. Only log rho^(-1), not its numerical reciprocal, enters heights. The determinant/trace lower bound on this positive Gram supplies a containing coefficient box for every strict-sup solution. Sign halfspaces remove zero as in the cited direct-sharp theorem. This inner-ball argument is for the stated unsliced reference; it is not silently inherited by an added exact-score hyperplane.

Apply that theorem's inherited Khachiyan--Porkolab Boolean quantified convex-integer contract, now with universal-block size d+2 and n^{O(d+1)} chart predicates. This finds a nonzero original-bank element satisfying the exact UNIFORM criterion, or correctly reports no such element in that bank/reference. A conservative bound is (n+T+v+[F:Q]+2)^{poly(d+v)} (beta+1)^C, also charging the written input/expanded bank size, with absolute original-height exponent C. For d,v and log(T+2) polylogarithmic in n and [F:Q] polynomial, this remains quasipolynomial. Ordinary rank v, not just field rank, is charged. No numerical inverse slack or unseen coefficient-height enumeration is introduced.

This is a composition of standard path-box KKT, affine arrangements and the existing exact coefficient-body search, not a new general convex-integer algorithm. The orientation source note already proves that orientation does not change WHOLE-SOURCE polynomial value modules; the present result prices its exact real low-reading ball image. Searches of the two audit directories found no earlier all-contact path/DAG projection theorem. The nearby piecewise-affine edge-weight argument in research-audits/dyadic-single-row/PRIMITIVE_COSET_GRAPH_EDGE_EXCEPTIONS.md concerns a different finite graph certificate; it is a scope comparison, not an operative dependency.

No actual short source word, uniformly passing bank, strict-winning affine-coset solver, or finite original-word reader is obtained by geometry alone. Readers keep their existing hypotheses. Moreover a T-INVARIANT tag has exactly the same image on the original ball and its oriented part: minimize the supplied real orbit, preserving the tag and decreasing energy. Thus orientation cannot improve a uniform test depending only on such tags. Noninvariant readings and actual source-conditioned constructions are not covered by that observation. The optional recession gate changes geometric scope, not arithmetic acquisition or occupancy.

Author FULL final repository-copy readback through(8), Sections1--6: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
