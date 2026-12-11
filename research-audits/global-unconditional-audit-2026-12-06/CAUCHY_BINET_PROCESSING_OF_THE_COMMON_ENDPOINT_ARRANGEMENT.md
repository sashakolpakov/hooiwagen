# Cauchy–Binet processing of the common endpoint arrangement

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This note gives a polynomial-time aggregate and sampling operation on the acquired endpoint bank. It does not identify integral short words from rational arrangement intersections without paying that final arithmetic filter.

## 1. Actual input and candidate normals

Write the original integral lattice as P=Z^d with positive integral Gram G and q(x)=x^t Gx. All coordinates refer to this actual basis. An acquired endpoint bank contains U_1,...,U_M in P. Let

    a_i=(U_i^t G,-1),     A=(a_i)_(i=1)^M.

The reviewed endpoint-bank theorem produces such a bank with the following simultaneous event: for every nonzero v in P with q(v)<=B, the incident rows

    I_v={i: <U_i,v>=q(v)}

contain d independent rows. Its width, confidence and preprocessing costs remain those of that theorem. Nothing below selects I_v using v.

Choose positive rational row weights omega_i, written before the following operations. For a d-subset J, let

    n_J=(w_J,h_J) in Z^(d+1)

be the signed cofactor normal to A_J. Thus A_J n_J=0. A different fixed orientation changes only the common sign. It is nonzero precisely when A_J has rank d. Because the last coordinate of every a_i is -1, w_J=0 implies h_J=0. Therefore q(w_J)>0 for every nonzero cofactor normal.

If h_J is nonzero, the unique nonzero rational point of the paraboloid t=q(x) on the line KER(A_J) is

    v_J=h_J w_J/q(w_J),     q(v_J)=h_J^2/q(w_J).          (1)

Here KER means the rational kernel, not a cyclotomic coefficient field. When h_J=0, the line meets that paraboloid only at zero. Record that case as a miss. Formula (1) is verified by substitution and is invariant under rescaling n_J. For a true incident group J contained in I_v it returns v exactly.

Every proposed v_J is tested for nonzeroness, membership in the original Z^d, and the original inequality q(v_J)<=B. A passed test is an actual protected word. It is not thereby certified to minimize q.

## 2. A matrix of all cofactor normals

Put D=diag(omega_i), K=A^t D A and R_0=diag(G,0). The adjugate identity is

    adj(K)=sum_(|J|=d) omega_J n_J n_J^t,
    omega_J=product_(i in J) omega_i.                    (2)

One proof applies Cauchy–Binet to each d-by-d cofactor minor of A^t D A; the mixed row and column minors are exactly the corresponding cofactor coordinates. This proves (2) also when K is singular. No subsets are enumerated to evaluate its left side.

In particular, the two nonnegative rational partition functions

    Z=tr(R_0 adj K)=sum_J omega_J q(w_J),
    H=(adj K)_(d+1,d+1)=sum_J omega_J h_J^2              (3)

are computable by rational matrix arithmetic in polynomial time. If Z=0 there is no rank-d row group and this operation returns a miss. Assume Z>0.

Define a distribution on the actual d-subsets by

    Pr(J)=omega_J q(w_J)/Z.                              (4)

Dependent groups have zero mass. If zero is assigned to h_J=0, (1)--(3) give the exact identities

    E q(v_J)=H/Z,
    E v_J=(adj K)_(1:d,d+1)/Z.                           (5)

These are means of rational candidates. They do not assert that the mean or any candidate belongs to P. In particular, a small value of H/Z alone is not an original-word certificate.

## 3. Sampling and conditional expectations without M^d expansion

We give a rational implementation rather than assume a determinantal sampler.

For any rational M-by-d matrix B, Cauchy–Binet gives

    det(B^t D B)=sum_(|J|=d) omega_J det(B_J)^2.          (6)

Its partition function with prescribed included and excluded rows is also polynomial-time computable. If the included k rows are dependent, the partition is zero. Otherwise choose an invertible rational column change C such that these rows become [L,0], with L invertible of size k. Write each remaining allowed row of BC as (p_i,z_i). Then the conditional partition is

    omega_included (det L/det C)^2
                  det(sum_allowed omega_i z_i^t z_i).   (7)

The last determinant has dimension d-k; the empty determinant is one. Formula (7) follows by expanding a completed minor along the included rows. It also handles an insufficient remaining rank by returning zero.

To apply this to Z, compute a rational positive LDL decomposition of G:

    q(w)=sum_(l=1)^d lambda_l (r_l w)^2,
    lambda_l>0,   r_l rational.                         (8)

Let k_l=(r_l,0), and choose a rational (d+1)-by-d matrix V_l whose columns form the kernel of k_l. Its cofactor column is c_l k_l^t for a computable nonzero rational c_l. Consequently

    det(A_J V_l)^2=c_l^2(k_l n_J)^2,
    Z=sum_l lambda_l c_l^(-2) det(V_l^t K V_l).           (9)

All summands are nonnegative. Formula (7), applied to each A V_l, computes Z under any inclusion/exclusion decisions with only d determinants. Likewise H uses (6) with B equal to the first d columns of A. Thus both H and Z have polynomial-time exact conditional partition computations.

Process the row indices in order. Conditional on the choices already made, include the next row with probability Z_include/(Z_include+Z_exclude). Zero branches are omitted. This samples (4) exactly in the ideal rational-coin model and finishes with precisely d rows. No field or real spectral decomposition is needed. An explicit bounded implementation approximates each rational coin to total variation epsilon/(2M), using a dyadic uniform integer and rational comparisons. The total law changes by at most epsilon. All registers, arithmetic and precision have polynomial bit length.

There is also a deterministic conditional-expectation operation. At each decision retain a positive-Z branch whose H/Z is no larger than its current value. Such a branch exists because the current ratio is the Z-weighted mean of the two ratios. At the final group this yields a rational candidate, possibly zero, with

    q(v_J)<=H/Z                                         (10)

for the initial ratio. This avoids row enumeration but does not remove the integrality or nonzero test. A zero result is a miss, not a shortest word.

Equations (2)--(10) cost polynomially many rational operations in M and d. Their bit lengths are polynomial in the original written bank, Gram and weight heights: every conditional determinant is a minor or a rational change of basis of the original matrices. One may bound every intermediate height by these original determinants, rather than repeatedly exponentiating a previously derived height. The sampling accuracy adds polynomial dependence on log(1/epsilon), with a fixed height exponent. Everything in this section is classical.

## 4. Exact probability of a true incidence group

The successful-group probability is an actual determinant ratio. For a fixed protected word v, form K_v using only its incident rows, for this proof alone. Equation (2) gives

    Pr(J subset I_v)=Z_v/Z,
    Z_v=tr(R_0 adj K_v).                                (11)

Every positive-mass group counted by (11) returns v. The event that some other group also returns an acceptable word can only increase the acceptance probability. Formula (11) does not require that I_v be known to the algorithm, but its numerical value is not an acquired certificate without further information identifying that incidence set.

The geometric content of (11) is especially transparent. Work only for the proof in physical orthonormal coordinates, so q is the standard Euclidean norm. Let m_0=sum_i omega_i, let bar U be the weighted endpoint mean, and let Sigma be their covariance normalized by m_0. If the endpoints affinely span the whole space, block elimination gives

    Z=m_0^d tr(adj Sigma),
    H=m_0^d det(Sigma+bar U bar U^t).                    (12)

In the original integral coordinates both right sides receive the same additional factor det G; it cancels from every ratio. Thus no square root of G is needed in the algorithm.

On I_v, write U=v+z with z perpendicular v. Let m_v be the total incident weight and let Sigma_v be the weighted covariance in v^perp. Its dimension is d-1. If it is positive definite there, then

    Z_v=m_v^d det_(v^perp)(Sigma_v),
    Pr(J subset I_v)
      =(m_v/m_0)^d det_(v^perp)(Sigma_v)/tr(adj Sigma).   (13)

Again a common det G is understood before taking the ratio. To verify the first equality, the determinant of the incident second-moment matrix is m_v^d q(v) det(Sigma_v): separate the unit direction of v and take the Schur complement. Every incident normal is proportional to (v,q(v)), so its contribution to H is q(v) times its contribution to Z. This proves (13). The convention det on a zero-dimensional space equals one covers d=1.

For example, if c s^2 Id<=Sigma<=C s^2 Id and the same bounds hold for Sigma_v on v^perp, then

    (c/C)^(d-1) (m_v/m_0)^d/d
       <= Pr(J subset I_v)
       <= (C/c)^(d-1) (m_v/m_0)^d/d.                   (14)

Thus well-conditioned incident groups do not by themselves replace the d-th power of the incidence fraction by a first power. This is a specific calculation for the sampler (4), not a limitation on arbitrary arrangement processors. An unusually favorable determinant ratio in (13), or a separate arithmetic mechanism, could still help.

## 5. What the operation certifies

An actual sampling run followed by the filters in Section 1 can safely improve an original incumbent whenever a returned word has smaller original norm. Every failed integrality test, zero, or over-cap point is a paid miss. A measured acceptance frequency estimates only the rate of obtaining actual words through the tested cap. It does not certify a first-word rate or the nonexistence of smaller words.

If a separately proved promise bounds (11) below by pi for at least one original first, then O(pi^(-1) log(1/eta)) independent trials, with total implementation error charged below eta, recover a first with probability at least 1-eta. All false groups are processed in polynomial time. This is a useful conditional interface, but no such general lower bound follows from rank d, zero-dimensionality, or the endpoint-bank coverage theorem alone. Under its simultaneous event, coverage proves Z_v>0; it does not prove an affordable lower bound on Z_v/Z.

The determinant aggregate therefore performs a real computation on all arrangement normals without listing them. The remaining arithmetic filter and useful incidence-group probability are explicit. The aggregate does not acquire a finite first-shell coefficient module or claim unrestricted exact shortest-word search.

## 6. Source and scope

The endpoint-bank dependency is [the common endpoint-bank proof](A_COMMON_ENDPOINT_BANK_DETERMINES_EVERY_SHORT_WORD.md), whose reviewed source has SHA256 8d4f1428b6dc77736a6bf55fbe2505619d70702d7205ee47bb3ed643aff39807. The linked copy retains the same proof and preparation contracts and identifies its published peer shell sources. The matrix identities and conditional sampler above are proved here from Cauchy–Binet and rational elimination; no determinant-sampling oracle is imported.
