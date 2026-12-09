# Exact coordinate-energy content at a split-prime unitary pole

Analytical note, 9 December 2026. Root and Socratic peer independently derived the formula; proof auditor independently checked the local derivative. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS. No mathematical execution is used.

## 1. Actual original ideal and the fixed frame

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], and let p be an odd rational prime completely split in K, equivalently p=1 modulo 2n. Fix a primitive 2n-th root a modulo p and P=(p,zeta-a); its conjugate bar(P) is the place at a^(-1). Take the actual fractional ideal I=P/bar(P) with the original coefficient metric q0(x)=Tr(x bar(x))/n=sum_(j=0)^(n-1) x_j^2, where x=sum_j x_j zeta^j. The frame is specifically the rational coordinate-axis decomposition, with energies q_j=x_j^2. No adaptive replacement frame is asserted equivalent to it.

The ideals satisfy pR subset I subset p^(-1)R, I bar(I)=R and NI=1. Thus the ordinary squared determinant scale is g=1. For x in I, x bar(x) belongs to R; its normalized trace is its integral constant coefficient, so q0(x) is an integer. In particular every nonzero word has q0(x)>=1, and any incumbent cap or cap containing a minimum has B>=1. Coordinate projectors need not preserve I, as permitted by gate83.

For 2<=k<=n define E_k(x)=e_k(x_0^2,...,x_(n-1)^2) and let delta_(k-1)>0 generate span_Z E_k(I). The exact formula is

    delta_(k-1)=p^(-(2k-1))       for 2<=k<n,
    delta_(n-1)=p^(-2n).                                  (1)

The value group is a rational discrete group, since pI subset R gives E_k(I) subset p^(-2k)Z. Formula (1) is about the entire original ideal, not the occupied words in a cap.

## 2. Local lower bound and a sharp first derivative

Lift a to its primitive 2n-th Teichmuller root in Z_p. For each root b of T^n+1 in Z_p, the split idempotent at b is e_b=(1/n)sum_j b^(-j)zeta^j. The local ideal I_p consists of tuples divisible by p at a, allowed a simple pole at a^(-1), and integral at every other component. Consequently z=px reduces modulo p to a scalar multiple of e_(a^-1). Its coefficient vector is a scalar multiple of w=(a^j/n)_j.

The numbers a^(2j), 0<=j<n, are exactly the n-th roots of unity. Hence prod_j(1+T w_j^2)=1-(T/n^2)^n, and e_l(w_0^2,...,w_(n-1)^2)=0 for every 1<=l<n. For every x in I_p and k<n this gives E_k(px)=0 modulo p and therefore v_p(E_k(x))>=-(2k-1). For k=n the general denominator bound gives v_p(E_n(x))>=-2n.

Fix 2<=k<n and put b=a^(2k-1). This place is neither a nor a^(-1), so v=e_b is an allowed integral free component and x_*=p^(-1)e_(a^-1)+e_b belongs to I_p. At the vector w, deleting its j-th squared coordinate gives e_(k-1)((w_i^2)_(i!=j))=(-1)^(k-1)w_j^(2k-2). Differentiating the ordinary polynomial E_k in direction v yields

    DE_k(w)[v]
      =2(-1)^(k-1) sum_j w_j^(2k-1) v_j
      =2(-1)^(k-1)/n^(2k-1),                            (2)

because v_j=a^(-(2k-1)j)/n. This is a p-adic unit. The exact leading value E_k(w)=0 and expansion E_k(w+pv)=p DE_k(w)[v]+p^2 Z_p show v_p(E_k(x_*))=-(2k-1). For k=n, take x_*=p^(-1)e_(a^-1): every w_j is a unit, so E_n(x_*) has valuation exactly -2n. Thus both local lower bounds are attained, with no enumeration of residue words.

## 3. Exact global content and original-height cost

The original ideal I is dense in I tensor Z_p in its supplied ordinary coordinates. Continuity of each fixed rational polynomial therefore gives actual global source words attaining the local valuations in Section 2. At every rational prime ell!=p, I tensor Z_ell=R tensor Z_ell. In this power-basis source E_k is an integer polynomial and attains 1 on the vector with exactly k coefficients equal to 1. Local density shows that its value ideal there is Z_ell. These local statements determine the rational value group and prove (1).

There is also a direct check on the numerator: I contains pR and E_k(p sum_(j<k) zeta^j)=p^(2k). Thus the positive rational content can have no numerator prime other than p; its exact p-valuation from Section 2 fixes it completely. Only source membership, the split chart, and the elementary derivative are used. No minimum, capped-value module, or ideal class representative has to be acquired to compute this content. Given the verified p,P and original chart, the closed formula has polynomial bit cost in n,k and the original written height, with output height O(k log p). The numerical norm p is not an enumeration length.

## 4. Every coordinate-axis gate fails, with its exact scope

For s=k-1 the sharp real bound in gate83 is U_s=binomial(n,k)(B/n)^k. Since B>=1 and p>=2n+1, formula (1) gives

    U_s>=n^(-k)>delta_s        for every 1<=s<n.           (3)

For k<n use 2k-1>=k and p>n; for k=n use p^(2n)>n^n. Thus no degree in the entire coordinate-axis elementary-symmetric family passes the strict gate U_s<delta_s. This remains true when I is a nonprincipal high-minimum prime twist furnished by a separate family theorem; no low-minimum exception is used. This note does not itself construct high-minimum or ordinarily indecomposable examples.

This is a fixed-frame statement, including the actual fractional denominators in its energies. It is not a bound against other Gram-derived rational frames, grouped-coordinate frames, a portfolio using different decompositions, joint tag relations, or a different positive energy polynomial. The capped value group can be smaller and is not computed here. In particular, fullness of an individual character's natural ideal does not by itself imply (1); the explicit original-coordinate calculation is essential.

The separate [elementary-symmetric energy-content gate](ELEMENTARY_SYMMETRIC_ENERGY_CONTENT_AND_CAP_SPARSE_SECTIONS.md), REVIEWED PRIVATE VERSION SHA256 d61906322cf2ae5f1f66090988af534c9b34959dd6a3e481b560b52c0ef66039, supplies the general acquired-content certificate and actual saturated-section completion. The earlier split-prime quadratic/tag arguments use the same local Fourier coordinates for different coefficient-module questions. Here the exact local values and derivative are reproduced, so no external family or unbundled solver is an operative premise of (1)--(3).

Full analytical coverage through (3), Sections 1--4. All-four FULL private saved-copy analytical reviews: PASS; all-four FULL final repository-copy and exact README reviews: PASS. No general frame-coverage conclusion is asserted.
