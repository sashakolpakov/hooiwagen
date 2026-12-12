# Exact incremental energy and orbit certificates

These unconditional rejection rules apply to exact search on a written
integral Gram. They do not bound the surviving search tree quasipolynomially.
The affine rule integrates an existing repository lemma. The root and proof
auditor independently checked the orbit rule and its all-rank Smith floor.

Let G be a positive definite integral d-by-d Gram. For marked rules also
supply an integral G-isometry J with J^n=-I, dyadic n>=1, and d=rn.
The four-orbit rule below requires n>=4.
No ideal factorization, free module basis or favorable metric is needed.

## Affine energy progression

In a reduced integral Gram H, fix suffix z_{k+1},...,z_d. Put

    E0=q(0,...,0,z_{k+1},...,z_d),
    l_i=2 sum_{j>k} H_ij z_j,
    c_k=gcd(H_ii+l_i, 2H_ii, 2H_ij : i<=k, i<j<=k).

Every completion has energy in E0+c_k Z. This is the exact content of the
variable integer-valued polynomial: z_i^2=z_i+2 binomial(z_i,2), and values
at e_i, -e_i and e_i+e_j recover its displayed coefficients by integer
combinations. The formula is already proved and implemented as
`affine_energy_progression` in
[odd_dual_certificate.py](../../../code/experiments/odd_dual_certificate.py).

For an attaining integer-energy incumbent M, use the strict-improvement cap

    B_k=E0+c_k floor((M-1-E0)/c_k)

in rational square completion. This can beat the global energy grid:
2z^2+2z is always divisible by four. Precompute the content of each doubled
prefix Gram; update l_i and E0 in O(d) arithmetic per edge. At k=0 evaluate
the actual word and its nonzero condition directly.

## Determinant floor at every module rank

Let Delta_n(G) be the gcd of its n-by-n minors, computable as the product
of the first n positive Smith invariant factors. No minor list is needed.
At rank one it equals det(G); for a unimodular Gram it equals one.

For nonzero integral v, the integral orbit matrix
X=[v,Jv,...,J^(n-1)v] has independent columns, since t^n+1 is irreducible
over Q. Double Cauchy--Binet expresses det(X^T G X) as an integer linear
combination of n-by-n minors of G. Hence

    Delta_n(G) divides det(X^T G X),
    det(X^T G X)>=Delta_n(G),
    q(v)^n>=Delta_n(G).

The last inequality is Hadamard, since all orbit vectors have energy q(v).
If c is the global energy content, an incumbent M is certified minimum
when (M-c)^n<Delta_n(G), allowing M-c=0. Marking validation is required;
det(G) itself is generally not a valid floor for one field line at r>1.

## Four-orbit correlation

Set T=J^(n/4), c(v)=<v,Tv>_G. The Gram of v,Tv,T^2v,T^3v is

    [ q  c  0 -c ]
    [ c  q  c  0 ]
    [ 0  c  q  c ]
    [-c  0  c  q ].

Here T^2 is skew-adjoint and T^3=-T^(-1). Its determinant is
(q^2-2c^2)^2. Partition the n orbit columns into n/4 such blocks and apply
Fischer's determinant inequality to obtain

    Delta_n(G)<=(q(v)^2-2c(v)^2)^(n/2).

Both q(v) and c(v) are integers. At energy cap B let

    A=ceil(Delta_n(G)^(2/n)),
    C=floor(sqrt((B^2-A)/2)).

If B^2<A there is no feasible nonzero word. Otherwise every feasible word
has |c(v)|<=C. All roots and comparisons use integer arithmetic. For
canonical unimodular input Delta_n=1, and this can be a weak constraint.

## Rejection from a partial assignment

Let p be the continuous minimum-energy suffix completion, orthogonal in G
to the free space F, and R=B-q(p)>=0. Every affordable completion is p+u
with u in F and q(u)<=R. The selfadjoint S=(T+T^(-1))/2 satisfies S^2=I/2.
Set cp=<p,Sp>_G and a=||projection_F(Sp)||_G^2. Then

    |c(p+u)-cp|<=2 sqrt(aR)+R/sqrt(2).

The branch is rejected if |cp|-C exceeds this bound. To test it exactly,
put g=|cp|-C and t=g^2-4aR-R^2/2. The equivalent rational condition is

    g>0, t>0, t^2>8aR^3.

The positivity tests make squaring reversible; equality is retained.

Write H=L^T D L with L unit upper triangular, D positive diagonal, and
w=Lz. The continuous completion sets free w_i to zero. Precompute the
symmetric rational K=L^(-T) H S L^(-1). Then

    cp=sum_{i,j>k} K_ij w_i w_j,
    a=sum_{i<=k} (sum_{j>k} K_ij w_j)^2/D_i.

Tail linear sums update in O(d) arithmetic per edge. Setup and storage
are polynomial, with polynomial bit lengths in the written instance and
bounded enumeration coordinates. Added per-node cost may exceed savings;
matched measurements must include it.

These certificates are global in validity, including nonfree modules and
arbitrary invariant metrics presented by (G,J). Surviving completions can
still require exponential search. The rules do not replace global class
information in Hermitian-value relaxations.

## An exponential core survives these precise rules

The root proposed and the proof auditor independently verified a sharper
limit than an absent running-time proof. On the canonical unitary classes
with mu>=c n, all four proposed fixed-basis modes still need exponentially
many nodes to finish. This holds for every ordered unimodular basis, even
if the initial incumbent already attains the minimum but is not yet
certified by the search. It concerns these rules,
not every arithmetic pruning algorithm or adaptive change of basis.

First, in any integral unimodular n-dimensional Gram H, a free coordinate
prefix of dimension k>n/2 has affine energy content c_k in {1,2}. Indeed
c_k divides twice every entry of H_ff. If an odd prime divides c_k, or
if four divides c_k, then H_ff is zero modulo an odd prime or modulo two,
respectively. The k-dimensional coordinate subspace is then contained
in its orthogonal complement for the nondegenerate bilinear form H mod p.
This forces k<=n/2 in every characteristic, a contradiction.

The global energy content divides both c_k and the suffix energy E0.
Thus doing global-grid rounding first does not add a second rounding
loss: the prefix progression itself is already in that global grid.
Its cap is at least M-2, hence at least mu-2 for every valid incumbent M.

Second, for Delta_n=1 and integer B>=2,

    C(B)=floor(sqrt((B^2-1)/2)) >= (B-2)/sqrt(2).

For example this follows from floor(sqrt((B^2-1)/2)) being greater
than sqrt((B^2-1)/2)-1, which is at least (B-2)/sqrt(2) for B>=2.
Selfadjointness and S^2=I/2 give |cp|<=q(p)/sqrt(2). Consequently
the Fischer gap is nonpositive whenever q(p)<=B-2. Every suffix with
continuous projected energy below mu-4 survives all four modes while
its free dimension exceeds n/2. Its ancestors have no larger projected
energy and also satisfy the dimension condition, so these suffixes are
actually reached; they are not merely counted in an inaccessible ball.

For completeness, let W be the orthogonal complement of the first n-j
basis vectors. Suffixes at depth j are the points of the projected
lattice Lambda=projection_W L. Its dual is L* intersect W. A translated
ball of radius R/2 and packing in that dual give

    # {y in Lambda : ||y||<R}
        >= (R lambda_1(L*)/j)^j.

The proof and constants appear in
[the projection enumeration bound](../dyadic-single-row/CONVEX_CERTIFICATE_COST.md#depth-of-ordinary-sphere-enumeration).
For integral unimodular L one has L*=L. Take R^2=mu-4, and put
T=sqrt(mu(mu-4)). At sufficiently large mu choose an integer
T/4<=j<=T/2. Minkowski's cube bound gives mu<=n, so j<n/2.
The preceding core therefore contains at least 2^j visited nodes.

The existing [ideal-class theorem](../../IDEAL_CLASS_MINIMUM.md) supplies
polynomial-size canonical unitary inputs with mu>=c n, outside an
exponentially small proportion of their class subgroup. On these inputs
j=Omega(n). This proves exp(Omega(n)) node cost for completion with the
specified tests, even when the incumbent already attains the minimum. Dynamic
incumbents are never smaller than mu and cannot invalidate the core.
Node or time limits may stop earlier, but then give no completed minimum
certificate. The finite ablation can still establish practical savings;
these additions alone cannot supply the requested uniform bound.
