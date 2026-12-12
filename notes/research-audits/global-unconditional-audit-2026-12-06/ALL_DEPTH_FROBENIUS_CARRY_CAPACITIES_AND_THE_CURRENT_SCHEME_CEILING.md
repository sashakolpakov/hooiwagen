# All-depth Frobenius carry capacities and the current scheme's ceiling

Alexander Kolpakov — Advent 2026

The third-carry construction remains unchanged. Here the same ternary hierarchy is extended to every useful depth, with exact allocation and degree accounting. This yields a finite bound for its determinant test and a sharper asymptotic bound for the current greedy hierarchy. Neither is a lower bound for other coefficient modules, other primes, new metric choices or different equation acquisitions.

**Allocation scope.** The later [skipped-step construction](A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md) uses a different priority allocation and proves the complete grade-ten ball. It is outside the greedy hierarchy bounded below.

## 1. Exact hierarchy on a finite chain

Fix integers s>=1 and k>=1, with variables X_0,...,X_(s-1). Define C_(0,u)=X_u, and, whenever u+t<s,

    C_(t,u)=(C_(t-1,u)^3-C_(t-1,u+1))/3.                (1)

The leading monomial is X_u^(3^t)/3^(b_t), where b_t=(3^t-1)/2. The separate coordinate degrees in X_u,...,X_(u+t) are bounded by 3^t,3^(t-1),...,1. All other monomials are lexicographically below the leading one in the displayed variable order.

At a local integral Frobenius chain over the unramified residue characteristic three, every C_(t,u) evaluates integrally. Indeed the residue Frobenius sends every rational-coefficient expression at site u to the corresponding expression at u+1. Once the preceding row is integral, its two values are congruent after cubing, so (1) remains integral. This is the same local premise as the reviewed first, second and third carries, iterated; no new divisibility at another prime is assumed.

For every index j=(j_0,...,j_(s-1)) in {0,...,k}^s, put a_(0,u)=j_u and define greedily

    a_(t,u)=min(floor(a_(t-1,u)/3),
                 k-j_(u+t)-sum_(l=1)^(t-1) a_(l,u+t-l)).         (2)

Set a_(t,u)=0 when u+t>=s. The capacity in (2) is nonnegative: the previous row's allocation a_(t-1,u+1) is at most k-j_(u+t)-sum_(l=1)^(t-2) a_(l,u+t-l). This proves the claim by induction, beginning with k-j_(u+1)>=0. Also

    0<=a_(t,u)<=floor(j_u/3^t).                         (3)

Only t<=min(s-1,floor(log_3 k)) can contribute. Form the finite product

    B_j=product_(u,t) C_(t,u)^(a_(t,u)-3a_(t+1,u)).     (4)

All exponents are nonnegative. Telescoping the separate coordinate-degree bounds in (1), the degree of (4) in X_v is at most

    j_v+sum_(t>=1) a_(t,v-t)<=k,                        (5)

where out-of-range terms vanish. The last inequality is exactly the capacity condition at the last nonzero allocation entering that site. The leading monomial is X^j, and its denominator is

    3^(e_j),     e_j=sum_(u,t>=1) a_(t,u),              (6)

since b_t-3b_(t-1)=1. Clearing this denominator leaves an integral triangular coefficient matrix with diagonal one. Thus the local module contains the starting monomial lattice. The index of the formal integer coefficient lattices is 3^E, where E=sum_j e_j; over the degree-d number field, imposing it at every place over three gives ordinary index 3^(d E). This is exactly the index that supplies the normalized determinant factor 3^(-2E/N) below. Gluing with the unchanged dyadic and other local data therefore works exactly as in the third-carry note.

These statements also hold for any nonnegative allocations with a_(t,u)<=a_(t-1,u)/3 satisfying (5), without the greedy equality (2). The stronger asymptotic estimate below will explicitly use the first three greedy rows.

All bases here are written in the actual box of N=(k+1)^s monomials. Expansion, rational coefficient arithmetic and HNF are charged at that explicit rank. The largest useful carry degree is at most k and e_j<=sk/2. This is finite algebra with polynomial bit work in the explicit coefficient data and the written box parameters; it does not turn logarithmically many variable registers into a low-rank filtration call. A growing chain also retains the separately paid equation-readout problem.

## 2. A finite determinant bound

For every j, (3) gives e_j<=sum_u j_u/2. Averaging the exact uniform box gives

    E/N <= sk/4.                                        (7)

This is a finite inequality, not a limiting integral. In the prescribed-cofactor quotient box, write M=Norm_K(D_0)^(1/(2d)) and use the same coefficient ideals and evaluation lower bound as the reviewed processor. Its determinant ratio after these carries is

    R=N 3^(-2E/N) (M/2)^(sk) M^(sk/(k+1)).              (8)

Consequently R<1 implies M^2<12. If M>=1, (7) implies

    M^(1+1/(k+1)) < 2 sqrt(3)/(k+1)^(1/k) <=2 sqrt(3),

and therefore M<2 sqrt(3). If M<1 the conclusion already holds. Thus this particular sufficient determinant test cannot be made uniform at cofactor cutoff c>=12 merely by taking more levels of the nonnegative ternary hierarchy. This says nothing about whether a particular input has smaller actual M than its stated cap, or whether some other acquisition produces an equation when (8) fails.

## 3. Sharper asymptotic bound for the present greedy rows

Write h=a_1, g=a_2 and r=a_3. The reviewed uniform box integrals are

    mean(h)/k -> 4/27,
    mean(g)/k -> 235/5832,                              (9)

away from the chain boundary. Every higher row is bounded geometrically by the preceding row. Thus the total contribution beginning with h is at most 3h/2, giving a general large-box density bound 2/9 for a hierarchy that retains the first greedy allocation.

For the sharper bound, retain both h and g and examine the third row. In the continuous scaled variables x=j_u/k, y=j_(u+1)/k, z=j_(u+2)/k and w=j_(u+3)/k, restrict to

    1/2<=x<=1,   0<=y,z<=1/2,   1-z/3<=w<=1.            (10)

On this set h_u=x/3, h_(u+1)=y/3 and g_u=x/9. Also h_(u+2)=1-w and g_(u+1)=0, so the third capacity is zero and r_u=0. Hence the average deficit from the unconstrained third bound g_u/3 has the explicit lower bound

    mean(g/3-r)/k >=
       (integral_(1/2)^1 x/27 dx)
       (integral_0^(1/2) dy)
       (integral_0^(1/2) z/3 dz)
       +O(1/k)
     =1/3456+O(1/k).                                   (11)

The sign of the O(1/k) term is not asserted. The first three allocations are bounded piecewise-linear functions with floors differing by O(1), so ordinary finite Riemann-sum error gives (11). No numerical integration is used.

All rows from r onward sum to at most 3r/2. Combining (9)--(11), then discarding only the O(1/s) chain-boundary fraction, yields

    limsup_(s,k->infinity) E/(Nsk)
       <=4/27+235/5832+(3/2)(235/17496-1/3456)
        =811/3888-1/2304
        =12949/62208 < 5/24.                            (12)

The same bound holds along arbitrary joint limits s,k->infinity: later-depth contributions are already dominated pointwise by 3r/2, so no uniform high-depth Riemann approximation is needed. For fixed s there are explicit missing boundary terms instead; (12) is not claimed to bound each finite box.

The limiting determinant threshold from (8) is c=4*3^(4 gamma), where gamma is the carry density. Thus the present greedy all-depth hierarchy has limiting threshold at most

    4*3^(12949/15552) < 4*3^(5/6) <10.                 (13)

The final comparison is exact: 3^5*2^6=15552<15625=5^6. This is an asymptotic design bound, not a proof that every finite box fails at grade ten. Floors, finite-rank prefactors and any alternate allocation require their own finite analysis. The finite universally valid conclusion for this hierarchy is (7)--(8), namely the bound twelve.

## 4. Constructive scope and retained sources

The all-depth basis (1)--(6) is constructive and keeps the local integrality, exact index and original coefficient-ideal gluing of the first three carries. The finite inequalities explain why this particular same-prime hierarchy cannot alone make its prescribed-norm cutoff unbounded. They do not exclude combining several primes, changing coefficient geometry, using another supplied integral value module, exploiting a smaller actual determinant, or reading a more informative collection of equations. The arbitrary-tap reader addresses a separate part of that design space: it prices its measured projection ambiguity rather than promising that the ambiguity is small.

The [third-carry source](THIRD_FROBENIUS_CARRY_AND_A_STRICT_PHASE_EXPONENT_GAIN.md) supplies the first three levels. The [second-carry source](SECOND_FROBENIUS_CARRY_INTERPOLATION.md), SHA256 17d5d96357c3f463c0b4ffdc229a7a59254eba8d4f6ad8f5d7fc34704772d830, supplies (9) and the coefficient-module construction in its first six sections. The quotient-box determinant formula is in [Prescribed norms from conjugate quotient boxes](https://github.com/sashakolpakov/hooiwagen/blob/6f5ec1174dfa1036eb2f48b7e005a1239c132f6a/research-audits/dyadic-single-row/PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md), SHA256 6393a5e1ae28bdcd5fd1e2c8a4bda37de15686a2c7bdbf9d392da52ce5d3dcb8. Existing original-height reset and fixed-rank quantum filtration contracts are unchanged; this note adds no new quantum complexity theorem.
