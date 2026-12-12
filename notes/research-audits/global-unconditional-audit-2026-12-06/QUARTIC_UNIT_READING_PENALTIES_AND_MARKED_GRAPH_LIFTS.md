# Quartic unit-reading penalties and faithful marked graph lifts

Analytical note, 9 December 2026. The penalty, averaging and graph-lift statements below were derived analytically with the root and Socratic reviewer. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Source, reading and prior scope

Let n>=8 be dyadic, R=Z[zeta_(2n)], and let L be an ordinary lattice of rank D=rn with a written rational positive Gram q(x)=<x,x> and an integral q-isometry J satisfying J^n=-I. Thus Q[J] is the degree-n field K. Put eta=J^(n/4), E=Q(zeta_8), O=Z[eta]. On E use the coefficient norm q_E(sum_(i=0)^3 a_i eta^i)=sum_i a_i^2. Supply an actual dual word y in L^#, and the integral O-linear reading

    f(x)=h(x,y)=sum_(i=0)^3 <x,eta^i y> eta^i.               (1)

Assume a nonzero original minimum w has f(w)=1, and write mu=q(w). The input need not name w. A written incumbent cap B>=mu will be used only in Section 4. The [quartic catalogue](../dyadic-single-row/QUARTIC_UNIT_READING.md), SHA256 f04df0b82849b86de19c7aa5fa33a7b17569954ebb5d191049746eaa647a8b0d, acquires polynomially many such readings after its stated fixed-rank marked frame acquisition, with at least one minimum-bearing unit branch. That catalogue contract is needed only to supply a bank of y's; every assertion below is proved for any given integral reading (1).

The published [quartic fiber note](QUARTIC_UNIT_FIBER_RADIUS_AND_COMPLEMENTARY_PAIRS.md), SHA256 5cc88936354cb411e6233560c969fbd9e6679919d72d4faecaf8bfc4001f3f88, Section 3 already distinguishes faithful transport from new complementary-row coverage. [Canonical-flag recurrence-bank scope](CANONICAL_FLAG_RECURRENCE_BANK_COVERAGE_SCOPE.md), Section 4, gives the same exact-transport principle for conjugated maps. These are prior credit, not imported coverage assertions. This note specializes that principle to an explicit positive graph construction and proves the residual inequality in the original metric.

## 2. What a penalty of the already fixed reading preserves

For lambda>0 the affine objective q(x)+lambda q_E(f(x)-1) has minimum mu on NONZERO source words whenever the branch contains w: every added term is nonnegative, and the term at w is zero. It is not a homogeneous quadratic Gram. Indeed its values at w and -w differ by 4lambda. The zero word is excluded here; no homogeneous-SVP interpretation is inferred from this affine observation.

Let L_real be the real scalar extension of L, put F={x in L_real:f(x)=1}, and let t be its continuous q-closest point to zero. For the homogeneous metric q_lambda(x)=q(x)+lambda q_E(f(x)), the added term is constant lambda on F. Therefore t is also the q_lambda-closest point of F, and

    q_lambda(w)-q_lambda(t)=q_lambda(w-t)=q(w-t)=mu-q(t).     (2)

Here f(w-t)=0 and t is q-orthogonal to ker f. The affine deviation penalty also vanishes on every point of F. More generally the same conclusions hold with any fixed positive quadratic form P on the four real reading coefficients, with lambda P(1) replacing the constant lambda. Thus a modification depending only on this fixed reading leaves the fiber's centered physical residual unchanged. This does not compare canonical scales of arbitrary modified lattices or exclude a useful additional independent reading.

The homogeneous penalty B_y(x)=q_E(f(x)) has real rank exactly four. The vectors y,eta y,eta^2 y,eta^3 y are rationally independent, since y!=0 and X^4+1 is irreducible; they span the image of the q-self-adjoint operator T defined by B_y(x,z)=<Tx,z>. If B_y were invariant under the ORIGINAL J, then TJ=JT, so im T would be a nonzero rational J-stable space. Every such space is a K-vector space and has rational dimension a positive multiple of n. Rank four is impossible for n>4. Consequently q_lambda does not retain the original J. A nonzero J-invariant sum of t positive weighted quartic penalties has rank at most 4t and at least n, requiring 4t>=n. These arguments concern invariance under the original mark; they do not rule out every different marking on the same lattice.

## 3. Full root averaging can discard the entire original first shell

The following explicit example was supplied by the Socratic reviewer and independently checked. Here n>=16, L=R and q=q_0 is the coefficient Euclidean norm. Put m=n/4 and

    y=sum_(j=0)^(n-1) zeta^j-zeta^m-zeta^(2m)-zeta^(3m).

Its coefficient at zero is one and those at m,2m,3m are zero, so f_y(1)=1. This is an actual surjective integral unit reading of height one. For all real coefficient vectors x, averaging over all 2n root rotations gives

    A_y(x)=(1/(2n))sum_(j=0)^(2n-1) q_E(f_y(zeta^j x)-1)
          =1+(4/n)q_0(x bar(y)).                            (3)

The linear terms cancel because sum_j zeta^j=0. For each of the four reading coordinates, the 2n signed rotations read each coefficient of x bar(y) twice up to sign, giving squared sum 2q_0(x bar(y)). This proves (3), including its normalization.

Take lambda=n/4. After subtracting its irrelevant constant, q_0+lambda A_y becomes the positive ORIGINAL-J-invariant metric q'(x)=q_0(x)+q_0(x bar(y)). Every original minimum is a root zeta^j and has q'-energy 1+q_0(y)=n-2. On the other hand q_0(1-zeta)=2 and q_0((1-zeta)y)=10: the latter product has coefficient 2 at zero and six distinct coefficients of magnitude one at the three missing sites and their successors. Conjugation and root multiplication preserve q_0, so q_0((1-zeta)bar(y))=10 also. Hence

    q'(zeta^j)=n-2>12=q'(1-zeta),   for every n>=16.         (4)

Thus this natural full-orbit averaging repair loses ALL original minima even though the supplied row covers one. This is a counterexample for a particular covered reading and penalty strength, not a claim that every branch of the complete catalogue or every invariant metric modification fails. The source and reading in this example are explicit; no unknown minimum is used to construct them.

## 4. A fixed-rank full-mark repair by a faithful graph lift

Appending only the quartic target O gives ordinary dimension rn+4. Since n>=8, its 2-adic valuation is exactly two. A dyadic cyclotomic field acting on this rational space has degree dividing rn+4, hence degree at most four. Thus the direct L plus O homogenization cannot retain a degree-n mark and has growing rank over its available quartic field. This dimension conclusion allows arbitrary new dyadic marks on that particular enlarged space.

There is nevertheless a positive full-mark construction when one appends R instead. Regard f(x) in O as an element of R, let q_R be the coefficient norm on R, choose a rational c>B, and define on the ACTUAL lattice L~=L direct-sum R

    S(x,t)=(x,t-f(x)),
    Q_c(x,t)=q(x)+c q_R(t-f(x)),
    J_c=S^(-1) diag(J,zeta) S,
    phi(x)=(x,f(x)).                                      (5)

The shear S and its inverse preserve the lattice integrally. Therefore Q_c is rational positive definite, J_c is an integral isometry with J_c^n=-I, and L~ has ring rank r+1 over its new marked copy of R. Explicitly J_c(x,t)=(Jx,zeta(t-f(x))+f(Jx)); f need not be K-linear under the original mark. The map phi is an isometry intertwining J and J_c. Under S the source and metric are the orthogonal direct sum (L,q) plus (R,cq_R).

Since min_(0!=u in R) q_R(u)=1 and c>B>=mu, the COMPLETE first shell of L~ is exactly {phi(w):q(w)=mu}. In particular every covered unit word survives as (w,1), but all other original minima survive too. This proves minimum preservation with an exploitable fixed-rank full mark, without knowing a minimum. It is a faithful direct-sum padding, not a new selector. A bounded number of such paddings retains bounded ring rank; an unbounded number must charge the resulting growing rank separately.

## 5. Exact comparison for a second catalogue or any named tuple of rows

Use the quartic subfield of J_c on L~. Any integral O-linear row F:L~->O restricts to an integral original row g=F composed with phi on L. Conversely every integral original row extends, for example by F(x,t)=g(x). Thus restriction from the padded row module onto the original row module is surjective. If F hits phi(w) at 1, its restriction hits w at 1. The new catalogue may select different original rows, but its unit-coverage theorem alone does not force independence from f or a stronger geometric capture statement.

More precisely, take any finite tuple F_i with F_i(phi(w))=1. In the S-coordinates write F_i(S^(-1)(x,u))=g_i(x)+a_i(u). Let t_0 be the continuous q-closest point of {x:g_i(x)=1 for all i}, and let t_1 be the continuous Q_c-closest point of {z:F_i(z)=1 for all i}. These systems are consistent because they contain w and phi(w). The points phi(x) with g_i(x)=1 form a feasible subset of the second system, so orthogonal projection gives

    Q_c(t_1)<=q(t_0),
    Q_c(phi(w)-t_1)=mu-Q_c(t_1)
                       >=mu-q(t_0)=q(w-t_0).               (6)

Dependent rows cause no problem: use their actual real affine spans. Thus the padded center captures no MORE of this minimum's original energy than the named pulled-back original rows do. In particular padding cannot improve their residual radius in the original-metric completion interface. This compares residual energies only; it makes no unsupported comparison of filtration scales on arbitrary different sources. A successful new row-selection procedure is not excluded by (6), nor are nonfaithful transforms.

## 6. Written cost and the remaining coverage requirement

All constructions use rational matrix operations on written source bases and the actual integral reading f. Their dimensions are D+n and their coefficient bit lengths are polynomial in D and the ORIGINAL written bit height, including y and B; one may take c=ceil(B)+1. Integral shear/inverse, marked Gram and exact affine centers are acquired in deterministic polynomial bit time with a fixed exponent on that original height. No numerical scan through B or through an unknown minimum's coefficients is involved. Enumerating a supplied finite row bank or its tuples still charges every chosen tuple, including inconsistent/failed branches. If the quartic catalogue is invoked again, its frame-acquisition cost and failure contract apply at ring rank r+1; this note does not replace them by a classical algorithm.

The positive statement is exact first-shell preservation and a full mark for the shear lift. The limits proved are the original-mark rank obstruction, the concrete averaged-penalty failure, invariance of the old fiber residual, and inequality (6) for this faithful lift. They do not imply that newly acquired independent rows cannot capture a minimum. What remains to be proved for that approach is input-only acquisition, at the required total cost, of a small jointly attaining row tuple whose ORIGINAL residual is within a priced completion radius. Existence of the unknown complementary row (1+H_w)y-w does not supply that tuple.

Full analytical coverage through (6), Sections 1--6. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
