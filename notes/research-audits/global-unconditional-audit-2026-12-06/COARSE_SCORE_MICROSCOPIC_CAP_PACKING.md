# Microscopic minimum-containing caps under the actual coarse-score draw

Analytical proof, 2026-12-09. Proof auditor derived the packing calculation while auditing whether coarse-score isolation forces a geometrically small cap. Root requested a saved precise proof before using the claim. Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (4), Sections 1–4: all PASS. No mathematical execution is used.

## 1. The fixed original chart and distribution

Let K=Q(zeta_(2n)), n>=8 dyadic, R=O_K, and let the actual fractional ideal I satisfy I bar(I)=R. Use canonical q(x)=Tr(x bar(x))/n and its real inner product. This is an integral unimodular ordinary lattice: products x bar(y) lie in R, normalized traces of R are integral, and NI=1. Hence its ordinary dual is I itself. Its first nonzero energy mu is an integer>=1.

Retain the acquired FULL dual basis v_1,...,v_n of the canonical coarse/fine chart. The integer readings y_i(x)=<v_i,x> give an intrinsic Z^n chart, and |y_i(x)|<=R0 for a written integer R0>=1 on the ENTIRE real q-ball through C0, with C0>=mu. Thus ||v_i||<=R0/sqrt(C0). We use R0 for this reading bound to distinguish it from the integer ring. Assume nR0>=32; the published choice R0=8192n^4 certainly satisfies this. All norms and angles below are in the original q inner product.

Let K0=4nR0 and choose the coarse coefficients w_i independently and uniformly from {1,...,K0}, exactly as in the acquired encoder. The fine reading is L/M, where L=sum_(i=1)^n A^(i-1)y_i, A=4R0+1, Lmax=R0 sum_(i=1)^n A^(i-1) and M>=16(Lmax+1). It is independent of the w_i. Write its dual vector as f. The real-cap bound gives ||f||<1/(16sqrt(C0)). The complete linear score has dual vector

    a_w=sum_i w_i v_i+f,
    ||a_w||<=S0=K0 nR0/sqrt(C0)+1/(16sqrt(C0)).           (1)

The K0^n choices are distinct, uniform points of the FIXED translate f+I. They are mutually separated by at least sqrt(mu). Moreover sum_i w_i v_i is a nonzero dual-lattice vector, so ||a_w||>=sqrt(mu)-1/(16sqrt(C0))>0. No isotropic sampling hypothesis is made.

For the affine encoder q+epsilon(c+ell_w)^2, positivity of c+ell_w on the declared real ball makes each nontrivial slice on q=mu a spherical cap with axis -a_w. The scalar c and epsilon may depend on the draw; that does not change the axis. The argument below permits ANY choice of cutoff after the draw, including adaptive choices and cutoffs not on the paid grid.

## 2. A cone packing estimate

The set S of all ordinary minimum vectors has size at most3^n. Indeed the disjoint open balls of radius sqrt(mu)/2 centered at S lie in the ball of radius3sqrt(mu)/2, and volume comparison proves this bound.

Fix one minimum vector x. If a cap centered at -a_w with angular radius at most rho contains x, then a_w lies within angle rho of the ray through -x. Assume 0<rho<pi/2. Put r=sqrt(mu)/2. The radius-r open balls around all such score vectors are disjoint. Since the score norms are at most S0, those balls lie in a cylinder of axial length S0+2r and cross-sectional radius S0 sin(rho)+r. Therefore their number is at most

    [vol(B_(n-1))/vol(B_n)] (S0/r+2)
                             (1+(S0/r)sin(rho))^(n-1).   (2)

Here B_j is the ordinary j-dimensional unit ball. The volume ratio is at most sqrt(n). To see this, slice B_n: its ratio to B_(n-1) is integral_(-1)^1(1-t^2)^((n-1)/2)dt, at least (2/sqrt(n))(1-1/n)^((n-1)/2)>=1/sqrt(n). The last inequality follows from (1-1/n)^(n-1)>=exp(-1)>1/4.

Let A0=S0/r. Since C0>=mu>=1,

    A0<=2K0 nR0+1/8.

Union over at most3^n minimum rays, divide(2) by the K0^n equally likely scores, and use sin(rho)<=rho. The probability that ANY minimum-containing cutoff has angular radius at most rho is bounded by

    3sqrt(n)(A0+2)/K0 * [3(1+A0 rho)/K0]^(n-1).          (3)

The minimum vectors and the selected cutoff may be unknown to the algorithm. Neither is enumerated in this proof.

## 3. An explicit microscopic scale

Choose rho=1/(100nR0). Since K0=4nR0>=128,

    3(1+A0 rho)/K0
        <=3/K0+3/50+3/(800nR0 K0)<1/10,
    3sqrt(n)(A0+2)/K0<=7 n^(3/2) R0.

Consequently

    Pr[there exists a minimum-containing cutoff of angular
       radius <=1/(100nR0)]
          <=7 n^(3/2) R0 * 10^(-(n-1)).                 (4)

For the published R0=8192n^4 this is exp(-Omega(n)) asymptotically. Conditioning on the good isolation event, whose probability is at least1/2, costs at most a factor2. Quasipolynomially many fresh draws still have exponentially small total probability by the union bound. These are sampling statements for this stated distribution, not unrestricted algorithmic lower bounds.

## 4. What this does and does not constrain

The event in(4) already allows every possible cutoff at the true minimum grade, so additional searching of the cutoff grid cannot create a smaller minimum-containing cap for a score axis outside this event. This gives a concrete limitation on a continuity certificate that would require such a microscopic neighborhood of an unknown minimum under this distribution.

It does NOT show that a successful cap is near a hemisphere, or even has constant angular depth. Larger inverse-polynomial angular radii are entirely outside(4). The paid singleton construction proves a lower bound on cap thickness; it does not assert that the cap attains that lower bound. A cap centered at a separately acquired or public winning word, a changed score distribution, or a successful relation requiring no tiny neighborhood is not excluded. In particular the calibrated growing-tower example has its own publicly centered cap and is not a counterexample to this sampling statement.

No coefficient integrality, first-term slope, sphere quotient, polynomial degree, readout success or uniform mixed-bank failure is deduced from this geometric estimate. The original chart and dyadic coarse/fine encoder are inherited from [COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md) and [DYADIC_COARSE_FINE_QUADRATIC_ISOLATION](DYADIC_COARSE_FINE_QUADRATIC_ISOLATION.md); only the exact score distribution and full-real-ball reading bounds are used. The proof uses no mathematical execution, lattice-point enumeration or unknown-minimum oracle.

Review record: Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (4), Sections 1–4: all PASS. No mathematical execution is used.
