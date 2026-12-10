# Weighted path lattices and an acquired unimodular quadratic-tag metric

Published constructive note, 10 December 2026. Root requested a growing-rank positive construction after the nonannihilating A2 Gram correction. The proof auditor derived the interval-tag construction and its weighted-source extension; the Socratic peer independently derived the same integral feature map, and root checked its unimodularity. The coordinate chart is written and verified. No unknown shortest word or hidden change of basis is supplied to the construction.

## 1. A recognizable source family

Let N>=2 and let w_1,...,w_(N+1) be positive rational numbers. In the actual source Z^N put x_0=x_(N+1)=0 and

    d_i=x_i-x_(i-1)  (1<=i<=N+1),
    q_C(x)=sum_i w_i d_i^2.                                  (1)

The Gram is tridiagonal: C_ii=w_i+w_(i+1), C_(i,i+1)=-w_(i+1), and every other off-diagonal entry is zero. Its positive definiteness follows because all weights are positive and the difference map is injective. The chart is acquired directly from such a written Gram: read w_(i+1)=-C_(i,i+1), recover the two endpoint weights from the first and last diagonal entries, then check every displayed identity and positivity. All operations have polynomial bit cost. More generally a supplied or independently acquired U in GL_N(Z) with U^t G_original U=C is verified exactly and charged at its written height. No algorithm for finding a hidden such U in an arbitrary input is asserted.

The difference map identifies Z^N with {d in Z^(N+1):sum_i d_i=0}. Every nonzero d has a positive and a negative coordinate, so

    mu(C)=min_(i<j)(w_i+w_j).                                (2)

Indeed q_C(x)>=w_i+w_j for a positive coordinate i and a negative coordinate j. Equality with the minimum in (2) forces precisely two nonzero differences, one +1 and one -1, since all weights are strictly positive. Conversely every such pair is attained. Write r_(a,b) in Z^N, a<b, for the interval word with coordinates one for a<=k<b and zero otherwise. Its differences are e_a-e_b. The shortest words are exactly the signs of those r_(a,b) whose endpoint weights attain (2). Ties are all included.

The minimum pair is not used in constructing the tag metric below. The family is also classically solvable by (2); the tensor construction is a positive arithmetic and readout control, not a claimed new hardness result or a family of large normalized minimum.

## 2. Complete actual quadratic arithmetic

Let Phi_2(x)=(x_i^2,x_i x_j for i<j), with P=N(N+1)/2 coordinates. Its ACTUAL value lattice Lambda_2 is Z^P: the values at e_i give square-coordinate vectors, and Phi_2(e_i+e_j)-Phi_2(e_i)-Phi_2(e_j) gives each mixed-coordinate vector. These written O(N^2) evaluations prove equality without saturation.

For every pair 1<=i<j<=N+1 define the quadratic function

    f_(i,j)(x)=-d_i d_j.                                     (3)

Write T for their P-by-P integer coefficient matrix on the raw Phi_2 coordinates. Every row has at most four coefficients, each of absolute value at most one. On an interval word r_(a,b), its difference vector has only d_a=1,d_b=-1. Therefore

    f_(i,j)(r_(a,b))=1 if (i,j)=(a,b), and 0 otherwise.       (4)

Let V have columns Phi_2(r_(a,b)), in the same pair order. Equation (4) gives T V=I_P. Both square matrices are integral, so T and V are unimodular and V=T^(-1). In particular the interval tags themselves form an ACTUAL integer basis of the full quadratic value lattice.

Consequently

    H=T^t T                                                   (5)

is an acquired positive integral unimodular Gram on Lambda_2, and every interval tag has squared H-norm one. Its entire unit set is exactly {+/-Phi_2(r_(a,b))}: applying T turns the metric into the standard Z^P metric. This proves a simultaneous unit certificate for every original minimum of every positive weighted source (1), including all ties, without testing or guessing a winning label.

The construction is polynomial in N and the submitted height. In the raw feature chart, ||T||_op<=2 sqrt(P), while V has only zero/one entries and ||V||_op<=P. Thus ||H||_op<=4P and ||H^(-1)||_op<=P^2; all entries have polynomial bit length. If an original chart U was supplied, the integral degree-two coordinate map Phi_2(U^(-1)z) transports H back to submitted coordinates, with a polynomial bit bound in the written U and U^(-1). Acquisition of U, when needed, is not free.

## 3. Exact original readout and cost

Ordinary integral unit listing on (Lambda_2,H), in dimension P, returns only valid units and includes all of them on its completeness event. This is the previously proved Part One quantum procedure with acquired short-dual advice. Its cost is P^(O(log P+log log(4P))) times a polynomial in the written height and log(1/epsilon), with fixed original-height exponent. For this particular metric the units are already explicitly available from V, so a quantum call is optional.

Every unit is a signed interval tag. One can read its pair after applying T, or use the general full-quadratic projective reader: choose a nonzero square coordinate, recover rational ratios from mixed coordinates, check every feature, and acquire the original integer line. Negative feature signs give the same projective line and are harmless. Lift through U when present, verify original membership and compare original energies. The source minimum is recovered because every minimizing line in (2) is present; no arbitrary nonpure element of the value span is accepted as a word.

There are exactly 2P units and P original lines. All acquisition, false-sign processing, coordinate transport and energy comparisons have polynomial numerical-dimension and binary-height cost. Thus the construction is an acquired positive metric family in every rank N, using one metric independent of the positive weights. Its classical recognizability and explicit shortest-line list are part of its scope, not an omitted algorithmic step.

## 4. The A2 correction and the exact higher-rank distinction

For N=2 and all weights one, C=[[2,-1],[-1,2]], q_C=2(x^2-xy+y^2). The three functions (3) are x^2-xy, xy, y^2-xy, and (5) is

    H=[[1,-1,0],[-1,3,-1],[0,-1,1]].                          (6)

It is positive integral with determinant one, and H[Phi_2(x,y)]=(q_C(x,y)/2)^2. The normalized symmetric-square background H_(C,2)/4 has entries [[1,-1,1/4],[-1,5/2,-1],[1/4,-1,1]]. Its correction to (6) has K_13=K_31=-1/4, K_22=1/2 and all other entries zero. Thus K vanishes on every pure diagonal but K Phi_2(e_1)=(0,0,-1/4) is NONZERO. This is a genuine nonannihilating Veronese-ideal correction. The shortest word e_1 has C e_1/2=(1,-1/2), which is not integral; the annihilating-correction divisibility argument therefore does not apply.

For unweighted rank N the pure value of (5) is instead

    H[Phi_2(x)]=sum_(i<j) d_i^2 d_j^2
              =((sum_i d_i^2)^2-sum_i d_i^4)/2.              (7)

When N=2, sum_i d_i=0 in three variables implies sum_i d_i^4=(sum_i d_i^2)^2/2, giving (6). For N>=3, x=(1,0,1,0,...,0) has differences (1,-1,1,-1,0,...), so q_C(x)=4 and (7)=6 rather than (q_C(x)/2)^2=4. The growing-rank construction is therefore an input-chart-adapted anisotropic metric, not merely another Gram representation of that fixed radial quartic.

There is an exact obstruction to that PARTICULAR same-diagonal extension. Suppose a positive integral Gram J on the actual Lambda_2 had J[Phi_2(x)]=(q_C(x)/2)^2 for all integer x in unweighted rank N. Every interval tag would then be a unit. Distinct interval tags are independent members of the basis V, so Cauchy--Schwarz gives |J(v_i,v_j)|<1; integrality forces their pairings to be zero. Hence V^t J V=I and J=T^t T uniquely. Equation (7) contradicts the required value at (1,0,1,0,...) when N>=3. This rules out that fixed quartic with that actual lattice in those ranks, while (5) positively supplies a different metric retaining all original minima. It is not a statement about all alternate Grams, all tensor banks or arbitrary inputs.

## 5. Source and execution scope

All value-lattice, interpolation, weighted-minimum and Gram statements are proved explicitly above. Full-Veronese acquisition/readout retains the reviewed source [full-Veronese acquisition and reader](FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md), historical private review SHA256 77171af525ec54b7242cbdef83cb2e8fd5991c5643768180d738170333c8eab7. Ordinary unit listing retains the complete reviewed Fourier/bootstrap manuscript [Fourier/bootstrap chapter](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), historical private review SHA256 0e56cf3349c6516e09f0b788bc43e1340a921b6526d345907d86e22ef7480502, and its preceding proof chapters. These algorithms are optional for the explicit class here, and no new quantum primitive is claimed.

The distinction from annihilating corrections refers to the unpublished alternate-quadratic-Gram/direct-congruence comparison, frozen SHA256 412880ae555bc65539b2b7b64692426f8ead7306f4afa52d207ad606c692c942. That historical comparison is unchanged and is not an operative dependency: the positive construction is proved above, and the precise annihilating-correction implication is proved in [the A2 companion](NONANNIHILATING_VERONESE_CORRECTION_AND_AN_EXACT_A2_UNIT_METRIC.md). No mathematical program, numerical experiment, test or build was used.
