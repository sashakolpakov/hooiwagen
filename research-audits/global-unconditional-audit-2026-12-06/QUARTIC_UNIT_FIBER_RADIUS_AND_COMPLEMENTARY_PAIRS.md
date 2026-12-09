# Quartic unit fibers: residual radius and complementary pairs

Analytical note, 9 December 2026. The single-fiber estimate and complementary-pair identity were independently checked analytically by the proof reviewer. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Actual source and normalization

Let L be an integral selfdual Euclidean lattice with an isometric action of O=Z[eta], eta=zeta_8. Write q(x)=<x,x>. Canonical unitary ideals with their coefficient metric are examples. Put E=Q(eta), and define the E-Hermitian pairing, linear in its first variable, by

    h(x,y)=sum_(j=0)^3 <x,eta^j y> eta^j,   H_x=h(x,x).

For source words this pairing is integral. At the two real places of E^+=Q(sqrt(2)), write H_x as the positive values h_(x,+),h_(x,-); their sum is 2q(x), so q(x)=Tr_(E/Q)(H_x)/4. The two complex components give the usual Hermitian Cauchy inequality. Fix a nonzero original minimum w with q(w)=mu, and an actual dual word y with f_y(w)=h(w,y)=1. Selfduality identifies y with a source word. These hypotheses are used below; no arbitrary dual minimum bound is inferred.

The supplied-reading interface comes from the published [quartic unit-reading catalogue](../dyadic-single-row/QUARTIC_UNIT_READING.md), SHA256 f04df0b82849b86de19c7aa5fa33a7b17569954ebb5d191049746eaa647a8b0d. Its polynomial catalogue of integral O-linear unit readings covers at least one original minimum. That catalogue theorem is operative only when invoked; the geometric statements here are proved for any stated y,w. A unit-reading fiber has ordinary codimension four, not bounded remaining dimension.

## 2. A single unit reading retains a growing radius

The unit 1+sqrt(2) and its inverse preserve L. Comparing their multiples of w with w bounds h_(w,+)/h_(w,-) between (1+sqrt(2))^(-2) and (1+sqrt(2))^2. Thus, with c=1-1/sqrt(2),

    h_(w,+)>=c mu,                 h_(w,-)>=c mu.             (1)

The real Gram of y,eta y,eta^2 y,eta^3 y has eigenvalues h_(y,+),h_(y,-), each twice. Its covolume is h_(y,+)h_(y,-). Every nonzero word of Oy has squared length at least mu. The elementary Hermite bound gamma_4<=4 gives h_(y,+)h_(y,-)>=mu^2/16, so at least one component is at least mu/4.

The continuous closest point of h(x,y)=1 is t=y/H_y. Orthogonality gives

    q(t)=(1/h_(y,+)+1/h_(y,-))/2,
    q(w-t)=mu-q(t)>=c mu/2-2/mu>=mu/10  if mu>=8.            (2)

Indeed Cauchy gives h_(w,sign)>=1/h_(y,sign), so both component differences are nonnegative. Retain the component where h_(y,sign)>=mu/4 and use (1). The last inequality holds at mu=8 and improves thereafter. A through-B reference with B>=mu therefore has residual squared radius B-q(t)>=mu/10. On canonical sources with first squared scale one, this fiber is not forced into a fixed-radius completion range as mu grows. This concerns the stated fiber and metric, not all algorithms on it. Any tensor or polynomial depending only on this same reading is constant on its entire fiber.

## 3. Exact complementary pair and its acquisition boundary

There is an exact complementary dual word

    z=(1+H_w)y-w.                                           (3)

It is integral since H_w is a real algebraic integer and L is an O-module. Also h(w,z)=(1+H_w)h(w,y)-H_w=1. The E-span of y,z contains w. Thus the continuous closest point of h(x,y)=h(x,z)=1 is precisely w: w is in the normal space and orthogonal to the homogeneous joint kernel. This also holds for dependent rows, using their actual span. Moreover sqrt(q(z))<=(1+2mu)sqrt(q(y))+sqrt(mu), since both embeddings of H_w are at most 2mu. Supplied data of polynomial written height permit polynomial-height arithmetic here.

Formula (3) uses the UNKNOWN w. Even after guessing H_w, the ball of radius sqrt(mu) around the known integral center (1+H_w)y is a translate of the original through-mu lattice ball. Enumerating z there is the original short-word problem. In a canonical cap B=poly(D), one may enumerate H_w=a+b sqrt(2) with |a|,|b|<=B; this energy-profile scan does not acquire z. Arbitrary binary-large B requires charging its numerical enumeration. Given a pair and H_w, the candidate w=(1+H_w)y-z is checked in the original source and metric.

Here is a precise paid coverage interface. Suppose an input procedure acquires a quasipolynomial catalogue Y of integral dual rows with polynomial original-data bit height. Enumerate its pairs, compute the actual least-norm point t of h(x,y)=h(x,z)=1 by rational linear algebra, and reject inconsistent pairs. For fixed gamma>1, call the ORIGINAL marked-lattice arbitrary-target list through radius sqrt(s)/gamma around t, where s is its first squared canonical scale. Filter all outputs for original membership, both readings, nonzero value and the original cap. If a catalogue pair covers a minimum w and mu-q(t)<=s/gamma^2, that call includes w. Every empty pair and false output is paid. The operative list contract is the published [marked arbitrary-target list contract](../dyadic-single-row/HN_DECODING_INDEX.md), SHA256 c501663870d9d6ffd23a772945ac16dac7018543ccda59388e3d194ea770f9cd; its fixed-rank mark, success/amplification and original-height premises remain required. This interface does not run a high-rank kernel CVP.

The missing assertion is acquired pair coverage, not existence of (3). Faithfully transporting source and Gram preserves the problem. A rank-four Gram modification must separately prove the relevant unknown word or row remains minimal; this does not follow from the unit-reading catalogue. Applying the catalogue recursively to the first fiber is not justified by the same marked fixed-rank interface: the child has large O-rank and is affine. No polynomial-to-the-D recursion is included in the pair interface.

## 4. Strict winning alone does not make the fiber small

Take L=O^t, t>=2, with orthogonal coefficient metric, and f(x)=sum_j x_j. The fiber f=1 contains exactly t source minima e_j, of squared length one. Its homogeneous kernel has minimum squared length two. Its continuous center is (1/t,...,1/t), and each minimum has residual squared distance 1-1/t. The centered affine class has additive order t: multiplying e_1-(1/t,...,1/t) by a positive integer enters the integral kernel first at t. The E-span of all winners has dimension t. Thus an integral unit reading and strict winning against its kernel do not bound this order or the span of all winners. Selecting one winner here is easy; this is not a selection impossibility statement. This example was supplied and independently checked by the proof reviewer.

The remaining constructive question is whether original input data can acquire a complementary pair, or another cap-valid set of independent equations, with the coverage and total cost above. Neither (2), the easy example, nor faithful tensoring of a fixed reading rules out that construction.

Full analytical coverage through (3), Sections 1--4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
