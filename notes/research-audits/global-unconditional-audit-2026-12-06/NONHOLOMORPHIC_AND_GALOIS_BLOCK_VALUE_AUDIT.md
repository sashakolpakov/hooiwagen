# Independent audit: nonholomorphic norm divisors and small Galois blocks

The complete saved versions of [nonholomorphic norm-ray divisors](COMPLETE_NONHOLOMORPHIC_NORM_RAY_DIVISORS.md) and [small Galois block value modules](SMALL_GALOIS_BLOCK_VALUE_MODULES.md) pass independent review. They are positive arithmetic acquisition results on written polynomial banks. Neither supplies uniform geometric capture or general zero-set readout. This review runs no producer, checker, or numerical experiment.

## Complete nonholomorphic ray normalization

Write E=Q(zeta_(4e)), F=E+, A=Z[i]. The explicit O_F basis and order proof check: O_E=Z[s]+zeta Z[s], s=zeta+zeta^-1, and conjugation invariance forces the second coefficient to vanish. The basis 1,zeta^j+zeta^-j has the stated trace Gram and discriminant. Thus restriction to an acquired O_F-module of rank 2R has the required explicit maximal-order data for the credited pseudo-HNF interface.

In those F-source coordinates, conjugation is linear and a degree-K polynomial f(z,bar z) remains an ordinary degree-K polynomial with E coefficients. No conjugate inputs are independent. Splitting coefficients in 1,zeta allows the existing q-ordering proof to acquire W_1 and the degree-2K pair module W_2 over O_F, with unchanged local interpolation/normal-form arguments. Its arithmetic portion does not require the base field to contain i.

For each later coefficient row c, the W_1 image and its O_E-span give J=<f_c(L)>_(O_E). The Hermitian image of W_2 is F-valued and gives K_c=<f_c bar(f_c)>_(O_F). Hence I=Norm_(E/A)(J) is always a valid Gaussian divisor, and F-source CRT makes M=Norm_(F/Q)(K_c) the exact rational gcd of squared Gaussian norm values. The quotient D=M/Norm_(A/Q)(I) is therefore a positive integer, also for fractional original coefficients.

The CRT must use F-primes here. An E-source CRT argument that treated conjugate source components independently would not prove the claim. The saved proof uses the correct domain:

* If ell splits in A, every F-prime over ell splits in E=F(i), and one E-prime over each F-prime lies over a specified Gaussian prime. F-source CRT simultaneously minimizes those selected valuations. Thus I is exact at each split Gaussian prime, though its two minimizing global words can differ.
* At two, the unique E-prime makes the baseline exact.
* At an inert Gaussian ell, the Gaussian valuation is half the valuation of the squared absolute norm. The additional exponent is exactly v_ell(D)/2.

Only the inert part of D supplies a correction. The saved Gaussian example with D=5 and full Gaussian divisor one correctly demonstrates why taking a square root of all D is invalid.

At a nonsplit E/F prime, the norm valuation is a fixed positive multiple of the single source valuation, so minimization commutes with it. At a split F-prime Q, normalize the two component polynomials separately by their coefficient contents. Their product is coefficient-primitive by Gauss's lemma. Its extra fixed divisor is at most w_(N(Q))(2K), whereas the discrepancy subtracts the two nonnegative individual fixed divisors. This proves

    0<=Delta_Q<=w_(N(Q))(2K),
    v_ell(D)<=e*w_ell(2K),
    D divides ((2K)!)^e.

In particular N(Q)>2K forces a simultaneous unit value, so there is no excess there. If ell is Gaussian-inert and Q splits in E/F, its residue field contains a square root of -1. Its residue degree over ell is even, so N(Q)>=ell^2. Therefore only inert rational primes ell with ell^2<=2K require examination. Enumerating them and extracting their valuations from D acquires the complete correction without factoring any large ideal norm or evaluation.

Both symbolic examples check in full. For the zeta_8 example the two displayed E-values differ by a dyadic-only element, have exact common dyadic valuation two, and supply J=P^2. The two reductions at three are t^8 and 1-t^8 over F_9, while the actual value at zero has relative norm six. Thus the complete divisor is six, baseline two, and D=9. The Gaussian example has value gcd one but squared-value gcd five, as stated.

The degree and height accounting is sound: W_1 has 2P F-components, W_2 has 2P^2, source rank is 2R, and numerical degree is respectively K and 2K. Fractional coordinate changes and pair coefficients are charged, while q-ordering bounds the additional structural depth independently of original height. The resulting operation normalizes all later sums BEFORE their final norm, including nonholomorphic dependence; it is not the complete Gaussian module of sums AFTER taking norms.

## Small Galois blocks

For h dividing n/2, F=Q(zeta_(2n)^h) has [E:F]=h, contains Q(i), and O_E is free over O_F on 1,zeta,...,zeta^(h-1). Restricting L to O_F and its marking to J^h is therefore exact, including nonfree modules after the charged pseudo-HNF step.

Every H=Gal(E/F) source conjugate is F-linear in the hR-dimensional chart. Consequently each partial norm g_i=Norm_(E/F)(f_i) is an ordinary F-polynomial of degree at most hK. Multiplication-determinant evaluation and interpolation can acquire its coefficient array with the stated numerical degree, monomial-count and coefficient-height charges. H fixes the formal F-coordinates; its action on the coefficients gives the actual partial field norm at every original source word.

Applying q-ordering acquires the full O_F-value module V_H, its bilinear dual, and the exact ideal c.V_H for every later F-linear combination. Ordinary F-polynomial continuity and module CRT then give the full Gaussian divisor after the remaining outer norm. This preserves cancellations inside the block. It is generally a different function from a Gaussian linear combination of the original full norms.

For metric normalization one may explicitly use

    h_F=(1/h) Tr_(E/F)(h_E),

whose average over the real places of F is the original q. Acquiring the restricted Hermitian form from the original Gram and J^h also includes this factor automatically. The cost polynomial in binomial(hR+hK,hR), field degree, bank size and written heights has the stated quasipolynomial regime when hR and logarithmic degree/bank size are polylogarithmic. The full-norm endpoint with large hR need not be affordable.

These two constructions should remain distinct. Real-subfield restriction prices conjugated source dependence and its norm-value discrepancy. A subgroup fixing i gives holomorphic block mixtures before the outer norm. Neither assertion by itself resolves the geometric selection limitations recorded in the [q-ordering geometric audit](Q_ORDERING_GEOMETRIC_SELECTION_AUDIT.md), and neither claims that a passing polynomial has an affordable general zero-locus readout.

## Constructive four-block escape on the isolated family

The complete [four-block escape note](FOUR_BLOCK_ESCAPE_OF_HOMOGENEOUS_RAY_LIMIT.md) also passes independent review. It supplies a concrete positive use of the block theorem on the SAME isolated-minimum family from the earlier geometric audit. This is not a uniform coverage theorem and needs no numerical run.

For e>=64 and F=Q(zeta^4), the extended ideal has the exact decomposition I=sum_(j=0)^3 zeta^j I_F. Relative-trace orthogonality gives

    (1/4)Tr_(E/F) h(x,y)=sum_(j=0)^3 h(X_j,Y_j).

Thus the general relative-average metric formula above specializes to the SUM of four H blocks, not one quarter of that sum. Each coordinate X_j=(1/4)Tr_(E/F)(zeta^(-j)x) is genuinely F-linear and takes the original module into I_F. It is not an E-linear source form. This is the essential distinction from the earlier homogeneous E-ray family.

The independent X coordinates prove that f=X_0 X_1 X_2 X_3 has full value ideal I_F^4. Its Gaussian relative ideal norm has an acquired generator gamma with |gamma|^2=1, since I_F is unitary. Gamma need not be a Gaussian unit or equal one; the saved proof correctly retains it. Norm_(F/Q(i))(f)/gamma is integer-valued on the original source. Its fifth power uses gamma^5, still of modulus one; valuations also show that this is the full power-ray normalizer.

For H=[[4,1],[1,5]], eliminating Y gives

    h(X,Y)=5|Y+X/5|^2+(19/5)|X|^2.

The four-coordinate sharp local capacity on sum h<=12 is therefore (15/19)^4. In the full eight-coordinate metric, different X_j have zero cross covariance and their self covariance is 5/19. The degree-twenty monomial f^5 consequently has exact squared Fock norm

    ((5!)^4/20!)*(5/19)^20.

The displayed integer identities prove its cap score chi<1: 20!/(5!)^4=11732745024, (60/19)^5<315, and 315^4<11732745024. There are [F:Q(i)]=e/4 remaining embedding factors. Product-reference contraction and AM--GM on the original q-ball give the global score chi^(e/4), with no missing metric or normalizer factor.

Finally the fifteen nonempty-subset columns Norm_(E/F)(sum_(j in S) X_j)=(sum_(j in S) X_j)^4 polarize to 24f. The division by 24 is justified by the acquired full block value module, not by declaring each column separately divisible. The zero set f=0 on actual F-words is the union of the four hyperplanes X_j=0. Their original-module intersections are saturated O_F-modules of rank seven, so the claimed proper-rank cover is exact.

The same-variable fifth power improves the bound while leaving this four-component zero set unchanged. Degrees, support and block rank are constant; the remaining norm stays contracted. The result therefore escapes the earlier homogeneous E-ray and its coefficient-slope limitation without contradicting either. Arbitrary child solving and a uniformly available block chart/margin remain separate, correctly stated obligations.
