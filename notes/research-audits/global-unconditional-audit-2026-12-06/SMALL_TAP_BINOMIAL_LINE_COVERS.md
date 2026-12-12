# Small-tap singular binomials give acquired small-field line covers

Analytical research note, 2026-12-08. The working proof and final repository copy received four full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and citations are frozen. No mathematical programs or experiments were run.

The output is a small-field LINE COVER containing all capped solutions of a supplied binomial. The lines may contain other original words. Exact original SVP or nonzero-class CVP on those lines therefore gives an original-word search operation, not a complete list of binomial solutions. No binomial-acquisition theorem is claimed.

## 1. Input and precise output

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, and G=Gal(K/Q). Let I be any nonzero fractional R-ideal, with q(x)=av_K(alpha x bar(x)), alpha in K^+ totally positive. Supply rational B>=0, nonzero b in K, and a NONZERO operator

    Theta=sum_(odd 1<=a<=D) c_a sigma_a in Z[G],
    sigma_a(zeta)=zeta^a, 1<=D<2n.                            (1)

The integers c_a may be signed and written in binary. Combine any repeated automorphisms and check Theta!=0 explicitly. The equation is

    x^Theta=product_a sigma_a(x)^c_a=b, x!=0.                (2)

Theta need not be invertible on the regular representation. There is a zero-error expected quantum algorithm acquiring at most 2n rational E-lines in K, for an acquired standard subfield E of degree e<=2D, containing EVERY x in I satisfying (2) and q(x)<=B. Their exact original intersections have polynomial bit height in n, the written exponents/source/tag and the binary cap.

Exact original SVP in these intersections costs 2^{O(e)} times polynomial written height. If a capped binomial solution exists, this gives a nonzero ORIGINAL word through B. That shorter word need not satisfy (2). A binomial certified on the entire original cap consequently gives an exact original cap decision/search reduction; a tag known only to retain one desired word gives the corresponding positive search guarantee. Failure of an uncertified tag is not an empty-ball certificate.

An extra original affine congruence class known not to contain zero can be intersected with each line and solved by exact rank-e CVP to zero. This retains the requested class. No uniform complete listing of all points in an arbitrary binary-radius ball is asserted.

## 2. A small-tap character lemma

Let chi be primitive of conductor q=2^f>=8. The units modulo q are {+/-5^t}, where 5 has order m=q/4. Induction by squaring gives v_2(5^(2^k)-1)=k+2, hence 5^(m/2)=1+q/2 modulo q. Primitivity makes chi nontrivial on this kernel of reduction modulo q/2. Therefore omega=chi(5) is a primitive m-th root.

The powers 1,omega,...,omega^(m/2-1) form a rational basis, since the minimal polynomial is X^(m/2)+1. Each chi(a) is a signed basis element. Two positive odd residues a,b occupy the same basis position only if

    a/b in {1,-1,1+q/2,-1+q/2} modulo q.                   (3)

These are exactly the residues whose powers of 5 agree modulo m/2, allowing the sign coordinate. For 0<a,b<=D<q/4, the congruences a=b, a=-b, a=b+q/2 or a+b=q/2 leave only a=b. Thus the chi(a), for distinct positive odd a<=D, are Q-linearly independent whenever q>4D.

Consequently chi(Theta)!=0 for every character of G whose primitive conductor exceeds 4D. This does not depend on exponent magnitudes or signs. Let Q be the smaller of 2n and the largest power of two at most 4D, and put

    E=Q(zeta_Q), e=[E:Q]=Q/2<=2D.                           (4)

Here Q>=4. Every character at which Theta vanishes factors through Gal(E/Q). If Q=2n, the single line K gives the theorem, and direct original SVP has dimension n=e<=2D; no ratio reconstruction is required.

Assume Q<2n. The automorphism h=sigma_(1+Q) generates Gal(K/E), since 1+Q has order 2n/Q by the same valuation induction. Every character zero of Theta is a zero of h-1. Semisimplicity of the rational group algebra therefore implies

    r Theta=h-1 for some r in Q[G].                         (5)

Acquire r by rational linear algebra in the n-dimensional regular representation. Complex solvability implies rational solvability for this rational system. Minor bounds give coefficient bit lengths polynomial in n and the written bits of c_a; in particular log(1+||r||_1) is polynomial. No character values or discrete logarithms are computed by the algorithm.

## 3. Bounds for the ratio

Choose an integer M>=1 with MI subset R and a power of two U>=1 bounding every |sigma x| for original B-words. A certified upper bound on sqrt(nB/min_sigma sigma(alpha)) suffices, with polynomial logarithmic height. B=0 has no nonzero targets. Put

    W=(MU)^n, V=ceil(n log_2(MU)).                           (6)

For a capped nonzero x the integer |N(Mx)| lies in [1,W]. Every finite valuation of Mx lies in [0,V], and |sigma x|>=M^(-n)U^(-(n-1)). Therefore y=h(x)/x satisfies W^(-1)<=|sigma y|<=W. Its signed prime valuations lie in [-V,V], as differences of two valuations of Mx; the rational M cancels at conjugate primes.

On each finite-prime orbit and the archimedean logarithm module, (2) and (5) give

    v(y)=r v(b), log|sigma y|=r log|sigma b|.                (7)

These are rational linear combinations, NOT expanded field power products. Unknown Theta-kernel components cancel. In particular, the support of (y) lies over the numerator/denominator ideal support of b alone.

## 4. Acquire its ideal and positive profile

Factor those two ideals using verified quantum integer factorization and cyclotomic prime decomposition. Complete each prime orbit and apply r to its valuation vector. Reject nonintegral proposed valuations or those outside [-V,V] BEFORE constructing ideal powers. All other ratio valuations are zero by (7). The candidate J_y has polynomial written size on every retained trial. Factoring M is unnecessary.

Acquire an exact integer denominator M_y with M_y J_y subset R, for example by multiplying rational primes to the largest required negative valuation in their orbit. Its logarithmic size is polynomial in the b-support and V.

Apply r to certified approximations of log|sigma b|. Its polynomial logarithmic norm bound charges the precision loss. Genuine results lie in [-log W,log W]. Use a fixed 1/2 guard outside this interval, rejecting trials certified farther out BEFORE exponentiation. Take preliminary log error at most 1/4; allowing for that approximation slack, the conservative derivative bound 2 exp(2) W^2 applies throughout retained exponentiation intervals. Polynomial precision then reconstructs M_y^2 y bar(y), since inverse cyclotomic Fourier interpolation averages n terms. Approximate all arithmetic and roots enough for coefficient error <1/4, then round the integral coefficients.

Reject unless the candidate eta=y bar(y) in M_y^(-2)R is real and totally positive and J_y bar(J_y)=(eta), exactly. The guards bound every false intermediate; no exact logarithmic-boundary comparison is required. Lenstra--Silverberg's prescribed-generator algorithm supplies y0 with (y0)=J_y and y0 bar(y0)=eta, or rejects. Its compatibility hypothesis is checked first. Every possible y differs by a root of unity, so enumerate y_j=zeta^j y0, 0<=j<2n. All genuine ratios occur. No potentially huge field power product for r(b) must be formed or checked; spurious ratios only give extra line proposals.

## 5. Original intersections and optimization

For each proposed y_j acquire over Q

    U_j=ker(v -> h(v)-y_j v), v in K.                       (8)

The kernel is zero or an E-line: for two nonzero solutions v,u, their ratio is fixed by h, and conversely uE consists of solutions. This uses exact n-dimensional rational linear algebra, not a supplied Hilbert--90 witness.

Intersect every nonzero U_j with the ORIGINAL I by rational kernels and integer HNF, retaining the original metric. Its ordinary rank is e because I is full in K and U_j is rational. Bases and rational Grams have polynomial written height; there is only one field restriction, so no recursive height inflation.

Run exact SVP in each intersection and retain any nonzero original word through B. A genuine capped binomial solution lies in one line, whose minimum is no longer. This is why imposing a final binomial test on the returned shorter word would invalidate the stated ORIGINAL-word guarantee. If a congruence coset not containing zero is requested, compute its actual intersection with U_j; reject emptiness or solve exact CVP to zero in the resulting affine rank-e lattice.

The exact SVP/CVP interface uses rational Gram inner products and rational linear algebra; it does not introduce algebraic Cholesky coordinates. Micciancio--Voulgaris gives 2^{O(e)} time times polynomial entry-bit dependence. All 2n phases, zero kernels, empty cosets and rejected line minima are charged. A conservative e^{O(e)} bound also suffices for polylogarithmic D.

## 6. Scope and prior arithmetic

The unpublished workspace manuscript `research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md` gives complete capped solution LISTING when the regular exponent operator is invertible. [Shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A, reproduces its fixed-exponent ideal/logarithm/norm-prescribed-generator arithmetic and records its provenance. Here a possibly singular Theta only reconstructs the ratio h(x)/x. Original small-field optimization then supplies a word; this is deliberately a different output contract.

The field-degree bound uses the largest positive TAP INDEX D, not the number of taps alone. Widely separated automorphisms do not give this bound. Exponents may have large binary height: rational linear algebra and its logarithmic precision loss are polynomial in that height. For D=polylog(n), all arithmetic and original optimization are quasipolynomial in n with an absolute polynomial exponent on original input bits.

The result can strengthen a coefficient-transporter test by allowing any nonzero difference of two distinct small-tap monomials, rather than a pure-power pivot. It does not acquire such a binomial uniformly, and it does not make the Witt radius cover an arbitrary mu/g. Relation certification and coverage remain required.

Primary exact lattice reference: [Micciancio--Voulgaris](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf), entry-bit dependence on page 5 and Theorem 3.9. Prescribed-generator reference: [Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373). Published arithmetic details: [shared odd-Witt interpolation](SHARED_ODD_WITT_INTERPOLATION.md), Appendix A.4--A.5. No new unbundled proof dependency is imported. The [odd-moment hypersurface decoder](ODD_MOMENT_HYPERSURFACE_READOUT.md) instead uses a jointly invertible family of coefficient ratios and gives complete listing; that stronger conclusion is not asserted for a lone singular binomial.

Review record: all four full working-copy and final repository-copy reviews through (8), Sections 1--6 PASS. The final header/footer update records review status only; mathematics and citations are unchanged. No mathematical execution or Git operation was used.
