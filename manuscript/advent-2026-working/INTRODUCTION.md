# Integral metrics, tensor tags, and exact lattice readout

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT — complete exposition of the primary ordinary integral unit/summand algorithm; conditional tensor recovery; no unrestricted exact-SVP claim.** The five foundational proof chapters now give the classical structure, finite Gaussian and class states, subgroup recovery, strict half-radius decoding and short-dual bootstrap. The exact tensor-recovery theorem retains its explicit minimum-coverage premise. Completing the quantum proof does not prove that premise for every input.

## Abstract

A polynomial tag replaces an integer lattice word by a vector of polynomial values. We acquire its actual integer value lattice and give exact original-word readers for full Veronese and compressed odd-power tags. For homogeneous rational metric families there is an exact simplification: any integral field-valued metric with local product below two on a rational tag descends to an ordinary rational integral metric giving that tag squared norm one. The quantum integral-lattice algorithm can therefore operate in the ordinary feature dimension P, without the artificial number-field factor. A finite bank acquired from a written two-generator positive-semidefinite cone preserves every individual unit-vector success in that cone. Classical decoding then recovers an original shortest word whenever one source-derived cone protects one original minimum. Metric-search completeness is proved; universal one-minimum cone coverage is not.

A separate unconditional forward result is developed in [Chapter 36](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md). After the charged cyclic compilation, actual Fourier samples produce a nonzero tag of an unknown shortest word in a proper target section with constant probability. Its original-ideal reader and the distinct stronger-height linearization regime are both proved. The probability of obtaining a useful proper original cut is not established, so this result does not remove Theorem B’s coverage premise.

[Chapter 37](CLASSICAL_SIMULATION_OF_FOURIER_CARRY_SAMPLING.md) supplies a classical simulation of that measured Fourier law under a certified dual-separation bound. In unary rank the earlier unweighted paired bound already suffices, leaving only canonical-section readout quantum at that scale; the stronger LLL implementation is fully classical. This implementation refinement also quantifies why increasing the scale can suppress proper actual-pair capture. It does not replace the missing original-minimum progress argument.

[Chapter 38](WEIGHTED_FOURIER_PAIRS_AND_ORIGINAL_READOUT.md) improves the paired scale by bounding the full tag norm and balancing its metric against the source norm. Its explicit sufficient bound is q^(1/n) > 2048 n^(5/2), with the same paid constant capture probability and exact original-metric projection. This improves acquisition of an actual pair; a probability of useful proper original progress is still required.

[Chapter 39](COMPACT_CYCLIC_FRAMES_FOR_MARKED_LATTICES.md) proves an unconditional compact presentation for every fixed-rank input: an O(n log n)-bit cyclic modulus, all original firsts retained and the exact original metric. The [proper-capture control](../../research-audits/global-unconditional-audit-2026-12-06/PROPER_FOURIER_PAIR_CAPTURE_FROM_A_GAUSSIAN_CARRY_SEAM.md) gives an explicit positive-probability proper original cut on a weighted family, with event-dependent precision and repetition costs. General useful original-minimum selection remains the outstanding operation.

[Chapter 40](CALIBRATED_FOURIER_SECTIONS_AND_ORIGINAL_RETENTION.md) retains the common phase and uses a single Fourier output to obtain a tunable omission bound. A confidence-controlled properness measurement can then justify coherent filtering; exact normalization, all rejected trials and original-height bounds are developed. The [general phase extension](../../research-audits/global-unconditional-audit-2026-12-06/ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md) and [deterministic binary phase bank](../../research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_FLAT_FRAMES_AND_BINARY_PHASE_BANKS.md) remove the cyclic and conjugate-coprime formation requirements in unary rank. No universal passing progress rate or word terminal is inferred.

[Chapter 41](DETERMINISTIC_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md) develops the formation theorem at every fixed native rank. Short independent words suffice to round a free frame deterministically; no cyclicity, oddness, conjugate coprimality or short-basis conversion is required. The exact finite-abelian Fourier law and a polynomial binary phase bank give paid nonzero scalar-tag capture, with one additional native track. All original firsts survive preprocessing, and each fixed first has the stated capture probability. The resulting original section can still equal the source.

[Chapter 42](COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md) uses the already proved shifted module Gaussian sampler directly at rational frame targets. Normalizing each column by its own canonical length scale removes arbitrary scale spread from the geometric-mean index, which is O_r(n sqrt(log n)/epsilon). A sparse fractional phase has a sharper joint retention bound, making sufficient tag-section gates accessible at O(n^(1+delta)) for every fixed delta>0. All original ties and their exact objective remain available. Single-tap phases have a classical sine-law sampler; the canonical frame and section algorithms retain their charged quantum costs. No useful original-projection probability is inferred.

## Two different theorem statements

**Theorem A (the primary ordinary integral unit/summand algorithm).** The algorithm of the [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), whose proof is developed in full in the following chapters, has this unconditional guarantee. Given a positive-definite integral Gram matrix of rank P and rational 0<epsilon<=1/2, it always returns valid pairwise orthogonal unimodular summands, and with probability at least 1-epsilon returns all indecomposable unimodular summands. Selecting the rank-one summands gives a sound list of unit vectors; on the same completeness event this is the complete list, of size at most 2P. Short dual advice is acquired from the original Gram by a Las Vegas procedure, not supplied by an oracle. The expected total cost is

    max(2,P)^(O(log(2P)+log log(4P))) poly(beta,log(1/epsilon)),

where beta is the original written input size and the polynomial exponent is absolute. The [Fourier/bootstrap chapter, Section 7](DUAL_GAUSSIAN_BOOTSTRAP.md#7-what-the-complete-pipeline-now-establishes) gives the explicit sum of the two copy budgets and closes the proof. Every returned summand and unit is valid even on an incomplete run; failure of completeness is not a certificate of absence.

**Theorem B (conditional original shortest-word recovery).** The theorem in Section 1 applies Theorem A to an acquired finite bank of ordinary integral metrics on an actual tag lattice. It recovers an original shortest word if one of the written source-derived or supplied cones protects one original minimum. The original lattice may have any written positive rational Gram; its tag, portfolio, generated metrics and all heights must satisfy the charged input assumptions below. No cyclotomic mark or marked preprocessing is needed in this rational-tag composition.

The quantum part of this composition is the repeated ordinary unit/summand extraction subroutine, including its advice bootstrap and probability amplification. It is not one quantum gate or one call. Exact tag acquisition, the elementary two-form bank, projective inversion and original-energy comparison are classical. Separately stated marked preprocessing in other research notes is not silently imported here.

## 1. Original words, actual values, and the coverage premise

Let L have an actual basis b_1,...,b_N and positive rational Gram G. Its words are x=sum_i z_i b_i for z in Z^N, and q(x)=z^tGz. Exact SVP minimizes this ORIGINAL q over nonzero words. Taking the integer span of polynomial tags never changes the original word set: general elements of that span need not be individual tags.

Use one of the following rational-coordinate tags.

* Full degree h>=1: Phi(z)=(z^alpha)_(|alpha|=h), P=binom(N+h-1,h), and Lambda=span_Z{Phi(z):z in Z^N} subset Z^P.
* Compressed odd degree h>=1: Phi(z)=(z_1^h,...,z_N^h), P=N, and Lambda=Z^N exactly.

The actual Lambda is acquired, not replaced by a saturation. Both maps are nonzero on every nonzero word. Every primitive word has a primitive tag in Lambda. A supplied rational line can be tested for a nonzero tag and, if it passes, decoded to one primitive original integer direction. The full tag permits both degree parities and all mixed monomials. The compressed tag retains P=N while allowing a much larger numerical degree.

A form Q on Lambda is integral when its entire bilinear Gram in an actual basis of Lambda has integer entries. Its positivity is positive definiteness on the full rational feature space.

**Coverage premise.** A fully charged source-derived or supplied portfolio consists of pairs of rational positive-semidefinite forms (A_j,B_j) on Lambda, with A_j+B_j positive definite. For one pair, positive rational weights u,v give a form Q=uA_j+vB_j that is integral on Lambda and satisfies Q(Phi(z_*),Phi(z_*))=1 for at least one original shortest nonzero word z_*.

Neither that word nor the successful weights are supplied. The premise is a property of the portfolio, not a promise that an unsuccessful quantum run can test. Section 3 proves that the premise is unchanged if one instead permits totally positive weights in a dyadic real field, requires integrality on the actual scalar extension, and asks for a local product below two. This equivalence applies to the stated homogeneous rational family. It does not apply automatically to affine parameter slices, nonrational matrix dictionaries, or arbitrary cap-dependent value modules.

**Theorem B (exact recovery under cone coverage).** Given the original lattice, either tag, the written portfolio and rational 0<epsilon<=1/2, a quantum-classical algorithm returns verified original lattice words or reports failure. Under the coverage premise, it returns an original shortest word with probability at least 1-epsilon. It requires no determinant gap, proper tensor section, first-shell list, successful-weight oracle or evaluation of the unknown target.

Tag arithmetic and original readers are classical. Each cone supplies a finite integral metric bank of polynomial written-bit size. Every bank metric is processed as an ordinary integral lattice in dimension P. On the completeness event all its unit vectors are listed; there are at most 2P. The full bank, every rejected unit vector and the original-coordinate tests are paid.

Writing T(P,beta)=P^(4 log_2 P+4 log_2 log_2(4P)) beta^C for the primary bound, the cost is the sum of the ordinary T-costs, including expected short-dual advice and completeness amplification, plus polynomial numerical acquisition/readout work. All generated metric heights and error parameters enter beta. Full degree h=log^{O(1)}(2N) has general quasipolynomial coordinate and node counts. The compressed odd tag has quantum dimension N independently of h and permits general quasipolynomial numerical h, charging power heights and all reader work. A fully charged quasipolynomial portfolio preserves general quasipolynomial dimension dependence and a fixed polynomial exponent on original written height. These are asymptotic bounds, not claims of practical quantum efficiency.

## 2. Exact tag arithmetic and original-line readers

For the full tag, evaluate at the Q=binom(N+h,h) integer simplex nodes a>=0, sum a_i<=h. The vector Newton identity is

    Phi(z)=sum_(|a|<=h) binom(z,a) Delta^a Phi(0).

Every difference is an integer combination of these actual node values. Every binom(z,a) is integral, also for negative coordinates. Thus the node lattice equals Lambda. Its rational rank is P: a homogeneous polynomial zero at all nodes has all its Newton coefficients zero. Column HNF acquires an actual basis without saturation. Node entries have O(1+h log(h+1)) bits; HNF, inverses and transport have polynomial cost in N,h,P,Q and the charged heights. For the compressed tag, Phi(e_i)=e_i gives Lambda=Z^N directly.

A shortest original word is primitive. If z is primitive, choose integers a_i with sum a_i z_i=1. The monomial coefficients of (sum a_i X_i)^h define an integer linear functional on Lambda taking Phi(z) to one. Thus Lambda intersect Q Phi(z)=Z Phi(z). For compressed powers use gcd(z_1^h,...,z_N^h)=1. These Bezout functionals prove primitivity; the acquisition algorithm does not require the unknown word or its functional.

For a full-tag line represented by w, find a nonzero pure-power coordinate w_(h e_i), put r_j=w_((h-1)e_i+e_j)/w_(h e_i), and test every identity

    w_alpha=w_(h e_i) product_j r_j^(alpha_j).

If they hold, clearing denominators and the integer coordinate gcd gives a primitive direction z_0. These tests are necessary and sufficient for a nonzero tag on the line, and the original integer fiber is exactly Z z_0. They work for even h and for h=1. For compressed odd powers require each rational ratio w_j/w_i to be a perfect h-th power in Q, and take its unique signed rational root. Oddness removes independent sign choices. Clear denominators and gcd in the same way. No h^N root enumeration is needed.

Vectors returned in an acquired arithmetic basis are first transported to the raw tag coordinates. Every accepted primitive direction is lifted through the original actual basis and evaluated in G. Its two signs minimize original q along that direction. The finite tests include all coordinates and their actual heights; no transformed tensor norm chooses the final original word.

## 3. Field-product certificates descend to ordinary unit metrics

This section proves why the artificial number-field dimension is unnecessary for the rational-family algorithm. Fix a dyadic n>=4, K=Q(zeta_(2n)), R=Z[zeta_(2n)], F=K^+, and tau=Tr_(K/Q)/n. The actual scalar extension is Gamma=R tensor_Z Lambda. It is not a saturation of the value image.

Let h be a positive K-Hermitian form with integral ordinary form tau(h) on Gamma. For a nonzero rational tag w in Lambda suppose

    product_(real embeddings sigma of F) h_sigma(w,w)<2.

In an actual Z-basis of Lambda, all h_ij lie in R. Indeed integrality of all pairings after multiplying a basis vector by each r in R gives tau(r h_ij) integral; the normalized-trace dual of R is R, because its power basis is orthonormal. Put a=h(w,w). It lies in O_F and is totally positive. Its norm is the displayed product, a positive integer strictly below two, hence one. Therefore a is a unit. The form h/a remains positive and integral over R. Now define

    Q(x,y)=tau(h(x,y)/a),  x,y in Lambda tensor Q.

This is rational, symmetric, positive definite and integral on Lambda, with Q(w,w)=1. The trace removes any imaginary skew part. Conversely any rational integral Q giving w unit norm extends by scalar multiplication to an integral marked metric on Gamma with local product one.

If h=sum_i alpha_i M_i for a fixed rational symmetric dictionary M_i, then

    Q=sum_i tau(alpha_i/a) M_i.

Thus descent preserves the homogeneous rational linear family. When the M_i are PSD and the alpha_i totally positive, the descended weights are positive rational. No bound on the unknown unit or its coordinates is required: descent proves an existence implication, while the separate rational metric search supplies and prices its own witness. It is not a trace estimate on the original h.

For the two-form coverage premise, this proves the exact equivalence between ordinary unit existence and field-product existence in its homogeneous cone. More general field-valued dictionaries can still require the marked-line machinery in the classical-foundations chapter. The simplification here must not be transferred beyond its stated rational-family hypotheses.

## 4. Why an ordinary unit is returned, even with sound incomplete outputs

For a positive integral Gram on Lambda of rank P, each unit vector w spans a rank-one unimodular orthogonal summand: projection x->Q(x,w)w preserves Lambda, since all pairings are integral. Conversely every rank-one unimodular summand has exactly two unit generators.

The primary integral-lattice algorithm has two relevant outputs. First, a Las Vegas quantum stage acquires P independent dual vectors of lengths at most 12P, at expected cost T(P,beta). Second, using that advice and epsilon, a uniform quantum stage returns pairwise orthogonal valid unimodular summands; with probability at least 1-epsilon these are all indecomposable unimodular summands. Select rank-one outputs and their two unit generators. There are at most 2P; every returned unit is valid even on an incomplete run. An omitted unit need not be detectable.

The [classical chapter](CLASSICAL_FOUNDATIONS.md) proves the projection algebra, exact extraction, incomplete-list soundness and amplification. The [Gaussian chapter](GAUSSIAN_CLASS_STATE.md) supplies the actual finite class state and its preparation error. The [subgroup chapter](SUBGROUP_RECOVERY.md) constructs coherent conversion and generator recovery with explicit copy and error counts; the [integral decoder](INTEGRAL_DECODER.md) fixes their simultaneous parameters and proves strict half-radius decoding. The [Fourier/bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md) proves the finite Fourier step and acquires short dual advice from the original Gram. These give a complete proof of Theorem A, including its quantum subroutine, rather than an HSP or Gaussian oracle substitution.

Allocate error across the finite metric bank and use fresh circuits. Unit tests, original-line readers and original-coordinate checks never turn a false tag into a nonlattice word. They do not certify absence after incomplete output. Minimum correctness follows from coverage and the joint completeness event.

## 5. An elementary finite bank hits every unit success in a two-form cone

Let A and B be independent rational PSD forms on the actual lattice Lambda, with A+B positive definite. Generate the rational row lattice C from all pairs (A_ij,B_ij) in an actual basis of Lambda. A weight vector w=(u,v) gives an integral form exactly when w belongs to W=C^#, because integrality requires every bilinear Gram entry to be an integer. Rational normal forms acquire a basis of this full rank-two lattice.

Choose a positive integer D0 clearing the denominators of that basis, and put M=D0 W subset Z^2. This is the actual scaled weight lattice, not a saturation. Let Delta=[Z^2:M]. Its binary length is polynomial in the input size, although Delta itself need not be small. The adjugate identity gives Delta e_1,Delta e_2 in M.

We construct a finite bank without knowing any successful weight or target. Partition the integer interval [1,Delta] into

    I_j=[2^j,min(2^(j+1)-1,Delta)],  0<=j<=floor(log_2 Delta).

For every rectangle I_i times I_j meeting M, acquire one actual point p in that intersection and include the metric Q_p=(p_1/D0)A+(p_2/D0)B. There are at most (1+floor(log_2 Delta))^2 metrics. They are positive definite and integral; their weight heights are polynomial in the written input.

**Why the bank preserves every unit success simultaneously.** Suppose some positive w in W gives a nonzero v in Lambda squared norm one. Set z=D0 w in M. Reducing each z_i to the representative z_i' in {1,...,Delta} modulo Delta gives z' in M with 0<z_i'<=z_i. Since A(v,v),B(v,v)>=0, the corresponding metric has norm at most one on v. It is positive integral, so that norm is exactly one.

Let p be the bank point in the dyadic rectangle containing z'. Each p_i<2z_i'. At least one of A(v,v),B(v,v) is positive because A+B is positive definite. Therefore

    0<Q_p(v,v)<2 Q_(z'/D0)(v,v)=2.

The left side is a positive integer, hence one. This proves simultaneous preservation for every successful nonzero lattice vector, including every tag. Neither the reductions of z nor the evaluations on v are performed by the algorithm; they prove that its target-independent bank works.

Here is an elementary exact construction of the points p. Write the integer column HNF of M as the basis (a,0),(b,c), with a,c>0 and 0<=b<a. Thus Delta=ac, and its points are (a s+b t,c t). For an integer rectangle [L1,U1] times [L2,U2], put

    t0=ceil(L2/c),  t1=floor(U2/c),  n=t1-t0+1.

If n<=0 the rectangle is empty. Otherwise the number of its M-points is

    F(n,a,-b,U1-b t0)-F(n,a,-b,L1-1-b t0),             (5.1)

where F(n,m,A,B)=sum_(i=0)^(n-1) floor((Ai+B)/m). This expression counts the allowed integers s separately for each t=t0+i. It is an exact integer count, not a lattice-volume approximation.

For completeness, F is computed by a Euclidean recursion. For n=0 return zero. Write A=q_A m+A0 and B=q_B m+B0 with 0<=A0,B0<m, using mathematical floor division even when A or B is negative. Then

    F(n,m,A,B)=q_A n(n-1)/2+q_B n+F(n,m,A0,B0).

The last term is zero if A0=0. Otherwise let Y=floor((A0(n-1)+B0)/m). Counting the integer levels y=1,...,Y under each column gives

    F(n,m,A0,B0)=nY-F(Y,A0,m,m-B0+A0-1).              (5.2)

Indeed the contribution of a fixed level y is n-ceil((my-B0)/A0). Summing these contributions is (5.2), with the new summation index y-1. The modulus has decreased from m to A0; after the next division the moduli follow the Euclidean algorithm. This proves termination in O(log(2m)) divisions. All counts and intermediate integers here have polynomial binary length; no loop runs over the numerical Delta or over all t.

A positive count in (5.1) yields a witness by binary search on the integer t interval, retaining a half whose exact count is positive. After O(log(2Delta)) count calls, one t remains. The least integer x>=L1 satisfying x=b t mod a is then x=L1+((b t-L1) mod a), and positivity of the count ensures x<=U1. Return p=(x,c t). The HNF, all dyadic cells, each count recursion and every witness thus have polynomial written-bit cost. This replaces an integer-hull oracle by an explicit algorithm.

If A and B are dependent, their positive combinations lie on the ray through Q0=A+B. If Q0 is positive definite, divide it by the rational gcd of all its bilinear Gram entries to obtain the primitive integral form on that ray. Every other positive integral form on the ray is a positive integer multiple of this one, so it alone preserves all unit successes. If A+B is singular, no positive combination is positive definite.

Apply ordinary unit listing and the exact original-line reader to every bank metric. Under the coverage premise one original minimum has a unit tag for a cone, and hence for a bank metric. The completeness event supplies that tag, and the reader returns its original direction. Every accepted output is checked in the original lattice and metric; selecting the least original energy gives an original minimum. This proves the conditional recovery theorem without an integer-hull import. It does not prove that some source-derived cone succeeds on every input.

## Provenance and working status

This is a separate successor to the frozen introductory draft fb12454e5e1e0f379b5a506f75d702264f48315f409fd95e4a6136ad2036661e. The new descent is proved in [Finite reading labels and one-sign integral shear metrics](../../research-audits/global-unconditional-audit-2026-12-06/FINITE_READING_LABELS_AND_ONE_SIGN_INTEGRAL_SHEAR_METRICS.md) (reviewed private precursor SHA256 ed27d7feb7c157c3e985b4f7d89f03481be284bd8decf3b183be01d67b284e47); this introduction uses its general Section0, not its narrower near-subspace shear coverage. [Full-Veronese](../../research-audits/global-unconditional-audit-2026-12-06/FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md) and [compressed odd-power](../../research-audits/global-unconditional-audit-2026-12-06/COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md) arithmetic and readers retain their exact reviewed source scope. The [classical](CLASSICAL_FOUNDATIONS.md), [Gaussian](GAUSSIAN_CLASS_STATE.md), [subgroup](SUBGROUP_RECOVERY.md), [integral-decoder](INTEGRAL_DECODER.md) and [Fourier/bootstrap](DUAL_GAUSSIAN_BOOTSTRAP.md) chapters together supply the complete ordinary quantum proof used here. The [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at anthropics/formal-math commit 487d55985d80f85f6b749248c513ec43eae38336.

No novelty is claimed for Newton interpolation, Euclidean floor sums, the primary quantum lattice algorithm or basic projective inversion. The elementary bank proof above is credited to the root author and independent peer/results reviews of the manuscript construction. Standard finite-gate compilation and polynomial-time exact integer linear algebra remain explicit foundations. The ordinary quantum proof is supplied; unrestricted exact SVP still requires the unproved minimum-coverage premise. All historical drafts remain frozen. No test, build or mathematical experiment was used.
