# Integral metrics, tensor tags, and exact lattice readout

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT — incomplete quantum proof; no unrestricted exact-SVP claim.** This introductory and theorem section supersedes the separate frozen marked-line introduction. The classical-foundations and Gaussian/class-state chapters are now drafted separately; subgroup recovery, integral decoding and short-dual acquisition remain to be written. The theorem below has an explicit minimum-coverage premise. Filling the exposition gaps does not prove that premise for every input.

## Abstract

A polynomial tag replaces an integer lattice word by a vector of polynomial values. We acquire its actual integer value lattice and give exact original-word readers for full Veronese and compressed odd-power tags. For homogeneous rational metric families there is an exact simplification: any integral field-valued metric with local product below two on a rational tag descends to an ordinary rational integral metric giving that tag squared norm one. The quantum integral-lattice algorithm can therefore operate in the ordinary feature dimension P, without the artificial number-field factor. A finite bank acquired from a written two-generator positive-semidefinite cone preserves every individual unit-vector success in that cone. Classical decoding then recovers an original shortest word whenever one source-derived cone protects one original minimum. Metric-search completeness is proved; universal one-minimum cone coverage is not.

## 1. Original words, actual values, and the coverage premise

Let L have an actual basis b_1,...,b_N and positive rational Gram G. Its words are x=sum_i z_i b_i for z in Z^N, and q(x)=z^tGz. Exact SVP minimizes this ORIGINAL q over nonzero words. Taking the integer span of polynomial tags never changes the original word set: general elements of that span need not be individual tags.

Use one of the following rational-coordinate tags.

* Full degree h>=1: Phi(z)=(z^alpha)_(|alpha|=h), P=binom(N+h-1,h), and Lambda=span_Z{Phi(z):z in Z^N} subset Z^P.
* Compressed odd degree h>=1: Phi(z)=(z_1^h,...,z_N^h), P=N, and Lambda=Z^N exactly.

The actual Lambda is acquired, not replaced by a saturation. Both maps are nonzero on every nonzero word. Every primitive word has a primitive tag in Lambda. A supplied rational line can be tested for a nonzero tag and, if it passes, decoded to one primitive original integer direction. The full tag permits both degree parities and all mixed monomials. The compressed tag retains P=N while allowing a much larger numerical degree.

A form Q on Lambda is integral when its entire bilinear Gram in an actual basis of Lambda has integer entries. Its positivity is positive definiteness on the full rational feature space.

**Coverage premise.** A fully charged source-derived or supplied portfolio consists of pairs of rational positive-semidefinite forms (A_j,B_j) on Lambda, with A_j+B_j positive definite. For one pair, positive rational weights u,v give a form Q=uA_j+vB_j that is integral on Lambda and satisfies Q(Phi(z_*),Phi(z_*))=1 for at least one original shortest nonzero word z_*.

Neither that word nor the successful weights are supplied. The premise is a property of the portfolio, not a promise that an unsuccessful quantum run can test. Section 3 proves that the premise is unchanged if one instead permits totally positive weights in a dyadic real field, requires integrality on the actual scalar extension, and asks for a local product below two. This equivalence applies to the stated homogeneous rational family. It does not apply automatically to affine parameter slices, nonrational matrix dictionaries, or arbitrary cap-dependent value modules.

**Theorem (exact recovery under cone coverage).** Given the original lattice, either tag, the written portfolio and rational 0<epsilon<=1/2, a quantum-classical algorithm returns verified original lattice words or reports failure. Under the coverage premise, it returns an original shortest word with probability at least 1-epsilon. It requires no determinant gap, proper tensor section, first-shell list, successful-weight oracle or evaluation of the unknown target.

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

The separately drafted classical chapter proves the projection algebra, exact extraction, incomplete-list soundness and amplification. The Gaussian chapter supplies the actual finite class state and its preparation error. To complete the requested self-contained proof, the subgroup-conversion/recovery, bounded-distance decoding and short-dual bootstrap must still be written and audited. Until then the interface in this introduction remains an explicitly identified primary theorem, not an internally completed quantum proof.

Allocate error across the finite metric bank and use fresh circuits. Unit tests, original-line readers and original-coordinate checks never turn a false tag into a nonlattice word. They do not certify absence after incomplete output. Minimum correctness follows from coverage and the joint completeness event.

## 5. A finite bank hits every unit success in a two-form cone

For independent rational PSD forms A,B with A+B positive definite, generate the rational row lattice C from all pairs (A_ij,B_ij) in an actual basis of Lambda. The exact integral weight lattice is W=C^#, acquired by normal forms. Write W=V Z^2. The inequalities u,v>0 become two strict rational linear inequalities on integer z; after positive denominator clearing and primitive normalization they are a_1 z>=1 and a_2 z>=1.

The integer hull of this pointed rational wedge has polynomially many vertices and a polynomial written-bit construction. Mapping these vertices back through V gives a finite bank of positive integral metrics. The standard two-dimensional integer-hull algorithm is an explicitly imported classical algorithm here; its complete implementation is not supplied by this introduction.

For any nonzero tag w, the functional

    Q_(u,v)(w,w)=u A(w,w)+v B(w,w)

is linear and coordinatewise nondecreasing. Every integral weight is a convex combination of integer-hull vertices plus a recession direction whose mapped coordinates are nonnegative. Hence some bank vertex has tag norm no larger than the given weight. If that weight makes the tag a unit, the selected vertex gives norm at most one. Its metric is positive integral and w is a nonzero actual lattice vector, so its norm is also at least one. It is therefore exactly one. The bank works simultaneously for every tag, without knowing any target. A dependent pair reduces to the least positive integral scale; a singular sum has no positive-definite combination.

Apply ordinary unit listing and the exact reader to every bank metric. Coverage supplies a unit tag of an original minimum; the reader returns that original direction. No verified original output can have smaller energy. This proves the stated conditional recovery theorem. The search covers every success inside the declared cones, but it does not prove that a source-derived cone succeeds on every input.

## Provenance and working status

This is a separate successor to the frozen introductory draft fb12454e5e1e0f379b5a506f75d702264f48315f409fd95e4a6136ad2036661e. The new descent is proved in [Finite reading labels and one-sign integral shear metrics](../../research-audits/global-unconditional-audit-2026-12-06/FINITE_READING_LABELS_AND_ONE_SIGN_INTEGRAL_SHEAR_METRICS.md) (reviewed private precursor SHA256 ed27d7feb7c157c3e985b4f7d89f03481be284bd8decf3b183be01d67b284e47); this introduction uses its general Section0, not its narrower near-subspace shear coverage. [Full-Veronese](../../research-audits/global-unconditional-audit-2026-12-06/FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md) and [compressed odd-power](../../research-audits/global-unconditional-audit-2026-12-06/COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md) arithmetic and readers retain their exact reviewed source scope. The [classical](CLASSICAL_FOUNDATIONS.md) and [Gaussian](GAUSSIAN_CLASS_STATE.md) chapters are proof drafts, while the remaining quantum chapters are still missing. The [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) is pinned at anthropics/formal-math commit 487d55985d80f85f6b749248c513ec43eae38336.

No novelty is claimed for Newton interpolation, integer hulls, the primary quantum lattice algorithm or basic projective inversion. No full quantum proof or unrestricted exact-SVP theorem is claimed merely from this working manuscript. All old drafts remain frozen; no test, build, mathematical experiment or publication operation was used.
