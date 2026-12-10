# Common-grid Gaussian overlaps and center-independent work erasure

Analytical supplement, 10 December 2026. Root proposed the shared-residual extension; the proof auditor independently checks the exact Fourier overlap and its implementation guards. This supplements, without changing, the frozen matched-factory note. It concerns one explicitly aligned implementation of two different lattice preparers. It is not a limitation on arbitrary work transformations, arithmetic evaluation or coherent comparison.

## 1. The aligned finite-grid circuits

Let K be a full sublattice of an integral Euclidean lattice T of ordinary rank N, for the same rational positive bilinear form b, with T/K isomorphic to (Z/2Z)^2. Write q(x)=b(x,x); duals and covolumes below use b. Assume

    dist_b(a,K)>2 for every nonzero a+K in T/K.               (1)

Choose a written dyadic M such that T is contained in F=M^(-1)K. Thus F#=M K# is contained in T#. Put A=K#/T#, of order four, and write H_K=K#/F#, H_T=T#/F#. Choose ONE representative system for H_K; use its intersection with c+H_T as the output representatives for each c in A. All physical residual registers use the same F coordinates. Extra work registers may be padded or identified by any fixed isometry independent of c that preserves the residual register.

Use a fixed safe K-decoder and a fixed safe T-decoder. They may be different and may have arbitrary internal coherent failures. Every non-none output o on the coset x+Lambda must lie in that coset and satisfy q(o)<=1, on every branch; here Lambda is K or T. Their inverse-uncomputation acts only on coset and decoder work, not on the physical residual. In particular the T-decoder and work embedding are independent of c. This last condition excludes arbitrary label-dependent garbage or phases.

For either lattice, write its erasure operation on a named grid point as

    |x>|x+Lambda>|0> -> sum_r |r>|x+Lambda>|eta_Lambda(x,r)>.

After subtracting a valid answer, r=x-o belongs to Lambda and ||x-r||<=1. A none answer leaves r=x. Subsequent decoder uncomputation can mix its work but cannot change these support alternatives. This statement remains true for each contributing term, without a successful-decoding assumption.

Let the K circuit start with any normalized finite amplitude function f(x) on F, independent of c. Let the T circuits start with any normalized finite amplitude function g(x), the SAME for all c, multiplied by exp(-2pi i b(c,x)). Apply the erasure, the exact finite quotient Fourier transform, and then shift the T dual output by +c. Denote the resulting normalized T state by V_c|0>; denote the K state by psi=U_K|0>. The phase is exactly the phase used for a primary T call centered at -c. On a final output y in c+H_T it cancels the +c shift in the Fourier character, leaving exp(-2pi i b(y,x)). The functions f and g need not be identical for the theorem.

## 2. The exact overlap is independent of the label

Set beta_c=<V_c 0,Pi_c psi>, where Pi_c projects the K output onto c+T# and leaves all work registers. Fourier orthogonality over H_T gives

    beta_c = (1/2) sum_{x,x' in F: x'-x in T}
        f(x) conjugate(g(x')) exp(2pi i b(c,x'-x))
        * sum_r <eta_T(x',r),eta_K(x,r)>.                    (2)

The factor is sqrt(|H_T|/|H_K|)=1/2. Equality of residuals in (2) is physical equality, not an identification that depends on c. The common representative choice makes (2) an exact finite-group identity; since c pairs integrally with K, the character is well defined.

Every term that can contribute in (2) has x'-x in K. Indeed, if r is outside T, both decoders must have taken their none alternative, so x=x'=r. If r is in T but outside K, the K alternative is none, x=r, and the T displacement x'-r has norm at most one, with zero included. Since x'-x is in T, (1) forces it into K. If r is in K, both displacements x-r and x'-r have norm at most one, again including zero from none, so their difference has norm at most two. Condition (1) again applies. These are support statements before arbitrary decoder-work inner products; no cancellation assumption is used.

Consequently exp(2pi i b(c,x'-x))=1 in every contributing term, and

    beta_c=beta for every c in A.                            (3)

The earlier radius-one support theorem also gives ||Pi_c psi||^2=1/4: all three nontrivial quotient-character expectations vanish. Finite Fourier aliases preserve those characters because T is contained in F. Thus psi_c=2 Pi_c psi is normalized, and alpha_c=<V_c 0,psi_c>=2 beta is a common complex scalar alpha.

Prepare two copies of psi and condition on equality of their A labels. Its probability is exactly 1/4, so one exact Grover iteration implements the normalized equality branch, as in the matched-factory note. Copy the common label, apply the two controlled V_c inverses and project their complete work/input registers onto zero. The unnormalized surviving label vector is

    (alpha^2/2) sum_{c in A} |c>,
    with success probability |alpha|^4.                     (4)

If alpha is nonzero, its quotient Fourier transform has ONLY the zero port; if alpha=0 this work projection never succeeds. The complex square in (4), rather than |alpha|^2, is essential, but its phase is common. This proves the same zero-port conclusion even when the K and T decoders are different, under the stated alignment conditions.

## 3. Paid Gaussian realization and its scope

This common-grid realization is a modification of Construction B.1, not an assertion that its default K and T grids or representative windows coincide. The quotient F/T is an explicitly acquired finite 2-group. HNF/Smith forms give its Fourier coordinates and an efficient product of dyadic cyclic Fourier transforms, without enumerating its elements. The encoding has polynomially many bits in the written lattice data and log M. Both circuits can use the same fine-grid Gaussian preparation from Lemma A.11; the original K basis divided by M is sufficiently fine after increasing log M by a polynomial amount. The original T decoder is applied to the exact rational cosets in F/T, so the verified-output contract is unchanged.

For written rational scalar original squared width s^2, use the metric s^2 b in B.1. The T center there is -c/s^2, producing precisely the phase in Section 1; the final original-metric dual output is shifted by c. Take s to satisfy the primary 26.1(b) width bound at the charged error for both integral inputs. The B.2 argument uses Poisson summation on the fine grid and Fourier orthogonality, both valid for this common F. For output representatives, enlarge M sufficiently for the common K-basis window to have small tails for all four shifted T-dual distributions as well. This has polynomial written-bit cost: the window tail threshold is bounded using the written K-basis lengths, while the shifted T-dual normalizers have the uniform Poisson lower bound s^N det(T)*(1-rho_(1/s)(T minus {0})), where det(T) is its physical covolume. At the legal width the last parenthesis is bounded below by a positive constant. No tiny port is used as a denominator in this tail estimate.

The resulting circuits have the same quasipolynomial dimension cost and fixed polynomial written-height dependence as the two original primary calls, with two acquired advice sets and constant label overhead. One may choose all four conditional circuits coherently from their explicit formulas; the center occurs only in the initial character and output recoding. This fixes their relative phases. It does not assert phase consistency for an unspecified black-box family of preparers.

If both legal preparations approximate their intended positive Gaussian states within epsilon, the K class probabilities remain bounded below by a constant (the exact common-grid circuit has probabilities 1/4). Conditioning therefore loses only a constant in vector error. Each V_c state then has overlap alpha=1+O(epsilon) with psi_c in the fixed phase convention, so the work projection can have probability 1-O(epsilon). This high success does not reveal a nonzero Fourier port: (3)-(4) hold exactly for the ideal aligned erasure/Fourier circuit. State-preparation deviations preserving its support and center independence do not invalidate that identity.

Finite Fourier rotations and other approximate gates are a separate simulation error. Assign per-gate errors by the full circuit-use count; the final vector is then O(epsilon) close to the ideal aligned result. Its leakage does not come with a relative ordering guarantee for tiny true ports. Reversing an implemented unitary exactly is not, by itself, a proof that its approximate gates satisfy the exact support identity.

The strict-winning Gaussian rank-two instance already verified in the matched-factory note satisfies (1), has genuinely unequal positive cold ports, and can use these legal broad calls. Thus the conclusion is not caused by absence of a promised comparison. A c-dependent work alignment, an operation mixing physical residuals, a different observable, or an arithmetic computation is outside this proof. Any such proposed escape needs its own explicit action, cost and relative-information analysis; no general quantum impossibility follows.

## 4. Source and review boundary

The matched predecessor is [shared work gaussian class cancellation and exact zero ports](SHARED_WORK_GAUSSIAN_CLASS_CANCELLATION_AND_EXACT_ZERO_PORTS.md) (reviewed private-precursor SHA256 16ce689598f6b189fad8e1063d7801c7cc42d7f1bb363d32cca01881bdd37ecf). Section 1 of that note and Section 2 above reproduce the operative safe residual-support argument from [primary Corollary27.2 and Construction B.1](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). Historical credit belongs to the unpublished *Radius-one Gaussian erasure and long-torsion character support* (reviewed SHA256 662e526e397aae20005d17d06d1d551932540cc77eeb544dd766766205921823). The separate ideal Gaussian normalization pipeline in the unpublished *Integral nesting, cold theta-amplitude states and four-port scope* (reviewed SHA256 9481bbe980a50299347173431c1d527e5635207dfa3c5a4a68eb5fd399601ae3) is contextual and is not used as an extra premise for the overlap identity. The complete primary B.1/B.2 proofs and 26.1(b) statement/proof were freshly read in this task; the reviewed text extraction has SHA256 bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729.

Reviewed private precursor of this note: SHA256 `ad80c95f5c001d1630a92217a76016bb930aa85213a63e9ee4f756e5bb426936`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
