# Exact local images of normalized invariant quadratic readings

Analytical repository companion, 9 December 2026. Root proposed normalization by the actual ordinary quadratic value lattice and exact5-adic image recovery; the proof auditor independently checked the construction and supplies this saved proof. The result strengthens the residue-image interface of the weighted fixed-rank companion. Earlier published predecessors and the FULL-reviewed private precursor remain unchanged. No mathematical program or experiment is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Acquire the actual value lattice from quadratically many values

Let K=Q(zeta_(2n)), n>=8 dyadic, R=Z[zeta], m=n/2. Supply an ordinary basis e_1,...,e_N of an actual marked R-module L of rank r, N=nr, and an invariant positive rational Gram for the ORIGINAL objective. Supply k invariant rational homogeneous quadratic readings q=(q_1,...,q_k). They need not be independent or positive. Their values have a common written denominator. Define the ordinary rational lattice J=span_Z{q(x):x in L} in its actual rational span.

Acquire q(e_i) and q(e_i+e_j), i<j, a total of N(N+1)/2 vector values. These generate J exactly, because for every a in Z^N,

    q(sum_i a_i e_i)=sum_i a_i^2 q(e_i)
       +sum_(i<j) a_i a_j [q(e_i+e_j)-q(e_i)-q(e_j)].        (1)

Conversely every acquired vector is an actual source value. Clear the common denominator, use ordinary HNF, and restore it to obtain an actual rational basis matrix B0 in Q^(k by s) with J=B0 Z^s. The integer combinations producing its columns may be retained. Choose a rational left inverse C0 with C0 B0=I_s and put q'=C0 q. Since every value q(x) lies in J, we have

    q(x)=B0 q'(x), q'(x) in Z^s,
    span_Z{q'(x):x in L}=Z^s.                              (2)

This is an ordinary rational output transformation, not a field-valued or p-adic change of the declared readings. Its entries and inverse maps have polynomial height in N,k and the original input length beta by ordinary minor bounds. The proper rank s is acquired exactly. If s=0 every reading is the zero quadratic polynomial, and the local image statement below is immediate. The original objective and source metric are not replaced by the normalized readings.

## 2. Integral bilinear coordinates at five

Use the actual input-derived pseudobasis and simultaneous ideal generators at both places over5 from the weighted fixed-rank theorem. Locally L_5 becomes B^r times B^r, where B is the unramified degree-m valuation ring over Z_5. The source

    S_5={(Z,W) in B^r times B^r:
                       Z mod5 !=0 and W mod5 !=0}

is the local primitive source excluding (2+i)L and (2-i)L. Every original nonzero minimum belongs to the corresponding global source: division by either Gaussian factor reduces the original invariant squared energy by5. This assertion does not require canonical weights or freeness over R.

The normalized invariant readings have exact expressions q'_l(Z,W)=Tr_(Frac(B)/Q_5)(Z^t A'_l W)/m. The matrices A'_l are computed from the actual Hermitian coefficients and local ideal generators. They are integral: (2) and density give integrality of q'_l on all B^r times B^r; isolating one entry and using the perfect unramified trace pairing, with m a5-unit, forces A'_l in M_r(B). Large known rational denominators can appear in the intermediate description, but their exact cancellation and required extra precision have polynomial original bit cost.

The matrices A'_1,...,A'_s are automatically F_5-linearly independent modulo5. Indeed a nonzero dependence u over F_5 would make u dot q' vanish modulo5 on the entire local source and hence on every actual x in L. This contradicts the full ordinary value span Z^s in (2). Thus this normalization removes ALL elementary5-adic dependence at once; it is not merely a choice of independent rows from one unnormalized residue matrix.

## 3. Exact surjectivity on the primitive source

Assume 0<s<m, write F=B/5B, and choose Z uniformly in F^r. For every nonzero u in F_5^s, A'(u)=sum_l u_l A'_l is a nonzero F-matrix, so Pr[Z^t A'(u)=0]<=5^(-m). The trace pairing shows that the map W -> (Tr(Z^t A'_l W)/m)_l has F_5-rank s unless one of these events occurs. The union bound gives failure probability at most(5^s-1)5^(-m)<1/5. Test the rank and repeat; all failed samples and tests are charged. A passing Z is nonzero. Lift it to an acquired element of B^r.

For this fixed lift define the Z_5-linear map T_Z:B^r -> Z_5^s by the exact readings. Its residue matrix has rank s, so one s-by-s minor in an integral ordinary basis is a unit. Inverting that minor gives an integral right inverse R_Z:Z_5^s -> B^r, and T_Z R_Z=I_s. Thus T_Z is surjective at EVERY precision and on the full5-adic modules, not only modulo5.

The residue kernel has dimension rm-s>0. Choose a nonzero residue kernel vector and any integral lift v. Since T_Z(v) is divisible by5,

    v0=v-R_Z T_Z(v) is in ker(T_Z),
    v0 mod5=v mod5 !=0.                                    (3)

For any exact target t in Z_5^s, start with W=R_Z t. If its residue is zero, replace it by W+v0; otherwise keep it. In either case W is primitive and T_Z(W)=t. The chosen Z is primitive as well. For s=0, take any nonzero residue vectors Z and W and the unique empty target. We have proved the exact equality

    q'(S_5)=Z_5^s, and q(S_5)=B0 Z_5^s=J tensor Z_5,
    provided s<m.                                         (4)

The last image is understood in the original rational reading coordinates and may have proper rank or fractional scales. The right inverse is a LOCAL5-adic linear map; it is not asserted to be a global rational source section. The theorem supplies no global point of an exact target fiber and no capped witness. When s>=m this proof gives no corresponding conclusion.

## 4. Effective precision and composition with the mixed bank

The acquired matrices and rank tests cost expected polynomial time in n,r,k,beta. Sampling a residue vector uses rm base-five digits, never a scan of5^m elements. At a requested output precision5^a, construct the trace matrix and unit minor at precision a plus the actual cancellation depth of their written denominators; invert the unit minor modulo5^a and perform (3). All these operations have polynomial bit cost in n,r,k,a,beta with an absolute beta exponent. Given a target modulo5^a, they return a primitive local source class having that target modulo5^a. An arbitrary exact5-adic target is an inverse-limit existence assertion, with the same finite-precision interface; no infinite constant oracle is used.

Any written polynomial bank of total energy degree at most D in q can be rewritten using q=B0 q' without raising D. Its parameter dictionary has at most binom(D+s,s) monomials. Expanding the written linear substitutions by truncated multivariate multiplication costs polynomially in that count, D,k and original written size; coefficient heights grow polynomially, with a factor D in the height rather than a new exponent on beta. Conversely rows written directly in the integral q' have known rational pullbacks to q, and their original-source integrality follows from (2).

Apply the weighted paired-transfer theorem to these s normalized readings. Every tuple modulo5 is now consistent, including zero, and every exact5-adic target is locally attained on the primitive source. Retain its original-degree conductor nu=T0+2D+v_5((T0+2D)!), mask degree H=D+4s nu, all binom(H+s,s) divided-power slots, and the actual chart factors. For fixed r, s=O(log n) with s<m, polynomial physical tag degree, original D=O(log n), and a quasipolynomial written bank, the complete global ordinary residue-conditioned acquisition remains expected classical2^O(log^2 n) beta^C. All5^s branches and failed trials are included. The priced raw expansion and the fixed-rank dense-linear-form norm caveat are unchanged.

Exact local freedom of the normalized readings does not make them independent of arbitrary simultaneous character coordinates. The paired transfer is still needed for that joint arithmetic. Nor does local exact surjectivity identify an occupied global exact grade, force a useful equation, shrink an original-word fiber or solve unrestricted exact SVP.

The operative companion is [the weighted fixed-rank paired-transfer companion](WEIGHTED_FIXED_RANK_PAIRED_TRANSFER_AND_RESIDUE_IMAGE.md), whose FULL-reviewed private precursor has SHA256 d596e93f856a68260b931b8b36628ca61397b05a4fb7bf0d96adc91c5caae6a2, fully read and independently reviewed. Its input-derived pseudobasis, local charts, integral divided-power carry, conductor, global patch and ordinary descent retain their precisely pinned dependencies. Equations(1)--(4) and the rational normalization are proved here; no new local norm-solving or primitive-generator oracle is imported.

Author FULL saved-copy analytical readback covers every line through(4), Sections1--4. No mathematical execution. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.
