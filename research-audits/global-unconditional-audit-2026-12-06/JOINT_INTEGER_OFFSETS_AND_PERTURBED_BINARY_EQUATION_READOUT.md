# Simultaneous integer offsets in an acquired binary equation bank

Analytical composition, 10 December 2026. Root proposed treating the unknown offsets as additional ordinary integer variables; proof auditor and Socratic peer independently checked the joint metric and projected reader. This gives an input-acquired reference that retains an original minimum, exact coefficient arithmetic, and a complete small-dimensional original reader CONDITIONAL on obtaining a useful equation. It does not prove that a coefficient gate passes.

## 1. Written data and an unconditional joint cap

Let K=Q(zeta_(2n)), n>=8 dyadic, R its full ring of integers, and sigma(zeta)=zeta^5, so Fix(sigma)=Q(i). Let I be the original nonzero fractional ideal with its written ordinary basis and original positive rational squared norm q, whose Gram in that basis is G. The input includes a rational cap B>0 containing an original shortest nonzero word; a written-basis incumbent supplies such a cap without a shortest-word oracle.

Choose k>=0 written rational scalar linear readings ell:I tensor Q -> Q^k, a nonzero gamma in K, coefficients b_1,...,b_k in K, and a positive rational M. Their written bit heights are charged. On the ACTUAL ordinary lattice Lhat=I direct-sum Z^k put

    X(x,t)=x,
    Y(x,t)=gamma sigma(x)+sum_i b_i t_i,
    Qhat(x,t)=q(x)+M ||t-ell(x)||_2^2,
    C=B+Mk/4.                                               (1)

The source is generally not an R-module in these joint variables. No such marking is needed for its integer-valued polynomial acquisition. It has ordinary dimension N=n+k, and X,Y are Q-linear K-valued readings. If E is the k-by-n rational matrix of ell, the joint Gram and its determinant are

    Ghat=[[G+M E^t E,-M E^t],[-M E,M I_k]],
    det Ghat=M^k det G>0.                                    (2)

The map (x,t)->(x,t-E x) proves positive definiteness and the determinant formula. For every original x with q(x)<=B, round each ell_i(x) to a nearest integer t_i. Then Qhat(x,t)<=C. Hence the joint cap contains at least one lift of EVERY such original word, including an original minimum. This is an existence proof for the joint reference, not an algorithm that enumerates the unknown t. If the readings are integral on I, t=ell(x) even gives zero added energy. For k>0 the explicit choice M=4B/k gives C=2B; arbitrary positive rational M is also permitted. For k=0 use the original cap and omit the auxiliary block.

Original-zero points (0,t) are allowed in this joint reference. They will never be accepted as recovered original words. No optimization of Qhat is substituted for the original objective q.

## 2. Actual selected value lattice and no identity

Fix a numerical h>=1 and a nonempty written S subset {0,...,h}, with p=|S|. Use the homogeneous binary columns

    f_j(x,t)=X(x,t)^(h-j) Y(x,t)^j, j in S.

Their translation-stable downward dictionary is the union of the rectangles 0<=u<=h-j, 0<=v<=j. It has size at most min((h+1)(h+2)/2, sum_(j in S)(h-j+1)(j+1)); the endpoint choice S={0,h} needs exactly2h+1 columns. Apply the existing additive-translation theorem in the actual ordinary basis of I direct-sum Z^k. Project the acquired ordinary value vectors to S, take their R-span V, and compute

    Gamma={c in K^p: sum_j c_j f_j(x,t) belongs to R
                         for every (x,t) in Lhat}.           (3)

This is the complete R-valued coefficient lattice, obtained by duality after actual value projection. It is not a saturation, a projection of the full coefficient dual, or capped-value arithmetic. Acquisition costs a polynomial in n+k,h, the written closure size and the charged original bit heights. No numerical range of t is scanned. The optional one-quadratic acquisition theorem is unnecessary for this pure binary bank.

Every nonzero selected formal polynomial F(X,Y) has a nonzero univariate polynomial P(Z)=F(1,Z). For original x!=0, its zero implies lambda=Y(x,t)/x is a K-root of P. There are at most h such roots. For each lambda the Q-linear equation is

    (gamma sigma-M_lambda)x+sum_i b_i t_i=0,                 (4)

where M_lambda denotes multiplication by lambda. The kernel of gamma sigma-M_lambda on K has Q-dimension at most2: when lambda=0 it is invertible; otherwise the ratio of any two nonzero solutions is sigma-fixed. Adjoining k scalar variables therefore bounds the kernel dimension in (4) by k+2. The x=0 subspace has dimension k. A finite union of these proper rational subspaces cannot contain a full lattice spanning K direct-sum Q^k, since n>2. For example choose a nonzero rational linear functional vanishing on each subspace and take their product; a nonzero rational polynomial cannot vanish on all integer points of a full ordinary lattice. Thus the selected columns are K-linearly independent as functions on the source. In particular Gamma is a full projective R-lattice of rank p.

## 3. Exact moments and a concrete conditional equation gate

Use normalized spherical measure on Qhat=C. Let H(c) be the mean of q0(F_c(x,t)), where q0(z)=Tr_(K/Q)(z bar(z))/n is the OUTPUT field norm. The coefficient metric is positive: all columns have the same total joint degree h, and a nonzero homogeneous polynomial vanishing on this full sphere would vanish on the entire real joint space, contradicting Section2.

For a centered Gaussian Z of covariance Ghat^-1, homogeneity gives the exact formula

    H(c)=C^h E[q0(F_c(Z))]/[N(N+2)...(N+2h-2)].              (5)

At each output embedding the column pairings use only the four linear forms X,Y,bar(X),bar(Y). Their pair covariances are acquired exactly from the rational joint inverse Gram using arithmetic in the written field. Wick recurrence on four exponent indices through2h has polynomially many states in numerical h. Taking the field trace yields the rational ordinary Gram of H on an actual basis of Gamma. This is polynomial in n+k,p,h and the written heights; no expansion into all N-variable monomials is required. Large rational entries in E,b_i,gamma,M or C enter through their bit lengths.

The full degree-h homogeneous polynomial space on an N-dimensional sphere has dimension D_h=binomial(N+h-1,h). Its orthogonal evaluation kernel has constant diagonal D_h by rotation invariance and normalized trace. Cauchy-Schwarz, applied to each real output coordinate and summed, therefore gives

    q0(F_c(x,t))<=kappa H(c),  kappa=D_h,
                  whenever Qhat(x,t)<=C.                    (6)

The interior follows by homogeneity. Only the binary representation of kappa is used. Multiplication of all coefficients by zeta multiplies the FIELD OUTPUT by zeta, preserving q0 pointwise, so H is compatible with the scalar marking on Gamma. No R-action on the joint source or invariance of Qhat under an input scalar is asserted.

For example, the existing canonical low-slope-prefix theorem gives a completely specified conditional selector. Compute the canonical filtration of (Gamma,H), and let nu_1 be its first normalized covolume. If kappa nu_1^2<1, the entire nonzero first term evaluates to zero at every joint source word in the reference. Select any nonzero basis coefficient from it. Section2 guarantees that it is not a global source identity. The more restrictive sufficient test kappa nd(Gamma,H)^2<1 also works, since the first slope does not exceed the total slope. This uses the established integral R-valued image/semistable quotient argument, with no short-basis or lift-CVP premise. Other previously priced selectors may replace it under their ACTUAL hypotheses. This note proves neither inequality nor the existence of a useful short unit-shell coefficient uniformly.

## 4. Complete original-word recovery without offset enumeration

Given such a nonzero field equation F, factor P(Z)=F(1,Z) over K and keep EVERY K-root. Repeated roots require no duplicate branch. A constant P has no nonzero original solution; a zero polynomial is excluded. For each retained lambda solve (4) on the actual integer lattice I direct-sum Z^k by rational denominator clearing and integer kernel/HNF methods. Project that INTEGER kernel to the original I coordinates and acquire the exact image lattice L_lambda. Do not replace it by the rational kernel span intersected with I: that saturation could add unproved lifts. Its rank is at most k+2.

If L_lambda=0, discard it. Otherwise use exact ordinary SVP in L_lambda with the ORIGINAL q, including all ties if the requested reader needs them. This excludes every solution whose original projection is zero, even when there are many nonzero auxiliary-only solutions. The projection automatically consists of genuine original words. All failed roots, empty projections, and arithmetic heights are charged.

It is safe, and useful, to drop the joint cap and restrictions on t during this last minimization. If x_* is an original shortest word with q(x_*)<=B, Section1 supplies an integer t_* in the joint reference. The selected equation vanishes at that lift, so x_* belongs to some L_lambda. Its shortest nonzero original word has grade at most q(x_*), and no nonzero original word anywhere can have smaller grade. Taking the least original grade over all branches therefore returns an original minimum. This proves capture of a minimum, not a promise that every returned intermediate lattice lies within the original cap. No root-hit or inverse-list-size probability is lost.

The arithmetic and all K-root finding are priced in numerical h and field/coefficient height, not merely log h. At the endpoint bank the actual nonzero K-ratio branches number at most gcd(h,2n)<=2n when both coefficients are nonzero, but the inherited root-finding cost still pays numerical h. Each projected reader has dimension at most k+2 and costs at most 2^O((k+2)^2) times a fixed polynomial in its written height using the established exact low-dimensional interface. For k=O(log n), quasipolynomial numerical h and written portfolios, and fixed selected coefficient rank p, the whole construction, conditional selector and complete reader have general quasipolynomial dimension cost with a fixed original-bit exponent. For larger p use the actual primary rank dependence. The known bound on every intermediate entry is polynomial in the displayed dimensions, numerical h, and charged input heights; no inverse geometric margin or numerical t-table is hidden. Bounded-error acquisition/selector calls are amplified over the entire declared portfolio, and every branch is capped and charged.

## 5. Prior credit and remaining obligation

The exact two-reading acquisition and semilinear kernel reader specialize the frozen affine-slice composition [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md) (SHA256 d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a), its sparse-bank corollary14eca9b9, and the published [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md). The low-slope selector is the published [CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING](CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING.md) contract. Four-form moments use the same elementary Gaussian contraction as the parent; here the relevant real dimension is explicitly n+k.

Unknown integer parameters, actual integer projection and subsequent original-metric minimization already occur in [RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES.md) and the unknown-offset section of [CLASSICAL_FOLDED_WINDOW_SEARCH_AT_COMPILER_PRECISION](https://github.com/sashakolpakov/hooiwagen/blob/14019e6114ef769821193e09c6d6cb74a077aed5/research-audits/dyadic-single-row/CLASSICAL_FOLDED_WINDOW_SEARCH_AT_COMPILER_PRECISION.md). [GRAPH_PRICE_PROGRESSION_LIFT](../dyadic-single-row/GRAPH_PRICE_PROGRESSION_LIFT.md) already uses a quadratic auxiliary-coordinate penalty and prices exclusion of physically zero responses under its graph hypotheses. Those priors have their own supplied progression, determinant or graph requirements; none is silently asserted for (1). Their operative sections were freshly read. The present composition instead obtains the small projected rank from one field-ratio equation and uses nearest-integer rounding only to acquire a joint reference containing a lift of every original cap word. It does not claim that auxiliary-variable lifting itself is new.

The field and its conductor remain the original K. Original q is retained for the final solve. No theorem for mixed nonhomogeneous F, no automatically passing reference, no optimization over continuous coefficient content, and no new unrestricted exact-SVP algorithm is asserted. The new constructive interface removes enumeration of unknown integer offsets; the remaining substantive task is to produce a passing nonzero relation in the acquired bank.

Provenance: the reviewed private precursor has SHA256 `fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
