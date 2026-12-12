# Weighted fixed-rank paired transfer and the exact residue image

Analytical repository companion, 9 December 2026. Root proposed the bilinear residue-image argument and its composition with the acquired marked pseudobasis and divided-power transfer; the proof auditor independently checked the local integrality, image, conductor and cost interfaces. The FULL-reviewed private precursor is preserved unchanged. No mathematical program or experiment is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Actual input, readings and local coordinates

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], m=n/2, and let L be an actual marked R-module of fixed rank r, with an arbitrary invariant positive rational Gram. Use the input-only pseudobasis L=direct_sum_j I_j b_j and retain the original coordinate map. Supply k<m invariant rational quadratic readings q_l, with k=O(log n) for the principal cost statement. Multiplying each reading by its known rational denominator makes it integral on L. These scalar changes and their inverse maps are retained; they do not change the original optimization objective. No bound on the numerical size of a denominator is assumed.

For each I_j acquire c_j generating it at both places above5. The primitive source

    S={x in L:x notin(2+i)L and x notin(2-i)L}

contains EVERY original minimum, because multiplication by2+i or2-i scales the invariant squared norm by5. In the two unramified degree-m completions, write the local source coordinates after the actual c_j normalization as Z,W in B^r, where B is the unramified valuation ring over Z_5. Then S is exactly the source whose two residue vectors Z mod5 and W mod5 are both nonzero. This allows zero individual coordinates. All chart factors of every declared character are retained.

Each invariant quadratic reading has an acquired Hermitian trace representation. After the normalization its two conjugate-place expressions agree, so it has the form

    q_l(Z,W)=Tr_(B_field/Q_5)(Z^t A_l W)/m, A_l in M_r(B).    (1)

The actual A_l are computed from the written Hermitian coefficients and c_j. Their integrality follows without a normalization promise: density and integrality of q_l on L imply integrality of (1) on all B^r times B^r. Set only Z_j and W_h nonzero. The unramified trace pairing is perfect and m is a5-unit, hence every entry (A_l)_(jh) belongs to B. The charts, matrices, denominators and finite-precision bases have polynomial height in the original written input. All failed semilocal chart samples are charged as in the pseudobasis companion.

## 2. The complete residue image is a computed linear space

Write F=B/5B, of size5^m. Regard the k matrices A_l mod5 as vectors over F_5, using the acquired residue basis. Choose s linearly independent ORIGINAL matrices and express every other one as their F_5-linear combination. This costs polynomially many bit operations in n,r,k and the original height. These known dependencies are necessary linear constraints on every residue tuple q mod5.

They are also sufficient on the primitive source. Suppose first s>0. For u in F_5^s nonzero, A(u)=sum_l u_l A_l is a nonzero matrix over F. Therefore the proportion of Z in F^r with Z^t A(u)=0 is at most5^(-m). Nondegeneracy of the finite-field trace pairing shows that the F_5-linear readings

    W -> Tr_(F/F_5)(Z^t A_l W)/m, 1<=l<=s,

are dependent exactly when Z^t A(u)=0 for some nonzero u. Consequently random Z fails to give rank s with probability at most (5^s-1)5^(-m)<1/5, since s<=k<m. Rank is tested exactly. A passing Z is nonzero. All failed trials and their rank tests are charged, and sampling uses m r ordinary base-five digits, not enumeration of F.

For a passing Z, each t in F_5^s is the image of an affine space of W of dimension rm-s>0 over F_5. It has a nonzero member: use any nonzero particular solution, or a nonzero kernel vector if that solution is zero. Thus EVERY t is attained with Z,W both nonzero. If s=0, choose any two nonzero vectors; the sole original residue tuple is zero. This proves that the full original k-reading image on S is EXACTLY the linear subspace given by the matrix dependencies. All inconsistent tuples are detected by linear algebra; every consistent tuple has a primitive representative. This is a local residue witness only, with no assertion about its original energy.

Every such source point has an entire affine coset modulo5B^(2r) inside its branch. No nonsingularity condition over characteristic zero or Hensel iteration is needed for this assertion. The same image description holds at the conjugate output place, since the rational readings and actual source are the same.

## 3. Compressed paired acquisition at fixed rank

Supply P raw nonnegative multicharacter columns in the r actual source coordinates and their Galois conjugates. At one output place, after restoring known factors, a column has exponents e_(j,l,a), f_(j,l,a) on sigma^a(Z_l), sigma^a(W_l), with sigma(zeta)=zeta^5. Set T0 to the largest total degree of a column and K0 to the largest sum of its2r exponents in a single Frobenius layer. Duplicate columns and proper rational spans are retained. The requested joint vector consists of these characters times q^alpha for |alpha|<=H; put Q_H=binom(H+k,k).

Use the integral divided-power algebra with basis e_alpha and multiplication e_beta e_gamma=binom(beta+gamma,beta)e_(beta+gamma), truncated at total degree H. In Frobenius layer a, multiply the raw character monomial by

    E_H((Z^t A_l W/m)_l), E_H(v)=sum_(|alpha|<=H)v^alpha e_alpha.

The product of the m conjugate layers has e_alpha coordinate exactly chi_j q^alpha. Its total physical degree is T_H=T0+2H, and each layer has degree at most d=K0+2H in2r variables. This follows from the same integral addition identity E_H(v)E_H(w)=E_H(v+w); there is no factorial division.

Represent every source coordinate by a=1+ceil(log_5(T_H+1)) Teichmuller digits. The primitive source is a union of (2^r-1)^2 zero/nonzero FIRST-digit patterns: on each side at least one coordinate's first digit is nonzero. All later digits are unrestricted, including their zero strata. Apply the finite carry transfer to the2r a digit variables, attaching the P Q_H coefficient slots. Compression is over B, never over the divided-power algebra, and cyclic closure takes the partial carry trace before coefficient extraction. The inherited representative-grid proof supplies the exact value module at every requested output precision, including all primitive patterns.

The coefficient lattice is acquired with independent physical variables for each layer. A layer has at most(d+1)^(2r) monomial coefficient rows. Iterative B-bilinear componentwise multiplication and B-module compression gives the full coefficient lattice without enumerating all physical monomials. Exact algebraic coefficient modules, local normalization by actual minors, and all known chart factors are handled exactly as in the paired predecessor. A primitive affine5-coset and total-degree Newton differences give a conductor T_H+v_5(T_H!). The cost is

    (d+1)^O(r a) poly(n,r,P,Q_H,output_precision,beta),       (2)

with an absolute exponent on original written height beta. Coefficient acquisition contributes(d+1)^O(r), within (2). Original coefficient-minor bounds reset the heights after each compression. The fixed-rank pattern factor4^r, all failed tests, numerical degrees and transition precision are included. No residue-field-sized scan, integer factoring or quantum subroutine is used.

## 4. Exact conditioning, global patch and ordinary descent

Let the ORIGINAL requested energy degree be D, T=T0+2D and nu=T+v_5(T!). Let V be its full local value module on all B^(2r), and V_t its module on the primitive source with the s selected independent readings congruent to t. Section2 supplies an allowed affine5-coset for every t. Hence5^nu V is contained in V_t, by the original-degree coset conductor. Define

    eta_t(q)=product_(l=1)^s(1-(q_l-t_l)^4).
    V_t=span_B{eta_t(q(Z,W))^nu v_D(Z,W):Z,W primitive}.      (3)

On the allowed branch eta_t is a unit, which preserves the span of its rows. On the other primitive points it is divisible by5, so their masked rows lie in5^nu V and hence in V_t. This proves equality. For s=0 use eta=1. The degree nu is computed BEFORE masking. Set H=D+4s nu, apply (2), and project the known mask coefficients to the requested original vector. Retain all k readings as feature variables even though only s enter the mask. All5^s branches are priced; the other original tuples are certified empty by the known linear dependencies.

Globally the source S_t is dense in the stated local branch at5 and in the entire original L at every other rational prime, by CRT in its actual ordinary basis. Its R-value module is therefore a finite5-primary patch of the acquired whole-source module, containing5^nu times that module. For D=O(log n), expand only the ORIGINAL mixed bank into its explicitly priced raw multicharacters using the marked pseudobasis theorem, close under output conjugation, and acquire the complete whole-source R-module. Patch the JOINT mixed local modules from (3) at both places over5. Never expand the enlarged degree H physical dictionary.

For every actual conjugate-expanded value row, the semilinear Galois action fixes the row pointwise. Averaging an R-linear combination multiplies each coefficient by Tr_(K/Q)(a)/n, an integer. Thus the normalized-trace image of the joint patched R-module is exactly the complete ordinary Z-value module on S_t, including all dyadic conditions. Ordinary normal forms and the written output projection give the original feature module and its scalar-integrality dual. Separate marginal spans are not substituted for this joint module.

For fixed r, k<m with k=O(log n), polynomial physical tag degree, original D=O(log n), and a quasipolynomial written bank, all branches have expected classical2^O(log^2 n) beta^C cost with an absolute C. More generally (2), Q_H and numerical degrees specify the cost. Arbitrary quasipolynomial tag degree alone does not ensure the compressed conditional bound. A dense norm of an arbitrary linear combination still pays its actual expansion; the fixed-rank theorem does not turn it into one coordinate character.

This is complete conditional arithmetic on explicit sources whose union contains EVERY original minimum for arbitrary weighted nonfree marked modules of fixed rank. The residue-image computation identifies no occupied capped branch, and no useful word-dependent relation, rank drop, cap sampler or unrestricted exact-SVP algorithm follows merely from complete arithmetic.

## 5. Reviewed interfaces and status

The actual pseudobasis, primitive source, weighted raw expansion and ordinary descent are from the FULL-reviewed private MARKED_PSEUDOBASES_AND_FIXED_RANK_PRIMITIVE_CHARACTER_BANKS precursor, [the published marked-pseudobasis note](MARKED_PSEUDOBASES_AND_FIXED_RANK_PRIMITIVE_CHARACTER_BANKS.md), whose FULL-reviewed private precursor has SHA256 3830bd39009819ec25c4d64db51f9b6b0d7cfd8b9cca2fedc8135b59bace9370. The integral algebra, coefficient lattice, carry cost and noncircular mask identity are from the FULL-reviewed private PAIRED_DIVIDED_POWER_PROFILE_TRANSFER_AND_CONDITIONAL_ORDINARY_BANKS precursor, [the published paired-transfer note](PAIRED_DIVIDED_POWER_PROFILE_TRANSFER_AND_CONDITIONAL_ORDINARY_BANKS.md), whose FULL-reviewed private precursor has SHA256 4232528bf1e512053a8a9f4ff72556ecf892234a8f2cb87bbc264edd306aa12e. These private precursors and earlier published predecessors are unchanged. The operative carry and whole-source character results are the precisely pinned dependencies in those notes, not new black-box assumptions.

Root's full saved-copy analytical readback covers every line and equations(1)--(3); no correction is outstanding. This is an analytical proof note, not formal verification or a mathematical execution report. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.
