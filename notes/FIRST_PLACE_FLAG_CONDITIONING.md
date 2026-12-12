# Conditioning a native coefficient state at every first-place syndrome

Use integral, linearly independent generators of a native lattice. A known inverse on their span lets the preparation erase coefficient registers after computing the physical word. Draw independent integer coefficients from written laws with coherent conditional lifts for each trit modulo three. The first place \(\pi=1+\zeta_8+\zeta_8^3\) is an additive ternary vector, so a \(b\)-row hash of it has the form \(C=H\sum_j v_j k_j\) over \(\mathbb F_3\). The vectors \(v_j\) are actual reductions of the generators in the intrinsic lattice quotient. A known affine offset can be subtracted from the requested syndrome. Every resulting word still satisfies the original lattice checks.

Choose a set \(J\) of linearly independent first-place columns inside a conductor child. Write the trit law on each of these columns as \(\lambda_j U_3+(1-\lambda_j)R_j\), with \(U_3\) uniform. For example one may use \(\lambda_j=3\min_a p_j(a)\), where \(p_j\) is the trit marginal. Sample independent flags with activation probabilities \(\lambda_j\). Denote the active set by \(A\), and set
\[
  r_A=\operatorname{rank}\{Hv_j:j\in A\},\quad
  d_H=\Pr_A(r_A<b),\quad
  D_H=\mathbb E_A(3^{b-r_A}-1).
\]

## Preparation for a named target

Draw the flags and keep full-rank settings. Generate all coefficients outside the active set from their original laws, using the remainder trit law at flagged-off reservoir sites. Solve the \(b\) affine equations for the active trits with uniform free trits and Gaussian elimination. Lift every trit with its original conditional integer law. All full-rank settings assign conditional likelihood \(3^{-b}\) to *each* named syndrome, independently of the outside digits. Therefore the result is exactly the original joint law of flags and words conditioned on both the named syndrome and full flag rank. Success before the rank check is \(1-d_H\), for every named target. The circuit uses the written scalar laws and polynomially many field operations per trial. It does not visit all targets.

For every \(c\), the unnormalized joint probability of a bad rank and \(C=c\) is at most \(3^{-b}(d_H+D_H)\). This follows by fixing the flags and every other trit: a consistent deficient affine system assigns likelihood \(3^{-r_A}\), and an inconsistent one assigns zero. The contribution of good flags is exactly \(3^{-b}(1-d_H)\). Consequently
\[
  \Pr(r_A<b\mid C=c)\le \frac{d_H+D_H}{1+D_H},
  \qquad d_H\le D_H/2.
\]
All targets are occupied if \(d_H<1\).

To prepare the physical pure state, sample all the discrete distributions in square-root amplitudes and retain the rank herald. Standard reversible elimination can use the trits themselves to erase the uniform free-coordinate index. In the ideal fully conditioned joint state, once the coefficient tuple is known, its posterior flags are independent and are unaffected by \(C=c\). Their activation probabilities are \(\lambda_j/(3p_j(a_j))\) on supported trits \(a_j\). Undo those local posterior rotations, then erase the coefficient tuple through its physical inverse. On the ideal state the flags are zero. The actual joint state has squared overlap exactly \(\Pr(r_A=b\mid C=c)\) with the ideal one, before and after these unitaries. Its reduced physical state is therefore within trace distance \(\sqrt{(d_H+D_H)/(1+D_H)}\) of the ideal pure state, plus implementation error. Measuring the coefficients before erasing flags instead gives the good-rank conditional classical law, within total variation \((d_H+D_H)/(1+D_H)\).

At a particular covered tuple \(x\) of positive probability, the exact preherald *classical* measurement probability is \(3^b P(x)\Pr(r_A=b\mid x)\). This formula applies also when the worst-target distance bound is large. It refers to measuring the word and summing over its flags.

## A bound uniform over all targets of the same random hash

Draw \(H\) as independent uniform ternary rows. For every nonzero dual vector \(u\in\mathbb F_3^b\), the row \(u^tH\) is uniform. Its evaluations on the independent reservoir columns are independent uniform trits. Counting nonzero elements of the annihilator of the active span yields the exact identity
\[
   \mathbb E_H D_H=(3^b-1)\prod_{j\in J}(1-2\lambda_j/3).
\]
If this expression is \(d\), Markov bounds \(D_H\) by \(d/\alpha\) except with probability \(\alpha\) over the hash. The same successful hash bound holds for **all** \(3^b\) targets; there is no union factor for implementing a rare named cell. This average-case certificate does not claim to compute the exact defect of a large fixed hash. In kernel dimensions where exact checking is affordable one can instead sum \(\prod_{j:u^tHv_j\ne0}(1-\lambda_j)\) over nonzero \(u\).

There is also a certificate for a *specified* hash matrix. If its inside columns contain \(k\) disjoint bases of the hash image with activation probabilities at least \(\lambda_0\), then
\[
                 D_H\le [1+2(1-\lambda_0)^k]^b-1.
\]
Indeed, upper-bound each term of the nonzero-dual sum by the product of \((1-\lambda_0)^{w_i(u)}\) for the \(k\) bases, where \(w_i\) is the Hamming weight on that basis. Hölder bounds the sum by the geometric mean of the sums of the \(k\)-th powers of the factors. Each basis permutes all nonzero dual vectors, so all these sums equal the displayed right side. Checking ranks and disjointness takes polynomial time. This can certify a moderate-width fixed hash with several independent bases.

For the native dyadic split-prime input of degree \(n\ge8\), the saturated even lane contains \(p\mathbb Z[X^2]\). Its first-place image has ternary dimension \(n/4\). Indeed \(X^2\) has order \(n\) in the residue field and the order of three modulo \(n\) is \(n/4\). The odd prime \(p\ne3\) does not change the image, and saturation lets an integral basis of the lane extend to a basis of the parent. Select independent reservoir columns by elimination on this actual basis.

Take trit probabilities \((1/2,1/4,1/4)\), with the half on zero, for each of these \(n/4\) columns. The flags then have \(\lambda_j=3/4\). In the dense range \(2^{n/4}\le p<2^{n/4+1}\), a width near the logarithm to base three of the first-shell size satisfies \(3^b\le 2^{(.222+o(1))n}\). Hence the displayed expectation is at most \(2^{-(.028-o(1))n}\). The sampler prepares those conditionals with exponentially small ideal-state error for most hashes.

For the shell-size estimate take ternary words of weight \(k=\lfloor n/28\rfloor\). Their count has binary exponent greater than \(n/4+\Omega(n)\), so one prime residue has exponentially many such words. The average pairwise squared distance in a bucket of size \(s\) is at most \(2ks/(s-1)\). Thus the native minimum satisfies \(\mu\le (1/14+o(1))n\). At a minimum word pin the first coefficient crossing cumulative energy \(\mu/2\), including its position and value. Each remaining side has energy at most \(\mu/2\). Fix the side with fewer coordinates. For the other side the inner products of distinct completions are nonpositive, since their differences are native. There are at most \(2n\) completions: normalizing nonzero vectors, their Gram matrix has trace \(s\), squared Frobenius norm at most \(2s\) and rank at most \(n\). A zero completion forces uniqueness. The fixed smaller side has at most \(26^{\mu/2}(\sum_{z\in\mathbb Z}26^{-z^2})^{n/2}\) possibilities. Including the polynomial pivot factors gives binary exponent below \((.222+o(1))n\).

There is a matching limitation. Any one physical word under this product prior has probability at most \(2^{-n/4}\), since the coefficients are unique. Even at its own syndrome the probability is at most \(3^b2^{-n/4}/(1-d_H)\) in the exact conditional prior. Thus at the displayed dense width, preparation of a singleton's *cell* can be efficient while direct observation of that particular minimum remains exponentially unlikely. One may use fewer reservoir columns or other trit probabilities, with their actual defect and word-mass bounds.

## Joint readings along a tower

Stack the requested ternary rows and use disjoint reservoir packages in the same original coefficient coordinates. If their block matrix is triangular in known order, let its diagonal blocks have defects \(D_j\), with independent flags across the packages. For any flag configuration choose a nonsingular minor of maximum size in each diagonal block. Their concatenated submatrix is triangular by blocks and nonsingular. Thus the combined rank deficiency is at most the sum of the separate deficiencies. Taking expectations gives \(1+D_{\rm joint}\le\prod_j(1+D_j)\). The same conditioning circuit solves one system for the entire named transcript, and the same posterior reversal clears all flags. Independence of the random hashes across levels is unnecessary for this fixed-matrix conclusion. The triangularity and membership of the proposed columns in their physical packages need to be checked on the actual supplied coordinates.

## Removing an unknown target when the inside is repriced

Fix a target and let \(U\) denote the full outside tuple. Its marginal under the good-rank conditional sampler is exactly its original unconditional law: the flags concern inside columns only and their full-rank likelihood is constant in \(U\). Suppose further processing on the true conditional input has probability \(\epsilon\) of providing an affordable original continuation *of that same outside tuple*. For a classical processing let \(E\) be the outside tuples admitting such a continuation. Then
\[
                 P_{\rm outside}(E)\ge \epsilon-(d_H+D_H)/(1+D_H).
\]
The same argument for a coherent processing which preserves the outside register, or whose success effect is supported on its good-coordinate subspace, loses at most the trace-distance bound. If a postselection herald or other operation changes the outside law, charge its unconditional success or bound the change of marginal explicitly. Sampling the outside from the original prior gives an actual affine lower-conductor child on a success; pricing that child remains necessary. The conclusion is simultaneous in hidden target and applies at any stage meeting its assumptions. It does not turn successful inside processing into an available subroutine.

## Finite verification

The [exact replay](../code/experiments/flag_conditioned_first_place.py) uses actual inside and outside basis rows at \((32,5953,2840)\), extracts eight independent inside residue columns, and fixes a seed before any target check. It tests all nine syndromes of the resulting two-row hash. A separate enumeration of every ternary two-by-four matrix and every active mask checks the ensemble defect formula. The physical and flag enumerations are finite reference costs. The conditional preparation for one named target needs one sampled mask, one small linear solve and the scalar lift operations.

At degree 32 the reference checked 26,244 physical words, 262,144 flag-decorated paths, all 256 masks and 257,976 full-rank affine solutions. The rank herald failed with probability \(521/32768\). Across all nine targets the largest discarded fraction was \(695/29359\), giving squared overlap at least \(28664/29359\) after local posterior inversion. The largest outside total-variation distance was \(172/14677\). Exact inside minimization for the four signed exterior tuples at caps one through twenty checked 180 target/cap comparisons. At cap eight and target zero the qualifying exterior probability was \(1/2\) under the unconditional source and \(7171/14337\) under the true conditional source. This test concerns completion in the specified finite coefficient support. The independent two-by-four ensemble audit used 104,976 matrix/mask combinations and recovered mean defect \(1/2\).
