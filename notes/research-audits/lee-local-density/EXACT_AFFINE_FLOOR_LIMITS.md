# Limits on simple exact affine floors in locally dense dyadic cosets

The odd-syndrome constructions supply many points in a translated ball strictly below the homogeneous minimum. The proposed application wants many *closest* points at one known radius, and control of every unintended homogeneous or tag layer. We checked three ways of obtaining an exact floor. The results are obstructions to particular constructions. An arbitrary nonlinear subset of a syndrome fiber is outside the binary-code obstruction. [Odd-syndrome density and finite cosets](../../DENSE_ODD_SYNDROME_COSETS.md) · [Reciprocal Lee construction](../../manuscript/src/dyadic-decoding/reciprocal-lee.tex)

## An odd-index lattice admits at most three free binary-linear bits below its minimum

Let Λ⊂ℤᴰ have finite odd index. Give the real ambient space any positive definite quadratic form q; write μ=min{q(x):0≠x∈Λ}. Suppose an injective affine map f over the binary field sends 𝔽₂ᵈ to {0,1}ᴰ⊂ℤᴰ with all images in a single translate of Λ. The ordinary binary representatives, without modular wrap in their real distances, are the points being measured. For every center t,
\[
       \max_s q(f(s)-t)\ \ge\ \frac{d\mu}{4}.
\]
This bound requires neither a common distance nor a cyclotomic marking. In particular d≤3 for a translated ball of squared radius strictly smaller than μ.

For d=0 the statement is immediate. Otherwise each nonconstant ordinary coordinate equals (1±χₐ(s))/2 for a nonzero Walsh character χₐ(s)=(−1)^(a·s). For each occurring nonzero a, let vₐ be the signed incidence vector on its coordinate positions. The supports are disjoint and nonempty. Write f(s)=z₀+(1/2)∑ₐχₐ(s)vₐ. Since the signs of a nontrivial character sum to zero, ∑ₛχₐ(s)f(s)=2^(d−1)vₐ is a sum of lattice differences and lies in Λ. Multiplication by any power of two is invertible on ℤᴰ/Λ. Thus vₐ∈Λ, also for d=1 where there is no division. At least d distinct nonzero characters occur, since their labels must span the dual of the parameter space by injectivity. Orthogonality of characters, valid for any quadratic form, gives the exact identity
\[
        \mathbb E_s q(f(s)-t)
          =q(z_0-t)+\frac14\sum_a q(v_a).
\]
This proves the bound. The constant is attained with independent cube coordinates in Λ=ℤᴰ under q₀. This proof covers affine **binary-field** completion maps, whose coordinates can have high ordinary real multilinear degree. The earlier real-Walsh degree estimate holds without the odd-index condition. [Earlier affine-real and degree obstruction](../../SMOOTH_COFACTOR_LOCAL_DENSITY.md#how-nonlinear-a-completion-must-be)

## One extra parity constraint

Suppose Λ=Λₒ∩ker ℓ where Λₒ has odd index and ℓ is one additive homomorphism from Λₒ into 𝔽₂. This includes the extra parity imposed by the reciprocal odd-syndrome construction. For a ball strictly below μ(Λ), the same affine binary code has d≤7.

All vₐ lie in Λₒ. Let e and o count the even and odd vectors under ℓ. Each even one costs at least μ. An odd v costs at least μ/4 since 2v∈Λ. For two distinct odd vectors both vᵢ+vⱼ and vᵢ−vⱼ are nonzero elements of Λ: their supports are disjoint. The parallelogram identity gives q(vᵢ)+q(vⱼ)≥μ. If o≥2, summing over pairs gives ∑odd q(v)≥oμ/2; the strict radius bound implies e+o/2<4, hence d≤e+o≤7. If o=1 the bound is e+1/4<4, giving d≤4. If o=0 the previous d≤3 bound applies. All maps and code variables may be chosen after seeing the lattice. Shattering d named physical positions using a nonlinear completion is a different condition.

## A half-grid certificate can retain only a small part of the sparse Lee fiber

Let F consist of at least two binary words of the same Hamming weight h in one integer lattice coset. Suppose the exact affine floor at a center t is certified by the sum of the ordinary individual coordinate minima over ℤ, with every f∈F attaining that certificate. At each of the m coordinate positions which vary in F the closest-integer choices must include both zero and one, so tᵢ=1/2. The common squared radius is at least m/4. The homogeneous squared minimum satisfies μ≤2h by taking a nonzero difference in F. A radius strictly below μ therefore requires m<8h. With constant positions fixed, |F|≤2^m≤2^(8h); more precisely |F|≤binomial(m,h′), where h′≤h is the common number of variable ones. Conversely, binomial(m,h′)≤(em/h′)^h′ when h′>0. For a fiber of size n^{Ω(h)}, this forces m/h to grow as a positive power of n (use ∑_{j≤h} binomial(m,j)≤(em/h)^h when m≥h, or directly the bound 2^m when m<h). Thus even sparse support recentering cannot keep all the n^{Ω(h)} promised points at a coordinatewise certified radius below μ. An exponential-in-h subfamily on O(h) varying sites is not excluded by this bound.

## A congruence on all affine energy grades leaves few exact ties

Another proposed certificate imposes q(t+x)∈a+mℤ for every x∈Λ, with 0≤a<m, and finds points at grade a. They are necessarily closest. But 2q(u)=q(t+u)+q(t−u)−2q(t) belongs to mℤ for every u∈Λ. The squared distance between two distinct closest points is therefore a positive multiple of m/2 at most 4a. There are at most s=⌊8a/m⌋≤7 possible distances. Any such set F satisfies |F|≤binomial(D+s,s). To see this, on its common sphere the inner product with f−t takes at most s values at points other than f. A product of s affine linear factors in that inner product vanishes there and is nonzero at f. The evaluation functions for different f are independent, and degree-≤s polynomials in D variables have the asserted dimension. This applies with arbitrary positive metric, arbitrary extra tracks and arbitrary congruence-modulus size. A congruence that holds only on a proposed binary witness family does not certify the floor over the entire coset. [Earlier few-distance enumeration](../../REFLECTION_SPAN_PRIOR_ART.md)

## What the computations establish

For the previously reported degree-128, modulus-257 syndrome (40,137), the independent exact audit finds affine minimum three with 41 nearest words, seven binary. Its 169 weight-four binary representatives all lie above that affine minimum. [Original coset’s exact floor](exact-floor-audit/RESULTS.md)

A subsequent even-parity cut supplies a positive finite example: the modified coset has exactly 2,608 nearest words of squared norm four, including all 169 binary words, and its homogeneous kernel has squared minimum six. The nearest points affinely span the entire 128-dimensional space. However no scalar tag weight strictly selects their root-tagged lifts: below weight two a norm-two tag wins; above two a homogeneous word wins; at two the three types tie. This separates existence of an exact affine floor from extraction of a desired tagged shortest vector. [Parity repair, full shell and tag comparison](exact-floor-audit/parity/RESULTS.md)

No growing nonlinear family with all the required properties has been established by these audits. The bounded-row obstruction also rules out directly transplanting an ordinary signed coefficient-sum floor into a dyadic ideal. [Bounded-row theorem](BOUNDED_ROW_FLOOR_INJECTIVITY.md)
