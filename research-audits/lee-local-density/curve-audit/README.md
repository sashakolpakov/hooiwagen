# Fixed quadratic constraint check in a cyclotomic residue field

Alexander Kolpakov

## Protocol fixed before enumeration

Use N = 8, p = 11 and E = F₁₁[w]/(w⁴+3w²−1). Write A = t+xw+uw²+vw³ in the displayed order. Test exactly two lists, with no variation in polynomial, sign, degree, packing, weights or inputs.

| List | Homogeneous constraints over F₁₁ | Predicted zero set |
|---|---|---|
| S | x(x−t), t(x−t), u²+v² | {(b,b,0,0) for b in F₁₁}, including zero |
| U | the preceding three, followed by tx | {0} |

The two first equations force x=t. The nonsquareness of −1 modulo 11 forces u=v=0. Adding tx then forces t=x=0. All predictions precede the computational run.

Construct the trace-dual basis by inverting the finite-field trace matrix over F₁₁. For coordinate i form the linearized polynomial with coefficient βᵢ^(11^j) on A^(11^j), j = 0,1,2,3. Expand the quadrics into one homogeneous Frobenius-quadratic polynomial per list. Weight equations successively by the independent elements 1,w,w²,w³ and combine the two mixed terms for indices j<k. Enumerate all 11⁴ = 14,641 A once. Verify every trace-dual coordinate, both full packed values versus their direct base-field evaluations, and the complete two zero sets. Archive the coefficients and every root. Use exact integer and finite-field arithmetic.

In R = Z[X]/(X⁸+1) form γ₊ = 3+X²+X⁶, γ₋ = 3−X²−X⁶. Verify conjugacy and γ₊γ₋=11, determine which generator vanishes in the specified residue field, check its coefficient norm and the signed rotations, and certify irreducibility of the chosen quartic. Check that the residue of 1+X belongs to the nonzero S zero set, with physical squared cost 2 < 11. For U the physical preimage is the kernel ideal P; equality P=(γ₊) follows by containment and equality of indices 11⁴. The similarity q₀(γ₊z)=11q₀(z) then proves μ(P)=11. No ambient SVP enumeration. The 60-second wall budget is for one fixed replay. Archive failures if any.

In this specific S example the accepted residues happen to form an F₁₁-line, so its physical inverse image is an additive lattice. Multiplication by w does not preserve that line. General homogeneous quadratic zero sets need not be additive. No hard dyadic-module instance or computational complexity lower bound follows from this finite check.
