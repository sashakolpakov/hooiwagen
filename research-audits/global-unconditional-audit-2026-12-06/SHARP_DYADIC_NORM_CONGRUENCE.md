# A sharp universal norm congruence at even modulus

Let `R=Z[zeta]`, `zeta^n=-1`, with dyadic `n>=2`. For every positive
even integer `Q` and `v,w in R`,

    Norm(v+Qw) = Norm(v) mod nQ.                         (1)

Moreover `nQ` is the largest universal modulus: it is the gcd of all
these differences as `v,w` vary. Thus the graph `y=Hx+Qz` obeys

    Norm(y) = Norm(H) Norm(x) mod nQ.                    (2)

This strengthens the modulus-Q norm-pair relaxation, including the
intermediate modulus-2Q observation. It does not assert that every
compatible pair of integer norms is represented by a graph word.

## Coefficientwise proof

Use universal integer coefficients for `v,w`, and set
`F(t)=det M_(v+tw)=sum_j a_j t^j`. Jacobi's polynomial identity gives

    F'(t)=Tr(adj(M_(v+tw)) M_w).

Cayley–Hamilton expresses the adjugate as an integral polynomial in the
multiplication matrix. The matrix under the trace is therefore itself
multiplication by a ring element with universal integer-polynomial
coefficients. Since `Tr(zeta^j)=0` for `0<j<n`, its trace is `n` times
its constant coefficient. Hence `n` divides `j*a_j` coefficientwise.

Because `n` is a power of two, `n/gcd(n,j)` divides `a_j`. For even `Q`,
`v2(Q^(j-1))>=j-1>=v2(j)`, so `nQ` divides every `a_j Q^j`, `j>=1`.
Their sum proves (1); norm multiplicativity gives (2). No inversion,
nonzero assumption, numerical embeddings, or principal ideal generator
is used. The practical agent independently checked this argument.

## Sharpness

Let `D` be the gcd of all differences in (1). Taking `v=0,w=1` gives
`Q^n`, so every prime factor of `D` divides `Q`. For any odd prime
`p|Q`, taking `v=w=1` gives
`((1+Q)^n-1)/Q=n mod p`. Thus `vp(D)=vp(Q)`.

Write `n=2^ell` and `v2(Q)=s>=1`. If `s>=2`, the same difference
`(1+Q)^n-1` has valuation `s+ell`, by successive differences of squares.
If `s=1`, take `v=1,w=zeta^(n/2)=i`. The difference is
`(1+Q^2)^(n/2)-1`, of valuation `2+(ell-1)=ell+1`, also when `n=2`.
Together with (1), these examples prove `D=nQ`. A particular fixed
row `H` may have further congruences; this sharpness statement concerns
the universal translation modulus.

## Acquisition cost and limits

An exact multiplication determinant computes `Norm(H)` in polynomial
bit time, and forming `nQ` is immediate. Existing two-variable
integer-hull or floor-sum procedures can use this larger modulus without
enumerating residues. The proof is an integral polynomial rule; it does
not require expanding the full norm polynomial or its symmetric tensor.

For Gaussian degree two, this is exactly modulus `2Q`. In particular,
the frozen `h=1+4i,Q=16` example still admits the false norm-only pair
`(2,2)`. The new congruence does not eliminate the gap between compatible
norm values and a shared integral vector. It is an unconditional
input-derived constraint, not the unrestricted exact-SVP algorithm.
No experimental run is added.
