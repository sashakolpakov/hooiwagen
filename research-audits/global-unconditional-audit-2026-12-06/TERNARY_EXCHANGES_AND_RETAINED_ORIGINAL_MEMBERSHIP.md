# Ternary exchanges and retained original membership

Analytical review and separate interface calculation, 10 December 2026. No mathematical programs, tests, builds, numerical fixtures, or publication edits were used.

## 1. Exact source and review verdict

The external [EXCHANGING_TERNARY_DIGITS_AT_THE_SAME_PHYSICAL_GRADE.md](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/EXCHANGING_TERNARY_DIGITS_AT_THE_SAME_PHYSICAL_GRADE.md) was copied before reading and reviewed in the historical private snapshot, SHA-256 `dbd27ab83be1e41b06764fd99f14c26d616431b66770088f9f6a89262bdb7153` (56 lines, 10391 bytes). Every saved line was read. **FULL analytical PASS on the stated theorems; no correction found.** The displayed numerical example is not evidence for this verdict.

The linked [affine-ternary predecessor](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md) was separately copied before review and read in full, SHA-256 `0f6a05a2b94f1dee32d4b1d95f7f530ce24a240b5fc6fc888f1d919d3e15d92a`. This review imports its local affine discriminant/cusp comparison, with the already independently verified [level-eighteen theorem](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/LEVEL_EIGHTEEN_CUSP_FORMS_AT_BINARY_PRECISION.md) at SHA `880018da75eb738fc8bf167c1bce1bb0cbc831114841cc60ec1131a643219b89`. It does not certify or use the predecessor's later machine-sized Sturm-prefix claim. The new exchange source's last counterpair has its own elementary proof, checked below. Primary Weil, eta, cusp-basis and level-lowering coverage is retained from the separate complete reviews of the dyadic and ternary sources, rather than claimed freshly reread here.

## 2. Neighbor, digits, and the complete-cell limit

In the nonzero-norm case, `a` has nondegenerate orthogonal complement of odd dimension `n-1` over F3. A nonsingular ternary form of dimension at least three is isotropic: either its diagonal has opposite entries or three equal entries. Splitting off hyperbolic planes therefore produces exactly `(n-2)/2` independent mutually orthogonal isotropic directions. All these operations are finite-field linear algebra, not searches over exponentially many points.

For the written lifts, division of their Gram by three is integral. Adding `3 sum_j A_ij f_j` changes that divided Gram modulo three by `A+A^t`, so the proposed correction makes all pairings divisible by nine. Consequently `T=M+sum Z(h_i'/3)` is integral. The independent residues give both indices `3^t`; hence its covolume is one and its positive Gram is the original physical Gram. Away from three it equals L locally; at three unimodularity and its square determinant give the standard local form. It is therefore in the required genus.

The displayed digit conditions equal `c+3T` exactly. For the reverse inclusion, subtract an integral combination of the corrected h_i' from a difference whose residue is in H; its remaining form is `3z`, and the modulo-nine equations are precisely the condition `z in M`. The shift `c=c0+3 sum u_i f_i` has exactly the specified pairings and belongs to M. Different u give disjoint cells. Their nonzero norm ensures that they are nonzero full ternary points on T. The already proved level-18 comparison gives odd parity at `g=4n`; its threshold holds also at n=8. In the isotropic version, `a in H` produces exactly one zero cell, whose positive-grade raw count is even by negation. The other cells have the stated parity. No intersection count is obtained merely by querying several cells.

For `eta=zeta^(n/4)` and `b=1+eta-eta^2`, direct multiplication gives `b bar(b)=3`. The two distinct quadratic factors of `X^4+1` modulo three, together with residue degree `n/2`, give the two reciprocal prime ideals `bR` and `bar(b)R`. Thus `T=(b/bar(b))I` is an isometric marked lattice, `3T=b^2 I`, and `bI` is contained in T. Every `c in bI \ b^2 I` is an isotropic nonzero ternary point on T. Dividing by b scales squared norm by three and gives exactly the asserted one-place reading at grade `4n`. This is a computation with actual ideals and the original physical metric.

The intrinsic two-digit statement is also exact. If an entire nonempty cell `c+3T` lies in unimodular L, then `3T subset L`. Dualizing gives `L subset T/3`; hence `9L subset 3T`. Every such cell, and every finite Boolean combination of such cells, is invariant under translation by `9L`. This limits those particular complete-cell operations; it does not prohibit taking an additional intersection with L when a later cell is not contained in L.

## 3. The source's projective counterpair

The element `h=(1-eta^3)/(1-eta)` is a unit and `d=(1-eta^2)/h` satisfies `bar(d)=-d`. Therefore `s=(2+3d)/(2-3d)` has norm one, is a unit at three, and satisfies `s=1+3d mod 9`. Multiplication by it takes `W=hV` to `W'=(4+eta-2eta^2)V` modulo nine. At the other primes the modulo-nine coset condition is vacuous. These facts give the claimed local affine identification while the homogeneous marked lattices are isometric.

The representatives 1,4,7 are precisely the three pairs of opposite units modulo nine. The e equal coordinate copies, with e dyadic, reduce by Frobenius to the three-coordinate square equation in the source. At grade `3*4^j`, reduction modulo four repeatedly forces all three coordinates even; the final magnitudes are all one. Thus the original magnitudes are all `2^j`. Exactly one unit-pair representative matches the three identical residues of W. The residues `4k,k,-2k` of W' belong to three different unit pairs, so none matches. This proves the two projective parities at all the displayed grades without a finite numerical check.

The level-324 scalar modularity follows from the doubled lattice `9R`, isotropic addresses, and permutation of the unit pairs by the diamonds. The local finite-discriminant identification matches constants at every cusp, so the difference is cuspidal. Its odd coefficients at unbounded dyadic valuations show why the level-18 contraction cannot simply be asserted at these higher levels. This does not preclude a forward evaluator using the written global lattice.

## 4. Repeated exchanges with an original-membership intersection

Here is a precise separate calculation for the proposed escape. Let `T0=L,T1,...,Tj` be integral unimodular lattices in the same physical space, with `3Ti subset T_(i-1)` at every exchange. Duality also gives `3T_(i-1) subset Ti`. Thus

    3^j Tj subset L,       3^j L subset Tj.

Suppose a full cell `c_j+3Tj`, with `c_j in Tj`, meets L. HNF on the written rational bases can decide this intersection and choose an actual member c. Then its exact original-word source is

    (c_j+3Tj) intersect L = c + A_j,
    A_j = L intersect 3Tj,       c in L intersect Tj.       (1)

No rational saturation is substituted for A_j. Since `3c in A_j`, this is still an address of order at most three in the discriminant module of A_j, even though A_j can impose deeper original digits.

To quantify the added constraints, take relative 3-adic Smith exponents `kappa_i` with `Tj,3 = direct_sum 3^(kappa_i) Z3 e_i` and `L3=direct_sum Z3 e_i`. They satisfy `-j<=kappa_i<=j` and `sum kappa_i=0`. Put `e_i=max(0,-kappa_i-1)` and `ell=sum e_i`. Then

    A_j,3 = direct_sum 3^max(0,kappa_i+1) Z3 e_i,
    [3Tj:A_j]=3^ell,       [L:A_j]=3^(D+ell).             (2)

Thus keeping original membership imposes precisely ell additional ternary digits on a full Tj-cell. In its coordinate filtration, the number of added equations at depth a is `#{i:e_i>=a}`. Each e_i is at most `j-1`; also `3^(j+1)L subset A_j`. At the first exchange ell is zero, recovering the complete-cell theorem. Later intersections can genuinely impose a third or further original digit. They are new affine sources, not covered by taking Boolean combinations of complete cells already contained in L.

There is a useful sharper level bound than squaring the containment exponent. For ordinary duals,

    A_j# = L + (1/3)Tj.

For `y=l+t/3` in this sum, `q(y)=q(l)+q(t)/9+2B(l,t)/3`. The first two numerators are integers and `3^j B(l,t)` is integral. Hence `3^(j+1)q(y)` is integral for j>=1. After doubling the pairing, the even-lattice level therefore divides

    N_j = 4*3^(j+1).                                    (3)

Its determinant is a square. The address c in (1) is isotropic and has order at most three, so its theta is scalar of trivial character on `Gamma0(N_j)`. One U2 step can lower the factor four to two, but the resulting levels are `18,54,162,...`, not all eighteen. Neither the previously proved level-18 recurrence nor the tame-level-one primitive-character theorem supplies their coefficients. Given the written bases and shift, all intersections, indices and conditions in (1)-(2) are exact polynomial-time HNF/Smith operations in those written heights. Generating an entire chain and obtaining its higher-level theta coefficients retain their separate costs; depth alone is not a bound on intermediate input height.

## 5. Explicit marked repeated-chain control

For the specific marked choice, put `Tj=(b/bar(b))^j I`, j>=1. The two prime valuations immediately give

    I intersect Tj = b^j I,
    I intersect 3Tj = b^(j+1) I.                         (4)

There are `n/2` Smith exponents j and `n/2` exponents -j. Thus the extra membership length in (2) is exactly `(j-1)n/2`. The intersected lattice has Gram similar to `3^(j+1)` times the original integral unimodular Gram. Since the canonical original lattice is odd at two, its doubled level is exactly `4*3^(j+1)`.

Every retained original word belongs to `b^j I`, so its squared grade is divisible by `3^j` and its least positive squared norm is `3^j mu(I)`. At the source's fixed marked grade `12n`, with n dyadic, this same-direction chain has no original words once j>=2. It also cannot retain an original shortest word for any j>=1. This is an exact limitation of this explicit chain, not of differently chosen ordinary neighbors, other coupled arithmetic, or all quantum algorithms. The general intersection formulation (1)-(3) leaves those alternatives open while specifying their new source and level.

Source-version scope: the linked immutable `4aa110a3fd5f47e92982d80298e7b32ddbde0e0f` exchange source preserves the historical operative text reviewed above. Its later inserted or appended material is not imported or newly certified by this note.

Reviewed private precursor: SHA256 `37767b44570add7aacd79e41c46b6e5466348542a24fcc4ea187de196e5b3963`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
