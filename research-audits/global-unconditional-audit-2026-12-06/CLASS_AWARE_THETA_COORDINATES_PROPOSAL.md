# A different operation: recover the input's modular coordinates

This is a proposal for the canonical unitary rank-one inputs missed by denominator descent. It groups all Hermitian profiles and all prime allocations by their **actual physical energy**, retaining the supplied ideal class throughout. It is not a proved algorithm. Its acquisition step is stated explicitly below.

I first checked the existing class-state, class-conditioned readout, allocation-width, digit-run, and Brandt-path routes. [Class states](../../DYADIC_WITTPIC_CLASS_STATES.md) acquire class relations; [class-conditioned sampling](../dyadic-single-row/CLASS_CONDITIONED_READOUT.md) can still have exponentially small winning mass; [allocation trees](../../ALLOCATION_BRANCH_WIDTH.md) and [digit runs](../../IDEAL_CLASS_DIGIT_RUNS.md) start with a prescribed profile; [Brandt paths](../../DYADIC_BRANDT_PATHS.md) price some individual global entries but leave general acquisition open. The operation here would instead acquire a finite vector describing the whole scalar theta series of the particular input. It is related to existing theta-value interfaces, but the constant-level modular compression below is specific to integral unimodular inputs. It does not apply unchanged to arbitrary determinant or level.

## Positive compression lemma

Let `L` be an integral unimodular ordinary lattice of dimension `n`, including the coefficient lattice of a unitary cyclotomic ideal. Put `d=floor(n/8)` and use `q^(||x||²)` in the theta series. The standard theta-group expansion gives

    Theta_L(q) = sum_{j=0}^d a_j theta_3(q)^(n-8j) Delta_8(q)^j,

where `a_j` are integers and `Delta_8=q+O(q²)`. Thus the entire series has only `d+1` unknown coordinates. [Hecke's expansion for unimodular lattices](https://web.spms.ntu.edu.sg/~ccrg/documents/slides_linfuchun.pdf#page=13).

This compression has explicit, easy reference lattices. Since `Theta_E8=theta_3^8-16 Delta_8`, the `d+1` series of

    Z^(n-8j) direct-sum E8^j,   0<=j<=d,

form another basis of the same space. Their coefficients through energy `n` are computable by polynomially many integer power-series operations. The basis-change matrix is triangular with diagonal powers of `-16`, so it also has polynomial bit cost.

All coordinates have polynomial bit length. Integrality gives minimum distance at least one. Packing disjoint radius-`1/2` balls bounds the number of lattice points through squared energy `k<=n` by `(1+2 sqrt(n))^n`. Hence those theta coefficients have `O(n log(n+2))` bits. The universal theta basis has polynomial-bit coefficients through degree `d`; its unit-triangular coefficient matrix recovers the `a_j` with, conservatively, `O(n² log(n+2))` bits. Once the coordinates are supplied, expanding through energy `n` and selecting the first positive coefficient returns the exact squared minimum in polynomial time, since Minkowski gives `mu(L)<=n`.

This lemma covers every unitary ideal class, including the classes excluded by every passing denominator cut. It is a compression statement, not a method for obtaining the coordinates.

## The precise acquisition question

Can the marked Gram and unitary ideal class of `L` be used to produce these `d+1` exact coordinates in `exp(polylog(n))*poly(S)` bit operations, where `S` is the written input length, through a **target-specific symbolic theta relation computation**?

A concrete implementation to investigate is an adaptive relation compiler. Its reference leaves are the displayed easy lattices. Its intermediate data are actual integral lattices and exact theta identities obtained from explicit isometries, direct sums, and priced neighbor/Hecke correspondences. Every intermediate presentation, relation search, and failed branch counts toward the total. A neighbor sum with exponentially many actual neighbors is not an available unit-cost instruction: the compiler must give and evaluate a compact arithmetic representation for that particular input sum. Merely citing a genus mass or a global Hecke trace does not identify the input's coefficients.

The falsifiable sufficient statement is that this compiler always constructs a relation system of quasipolynomial total bit size and acquisition cost whose elimination uniquely determines the input's theta coordinates. Universal linear algebra and basis preparation cost only `poly(n,S)` afterward. No class-group-wide table, profile catalogue, minimum-bearing tensor, or allocation is supplied. A proof of the proposed acquisition bound would give a new exact **value algorithm on all canonical unitary rank-one inputs**, independent of numerical graph energy. It would not by itself establish the full original target: witness extraction or the search reduction's nonunimodular queries still require coverage.

## A necessary correction to the tempting class-Fourier implementation

The small scalar theta space is not automatically a representation of class-group translations. There is a concrete obstruction already in degree 32.

Take the verified unitary ideal `U=P/bar(P)` of order 17. Its minimum is three, while `R` has minimum one. Let `G=<[U]>` and define the rational linear map

    T: Q[G] -> Q[[q]],    [U]^a -> Theta_(U^a).

Its image has dimension at most five by the modular expansion. If `ker(T)` were translation-invariant, `im(T)` would be a quotient of the rational cyclic-group algebra `Q[C_17]`. That algebra is the direct sum of its one-dimensional trivial part and its irreducible 16-dimensional cyclotomic part. The map is nonconstant on classes, so it cannot factor through only the trivial part. It would therefore have image dimension at least 16, a contradiction. [Verified order-17 ideal and minima](../../ENDOMORPHISM_TWIST_ACQUISITION.md#balanced-tensors-and-the-determinant-can-lose-the-unary-minimum).

Consequently there is no family of linear operators on these five scalar-theta coordinates implementing all translations of this actual class orbit. Preparing class labels and applying a class Fourier transform does not supply the proposed coordinate map. This is a restriction on that linear implementation, not on nonlinear or adaptive class-aware algorithms.

The useful next test is therefore concrete: construct one new target-dependent theta relation on a genuinely nonprincipal input, with every neighbor aggregate and isometry acquisition priced, and check whether the relation rank grows toward determining its coordinates. A uniform quasipolynomial relation-acquisition theorem remains missing. The compression lemma does not establish it, and no quantum speedup is claimed from the mere existence of the short output vector.
