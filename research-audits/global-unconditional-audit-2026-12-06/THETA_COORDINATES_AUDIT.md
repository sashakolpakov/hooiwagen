# Independent audit of the scalar-theta coordinate proposal

The compression lemma, reference-lattice basis, polynomial coordinate-size estimate, and cyclic-class translation obstruction are correct. They provide a small exact output format. The target-dependent acquisition algorithm remains unproved, and the proposal states that limitation accurately. No new lattice enumeration was used in this audit.

## Theta basis and reference lattices

For positive-definite integral unimodular lattices, with q=e^(pi i tau), the stated expansion

    Theta_L = Σ_{j=0}^{floor(n/8)} a_j theta_3^(n−8j) Delta_8^j

is the standard theta-group formula. The cited source states it for every unimodular lattice with integer a_j and Delta_8=q+O(q²), so it includes both even and odd integral lattices. [Hecke expansion, slide 13](https://web.spms.ntu.edu.sg/~ccrg/documents/slides_linfuchun.pdf#page=13).

The E8 identity has the correct normalization. Its usual theta expression is (theta_2^8+theta_3^8+theta_4^8)/2. Using theta_3^4=theta_2^4+theta_4^4 and Delta_8=theta_2^4 theta_4^4/16 yields

    Theta_E8=theta_3^8−16 Delta_8.

Consequently the reference series for Z^(n−8j)⊕E8^j have expansion coefficients binom(j,k)(−16)^k in the universal basis. The change-of-basis matrix is triangular with diagonal (−16)^j. It is invertible over Q with polynomial-bit entries and inverse. The universal coordinates a_j are integers; the reference-lattice coordinates need only be rational. Also a_0=1 is known in advance, so the d+1 coordinates include one fixed coordinate.

The reference lattices are ordinary unimodular lattices. They need not admit the original irreducible cyclotomic marking: a reference with a nonzero proper norm-one subspace cannot carry an irreducible scalar action. This does not invalidate their use as a basis of scalar theta series, but a relation compiler must allow such ordinary reference objects rather than silently require every leaf to remain a marked rank-one ideal lattice.

## Coordinate size and extracting the value

Integrality and positivity imply that distinct lattice points have distance at least one. The disjoint radius-1/2 ball argument therefore bounds all points through squared energy n by (1+2 sqrt(n))^n. Each relevant theta coefficient has O(n log(n+2)) bits, independent of the written Gram height.

The universal basis element indexed by j begins with q^j with coefficient one. Its coefficients through degree d=floor(n/8) have polynomial bit size. For an explicit crude estimate, the coefficients of theta_3 through that degree are at most two, while those of Delta_8 have polynomial size in the truncation degree; taking at most n powers yields O(n log(n+2)) coefficient bits. Solving the unit-triangular system can amplify this by a factor O(n), giving the claimed conservative O(n² log(n+2)) bound for a_j. Equivalently, the inverse of a d-dimensional unit-triangular matrix with entry bound A has entries bounded by (1+A)^d.

Thus exact rational coordinates really are sufficient for polynomial-time series expansion through degree n. Minkowski's cube bound gives the squared minimum at most n for determinant-one lattices, so the first positive nonconstant coefficient gives the exact minimum. This is a value algorithm after acquisition, not a shortest-vector output algorithm.

## The C17 linear-translation obstruction

The map T must use the verified polarized period: U^17 has a norm-one principal generator, so Theta_(U^(a+17))=Theta_(U^a). That fact is available for the concrete ideal. Ordinary class equality alone would not justify replacing canonical metrics by one another without a compatible norm-prescribed generator.

With this interpretation, the argument is valid. If ker(T) were invariant under multiplication by C17, its image would be a quotient of

    Q[C17] ≅ Q ⊕ Q(zeta_17).

The second summand is irreducible of dimension 16. Since Theta_U differs from Theta_R, that summand cannot be killed. Hence image dimension would be at least 16, contradicting the theta-space upper bound five. In fact the trivial summand survives too: its image has constant coefficient 17, whereas all augmentation-ideal images have constant coefficient zero. Translation invariance would therefore force dimension 17. The weaker contradiction in the proposal is sufficient.

This excludes linear class translations on these scalar-theta coordinates, including overcomplete implementations whose operators preserve the represented theta relation. It does not exclude nonlinear input-dependent computation, an enlarged state space, or direct handling of particular Galois orbits. A further Galois collapse of nonzero classes would strengthen the small-image phenomenon without repairing translation invariance.

## Remaining scope

The proposal accurately limits its intended acquisition theorem to exact values on canonical unitary rank-one inputs. The standard search-from-values reduction changes metrics and uses additional ranks or nonunimodular ideal restrictions; the small fixed-level theta basis has not been extended to all those queries. Exact theta coefficients also count witnesses without locating them.

The polynomial number and bit size of coordinates do not bound the time to obtain them. Genus averages, global Hecke traces, and unpriced neighbor sums do not determine the supplied input's theta series. The proposed compiler explicitly charges relation discovery, intermediates, failed branches, and neighbor aggregation, but supplies no uniform bound for those operations. Thus no quantum primitive, unrestricted exact-SVP algorithm, or removal of numerical-energy dependence follows from the compression lemma alone.
