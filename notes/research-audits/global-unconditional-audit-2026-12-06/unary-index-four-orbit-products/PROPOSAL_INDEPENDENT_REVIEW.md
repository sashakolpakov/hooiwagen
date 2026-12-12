# Independent design review

The current exact-ideal/exact-sharp proposal passes mathematical review.
This is design review only, not authorization to implement, construct
fixtures, import sources, seal or execute. No candidate arithmetic was
performed. The original input remains UNKNOWN 3–9.

The rational cyclic chart, fractional source retention, linear-first
metric orientation, beta=(1/4)sum a_r*zeta^(-r), and u=4*beta*bar(beta)/c
agree. The image ideal A_ell is acquired from original words, and the
complete product ideal is A_ell^4. The positive fourth-root gate uses
Norm(A_ell), not Norm(A_ell)^4. The proposal's simpler odd-residue proof
already suffices for h=4; the general theorem now proves the single-ray
identity for every permitted dyadic h. The joint-module supplier is a
distinct optional operation and retains its own degree restriction.

Dictionary normalization and orbit deduplication are sound. If
ell'=c*ell*T^j, then f_ell'=c^4*w^j*f_ell. The complete value ideal
scales by the same scalar, so the normalized score and hyperplane
cover agree. A concrete implementation should choose a deterministic
representative from the four normalized orbit rows, retain the first
offer and its exact scale/rotation witness, and charge every offer.
No successful-selection guarantee is supplied by this finite bank.

The proposed three-chain reuse is sound with an explicit automorphism
index map. For n=32, take tau=sigma_17 modulo 64 and F-real base
representatives a=1,3,5,7. In fiber a, relative index j has canonical
E-real exponent

    r= min(t,64-t),       t=a*17^j mod 64.

Comparing relative indices j and k uses the chain for
g_d=u-tau^d(u), d=(k-j) mod 4, evaluated at the root indexed by
sigma_(a*17^j). Exact-zero queries and ties must be handled explicitly.
The four fibers cover ALL SIXTEEN real E-roots, including negative
roots; the eight positive intervals from the earlier binary gate alone
would not suffice. Root ordering, exponent labels, polynomial
automorphisms and comparison orientation must be independently checked
in any later source review.

The full rational-parameter intersection D*W^(-T) gives the saturated
rank-three child. No extra integral-parameter constraint is justified.
The J^(-j) child transports and restricted J^4 action are correct.
The proposal expressly rejects a unary full-determinant bound on the
rank-three child; the grid, valid integer-support bound or separately
proved all-rank determinantal-divisor bound must be used instead.
A passing parent gate does not finish this child's SVP problem.

The controls are mathematically consistent. Canonical G=I_8 should
have its cap and tested covector fixed explicitly in a future protocol.
For the fractional cyclic-chart control one concrete presentation is
U=I+2*e_1*e_0^T, G=U^T*U and J=U^(-1)*J_0*U. Its first physical word
is 1+2*zeta; the cyclic-chart index is Norm(1+2*zeta)=257. Coordinate
dictionary entries in two different cyclic charts need not denote the
same physical covector, so identical dictionary scores must not be
assumed. A deliberately transported physical covector can test that
invariance separately. The degree-eight ordinary-Z Newton simplex has
binomial(12,4)-1=494 nonzero points, as stated.

The rank-three Gaussian control diag(I_2,100 I_2,100 I_2), with the
corresponding block scalar action, has an energy-one coordinate word
and correctly rejects an inapplicable unary determinant lower bound.
The explicit fixture matrices, exact dictionary/deduplication schedule,
all-row versus first-passing readout schedule, bounds and process caps
remain to be fixed before implementation is authorized. No source or
runtime-performance claim follows from this document review.

## Fixed protocol review

The subsequently saved PROTOCOL.md passes full mathematical and cost
review for SOURCE PREPARATION ONLY, subject to correcting the copied
input identifier's spacing. This is not permission to import sources,
construct fixtures, seal or run. The parent retains execution authority.

The fixed 36-offer order, first-representative orbit deduplication,
complete ideal/gate schedule before first-passing readout, all sixteen
root intervals and exact comparison orientation agree with the review
above. W is now explicitly stored with basis vectors as COLUMNS, so
the parameter basis D*W^(-T) has the required orientation.

The mixed control follows symbolically from beta=(1+zeta^3)/4. For
base exponents a=1,3,5,7 its four phases differ by quarter-turns.
The closest phases to zero are respectively

    (3,-7,-1,5)*pi/32,

giving relative winners (0,3,1,3) and real exponents (1,19,21,23).
Each phase lies strictly between -pi/4 and pi/4, so the winner is
unique and every selected u exceeds 1/2. Hence the prescribed cap-two
gate strictly refuses. This was a hand derivation, not a field or sign
evaluation.

For the fractional control, multiplication by 1+2*zeta sends the old
physical zero-th coordinate to X_0+2wX_3 as specified. On its raw
kernel X_0=-2wX_3, the remaining physical coordinates are obtained
from parameters (X_1,X_2,X_3) by the F-matrix

    [1 0 -4w; 2 1 0; 0 2 1].

Its determinant is 1-16w; with w=i its Gaussian norm is 257. Thus
the raw child is indeed integral but nonsaturated of index 257, and
the proposed parameter-basis corruption must fail primitivity.

The canonical boundary/pass controls and all four negative controls
have the stated independent acceptance/rejection grounds. For the
main rank-three child, the first eight Smith invariants produce the
eighth determinantal divisor. The validated J^4 action has irreducible
minimal polynomial X^8+1, so each nonzero word has eight independent
orbit vectors; Cauchy--Binet and Hadamard justify this bound. The full
24-dimensional determinant remains inapplicable as a unary bound.

The fixed stage caps sum to 215 seconds; the 225-second outer cap
includes overhead and may truncate the run. Startup, imports, field
and sign work, serialization and every offered/refused direction are
charged as stated; constructor/seal and inherited costs are separately
identified. No runtime success prediction follows. No numerical
arithmetic, source import, fixture or experiment was executed during
this protocol review.
