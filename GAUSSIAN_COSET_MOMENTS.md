# Global shortest vectors in a Gaussian scalar coset

This note proves a uniform local structure theorem and an exact polynomial-bit
reconstruction algorithm from moments of degree at most four. It applies to
arbitrary integral bases and nonfree modules in the power-of-two cyclotomic
input model. It does not assume a global moment factory, an occupied-coset
sampler, or an efficient procedure for determining the lowest theta shell.

The later [robust recovery theorem](ROBUST_MOMENT_RECOVERY.md) removes the
need for exact supplied entries: integer orbit-frame features and bounded
finite-temperature expectations suffice at inverse-polynomial precision.
Its occupied-coset and normalization access requirements remain explicit.

## Input and the selected global shell

Let L be a nonzero integral positive-definite lattice, of ordinary dimension
D, with quadratic form q(x)=xᵀGx and bilinear pairing <x,y>=xᵀGy. Suppose
the supplied integral isometry J satisfies J^n=-I, where n≥2 is a power of
two. No free module basis is required. Put

    I = J^(n/2),       Δ = (1+I)L,
    μ = min {q(v) : 0≠v∈L}.

Here I is an operator, not an ideal; it satisfies I²=-1 and I*=−I. For a
selected coset c+Δ, define

    S_c = {v∈c+Δ : q(v)=μ}.

These are GLOBAL shortest vectors lying in the selected coset. The theorem
below concerns S_c when it is nonempty. It does not concern an arbitrary
coset's nearest vectors when their squared norm exceeds the global μ.

## Gaussian scalar identities and the frame theorem

For every x∈L we have <x,Ix>=0. Therefore

    q((1+I)x)=2q(x),                 (1-I)(1+I)=2.

Consequently

    λ₁(Δ)²=2μ,      2L⊂Δ,      [L:Δ]=2^(D/2).             (1)

The index follows also by taking determinants in
(1+I)* (1+I)=2. In particular D is even and Δ has finite index.

**Frame theorem.** If S_c is nonempty, then

    S_c = {±v_1,...,±v_d},
    <v_j,v_k>=0 for j≠k,        q(v_j)=μ,        d≤D.       (2)

Indeed, 2L⊂Δ makes S_c antipodal. If v,w∈S_c and v≠±w, both v-w and
v+w lie in Δ and are nonzero. Equation (1) gives

    2μ-2<v,w>=q(v-w)≥2μ,
    2μ+2<v,w>=q(v+w)≥2μ.

Thus <v,w>=0. A positive-definite D-dimensional space has at most D
nonzero mutually orthogonal vectors, proving |S_c|=2d≤2D.

There is additional compatible structure: I acts on each individual coset,
because (I-1)c=I(1+I)c∈Δ. Thus S_c is a union of four-element orbits
{v,Iv,-v,-Iv}; its real span is I-stable, d is even, and |S_c| is divisible
by four. The ordinary zero coset is unoccupied, by λ₁(Δ)²=2μ.

This gives the uniform elementary global bound

    |Min(L)| ≤ 2D(2^(D/2)-1),                              (3)

but (3) is exponential. Fixed ring rank does not turn the number of Δcosets
into a constant: for D=rn that number is 2^(rn/2).

## Exact second and fourth moments

Work in the supplied integral Z-basis of L. Suppose we are supplied the
EXACT UNWEIGHTED moments of S_c, including BOTH signs:

    (M_2)_(ab) = Σ_(v∈S_c) v_a v_b,
    (M_4)_(abcd) = Σ_(v∈S_c) v_a v_b v_c v_d.              (4)

For an occupied coset, put

    τ_2 = Σ_(ab) G_(ab) (M_2)_(ab),
    τ_4 = Σ_(abcd) G_(ab) G_(cd) (M_4)_(abcd).

If N=|S_c|, then τ_2=Nμ>0 and τ_4=Nμ². Hence the global minimum and
support size can be read from these moments without being separately given:

    μ=τ_4/τ_2,       N=τ_2/μ,       d=N/2.                 (5)

The frame identity gives

    M_2=2Σ_(j=1)^d v_j v_jᵀ,
    P=M_2 G/(2μ).                                         (6)

The operator P is the G-orthogonal projector onto

    W=span_Q{v_1,...,v_d}=range_Q(M_2).

In particular P²=P, and all these data are rational and exactly checkable.

## A fourth-moment contraction exposes the individual vectors

Choose an integral covector ℓ∈Z^D. Contract two indices of the fourth moment:

    B_ℓ = Σ_(v∈S_c) ℓ(v)² v vᵀ,
    A_ℓ = B_ℓ G/(2μ).                                     (7)

The entries of B_ℓ are computed from M_4 using O(D^4) rational arithmetic
operations. For the frame vectors in (2),

    A_ℓ v_j = ℓ(v_j)² v_j.                                (8)

Thus, on W, A_ℓ has the desired vector lines as eigenlines and has
nonnegative integer-square eigenvalues.

To make those lines individually distinguishable, choose the D coordinates
of ℓ independently and uniformly from {0,...,4D²}. The bad events are

    ℓ(v_j)=0,
    ℓ(v_j-v_k)=0 or ℓ(v_j+v_k)=0  for j<k.

Every vector defining one of these hyperplanes is nonzero. Fixing all but
one coordinate where it is nonzero leaves at most one bad choice of the
remaining coordinate. There are

    d+2·binom(d,2)=d²≤D²

bad hyperplanes. A union bound gives failure probability at most
D²/(4D²+1)<1/4. Thus a constant expected number of independent trials
gives distinct NONZERO eigenvalues on W.

This is a Las Vegas selection step: compute a rational basis of W, restrict
A_ℓ to it by rational linear algebra, and factor its characteristic polynomial
over Q. A good trial has d distinct, nonzero, positive integer roots, each a
perfect square. Repeated or zero roots are detected and the trial is retried.
No numerical eigenvalue separation or floating-point eigensolver is used.

For an eigenvalue λ_j and a nonzero rational eigenvector u_j, write

    s_j = integer_sqrt(λ_j),
    w_j = (s_j/ℓ(u_j))u_j.                                 (9)

Equation (8) and one-dimensionality imply u_j is a rational multiple of v_j;
the nonzero eigenvalue ensures ℓ(u_j)≠0. Therefore w_j is exactly v_j or
-v_j. Its coordinates are integral. Equivalently, one may first take a
primitive integer generator p_j of the rational eigenline and use
s_j/|ℓ(p_j)| to find its exact integer scale. Return both signs.

One can replay every conclusion: w_j∈L, q(w_j)=μ, the vectors are pairwise
G-orthogonal, and their reconstructed M_2 and M_4 equal the supplied moments.
Membership in the selected coset has the particularly simple exact test

    w_j-c∈Δ  iff  (1-I)(w_j-c)∈2L.                        (10)

Thus the method reconstructs the actual integral vectors, not just real
orthogonal directions or a rational span.

## Unknown common normalization is harmless for exact moments

The same reconstruction works if the supplied tensors are

    M̃_2=cM_2,       M̃_4=cM_4,

for ONE unknown positive rational c. This includes uniform normalized
moments of the selected global shell. It does not assert the same input
format for arbitrary nonuniform weights.

Compute d=rank(M̃_2), and let τ̃_2,τ̃_4 be its G-traces as above. Their ratio
still gives μ=τ̃_4/τ̃_2. The frame theorem gives the true cardinality N=2d,
and the common nonzero eigenvalue of M̃_2G is

    s=τ̃_2/d=2cμ.

Consequently the correct exact normalizations are

    P=M̃_2G/s,       A_ℓ=B̃_ℓG/s.

These are exactly the projector and contraction operator used above, so
the integer-square eigenvalue reconstruction is unchanged. If desired the
unknown common factor itself is recovered as c=s/(2μ).

Alternatively, once a rational eigenline generator u_j is known, normalize
it directly to the already recovered squared norm:

    w_j=sqrt(μ/q(u_j)) u_j.

The ratio is a positive rational perfect square, since u_j is a rational
multiple of a true integral minimum vector. Its numerator and denominator
in lowest terms therefore have exact integer square roots. This also
recovers ±v_j with no knowledge of c.

These are statements about EXACT rational moment data. They provide neither
a required precision for approximate moments nor a spectral-gap guarantee
for noisy numerical decomposition. They also do not construct the state
or distribution whose normalized moments are being supplied.

## Bit complexity and uniform scope

There are O(D^4) entries in the supplied unweighted data, all integers. Their
bit heights are polynomial in the original input length. To see this, let
T=tr(G). Since G is positive integral, det(G)≥1 and

    λ_min(G)≥det(G)/T^(D-1)≥T^(-(D-1)),
    μ≤min_i G_(ii)≤T.

Every minimum vector therefore satisfies

    ||v||_2²≤μ T^(D-1)≤T^D.

Its coordinate bit length is O(D log(T+1)). There are at most 2D vectors in
S_c, so moment entries of degree at most four have polynomial bit length.
The same holds for (5)-(10), the rational restrictions and eigenvectors.
Factoring the degree-d rational characteristic polynomial, extracting its
integer roots and square roots, and all other linear algebra have polynomial
bit complexity. The procedure uses a constant expected number of trials.

Uniform normalization divides by N≤2D and preserves these polynomial bit
heights. For an arbitrary common positive rational scale, the arithmetic
cost also includes the bit length of the supplied scaled tensors; that
scale is not asserted to have bounded height in the original lattice input.

No free presentation, principal ideal generator, fixed numerical μ, bounded
metric condition, or small characteristic modulus is assumed. The only
scalar used is the actual integral isometry I=J^(n/2), available in every
power-of-two cyclotomic input with n≥2. In particular this local theorem
applies to nonfree modules and arbitrary invariant integral metrics.

## The precise access gap

The hypothesis (4) concerns the GLOBAL lowest nonzero shell restricted to an
OCCUPIED Δcoset. Locating such a coset, determining that it is occupied by
global minima, and obtaining its moments at polynomial or quasipolynomial
cost are not supplied by this proof. There are exponentially many possible
cosets. A constant-degree output description does not bound the overlap of
a procedure trying to select one of them.

In particular, the first nonzero shell of an arbitrary coset can have energy
larger than μ. Its vectors need not be orthogonal. Even if an arbitrary
coset happened to have a frame first shell, the reconstruction checks alone
would not certify that its energy is the GLOBAL minimum. That global
identification cannot be inferred from successful tensor decomposition.

Similarly, low-degree moments of the entire global minimum set generally
mix many different frames; (7)-(9) do not assert a simultaneous diagonalization
of that global mixture. No efficient coherent minimum-state preparation,
exact signed-theta coefficient routine, or finite-phase Gauss-sum replacement
is assumed. The positive conclusion is precise: once one occupied Gaussian
scalar coset's true global-shell moments are available, degree FOUR suffices
to recover its actual minimum vectors in polynomial bit time, uniformly
over the full algebraic input class.
