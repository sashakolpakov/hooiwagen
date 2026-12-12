# Exact closure from a small certified set of anchor states

This is a readout operation for the acquired coupled transfer, not a global
small-state theorem. It uses the [six-register word/state bijection](COUPLED_GRAPH_SIX_SLOT_TRANSFER.md)
and the separately verified [same-state potential inequalities](coupled-bellman-gap-cover/README.md).
No new Bellman pass is required by this construction.

Let a boundary state be u=(s,p), where s contains the pending residues and
p is the previous x coefficient. A genuine negacyclic word has terminal
state -u after n steps. Suppose verified potentials h_0=0,h_1,...,h_k
obey, for every genuine word anchored with first x positive,

    h_j(u)-h_(j-1)(u) <= q.

Write g(u)=max_j(h_j(u)-h_(j-1)(u)). For a new threshold T no larger than
the cap used to construct those potentials, acquire the COMPLETE set

    A_T={u:g(u)<=T}.

Because g>=h_1, a prior restriction h_1<=cap loses no such states.
Any smaller coefficient alphabet must still contain every through-T word.
For this metric, |x_i|<=floor(sqrt(2T)) suffices. The saved state's p
encoding must be decoded using its original alphabet, not the new one.

## All rotated constraints hold on the same physical word

Rotate a genuine through-T word to an edge with state v and coefficient x.
If x>0, the rotated word is positively anchored, so v belongs to A_T.
If x<0, negate the rotated word, so -v belongs to A_T. Thus

    x>0 implies v in A_T;
    x<0 implies -v in A_T.

No such condition is imposed when x=0. The marked isometry and the
negacyclic state formula justify every rotation, including wraparound.
This is a simultaneous necessary condition, not a sampling assumption.

For the acquired graph, exact local y minimization keeps its residue,
state transition and x values. It cannot increase energy. If a through-T
word exists, a locally minimized one therefore exists. At x=0 the resulting
state transition is deterministic. Ties in y have identical residue and
cost; retaining one suffices for decision and one witness. At T=30 even
the first possible tie costs at least 32 and is absent.

The all-x-zero nonzero branch costs at least 2Q^2. When T<2Q^2, every
candidate has a nonzero x and can be signed/rotated to first x positive.

## A finite graph that retains exact length and closure

Use signed anchor vertices S=A_T union (-A_T). From each vertex take every
allowed nonzero x in the bounded alphabet with the sign test above. Follow
it by t zero actions, for every t=0,...,n-1. Record each encountered signed
anchor endpoint with its segment length1+t, energy and coordinate sequence.
Continue through intermediate anchors: a real word may take a zero step
there. Discard a segment only for exceeding the energy cap or total length.

For each initial u in A_T, run a length-indexed minimum-cost dynamic program
on these edges. Its first nonzero action must be positive. Accept only
total length n and endpoint -u, including the previous-x component. Every
real candidate decomposes into such nonzero-plus-zero segments, so this
readout is complete. Conversely a closed accepted path reconstructs x,y;
verify (y-Hx)/Q is integral and verify its word against the ORIGINAL Gram.
The zero word cannot be accepted because the first action is nonzero.

If K=|A_T| and X=floor(sqrt(2T)), at most 2KX nonzero anchor-actions and
2KXn segment prefixes are examined. The elementary per-start dynamic
program costs O(K^2 X n^2) arithmetic operations beyond acquisition,
with exact length/cost labels and written-bit costs also charged. This
depends on the actual certified locus size. It does not price acquisition
of A_T for arbitrary lattice inputs or prove that K is uniformly small.

## The fixed threshold-30 instance

The saved joint histogram certifies K=10 at T=30. Here X=7, n=16 and Q=8,
so there are at most 140 nonzero anchor-actions and 2,240 segment prefixes.
The saved arrays use P=19 and p=-9,...,9; the new action alphabet does not
change that indexing. Acquiring all ten indices requires a newly charged
immutable-array filter. Completeness can then be checked with ten distinct
passing states, forty direct potential reads and the prior histogram count.

A found word proves minimum 30, using the existing lower bound. Complete
exclusion raises the lower bound to 31. Either conclusion requires the
separately reviewed finite computation; neither follows from the existence
of ten relaxation states. Its implementation is recorded separately.

The root and proof auditor independently checked the signed rotations,
zero-run decomposition, exact terminal condition, local-lift treatment and
cost bound. No full closure table or additional potential pass is assumed.
