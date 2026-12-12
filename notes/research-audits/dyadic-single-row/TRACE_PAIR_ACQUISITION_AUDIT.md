# Proper-field pair projections do not acquire the required child data

Alexander Kolpakov

The proposed operation is to project a canonical graph onto coefficient pairs over smaller fields, solve the projected planar or lower-field problems, and reconstruct a global relation by ring Padé methods. The following obstruction concerns the acquisition step. It does not exclude reconstruction using the full multiplier and jointly selected higher-shell data.

## A family sufficient for unrestricted rank-one search

Let \(R_n=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\). For every integer \(k\ge2\), arbitrary marked rank-one exact SVP reduces to one coefficient graph
\[
 \Lambda=\{(u,v)\in R_n^2:v=Su\bmod qR_n\},\qquad
 q=2^t,\quad S\equiv1-X\pmod{2R_n},
\]
such that every shortest word belongs to
\[
 2^{k-1}R_n^2.
\tag{1}
\]
The conductor is unchanged. Construction and decoding have polynomial cost in the original written input and \(k\), including the written modulus. No hypothesis on the source ideal class or invariant metric is added.

This is a direct use of the existing [prescribed folded slope reduction](FIXED_BINARY_LAYER_UNIVERSALITY.md), not a new reduction mechanism. After coefficient reduction gives an integral ideal \(I\), replace it by \(2^k I\), decoding by division by \(2^k\). Prescribe the folded residue \(S_0=1-X\bmod2R_n\). Enlarge the pre-fold modulus \(Q=2q\), if necessary, to be divisible by \(2^{k+1}\); all previous separation inequalities remain valid.

Those inequalities certify that every pre-fold minimum is an intended lift with first track \(x\in2^kI\) and second track \(y=Hx-Qz\), \(z\in R_n\). Both tracks belong to \(2^kR_n\). The exact fold
\[
 u=(x+y)/2,\qquad v=(y-x)/2
\]
therefore proves (1). The fold divides every squared length by two and preserves the whole minimizing set of its pre-fold graph. The earlier coefficient approximation may split tied original source lengths, but every decoded target minimum is still an original minimum.

## Every proper pair projection is the entire coefficient lattice

Take any standard proper subfield degree \(d\mid n\), write \(e=n/d\ge2\), \(Y=X^e\), and decompose
\[
 R_n=\bigoplus_{j=0}^{e-1}X^j R_d.
\]
For any two block indices \(j,\ell\), the image of \(\Lambda\) under
\[
 (u,v)\longmapsto(u_j,v_\ell)
\]
is exactly \(R_d^2\), in its ordinary coefficient metric.

To prove this, reduce the block multiplication matrix of \(S\) modulo two. The relation \(S\equiv1-X\) gives two distinct unit entries in each output row: one from the same input block and one from its predecessor, with the unit seam factor \(Y\) at the boundary. Fixing the single selected input block \(u_j\) leaves at least one of these two input blocks free. Its multiplier is a unit modulo \(qR_d\), so it can produce any required residue for \(v_\ell\). The independent \(qR_d\) adjustment in the output then gives any exact integral value. This proves surjectivity, not just a determinant bound.

The assertion remains true after every Galois reindexing \(X\mapsto X^a\), \(a\) odd: the two unit positions now differ by the nonzero residue \(a\bmod e\). Root rotations of either track just permute and sign these block positions. Unnormalized traces multiply the projected lattices by their known trace factor; dividing by that factor returns the same images. The claim concerns monomial coefficient projections and their trace realizations, not arbitrary input-dependent weighted projections.

Thus all these complete marginal lattices, with their entire spectra, are independent of the higher digits of \(S\) and of the modulus. Keeping several projected pairs with their full joint compatibility can of course recover information; that compatibility is precisely what separate projected optimization discards.

## Failure of first-shell acquisition and the cost of extending its horizon

The first shell of each projected \(R_d^2\) has squared length one and consists of its \(4d\) signed coordinate units. By (1), no nonzero projection of a parent minimum belongs to that shell. More generally, any nonzero such projection has squared length at least
\[
 4^{k-1}.
\tag{2}
\]
This excludes **every** choice from the projected nonzero first shells, even after collecting all proper standard cuts, all ordered block pairs, and all Galois reindexings. It is stronger than a single example of a mistaken planar minimizer: the family still encodes unrestricted rank-one search.

Increasing the child energy horizon does not have a uniform bit-cost bound by ordinary listing. To reach (2), listing the whole projected ball already outputs the \(2^k\) nonzero signed multiples of one coordinate unit of magnitudes at most \(2^{k-1}\). Taking \(k=n+1\) gives an exponential output count on polynomial-bit constructed inputs. This statement is about explicit ball listing, not compressed representations or quantum processing with a separately proved extraction bound.

Two qualifications are necessary. The first shell spans the entire child module, so retaining its full ring span gives coverage but imposes no useful restriction. A winning projection can also be zero; allowing that label does not by itself solve its completion problem. Neither observation supplies a bounded-cost global minimizer.

This obstruction survives the standard initial parity fold. Indeed the folded graph's squared-norm content is one: \(q_0(1,S)\) is odd, whereas \(q_0(0,q)=q^2\) is a power of two. The [integral similarity audit](EXACT_FOLD_CONTENT_AUDIT.md) therefore excludes another whole-lattice integral rescaling that reduces its covolume. It does not exclude minimum-only preprocessing, alternative presentations, or coupled operations using the full input.

## Frozen arithmetic verification

The [protocol](trace-pair-audit/PROTOCOL.md) fixes six constructed cases before running them: degrees two, four and eight, with \(k=2\) and \(k=n+1\), using source ideals \(2^kR_n\). The [checker](../../../code/research-audits/dyadic-single-row/trace-pair-audit/check.py) constructs the actual prescribed-residue graph and fold, verifies the exact separation inequalities, transports and certifies the entire minimizing shell, and computes every proper block-pair image by integer column HNF. It also checks all parent-shell projections against the child first-shell energy.

The [exact ledger](../../../code/research-audits/dyadic-single-row/trace-pair-audit/results.json) records 1,520 projected HNFs, 22,848 projections of 56 certified signed parent minima, and 8,000 child seed representatives unable to retain a minimum. All six cases passed in 1.385 seconds locally, with zero retained minima and no failed assertions. An [independent isolated replay](../../../code/research-audits/dyadic-single-row/trace-pair-audit/root-replay.json) reproduced every non-timing field in 3.004 seconds and preserved all frozen files. The certificates use integer arithmetic; floating point is confined to timing. These controls test arithmetic implementation. Their source ideals are principal and easy; the unrestricted scope, including nonprincipal sources, follows from the reduction proof above. Seed counts include repeated views and count representatives proved unable to retain a minimum. They are not claims that an affine CVP oracle was run once per seed. There is no quantum or Gaussian experiment.

## The known short dual frame also retains only the low digits

A related proposed certificate starts from the [four known shortest patterns](FOUR_LINES_AFTER_LIFT.md) for random high digits of \(H\equiv1+2X\bmod4R_n\). Put \(L_4=\Gamma_4(1+2X)\). The four patterns, multiplied by \(Q/4\), have squared length \(3Q^2/8\) in every such graph. The distributional proof that these constitute the full first shell with probability \(1-\exp(-\Omega(n))\), for \(16\le Q\le n/128\), passes the independent check. It does not provide a deterministic certificate on a specified multiplier.

There is an exact description of all information supplied by integrality against their dual frame. The root rotations of
\[
 (1,1+2X),\quad(1,1-2X),\quad(1+2X,1),\quad(1-2X,1)
\]
span \(L_4\): the first two give \((0,4X)\), hence \((0,4)\), and \((1,1+2X)\) is the other graph generator. Thus the known primal words span \((Q/4)L_4\).

For \(C(x,y)=(-\bar y,\bar x)\), exact graph duality is \(\Gamma_Q(H)^\#=Q^{-1}C\Gamma_Q(H)\). The corresponding known dual words therefore span
\[
 Q^{-1}C((Q/4)L_4)=L_4^\#.
\]
Requiring integer pairings with every such probe is exactly membership in \(L_4\), whose squared minimum is six. Reweighting the same probes does not add the missing higher-digit constraints. This conclusion concerns their integrality information; it does not rule out using the actual high-digit residue code of their readings, if that additional computation is priced.

An immediate control lies inside the stated numerical regime: \(H=1+6X\) has \((H-1-2X)/(4X)=1\), a dyadic unit, but \((1,1+6X)\) has squared length \(38<3Q^2/8\) for every \(Q\ge16\). Thus the unit test alone cannot certify the proposed value. Exact low-level enumeration remains valid, while the primitive levels at \(b\asymp n\) have numerical cap \(3b^2/8=\Theta(n^2)\). The earlier odd-prime block-distance certificate relied on constant occupied support and large odd residue fields; those bounds do not transfer here. Conditional expectation over high digits is not a free certificate either: after all digits are fixed, it is the exact exceptional-word count to be computed. A procedure that finds no exception by the currently priced partial tests must report that certification is incomplete.

## What remains for the proposed joint operation

The full multiplier remains available and contains the missing information. Ring Padé reconstruction may use it, but a uniform theorem must specify which higher-shell data it acquires, why at least one compatible choice retains a minimum, and how the entire selection and lift are priced. Solving every projected marginal exactly, then assuming a suitable global relation will emerge, does not perform that computation. The unrestricted solver remains open.
