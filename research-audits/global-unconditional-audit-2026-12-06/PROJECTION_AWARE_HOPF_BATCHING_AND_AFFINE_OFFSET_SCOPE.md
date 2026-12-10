# Projection-aware Hopf batching and the role of affine offsets

Analytical companion, 9 December 2026. The user proposed Hopf subdivisions and successive suspensions. This note combines the prior exact projection/fiber method with the current integral-ball primitive, then computes the actual content in two concrete grid and Gaussian tests. Root, the Socratic peer and the proof auditor independently checked the main formulas. It does not supply a uniform minimum-covering family. No mathematical program or numerical experiment was used in developing this proof; the earlier private geometry106 and discrete-batch60 proofs remain unchanged. Private precursor SHA256 `19f789b65575d052e6abacfb5e390b862b9534692e43a561a8356c712f204238`. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

## 1. Project the continuous center directions, then recover original words

Let L=Z^N in its actual written basis, with rational positive Gram G. Let U be a supplied rational subspace of dimension r<N, and z a rational center. Acquire the primitive lattice D=L intersect U by integer normal forms and extend its basis V to a unimodular basis [V Z] of L. Write

    [V Z]^T G[V Z]=[A B; B^T C],
    S=C-B^T A^(-1)B,       c_S=gcd_Q(all entries of S).             (1)

The actual orthogonal projection lattice pi L has basis pi Z and Gram S. Its coordinates are the last N-r coordinates in [V Z]. This uses the actual projected lattice, not a saturation or an unspecified real splitting. If a protected original word w satisfies q_G(pi(w-z))<=c_S, one complete radius-one list on the integral Gram S/c_S at pi z includes pi w with the stated bounded-error completeness. Its original fiber is Z u+D for the corresponding integral projected coordinate u. Exact CVP in that rank-r affine lattice returns a least original word; if the fiber contains zero, use shortest NONZERO recovery instead. All ties can be listed by the inherited residue-class CVP construction. Extra fibers are safe original competitors. The least nonzero candidate is a global minimum whenever a captured fiber contained a global minimum.

Consequently one query handles EVERY center in z+U, without an angular, phase, latitude or numerical-length enumeration. Only the transverse radius and actual c_S matter. An original cap can be imposed after recovery; no exact membership predicate for a geometrically named cell is required. When r=0 this is the original ball query, and when r=N the problem is the full rank-N original completion, not a zero-dimensional shortcut.

Normal forms, rational Schur complements, targets and lifts have polynomial original bit height. The cost is one Las Vegas quantum advice acquisition and one quantum radius-one list query in dimension N-r, followed by N^{O(1)} 2^{O(r)} times a fixed polynomial in original written height for all original CVP/SVP completions. Portfolio errors and every unsuccessful query are charged. For N=poly(n) and r=O(log^2 n) this is strict quasipolynomial. Different subspaces generally have different projected Grams and require their own advice unless an actual transport is supplied. A verified integer embedding of S/c_S gives the inherited classical alternative.

This projection and original-fiber mechanism is inherited from [SHORT_DIRECTION_QUOTIENT](../../SHORT_DIRECTION_QUOTIENT.md) and the continuous-subspace part of the external working precursor `AFFINE_FAMILIES_OF_CENTERS_FOR_THE_ORIGINAL_WORD` identified in Section 6. The present input to its projected enumeration is the previously reviewed ordinary integral-lattice radius-one primitive. No new general projection theorem or uniform coverage assertion is claimed.

## 2. What a rational grid loses, and how to avoid that loss

Take L=Z^N with ORIGINAL G=I, U the first k coordinate directions, 0<k<N, and C_D=D^(-1)Z^k in U for an integer D>=1. The discrete sum lattice M=L+C_D has Gram diag(D^(-2)I_k,I_(N-k)) and exact content D^(-2). Rounding the U-coordinates of any point to the nearest grid center gives a covering bound

    original squared residual <=k/(4D^2)+epsilon^2,
    normalized discrete gate: k/4+D^2 epsilon^2<=1,                (2)

where epsilon bounds the transverse distance to z+U. The bound is sharp for the full cubical tube. Thus a finer denominator does not improve the longitudinal term and worsens the allowed transverse thickness in this same metric. For k<=3 it still gives a genuine positive fixed-rank batch with sufficient transverse margin; no center enumeration occurs.

The decoder is allowed to use a DIFFERENT rational metric from original recovery. With query metric G'_D=diag(D^2 I_k,I_(N-k)), the same M has integral Gram I and content1. Its radius test becomes k/4+epsilon^2<=1, independent of D. The original fiber optimization still uses G=I, so minimum retention remains valid. No comparison G'_D>=G is needed for that argument: the query metric only certifies which original fibers were captured.

Projecting U out entirely is stronger here. The actual projected lattice is Z^(N-k), content1, and the sufficient test is simply epsilon^2<=1. This removes both the mesh denominator and the k/4 rounding term. For general input G the projected S and its content must be acquired; neither the standard-coordinate value1 nor monotonic improvement of content is automatic. These calculations exhibit a concrete denominator escape, not a theorem that all geometric center descriptions have a useful low-rank span.

## 3. A whole Hopf fiber and all suspension latitudes form one tube

Work first in a written four-real-dimensional complex block with its specified metric realization. For unit vectors u,w in C^2 the Hopf map h satisfies

    dist(u,Cw)^2=1-|<u,w>|^2=||h(u)-h(w)||^2/4.                    (3)

Unlike the distance to one phase-fixed center, this is distance to the entire complex line. A Hopf base patch of chordal radius delta around h(w) therefore lies in the tube of squared transverse radius delta^2/4 around Cw. The whole circle fiber is included; it needs no phase mesh.

Assume the plane U0=Cw is rational in the original written coordinates, for example U0=span_Q{w0,Jw0} for a nonzero rational w0 and a written rational orthogonal complex structure J. Its projector is acquired without irrationally normalizing w0; unit normalization is used only in the proof of (3). After k orthogonal suspension directions a point has the form x=(a u,t), with a>=0 and a^2+||t||^2=B. Set U=U0 direct-sum the k suspension axes. Then dim U=k+2 and

    q_G(pi_Uperp x)<=a^2 delta^2/4<=B delta^2/4.                  (4)

Thus one projected query and rank-(k+2) ORIGINAL completion handle this entire base patch, all Hopf phases and all suspension latitudes whenever B delta^2/4<=c_S. More generally the same statement applies to a translated tube using pi z. The axes, block map and rational subspace must actually be written or acquired with polynomial original bit height. A real local embedding factor is not automatically a rational low-dimensional subspace of the full ordinary source. Approximating an ideal line also incurs its original-metric projector error, with a certified spare margin; the resulting c_S is recomputed rather than held fixed by assumption.

This is a genuine compression of phase and latitude addresses. It still pays the number of base patches or other distinct affine families and the rank of their original completions. Suspending S^3 all the way to dimension N-1 makes k+2=N-2; the 2^{O(k)} completion cost is then exponential. Compact shared processing beyond these costs remains a separate possible construction.

## 4. An explicit height-controlled Gaussian Hopf cover

For the STANDARD Gaussian lattice Z[i]^2 with q(x)=|x1|^2+|x2|^2, let v=(a,b) be Gaussian primitive and H=|a|^2+|b|^2. The functional x -> a x2-b x1 has image Z[i] by Gaussian Bezout. It identifies the projection away from Cv with Z[i] having Gram H^(-1)I_2. Consequently c_S=1/H and the passing condition is exactly

    |a x2-b x1|^2<=1.                                           (5)

This explicitly includes the rational line-height loss. Nevertheless all points of q<=B have an affordable covering portfolio when numerical B is polynomial. Set Q=max(1,ceil(sqrt(2B))). On the chart |x1|>=|x2| with x1 nonzero put t=x2/x1, so |t|<=1. The (Q+1)^2 Gaussian integers d with real and imaginary parts in {0,...,Q} give that many fractional parts of d t in the unit square. Partition the square into Q^2 boxes of side1/Q. Two points in one box give a nonzero Gaussian a with |a|<=sqrt(2)Q and a Gaussian b satisfying |b-a t|<=sqrt(2)/Q and |b|<=sqrt(2)Q+sqrt(2)/Q. Therefore |a x2-b x1|<=sqrt(2B)/Q<=1. Divide (a,b) by its Gaussian gcd; this only improves (5). Interchange the two coordinates for the other chart. The zero block is captured by every line.

Enumerating all nonzero Gaussian pairs in the coordinate box of radius3Q, then reducing them primitively, costs O(Q^4)=O((B+1)^2) candidates and a fixed polynomial in written height per candidate. Gaussian Euclidean arithmetic suffices; no integer factorization, minimum word, experiment or field scan is assumed. Each line has H=O(Q^2), so the total actual query heights remain polynomial. This is a height-aware cover of the full Hopf base, not an assertion that an arbitrary rational mesh has fixed content.

Adding k STANDARD orthogonal suspension coordinates in Z^(k+4) leaves the projected rank two lattice and (5) unchanged. One query per direction plus rank-(k+2) original completions covers every word through B. Its total cost is O((B+1)^2) times the sum of the relevant list cost and 2^{O(k)} times polynomial height, including every direction and failed query. In this standard case the projected normalized Gram I_2 even has the obvious classical embedding. It is an explicit small/sparse-active control, not a new high-minimum family: the original standard lattice already has minimum1. For an arbitrary embedded block or canonical unitary ideal, replace every standard calculation by its actual projected Gram; the portfolio does not automatically transfer.

## 5. A sharp zero-offset test on a canonical unimodular Gaussian source

Let now L be integral unimodular with a lattice-preserving orthogonal i and Gaussian rank at least two. With ordinary bilinear form < , > use h(x,y)=<x,y>-i<ix,y>, so h(x,x)=q(x), with no factor2; its entries are in Z[i]. Canonical unitary cyclotomic ideals have these properties. The Gaussian module is free since Z[i] is a PID. Suppose U is a complex line with D=L intersect U=Z[i]v, and H=q(v). The word v is primitive over Z[i], its Gaussian quotient is free, and D is primitive as an ordinary sublattice. Its ordinary Gram is H I_2. Gaussian rank one has no nonzero transverse space or off-line case and is excluded from this content calculation.

Here the projected content is STILL exactly1/H, even though the input need not be the standard lattice. For completeness, put K=L intersect Uperp. Unimodularity and primitivity imply pr_U L=D#: every integral functional on D extends to L. Projection identifies L/(D+K) with both D#/D and K#/K. Also pi L=K#. Thus the discriminant group of K has exponent H. For any integral Gram A_K, the rational gcd of entries of A_K^(-1) is the inverse of its largest Smith factor: unimodular row and column operations preserve that gcd and the Smith factors divide the last one. This proves c_S=1/H, including at the ramified prime2.

If x in L is outside U and passes the ZERO-OFFSET projected gate, its two-dimensional Gaussian Gram has positive integral determinant

    Delta=H q(x)-|h(v,x)|^2=H q(pi x)<=1.                        (6)

Hence Delta=1. Every positive Gaussian binary lattice of minimum a has determinant at least a^2/2: choose a shortest primitive first vector, extend it to a Gaussian basis, and reduce the off-diagonal b modulo a Z[i] so |b|^2<=a^2/2; the second diagonal is at least a. In the lattice generated by v,x one has a>=mu(L). For Delta=1 the integral a is at most sqrt(2), hence a=1. Therefore when mu(L)>=2, this projected unit-radius test captures only words ALREADY ON the acquired complex line. The conclusion is uniform in that line's height. It is restricted to zero-offset complex lines and the inherited projected metric; it does not rule out affine offsets, higher-rank directions or other query metrics.

There is a precise affine escape. Let h be the order of pi z in K_Q/pi L, acquired by rational denominator clearing in the projected basis. Choose x0 in L lifting h pi z. If a captured x lies outside z+U, then y=h x-x0 is a nonzero off-line original word with q(pi y)<=h^2/H. Applying the same determinant inequality to v,y gives h^2>=mu(L)^2/2, or h>=mu(L)/sqrt(2). This is necessary, not sufficient. For growing minimum of polynomial size, such h is itself only polynomial, and its binary height is affordable. Unlike adjoining fractional grid generators, putting this denominator in the COMMON TARGET z does not change c_S. Acquiring a minimum-covering portfolio of these affine targets remains an actual task; the denominator condition supplies neither their number nor their existence in a specified bank.

## 6. Exact provenance and remaining scope

The full operative prior [SHORT_DIRECTION_QUOTIENT](../../SHORT_DIRECTION_QUOTIENT.md) was read, SHA256 6289f80ed2d00500d4062c8dbfc7af599b710af97d7d8ef6fdd8cd75daf4a971. It supplies exact projected source/fiber bookkeeping with a separately priced projected enumerator. The entire external working note `AFFINE_FAMILIES_OF_CENTERS_FOR_THE_ORIGINAL_WORD.md` was also read from a preserved private snapshot, SHA256 `0a48eb8e68769bb0bae8a88861b8302caeb4f5ae93979f826aa656141b75a0ad`. It is an unbundled private working-source antecedent, not a claim of remotely verified publication. The projection construction used here is explicitly reproduced in Section 1, and the discrete companion is [batched original readout](LOW_RANK_CENTER_DIFFERENCE_LATTICES_AND_BATCHED_ORIGINAL_READOUT.md). Its continuous-subspace, affine-family, exact-content and source-completion contracts are credited; the Gaussian Hopf specialization above is the additional scoped calculation.

The private precursors of the bundled [unified geometry companion](HOPF_SUSPENSION_CELLS_AND_ORIGINAL_AFFINE_LABEL_READOUT.md) and [discrete-batch companion](LOW_RANK_CENTER_DIFFERENCE_LATTICES_AND_BATCHED_ORIGINAL_READOUT.md) had SHA256 `d169fe912a46ae071ce18e3cf51292a8010d236fba17a3f23b0be1eb5b7cf91f` and `cc69ff5844e506df150a87bb04ae56a22f94158528e3355c29fab217ffbc3f04`, respectively. Those identify the reviewed private proofs, rather than the metadata-updated repository copies. Their primary radius-one, advice and classical CVP/SVP contracts were already reviewed. No fresh full proof of those imported algorithms is claimed. No pending publication is enlarged.

The full private proof and its declared publication deltas are the scope of the repository-copy review. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.
