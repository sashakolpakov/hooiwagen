# Prime-neighbor pairing and extra-sign fixed points

Analytical companion, 10 December 2026. This constructs a source-derived paired-overlattice operation and identifies its fixed points exactly. It uses the reviewed parity-only isometry decoder and retains the distinction between a computable walk and a minimum-bearing input distribution. No mathematical programs, experiments, tests, builds or publication edits are used.

## 1. The two extensions are acquired

Let L=Z^N be positive integral unimodular and INDECOMPOSABLE, with N>=3. Let p be an odd prime. A valid address is a primitive isotropic line A=F_p a in L/pL, and

    K_A={x in L:b(a,x)=0 mod p},  [L:K_A]=p.

All addresses and image lattices use canonical HNF encodings. This construction acts on a supplied address; it does not enumerate or presume a favorable address.

The discriminant group K_A#/K_A is a hyperbolic plane over F_p. Indeed K_A#=L+Z(a/p), and a belongs to K_A. Choose v in L with b(a,v)=1 modulo p. The classes alpha=v and beta=a/p have order p and generate the discriminant group. Write t=q(a)/p, an integer, and d=b(a,v), so d=1 modulo p. Their pairing, in (1/p)Z/Z, is represented by

    [[0,1],[1,t]] modulo p.

Replacing beta by beta-s alpha, where 2s=t modulo p, gives a hyperbolic basis. Thus there are exactly TWO isotropic lines, and hence exactly two integral unimodular overlattices of K_A of index p. One is L. The other, denoted E_A, is explicitly

    E_A=K_A+Z(a/p-s v).                                  (1)

Its norm is integral because t-2s d is divisible by p. All its pairings with K_A are integral, its index over K_A is p, and its determinant is one. These assertions can also be verified exactly from its acquired basis. The formula is independent of choices as an actual overlattice, since it is the unique extension different from L.

All steps in(1), including modular Bezout, HNF and Gram verification, have polynomial written-bit cost in N, the original height and log p. There is no enumeration of p^(N-2) addresses or of the discriminant group.

## 2. A partial involution with a unique address output

Because p is odd, the original inclusion K_A into L extends to a prescribed identification E_A/2E_A -> L/2L: reduce its rational physical-coordinate matrix modulo two. Apply the parity-only glue decoder to seek an isometry

    U_A:E_A -> L,     U_A=I modulo two in physical coordinates.

Here the congruence has its exact transported integral-coordinate meaning. Acquire short primal frames in E_A and L by the bounded unimodular short-advice algorithm; every frame and returned isometry is verified. If no such isometry exists, the ideal output is an explicit undefined flag. Otherwise define

    tau(A) = the address whose lattice is U_A K_A.         (2)

Two compatible isometries differ on the left by Aut(L)[2]. Since L is indecomposable, this group is {I,-I}; both give the SAME image lattice. Thus(2) is a unique classical output, although the isometry witness itself need not be unique. The new image is again a valid address: its index in L is p and its discriminant form is the same hyperbolic plane. Equivalently its primitive annihilator is isotropic modulo p. Verify these facts in the actual output coordinates.

The operation is a PARTIAL INVOLUTION. If B=tau(A), then U_A takes the two extensions of K_A to the two extensions of K_B. It takes E_A to L and consequently takes L to E_B. Its inverse gives the prescribed parity isometry E_B->L and takes K_B to K_A. Hence tau(B)=A.

The bounded per-address algorithm has quasipolynomial cost in N and polynomial cost in the original height, log p and the inverse-error logarithm. Fresh short frames in the unimodular extensions avoid a numerical-p frame bound. Every false trial is a paid bounded call; outputs are verified and a failure can only omit an existing witness. Amplification and compute/copy/uncompute give the unique address-or-undefined function with uniform vector error on arbitrary entangled address inputs. This is the usual unique-output cleanup, not postselection on isometry existence.

Extend tau by the identity on undefined addresses. Its ideal permutation is an involution. Two clean function evaluations and reversible register swaps implement this permutation with the sum of their uniform errors. A separate clean defined flag distinguishes an undefined self-loop from a genuine defined fixed point. Primal frame and coordinate heights have fixed polynomial dependence on the original written height.

## 3. Fixed points are exactly the extra-sign addresses

Write r_A for the number of ordinary orthogonal atoms of K_A. Then

    tau(A) is defined and tau(A)=A  if and only if r_A>1.  (3)

For the forward direction, a witness U_A preserving K_A is an ordinary isometry of K_A. Its physical parity congruence implies (U_A-I)K_A is contained in 2L intersect K_A=2K_A, since the index is odd. It is therefore a principal-two sign on K_A. It cannot be I or -I: either would preserve E_A rather than take E_A to the distinct lattice L. The Boolean atom description of Aut(K_A)[2] gives r_A>1.

Conversely, an extra principal-two sign h of K_A permutes its two integral unimodular extensions. If it preserved L, then h would belong to Aut(L)[2]={I,-I}, a contradiction. Consequently it exchanges L and E_A. Its restriction E_A->L is an allowed witness for(2), and its image of K_A is K_A. This proves(3).

Every atom of the proper sublattice K_A has determinant at least two. A determinant-one atom would be a unimodular summand of L and would contradict indecomposability. The atom determinants are positive integers whose product is p^2. Thus in the case(3), K_A has exactly TWO atoms, both of determinant p.

This also makes the scope of a "second embedding" precise. A compatible second extension E_A may map to L while sending K_A to a DIFFERENT address; that gives a two-cycle, not an extra sign of K_A. Extra signs are equivalent to the defined FIXED-IMAGE condition in(3).

If an atom has rank one, its generator z has q(z)=p. It is primitive in L: writing z=t z0 would imply t^2 divides the prime p. Conversely a primitive original word x of norm p gives

    K_[x]=Zx orthogonal-sum (L intersect x-perp),

so its address is a defined fixed point. A fixed point with two atoms of ranks greater than one need not yield a norm-p word. No further numerical-p decomposition call is needed: its verified witness h=U_A is a principal-two involution different from I and -I, so (I+h)/2 and (I-h)/2 are exactly the two atom projections. Acquire their actual images on K_A by HNF and retain rank-one images, checking their primitive original generators and norm p. Replacing h by -h only exchanges the two images. All false fixed points are explicitly checked. At the true first grade p, every occupied address is therefore among the fixed points, with this complete original-word readout at the same binary-height cost.

## 4. What the immediate walk statistic does and does not give

Every nontrivial component of tau is a two-cycle. The normalized positive sum of the two addresses in a two-cycle is a +1 eigenvector, just as a fixed address is. In particular the positive uniform state on all valid addresses is exactly invariant under the extended permutation, including its undefined self-loops. Ordinary phase estimation of this one involution on that state does not distinguish occupied fixed points from two-cycles or undefined points.

This is an exact calculation for this particular acquired walk, not an oracle lower bound. The defined flag and rank-one test are available, but preparing or measuring a state with favorable weight on their conjunction is a further operation. The underlying Gaussian/class states contain more data than this address permutation; no assertion here rules out using their actual cross-address correlations, other source-derived operations, or an extraction that does not measure an occupied address.

## 5. Dependencies and scope

The parity-only decoder and Aut(M)[2] atom-sign identity are proved in [bottom parity fibers and exact atom-sign normalization](BOTTOM_PARITY_FIBERS_AND_EXACT_ATOM_SIGN_NORMALIZATION.md), historical private review SHA256 c96359cd83f881f0ecdbfa698f493a8b40e27e30c8db5c8a4eb0a14151880e64, using the complete parity-glue source [parity-glue isometry and discriminant fiber acquisition](PARITY_GLUE_ISOMETRY_AND_DISCRIMINANT_FIBER_ACQUISITION.md), historical private review SHA256 25cb3dc90df475cb93771475e2686ea89997f0a60fddaee6438de1c365466184. Both complete bodies were independently FULL-read. Uniform unique-output cleanup and binary-height advice acquisition are in [coherent short-advice cleanup and binary-height neighbor costs](COHERENT_SHORT_ADVICE_CLEANUP_AND_BINARY_HEIGHT_NEIGHBOR_COSTS.md), historical private review SHA256 9d000c7c001aef8ab45d6158870986d854f4ecdabf45a772621d56c42f384e6c.

The new elementary statements are the explicit prime-neighbor pairing, unique address-valued partial involution, extra-sign fixed-point criterion and its rank-one filter. This note does not extend these claims to arbitrary composite modulus, supply a favorable initial address distribution, or assert unrestricted shortest-vector coverage.
