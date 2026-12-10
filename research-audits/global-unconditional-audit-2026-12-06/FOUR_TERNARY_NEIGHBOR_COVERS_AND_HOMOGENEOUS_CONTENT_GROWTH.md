# Four ternary neighbors retain every original word

Analytical composition, 10 December 2026. The neighbor construction and its full-cell counting contract are inherited from the two pinned ternary sources below. The additional calculation is an input-derived four-way cover, exact progress and height bounds for its retained original sources, and a reversible word-routing interface. These establish retention without a supplied shortest word. They do not prepare a minimum state or evaluate the newly restricted theta series. No mathematical programs, tests, numerical fixtures or publication edits are used.

## 1. A constant-size physical cover

Let L be a positive integral unimodular lattice of ordinary dimension D divisible by8, in the ordinary genus of Z^D. The original integral basis and Gram G are written, with entry bit height beta. All lattices below inhabit the same rational physical space with the SAME positive pairing B and q(x)=B(x,x). The original cyclotomic mark, if any, need not act on the new ordinary neighbors; original coordinates and membership are always retained.

For any such unimodular T, the quadratic space V=T/3T is split of dimension D: its determinant is a square and D/2 is even. Finite-field diagonalization acquires a maximal totally isotropic subspace U of dimension D/2. Choose a two-dimensional plane H in U. It has exactly FOUR projective lines l. For each l, the source's corrected lift h_l in T satisfies q(h_l)=0 mod9, and the actual neighbor is

    M_l={x in T:B(x,h_l)=0 mod3},
    T_l=M_l+Z(h_l/3),
    T intersect T_l=M_l,       [T:M_l]=[T_l:M_l]=3.       (1)

The correction uses a dual partner modulo three and one scalar correction modulo three. Thus all bases in (1) are acquired by finite-field and rational HNF arithmetic, not by finding a short word. Each T_l remains integral unimodular in the original ordinary genus and physical metric.

Every linear functional on H has a kernel line. Apply this to B(x,.)|H. It follows that

    T = union_(l in P(H)) M_l.                            (2)

The cover includes zero and every nonzero word at its exact original grade. A word whose restriction to H is nonzero belongs to exactly one member; a word annihilating H belongs to all four. Consequently the cover is NOT a disjoint count identity: its theta series satisfy sum_l Theta_(M_l)=Theta_T+3 Theta_(T intersect H^perp mod3). No XOR or addition of the four shell counts is silently substituted for the original count.

## 2. Exact retained sources and forced index progress

Start T_empty=L. A node p at depth j carries the current ordinary lattice T_p and the ACTUAL retained original lattice

    Lambda_p=L intersect T_(p|1) intersect ... intersect T_p.

For the four children, put Lambda_(p,l)=Lambda_p intersect M_l=Lambda_p intersect T_(p,l). Equation (2) gives union_l Lambda_(p,l)=Lambda_p. Thus the leaves at EVERY finite depth cover all original words. Each original minimum belongs to at least one leaf, and the least nonzero norm across the original leaf lattices equals mu(L). No foreign T_p-word is accepted as an original word.

Each step imposes at most one nonzero linear congruence on Lambda_p. Therefore, for an integer e_p with 0<=e_p<=j,

    [L:Lambda_p]=[T_p:Lambda_p]=3^e_p.                    (3)

Both ambient lattices have covolume one, which explains the second equality. All intersections are integral lattice intersections, without rational saturation.

One can force e_p=j on EVERY path through any depth d<=D/2-1. Inductively suppose [T_p:Lambda_p]=3^j. Let W be the image of Lambda_p in V=T_p/3T_p. The quotient V/W is a quotient of T_p/Lambda_p, so codim(W)<=j. In the maximal isotropic U, dim(U intersect W^perp)<=j. If j<=D/2-2, choose a two-plane H inside a linear complement of U intersect W^perp in U. Then H intersect W^perp=0. Every nonzero line l of H induces a nonzero functional on W; hence each of its four child intersections has index EXACTLY three in Lambda_p. This choice is polynomial-time finite-field linear algebra. It gives a four^d portfolio with leaf index exactly 3^d, still covering every original word at its original grade.

## 3. All basis heights and the reversible route are paid

The neighbor inclusions imply 3T_p subset T_parent and 3T_parent subset T_p. At depth j,

    3^j L subset T_p subset 3^(-j)L.

Normalize 3^j T_p by integral HNF in the ORIGINAL L coordinates at each node. Its index in L is 3^(jD), so the HNF entries have O(jD) bits. Dividing by 3^j gives a written basis of T_p of the same polynomial height. Its Gram has beta+O(jD+log D) bits. The HNF of Lambda_p has O(j) bits, since its index is at most 3^j. Exact intersection, reduction modulo three, corrected lifting and the next HNF are polynomial in D,j,beta with a fixed exponent of beta. Larger auxiliary arithmetic representations are not passed recursively as the next input. Thus the full depth-d tree and all its original membership quotients are acquired within

    4^d poly(D,d,beta),
    |T_p/Lambda_p| <= 3^d.                               (4)

This is quasipolynomial for d=O(log^2 D). It is an arithmetic representation bound; it does not enumerate a shell or supply a theta evaluator on Lambda_p.

A compact coherent route is also exact. Given a bounded written original-word register |x>, compute B(x,.)|H in the current T_p basis and choose deterministically its kernel line; use the first line if the functional is zero. Record this choice and update the actual lattice data. By induction x belongs to each chosen T_p and Lambda_p. Reversible arithmetic implements

    |x>|0> -> |x>|p(x)>,

preserving x and its physical q exactly, without a projection, guessed root or success factor. The path has 2d bits. A uniform implementation computes the node data along this path in polynomial time per level in D,d,beta and the original word-register width; alternatively one can use the completely acquired tree (4). Work can be uncomputed while retaining x and the path. No initial state containing an unknown minimum is supplied by this construction. The address leaves the full-rank original source Lambda_p with additional finite residue conditions, and is not an original-word reader.

## 4. Exact homogeneous content and the cost of increasing it

Let c_p be the positive bilinear content of the Gram of Lambda_p in the ORIGINAL physical metric. Since L is integral unimodular, that Gram is integral and

    det Gram(Lambda_p)=3^(2e_p),
    c_p^D divides 3^(2e_p),
    c_p=3^a for some integer a>=0,
    c_p <= 3^(2e_p/D) <= 3^(2d/D).                       (5)

In particular c_p=1 whenever 2e_p<D. The forced-progress construction of Section2 therefore has content EXACTLY ONE at every leaf throughout its entire guaranteed range d<=D/2-1. The same conclusion holds for every tree of this type of depth d<D/2, whether or not every index step is strict. The primitive-content metric Gram/c_p is exactly the one used by the ordinary origin radius-one integral-dual reader; here this primitive scaling has not enlarged the physical radius.

For this particular reader to cover an original grade mu, a necessary condition is mu<=c_p. If mu>1, (5) requires

    d >= (D/2) log_3(mu).                                (6)

At growing mu of order D this is Omega(D log D). Explicitly expanding the full four-way tree to such a depth costs 4^d=exp(Omega(D log D)); a depth O(log^2 D) has content one for all sufficiently large D. These statements do not exclude compressed processing of the tree, smarter pruning, an affine center, a different metric with its actual arithmetic, or a reference restricted by the cap. They say that the given homogeneous physical sources and their origin content do not acquire a larger radius merely by storing the neighbor choices coherently. Exact retention and compact routing already hold; they are not the missing operation.

## 5. The precise next counting interface and the marked-chain control

The original-membership register at a leaf is the acquired quotient T_p/Lambda_p of size at most3^d. A ternary-affine count on T_p can directly impose this membership only when 3T_p subset Lambda_p: only then is Lambda_p the full inverse image of a subspace of T_p/3T_p. If this inclusion fails, its extra Smith digits are genuine higher-power conditions. Appending their readily computed register does not by itself evaluate its zero-address theta component. Even when the inclusion holds, 3T_p subset L and duality imply 9L subset 3T_p. Thus every complete counted cell already contained in the original L is a union of original modulo-nine classes. This is the exact scope of the two-digit limit, not a restriction on all conceivable joint circuits.

There is also an exact level bound with ALL previous membership restrictions retained. At depth d>=1, intersect a full ternary cell of T_d with Lambda_p. If it is nonempty, acquire a representative c by HNF; its source is c+A with A=Lambda_p intersect 3T_d. Ordinary duality gives

    A# = sum_(i=0)^d T_i + (1/3)T_d.

For i<=j, 3^(j-i)B(T_i,T_j) is integral. In the displayed dual sum, unscaled mixed terms therefore have denominators at most3^d, the scaled self-term has denominator9, and its mixed term with T_i has denominator at most3^(d-i+1). Consequently 3^(d+1)q(A#) is integral. The doubled even lattice has level dividing 4*3^(d+1). Moreover 3c is in A and q(c) is integral. Its theta has the same order-at-most-three isotropic-address scalar contract as in the source, at this higher level. The determinant is square, since A has integral index in the unimodular L and D is even. This extends the separate retained-membership audit's level calculation from one final intersection to the entire path.

The numerical level is quasipolynomial at d=O(log^2 D), but the existing level-eighteen coefficient formula does not evaluate the new input-dependent series at these higher levels. The precise missing operation is a paid coefficient on this actual affine source at the SAME physical grade. No modular nilpotence assertion is converted into a complex spectral-gap claim. The present tree supplies a minimum-retaining portfolio, compact routing, exact membership quotients and a bounded level; it does not supply those coefficients or a new ordinary radius-one gate.

For comparison, on a canonical dyadic ideal of degree n>=8, the source's marked same-direction chain T_j=(b/bar b)^j I with b bar b=3 has I intersect T_j=b^j I. Every retained original word has grade divisible by3^j and minimum 3^j mu(I). Consequently it loses ALL original minima at its first step; its original intersections are empty at grade4n for j>=1, and at grade12n for j>=2. Offsets outside T_j would change the quoted full-point source. The four-neighbor cover avoids this specific retention failure without asserting that its leaves pass a formation or decoding gate.

## 6. Pinned sources and exact scope

The two external notes were copied before their entire saved bodies were read: [the exchange source](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/EXCHANGING_TERNARY_DIGITS_AT_THE_SAME_PHYSICAL_GRADE.md), reviewed in its historical private snapshot, SHA256 `dbd27ab83be1e41b06764fd99f14c26d616431b66770088f9f6a89262bdb7153`, and [the affine-ternary source](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/AFFINE_TERNARY_SECTIONS_IN_THE_STANDARD_GENUS.md), SHA256 `0f6a05a2b94f1dee32d4b1d95f7f530ce24a240b5fc6fc888f1d919d3e15d92a`. The corrected neighbor and complete-cell limit are credited directly to them. This note does not import their modular-primary proof as a new certification, and does not use or replay their numerical/Sturm-prefix examples.

The separate [TERNARY_EXCHANGES_AND_RETAINED_ORIGINAL_MEMBERSHIP.md](TERNARY_EXCHANGES_AND_RETAINED_ORIGINAL_MEMBERSHIP.md), SHA256 `37767b44570add7aacd79e41c46b6e5466348542a24fcc4ea187de196e5b3963`, was freshly read in full for the exact intersection/Smith/level and marked-chain statements. Root proposed the four-line cover, homogeneous content price and coherent routing; the independent proof auditor checked the forced-progress and height argument. No claim of a new all-input exact-SVP algorithm, acquired original minimum, or guaranteed passing coefficient follows.

Source-version scope: the linked immutable `4aa110a3fd5f47e92982d80298e7b32ddbde0e0f` exchange source preserves the historical operative text reviewed above. Its later inserted or appended material is not imported or newly certified by this note.

Reviewed private precursor: SHA256 `592b3a78deff5df26047ae61132e832f842792445f0fae4beca99d25e5f8720a`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
