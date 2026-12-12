# The actual central discriminant code and its middle theta coefficient

Analytical note, 10 December 2026. This answers a concrete part of the forward middle-bit question using the ACTUAL canonical lattice. Its marked discriminant form, all quadratic Gauss sums and its mark-stable unimodular overlattices are acquired explicitly. They are independent of the canonical ideal. An exact polarization formula describes the remaining input-dependent count. This does not assert that the middle bit varies among actual ideals, nor that another arithmetic constraint cannot force it. No mathematical execution or publication mutation is used.

## 1. The actual central finite quadratic space

Let n>=16 be a power of two, R=Z[zeta_(2n)], pi=1-zeta, and I bar(I)=R. Keep the ORIGINAL metric q(x)=Tr(x bar(x))/n and its bilinear pairing. Put

    t=n/4,  d=n/16,  a=1-zeta^t,  M=pi^t I=a I.

The equality of ideals follows from (a)=pi^t R: a has absolute norm 2^t and dyadic valuation t. The already checked central lattice is even, of determinant 2^(2t), and M^#=bar(a)^(-1)I. Its dual has integral squared grades: (1+i)M^#=M and multiplication by1+i doubles squared grade. Thus

    D=M^#/M,    Q(v+M)=q(v) modulo2,
    beta(v+M,w+M)=2<v,w> modulo2                         (1)

are a well-defined nonsingular quadratic space over F_2. Well-definedness uses evenness of M and its integral pairing with M^#. If beta(v,D)=0, then v pairs integrally with M^#, so v belongs to M; this proves nonsingularity. Multiplication by bar(a) identifies the underlying marked group with I/(a bar(a))I. Since I_2=R_2 and (a bar(a))=pi^(2t)R, this gives

    (D,J) = (F_2[u]/u^(2t), multiplication by 1+u).      (2)

Here J is multiplication by zeta. In particular J has a single Jordan block of size 2t. This is an actual quotient, not a saturation. The quadratic refinement is also independent of I: both M_2 and the original local pairing equal those for pi^t R, and the global discriminant is entirely 2-primary. Passing to the dyadic completion therefore identifies the complete finite quadratic module, including J and Q.

There is a simple explicit form. On the FREE source, group power-basis positions modulo t. These are t mutually orthogonal four-dimensional blocks. In each block, multiplication by a=1-zeta^t is multiplication by 1-Z on Z[Z]/(Z^4+1). Its image has index two and has even coefficient sum, hence is precisely D_4={z in Z^4:sum z_i even}. Consequently the unmarked quadratic space (1) is the orthogonal sum of t copies of the discriminant form of D_4. In one copy all three nonzero classes have squared grade one modulo two (vector and the two half-integral classes), so this two-dimensional quadratic space is anisotropic.

## 2. Gauss sums and the invariant overlattice are fully priced

The preceding description gives exact formulas without enumerating 2^(2t) classes:

    sum_(v in D) (-1)^Q(v) = (-2)^t = 2^t,
    sum_(v in D) (-1)^[Q(v)+beta(v,b)] = (-1)^Q(b) 2^t, (3)
    #Q^(-1)(0)=2^(2t-1)+2^(t-1),
    #Q^(-1)(1)=2^(2t-1)-2^(t-1).

The second equality is the change of variable v to v+b. Here t is even. All additive characters arise from beta(v,b), by nonsingularity. An actual class b is represented using ordinary Gram inversion and integer normal forms, and Q(b) is exact rational arithmetic modulo two. These computations have polynomial cost in n and the original written height; the displayed integers have O(n) bits. Thus an unnamed or exponentially large Gauss-sum table is not the issue for this particular finite module.

An integral unimodular overlattice of M corresponds to a beta-isotropic subspace H of dimension t. It is J-stable precisely when H is stable under J. In the cyclic module (2), every J-stable subspace is an ideal of F_2[u]/u^(2t): stability under J gives stability under u and all its polynomials. There is exactly one such subspace of dimension t, namely u^t D. The actual I/M has that dimension, is J-stable and is beta-isotropic because I is integral. Therefore the UNIQUE J-stable integral unimodular overlattice is I itself.

It is odd. Indeed I_2=R_2, and density supplies a global vector of I whose dyadic localization is 1 modulo2R_2; its squared grade is odd. Hence Q restricted to I/M is a nonzero linear form, rather than the zero form. There is no J-stable EVEN unimodular overlattice of M. Dropping mark stability permits other isotropic subspaces, but their construction does not supply their theta coefficients. This is a precise closure statement for the actual code, not a claim about every neighbor method.

## 3. An exact polarization dependency for the middle bit

Use the existing integral level-two expansion with a different symbol a_0=n/8:

    Theta_M = sum_(j=0)^a_0 A_j F^(a_0-j) B_mod^j,
    C_mid=A_d/(2n),      d=a_0/2=n/16.

B_mod denotes the weight-four modular form, not an energy cap. At squared grade g_*=n/8=2d, the normalized orbit bit is 1+C_mid modulo two. This is the retained Fricke calculation, not a new assertion of a value for C_mid.

Define the original integral quadratic polarization p(x)=<x,J^t x>. It is integer-valued on I. The self-adjoint operator H=J^t+J^(-t) satisfies H^2=2 Id, and p(x)=<x,Hx>/2. Thus |p(x)|<=q(x)/sqrt2. Direct expansion of the written multiplier gives

    q(a x)=2[q(x)-p(x)].                                (4)

For integers u,v let N_I(u,v) count the actual words x in I with q(x)=u and p(x)=v. These sets are J-stable, so their positive-grade counts are divisible by2n. Equation (4) and the preceding inequality give the exact finite dependency

    C_mid = 1 + sum_(u=1)^(4d) N_I(u,u-d)/(2n) modulo2. (5)

Indeed q(ax)=2d precisely when p(x)=q(x)-d. Any such x obeys q(x)<=d/(1-1/sqrt2)<4d, so the displayed O(n) range contains every possible term. Multiplication by a is a bijection I to M and commutes with J, so no orbit factor is lost. Both q and p are written using the original Gram and mark, with polynomial original-bit height. Formula (5) requires the actual two-quadratic profile counts; the finite discriminant Gauss sums (3) do not compute them.

In the free case the separate explicit-shell calculation and the prescribed-parent parity give C_mid=0: every grade-n/8 word in pi^(t-1)R actually lies in pi^t R, and the parent has odd orbit count. This is a positive actual-input value. Nothing above proves that another canonical ideal has a different central bit or that zero is not universal.

## 4. Existing forward classes and the exact remaining scope

The freshly FULL-read source EXACT_THETA_COUNTS_IN_A_NAMED_DYADIC_COSET already supplies a concrete exact forward algorithm. For A=I intersect R and M_0=[I:A]=[R:A], it combines an O(n)-operation repeated-root binary fold with a group-ring energy dynamic program, costing polynomial(n,M_0,B,beta,log(2+b)) for a named depth-b address and numerical energy cap B. Set address zero, b=t, B=n/8. Its integer count N at that grade directly gives C_mid=1+N/(2n) modulo2; it is enough to keep N modulo4n. The source also prices a measured packet-boundary alternative. These are existing arithmetic evaluators on their stated input classes, with no Gaussian normalization or statistical error.

The full numerical index and packet boundary sizes remain charged. Neither the root action nor the description (2) bounds those quantities quasipolynomially on all canonical inputs. The same source proves an ACTUAL distinction between free and high-minimum ideals for a fixed portfolio of deeper valuation-layer queries by telescoping, but does not identify the central member of that portfolio as differing. This note therefore neither replaces that result with a formal modular counterexample nor upgrades it to actual variation of C_mid.

The exact residue form, its Gauss sums and its sole marked unimodular closure are now explicit. A general central-bit formula still needs a further actual-lattice constraint or a priced evaluator of the remaining physical coefficients, for example the profiles in (5). This is the status of these particular mechanisms, not a generic lower bound for arithmetic or quantum methods.

Source pins and review scope: the [prescribed-shell source](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md) at SHA256 2d76c7d1097ffd00372ab8a8b7229c65465b097efea9cbc6765095533bce3876 has a retained fresh FULL analytical review, with operative modular primary contracts checked and numerical fixtures excluded. The [named-coset source](https://github.com/sashakolpakov/hooiwagen/blob/4aa110a3fd5f47e92982d80298e7b32ddbde0e0f/research-audits/dyadic-single-row/EXACT_THETA_COUNTS_IN_A_NAMED_DYADIC_COSET.md), reviewed in its historical private snapshot at SHA256 f26edb5a1af7b7eefe77d485730ce62e160ddf3c1646cb3e6b2347fb2f344589 was freshly read in full; the repeated-root/index algorithm and telescoping clauses used here were checked directly, while its separate cited modular-kernel literature is not newly certified here. The [free-shell control](PRESCRIBED_DYADIC_SHELL_AND_FREE_SOURCE_VALUE_MODULE_GAIN.md), reviewed in its private precursor at SHA256 3d6ead16c1edfcf237e332e25aa7d550d92e6182ed2a29aaa8c1b5f6d8db6c97 has a retained FULL independent review. No numerical fixtures or programs are evidence for this note.

Source-version scope: the linked immutable `4aa110a3fd5f47e92982d80298e7b32ddbde0e0f` named-coset source preserves the historical operative text reviewed above. Its later inserted or appended material is not imported or newly certified by this note.

Reviewed private precursor: SHA256 `202e475817efbc46ab313899cc5f89cfe3302cd8594ab178d4c64a91245bd6f7`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
