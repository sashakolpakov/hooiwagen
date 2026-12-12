# A small-index restriction for a hidden quaternary graph

Let $n=2m\ge8$ be dyadic, $R_n=\mathbb Z[X]/(X^n+1)$ and $Y=X^2$. The input is an integral Gram matrix and marked scalar action on a lattice isometric, with its action, to
$$
 L(f)=\tfrac12\{(u,v)\in R_n^2:v\equiv f u\bmod4\}
$$
with coefficient norm. We assume the graph is Type II, hence even unimodular. In the hidden coordinates $J$ multiplies both tracks by $X$. The graph always contains the vector $(0,2)$ of squared length four. The slope and tracks need not be supplied.

Write $f=a(Y)+X b(Y)$. Let $\pi_j=1-\zeta_{2j}$ for a degree-$j$ ring, and let $\nu_j(c)$ be its integral valuation at $\pi_j$, so $\nu_j(2)=j$. Modulo two, reduction gives the ring $\mathbb F_2[Z]/(1+Z)^j$ and the truncated valuation $\min(j,\nu_j(c))$. There are two sufficient promises for finding an original shortest vector.

| Condition on a hidden presentation | Cost parameter $s$ |
| --- | ---: |
| $b=2c\bmod 4$ | $s=\min(m,\nu_m(c))$ |
| $b\ne0\bmod 2$ | $s=2k$, where $k=m-\nu_m(b)$ |

**Theorem.** Given an upper bound $s_0$ for the relevant parameter, one can find an exact shortest vector in the supplied basis with bounded-error quantum bit complexity
$$
             2^{O(s_0)}\, n^{O(\log(2n))}\operatorname{poly}(\beta),
$$
where $\beta$ is input bit length. Either case therefore works for polylogarithmic $s_0$. There is no small-degree restriction on the other slope block $a\bmod2$. The promise may hold after independent signed root rotations of the two hidden tracks, since those rotations give an isometric marked presentation. This method can apply when the graph has only one class under all coordinate sign symmetries. [Hidden sign descent](HIDDEN_QUATERNARY_DECODING.md)

## The first intersection and fixed lattice

Work in numerator coordinates in this proof. The half-field involution $\tau$ sends $X$ to $-X$ and acts on both tracks. Two graph congruences, at $f$ and $\tau f$, differ by $2Xb\,u$. Consequently
$$
  L(f)\cap\tau L(f)
     = \tfrac12\{(u,v):v\equiv f u\bmod4,\quad b u\equiv0\bmod2\}.
$$
When $b\ne0\bmod2$, $\nu_n(b)=2\nu_m(b)$ and the second condition is $u\in\pi_n^{2k}R_n$. Since the first projection of the graph ranges over all $R_n$, this intersection has cyclic $R_n$-quotient $R_n/\pi_n^{2k}$, of order $2^{2k}$. Every $\tau$-stable sublattice of the original graph is contained in this intersection, so this first-step index is sharp for the given involution.

When $b$ is even, the original graph itself is $\tau$-stable. In either case the true positive eigenspace intersection consists of pairs with $u,v\in R_m$, satisfying
$$
                 v\equiv a u\bmod4,\qquad b u\equiv0\bmod4 .
$$
In the second case restricting first to $L(f)\cap\tau L(f)$ adds no further condition, since every fixed vector of $L(f)$ already belongs to the intersection. At odd primes the restriction on $u$ is empty. At two, if $b$ is nonzero mod two, the condition is $\nu_m(u)\ge 2m-\nu_m(b)=m+k$, hence $u\in2R_m$.

If $b=2c\bmod4$, the condition is $u\in A=\pi_m^{m-s}R_m$. Its image under the first projection is exactly $A$, since $v=au$ is allowed. Imposing $u\in2R_m$ costs
$$
            A/2R_m \simeq R_m/\pi_m^s
$$
as a module. This is the one small-index restriction in the first case. At $s=0$ it is the full fixed lattice.

## All subsequent folds

At this point the hidden numerator model has even first coordinate $u$ and $v\equiv a u\bmod4$, so $v$ is even as well. The lattice is physically integral in the hidden coefficient coordinates. Its first-coordinate ideal is $\pi_m^{m+k}R_m$ in the nonzero case, and $2R_m$ in the even case. Both are preserved by the next half-field sign involution. That involution changes $a$ by an element of $2R_m$; multiplying by an even $u$ kills the change modulo four. Thus it preserves the entire lattice.

Here are the details needed to iterate that observation. Suppose in degree $j$ the inherited numerator model has $u\in A_j$, a power of the unique ideal above two, with $A_j\subseteq2R_j$, and $v\equiv a_j u\bmod4$. Write $a_j=a_0(Z)+X' a_1(Z)$ with $Z=(X')^2$. In the positive fixed lattice the first coordinate belongs to
$$
        (A_j\cap R_{j/2})\ \cap\ \{u\in R_{j/2}:a_1u\in4R_{j/2}\}.
$$
Both conditions are powers of the prime above two, allowing the full ring for a vacuous condition. Their intersection lies in $2R_{j/2}$ because $2R_j\cap R_{j/2}=2R_{j/2}$. The new slope is $a_0$. This proves the same invariant at every half-step. The vector $(0,2)$ survives every positive eigenspace and the small-index restriction. When degree is one the ambient integer dimension is two.

## Recovering the successful branch without its coordinates

1. Run the all-reflecting-vectors algorithm on the original lattice, retaining every verified norm-two root. If such a vector is returned it is shortest by evenness. Completeness, including the empty-shell case, holds with the requested high probability. [Global norm-two detection](REFLECTIVE_VECTORS.md)
2. Try both placements of a single cyclic restriction, before the first half-fold and immediately after it. For each $0\le e\le s_0$ enumerate the kernels of surjections from the current $R_j$-lattice $M$ to $R_j/\pi_j^e$. Locally $M$ is free of rank two over the dyadic discrete valuation ring, so there are at most $2^{2e}$ homomorphisms. From the given integer matrices compute this group by linear congruences imposing commutation with the marked scalar on the images of an additive basis. Smith normal form gives generators and direct enumeration of the solution group. Surjectivity and each kernel are checked by integer linear algebra. This avoids enumerating all maps on the ambient free abelian group.
3. At each half-fold enumerate the complete scalar-intertwining isometry list for $(M,G,J_j)$ and $(M,G,-J_j)$; retain the maps $T$ with $T^2=1$. Intersect with the rational $+1$ eigenspace by an integer kernel and use scalar $J_j^2$ there. At $j\ge2$, $J_j$ exchanges the two eigenspaces, so their new ring ranks stay two. The marked-isometry list includes the true hidden half-sign on the successful branch. Keep all branches until a vector of squared length at most four has been found by an exact constant-dimensional search and verified in the original Gram. The preceding construction guarantees one. If step 1 reported no root, a verified vector of norm four is shortest when that list was complete.

The scalar-linear automorphism group has size $(2n)^{O(1)}$ at ring rank two, and each nonempty intertwiners list is one coset. There are $\log_2 n$ levels and at most one cyclic restriction on a branch, giving the stated node bound. Basis updates use integer kernels, projective module rank and rational matrix arithmetic; re-encoding at each level costs a factor polynomial in dimension on bit lengths by the minor bounds, hence at most $n^{O(\log(2n))}$ in all. Amplify the probability of complete isometry lists by a union bound on the node budget. [Galactic, Theorem 31.5](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L344) · [Group sizes and small-index search](BLIND_SMALL_GLUE_FRAMES.md)

## Connected examples and the limit of a sparse word

For any Type II base slope $a_*(Y)$ in degree $m$, its binary residue is a unit. Given any $U\in R_n$ invertible mod four, twisting $a_*$ by $U/\bar U\bmod4$ preserves both Type II tests. The norm product mod four is unchanged. To see invariance of the squared coefficient norm modulo eight, set $z=\bar U^{-1}a_*\bmod4$. For integral lifts, $q(Uz)=q(\bar U z)$ by the embedding norm identity; changing any coefficient by four preserves its square modulo eight.

* An even-block example with $s=1$ is $f=a_*(Y)+2X c(Y)$ where $c/a_*\equiv1+Y^{-1}\bmod2$. The cross term in $f\bar f$ vanishes modulo four because $c/a_*=Y^{-1}\overline{c/a_*}$ modulo two. The contribution of $2Xc$ to $q(f)$ is $4q(c)$, zero modulo eight because $c(1)=0\bmod2$. Thus the smaller graph can have an arbitrary Type II slope.
* For a connected binary support with $k=1$, take $U=1+X(1+Y)^{m-2}$. Its tail $T$ and the conjugate tail span binary elements in $(1+Y)^{m-2}$, whose square vanishes for $m\ge4$. In characteristic two the twist reduces to $1+T+\bar T=1+X(1+Y)^{m-1}$. Since $(1+Y)^{m-1}=1+Y+\cdots+Y^{m-1}$, the resulting binary slope has the binary even support of $a_*$ together with **all** odd slots. The odd multiplier has rank one and the first intersection index is four. The differences of supported exponents generate $\mathbb Z/n\mathbb Z$ because there is an even and an odd exponent. For a systematic graph with orthogonal binary circulant $F$, preserving masks satisfy $D_tF=FD_s$ on the two tracks; hence they are constant on components of the bipartite support graph. The graph here is connected.
* A sufficient binary word test is an input-output pair $(u(Y),v(Y))$ with $u\ne0\bmod2$. Its two even supports force $b u=0\bmod2$, giving $k\le\nu_m(u)$ in the nonzero case. In particular $u=1+Y^h$ with odd $h$ gives $k\le1$, and a polynomial $u$ of ordinary degree at most $t$ gives $k\le t$. If $b$ vanishes mod two, the separate even-block parameter depends on the next quaternary bit.
* Sparse support by itself gives no such first-step bound. Extend $1+Z-Z^2+2Z^3$ with $Z=X^{n/4}$ and twist by $U=1+X(1+X^m)$ for $m\ge8$. The binary twist is $1+(X+X^{-1})(1+X^m)$. The resulting binary word $(1,f)$ has weight at most 16. Its odd multiplier, up to a binary unit, is $(1+Y^{-1})(1+Y^{m/2})$ and therefore has valuation $1+m/2$. The exact cost of the canonical first intersection is $2^{m-2}$. This lower bound concerns that hidden coordinate involution and leaves other descent symmetries possible.

The [finite degree-16 replay](../code/experiments/hidden_quaternary_low_index.py) checks both Type II tests, the index by a binary shift-image calculation, and the restricted first-coordinate set by exhausting all $4^8$ residues of the smaller ring for each example.

| Example | Binary slope weight | Support stride | First intersection index | Fixed first residues | Even fixed first residues |
| --- | ---: | ---: | ---: | ---: | ---: |
| Even block | 3 | 4 | 1 | 512 | 256 |
| Connected, $k=1$ | 11 | 1 | 4 | 128 | 128 |
| Sparse, $k=3$ | 7 | 1 | 64 | 32 | 32 |
