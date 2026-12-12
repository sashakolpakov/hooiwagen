# Choosing a cycle window from Galois products

Let $n\ge8$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, and $P=(p,\zeta-\omega)$ for an odd split prime with $\omega$ of order $2n$. Write $q(f)$ for squared coefficient length. The following constructions concern this native input and use its actual prime. An energy bound $B$ is numerical. On the hard family $B=O(n)$.

## A product window guaranteed to contain a minimum

Put $m=n/2$ and $\sigma(\zeta)=\zeta^5$. For odd $u\bmod m$ let $\gamma=\sigma^u$ and $z=f\gamma f$. A nonzero product determines a four-dimensional rational space containing $f$. Solve
$$
                         z\,\gamma^2 x=(\gamma z)x .
$$
The ratio of any two nonzero solutions is fixed by $\gamma^2$, whose fixed field is $E=\mathbb Q(\zeta_8)$. The true word is a solution. Integral lattice intersection restricts the space to the original prime ideal.

The input energy cap gives the following bound on at least one product.
$$
                 \min_{u\ {\rm odd}} q(f\sigma^u f)\le q(f)^2.
$$
Indeed let $a_j=|\sigma^j f|^2$ in a chosen complex embedding, with indices modulo $m$. These represent the conjugate pairs. Parseval gives $q(f)=m^{-1}\sum a_j$, and the product energy is $m^{-1}\sum a_ja_{j+u}$. Averaging over all odd $u$ gives the product of the even-index and odd-index means. Their arithmetic mean is $q(f)$. The shifts $u,-u$ give equal costs, so one member of each inverse pair suffices.

Consequently, searching nonzero product candidates through $B^2$ at each generator and verifying the four-dimensional lifts gives an exact decision through $B$. For every $z=f\gamma f$, its two prescribed prime evaluations vanish and the sums of its coefficients at indices $1\bmod4$ and $3\bmod4$ are separately even. For the latter assertion write $f=a+\zeta b$ over $\mathbb Z[\eta]$, $\eta=\zeta^2$. Modulo $1+\eta^2$ this ring maps to $\mathbb F_2[\eta]/(1+\eta^2)$, $\gamma$ acts trivially, and $\zeta^{5^u-1}=1$ there. The odd component of the product divided by $\zeta$ therefore vanishes. The implementation joins two physical coefficient halves on both prime residues and both parity checks.

This guaranteed window can still be expensive. If $p<2^{1+n/4}$ and $B\ge c n$ for fixed $c>0$, partition the $3^{n/2}$ ternary words on the first half by their two residues and two parities. The largest class has at least $3^{n/2}/(4p^2)$ elements. Subtract one of its members from all the others. These are distinct additive candidates of energy at most $2n\le B^2$ for large $n$. Thus even a method that materializes only the additive matches has exponentially many objects before the nonlinear check. This calculation does not bound the cost of an implicit contraction.

## Four coordinates from the first nonzero prime digits

Use the two cycles of split evaluations, starting at $\omega$ and $\omega^{-1}$. A root always means its Hensel lift when taking a valuation. On a cycle write $v_i=v_p(z_i)$ and $c_i=p^{-v_i}z_i\bmod p$. They are defined for every nonzero field element, including fractions. The needed precision is polynomial in its written bit length, by bounding the norm of the numerator and denominator.

For a genuine product put $s_i=v_p(f_i)$, $u_i=p^{-s_i}f_i\bmod p$. Then
$$
         s_{i+2}-s_i=v_{i+1}-v_i,\qquad
         u_{i+2}/u_i=c_{i+1}/c_i .
$$
Both recurrences must close on each parity of each cycle. In particular the alternating unit products must agree even when several ordinary residues are zero. Sum the differences and multiply the ratios starting at one site of each parity. On that parity retain the resulting unit values only at sites minimizing the cumulative valuation. Their common unknown scalar gives all ordinary values of $f$ there. A scalar of zero permits an entire parity to vanish. This puts the vector of physical coefficients, by inverse Fourier transform, in a known four-dimensional space over $\mathbb F_p$.

If $p>2\lfloor\sqrt B\rfloor$, select four physical pivot coordinates, enumerate their bounded integer values, reconstruct all other coefficients modulo $p$, center, and check the original word. For an exact product query also check $f\gamma f=z$. For a proposed local profile one can directly accept any verified short word in $P$. Smaller $p$ permits the direct syndrome DP in polynomial time in the numerical bound. [Syndrome DP](NATIVE_TARGET_SELECTION.md)

## Contracting all paths in an input-generated product family

Use a layered directed acyclic graph whose edges carry explicit nonzero field elements. A path represents their product and can include reciprocal factors. The coordinate $c_{i+1}/c_i$ of the path is the product of the corresponding edge coordinates, and $v_{i+1}-v_i$ is their sum. The two unit-cycle defects, given by the even/odd unit-product quotients, also multiply. The prime, graph, seed and edge factors determine all transition maps.

One finite-field contraction stores actual paths giving a basis of terminal feature vectors. For example, use the constant, the $n$ neighboring unit ratios and the two defects. Each edge acts diagonally. At each vertex transform the incoming bases and discard linear dependencies, retaining paths for the selected vectors. This computes the span over *all* paths by induction. The operation needs at most $n+3$ stored representatives per vertex regardless of the number of combinations. For varying valuations one can append the valuation differences and a constant with additive updates. Reducing those differences modulo $p$ is sufficient for feature pruning when the final readout uses the actual retained paths and their exact valuations.

More generally all monomials through total degree $h$ are closed under these affine updates. If a polynomial of degree at most $h$ vanishes on every unsuccessful terminal signature but is nonzero on a successful one, every actual terminal basis contains at least one successful path. The polynomial itself need not be given. This is a sufficient condition on the path family. Absent such a condition, physically checking representatives certifies each returned word but can miss another eligible line.

A stronger check uses no saved path as a candidate. Take one orbit of $\gamma^2$ and form the **cumulative unit ratios** described above, starting with one on this orbit. These whole vectors also multiply coordinatewise on edges. Propagate their linear spans under the edge maps. All intermediate dimensions are at most $n/4$, so the computation of the terminal residue space has polynomial cost. An arbitrarily large family, with independent choices at every layer, can have a small final rank $r$. More generally a residue space generated by directly multiplying proposed one-block values is usable with the same argument.

This span can also be computed for **unrestricted signed exponents**. Let $a_i$ be the initial nonzero reading at site $i$ and $b_{ji}$ the nonzero multiplier there for generator $j$. Group sites by identical tuples $(b_{1i},\ldots,b_{ki})$. The exact span of $(a_i\prod_j b_{ji}^{e_j})_i$ over all integer exponent vectors is generated by the restriction of $a$ to each class. For a constructive proof, the span of the constant function on these tuples under multiplication by their coordinate functions contains a class indicator. For each other tuple choose one coordinate in which it differs, subtract its value there, multiply the resulting factors, and normalize at the desired tuple. This proves the claim over the actual prime field. The number of distinct products or the orders of the generators never enter this calculation.

For a true word, exclude its sites of positive valuation on the orbit before requiring agreement with this space. There are at most
$$
 t=\left\lfloor\log_p B^{n/2}\right\rfloor
$$
such sites over the entire field by the nonzero integer norm bound. One can try every erased subset of size at most $t$, setting those rows to zero in the computed space. This costs $n^{O(t+1)}$, quasipolynomial on $p\ge2^{n/4}$. If a lowest-valuation mask is known from the input it can be used directly. Coverage only requires the true evaluation vector to belong to this terminal space after erasure. It can lie outside the projective profile of **every individual path**.

## Pricing one terminal residue space in the original coefficients

Set $\xi=\zeta^{n/4}$ and $l=n/4$. Write $f=\sum_{j<l}\zeta^j F_j$ with $F_j\in\mathbb Z[\xi]$. The selected $l$ roots share their value $\nu=\rho^l$ of $\xi$ and exhaust the roots of $X^l-\nu$. Thus
$$
            F_j(\nu)=l^{-1}\sum_{\rho^l=\nu}f(\rho)\rho^{-j}\pmod p .
$$
This formula uses the roots as a set and works in any cycle order. Also $\sum_j q_E(F_j)=q(f)$.

Apply the displayed inverse transform to the terminal space. Choose $r$ pivot block positions determining every coordinate of the transformed residue vector. Exhaust the energy-bounded values of the **four integer coefficients** of each pivot block. For any resulting complete residue vector, all other blocks lift uniquely through $B$ if $p>16B^2$. Indeed a nonzero difference in the split prime of $E$ has absolute norm at least $p$, hence squared length at least $\sqrt p$. Two blocks of energy at most $B$ have squared difference at most $4B$. A dictionary of the bounded four-coordinate blocks supplies each lift or certifies absence. If $p\le16B^2$, direct syndrome DP solves the native input in polynomial time in $n,B$. In particular a single computed rank $r$ costs $(2\lfloor\sqrt B\rfloor+1)^{4r}\operatorname{poly}(n,B,\log p)$ to price. This bound allows exponentially many paths and exponentially many distinct local residue profiles.

There is also an explicit rational subspace cut. On each set of $r+1$ block positions enumerate bounded local tuples consistent with the projected residue space. Take their span over $E$. Its dimension is at most $r$ whenever $p>B^{2(r+1)}$. Indeed, under this inequality the determinant of $r+1$ independent tuples has absolute norm divisible by $p$. At each embedding use Hadamard on the columns, and then AM–GM over the four embeddings. This bounds the norm by the product of their squared energies each raised to the second power, at most $B^{2(r+1)}$, a contradiction. Intersect the preimages of all these local spans over $E$. A subspace of rank above $r$ would have a nonzero minor on $r+1$ coordinate positions. The intersection therefore gives a rational physical space of dimension at most $4r$ containing every covered bounded word. If $r=l$, use the whole physical space. The finite replay implements this determinant version and intersects with the original prime at readout.

The same local computation can use several windows at once. Take $s$ positions and split primes $\mathfrak q_i$ of $E$ that are distinct as ideals, including different places over one rational prime. Suppose the local residue spaces there have ranks $r_i$. The determinant of $s$ independent bounded tuples vanishes to order at least $s-r_i$ at $\mathfrak q_i$, by Smith form over the local discrete valuation ring. Thus the input inequality
$$
             \prod_i N(\mathfrak q_i)^{s-r_i}>B^{2s}
$$
forces a proper local $E$-space. Enumerating the bounded $4s$ physical digits constructs it. One can intersect the resulting rational restrictions from all sets of at most $s$ positions. The rank of that intersection is computable even when no single full window has small rank. Coverage requires the same short word to satisfy the windows used together.

## Input-only tests and scope

- At $(16,97,19)$ the exhaustive product window excluded physical energies one and two. At physical energy three, the two generator searches together generated 67,618 half words per side, 784 matched products and 96 passes of the first-digit cycles. The four-pivot lifts returned all 64 minima, independently checked in the original ball. With the generator $\zeta\mapsto\zeta^5$, the additive conditions alone admit a word of energy seven, below the actual product energies nine and eleven. Its unit-cycle test fails. [Product-window replay](../code/experiments/skew_product_windows.py)
- At $(16,99713,43978)$ all 16 native LLL rows had squared length at least ten. The cap was the incumbent minus one. Two rounds of independent dyadic-binomial choices gave 1,336,336 paths. The finite-field contraction used 14,688 extensions and priced 304 final representatives. It recovered 16 of the 32 independently verified energy-eight minima. The bare profiles missed the cap. This fixture was selected by scanning for an improvement. [Path and span replay](../code/experiments/skew_product_path_basis.py)
- At $(16,4993,469)$ the one-orbit residue space had rank two. Across two nonminimum seeds, all 512 literal path profiles missed every shortest word on that orbit. The rational-space cut nevertheless recovered 16 of the 32 minima. The winning seed had squared length six and the minimum is four. The factors in this particular family lie in the degree-eight half field, which explains the rank bound. The full LLL basis on this fixture already attains four. [One-block replay](../code/experiments/skew_product_path_basis.py)

The guaranteed product cap, finite-field contractions, measured ranks and physical readouts are separate costed steps. To obtain the general quasipolynomial bound by this route one still needs an input rule for which **a minimum lies in a terminal residue space of polylogarithmic rank** on some window, or a sequence of paid cuts with the same total guarantee. A full-rank span can contain every minimum and give no dimension reduction. The positive examples use classical arithmetic throughout.
