# Preparing a native word from adjacent residues of one child catalog

Let \(s(x)=\sum_{j=0}^{n-1}x_j\omega^j\bmod p\), where \(\omega\) has order \(2n\), \(n\ge2\), and \(P=\ker s\) has coefficient norm \(q(x)=\sum_jx_j^2\). Write \(B=\mu(P)\). From an integer upper bound \(U\ge B\) prepare the single catalog
\[
       A=\{x\in\mathbb Z_{\ge0}^n:x_0=0,\quad q(x)\le\lfloor U/2\rfloor\}.
\]
For each occupied residue keep a cheapest representative, breaking ties deterministically. Insert its residue into a cyclically ordered set in order of nondecreasing cost. On each insertion at \(r=s(x)\), inspect its predecessor and successor among the earlier keys. For each distinct neighbor \(s=s(y)\), take
\[
         c=\operatorname{center}_p(s-r),\qquad F=c\,e_0+x-y.
\]
The two keys differ, so \(F\ne0\) and \(F\in P\). Keep the edge when \(c^2+q(x)+q(y)\le U\). Since \(\langle x,y\rangle\ge0\), its physical energy is at most this bound. At least one retained edge gives a global minimum. Neither a winning key, a support, nor an odd-digit sign prediction is an input.

## Why a shortest word occurs at neighboring keys

For a signed word \(f\) of energy \(B\), let \(D_j\) be its positive energy minus its negative energy after flipping the signs of coordinates \(0,\ldots,j-1\). From \(D_0\) to \(D_n=-D_0\), choose a crossing step at a nonzero coordinate \(i\). If \(D_0=0\), use the first nonzero coordinate. Set \(a=|f_i|\). The contribution of the remaining digits to the difference, the midpoint of the two crossing values, is in \([-a^2,a^2]\). The remaining digits have total energy \(B-a^2\). Hence both their positive and negative parts have energy at most \(\lfloor B/2\rfloor\).

Signed rotation by \(X^{-i}\) in \(\mathbb Z[X]/(X^n+1)\) moves the pivot to coordinate zero and negates precisely the preceding coordinates that wrap. Thus, in the **same all-positive catalog** for every crossing, the rotated minimum is
\[
          f'=c\,e_0+x-y,\qquad x,y\ge0,\quad
          x_0=y_0=0,\quad \langle x,y\rangle=0,\quad
          c^2+q(x)+q(y)=B.
\]
Here \(c\ne0\) and \(|c|<p/2\). Indeed \(X-\operatorname{center}_p(\omega)\) is a native word of energy at most \(1+(p-1)^2/4<p^2/4\) for the eligible odd primes. The two residues therefore differ by exactly the signed pivot correction on their shorter arc.

Both \(x\) and \(y\) are cheapest at their respective keys. Substitution of a strictly cheaper representative at the same key would keep the nonzero pivot and reduce the upper bound on physical energy below \(B\). Substitution at a tie gives another genuine minimum by the same bound.

Assume \(q(x)\ge q(y)\). If a different key strictly inside the shorter arc had a representative \(z\) of energy at most \(q(x)\), retain \(y\) and replace \(x\) by \(z\). The new centered pivot is nonzero and strictly smaller in absolute value. The resulting native vector would have energy at most
\[
          \big|\operatorname{center}_p(s(y)-s(z))\big|^2+q(z)+q(y)<B.
\]
Thus the two keys are adjacent in the sublevel through \(\max(q(x),q(y))\). When the later endpoint is inserted, the earlier one is a neighbor, including for ties in the insertion order. Using one cheapest representative per key guarantees at least one optimum. Every optimum orbit gives a neighboring *key pair* through this proof. To retain its particular words in the presence of ties, keep every cheapest representative at those keys.

## Physical state and price

Rank the retained edges in insertion order. Prepare a uniform rank and reversibly compute its endpoints and \(F\). With \(E\) retained edges and \(G\) edges of physical energy \(B\), measurement of the physical word has ground probability \(G/E\). Registers holding the edge rank can be retained. For a pure untagged state uniform on *distinct words*, materialize the words, sort and deduplicate them, then use reversible rank and inverse-rank lookup. Its probabilities count distinct words. One can also minimize the true energy across the priced edges to return a minimum deterministically. Every retained edge is a minimum when \(U=B\).

For \(N=|A|\), at most \(2N\) pairs are inspected. The explicit construction costs \(O(N\log(2N))\) comparisons and polynomial physical bit work per record, using a dynamic ordered set or compressed keys with order statistics. A depth-first ordinary energy enumeration supplies the catalog with polynomial delay. At linear energy, \(N\) can be exponential. The coverage theorem removes independent child choices and reduces the complete physical join to adjacency. Obtaining the relevant adjacencies within quasipolynomial work on every dense input remains open.

At the true cap two distinct catalog words at the same residue have disjoint supports, because their native difference has energy at least \(B\), their individual energies sum to at most \(B\), and their dot product is nonnegative. At positive sublevel \(e<B/2\) the residue map is injective. For distinct residues \(r,s\) in this sublevel the stronger circular separation bound is
\[
       |\operatorname{center}_p(r-s)|^2
          \ \ge\ B-q(x)-q(y)+2\langle x,y\rangle
          \ \ge\ B-2e .
\]
These bounds follow from the actual native word with centered pivot. They do not bound \(N\) by a quasipolynomial.

There is also an implicit version for a supplied cover by \(K\) affine lines with integer parameters in intervals, each producing integral words in this catalog. It suffices that the cover contain the two words of one winning pair. For each two lines \(x(j),y(k)\), use a third integer variable for the multiple of \(p\) in the signed pivot. The bound \(c^2+q(x(j))+q(y(k))\le U\) is convex quadratic in the three variables. Impose either sign of \(0<|c|\le(p-1)/2\), and the written interval bounds. Fixed-dimensional convex integer feasibility tests a threshold and returns a witness. Minimize the threshold on each feasible pair and verify the actual physical word. This costs \(K^2\operatorname{poly}(\text{input bits},\log(U+1))\) for written lines, including empty pairs, even when each line contains a large number of points. The covering cost is additional. [Joint affine-window pricing](NATIVE_JOINT_INTERVAL_PRICE.md)

## Verified preparation before the original-shell audit

The replay builds the complete edge source, filters using only the separately evaluated child costs and pivot, and records its distribution before the independent full physical ball check. The displayed probabilities keep the edge rank. The budgets are fixed trial upper bounds. [Executable replay](../code/experiments/orthant_neighbor_state.py)

| \(n,p,\omega\) | \(U\) | Catalog words | Distinct keys | Edges tested | Retained edges | \(B\) | Ground edges | Ground probability | Physical minima recovered after signed rotations |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(8,3217,279\) | 12 | 281 | 280 | 557 | 6 | 11 | 2 | \(1/3\) | 16/16 |
| \(16,1153,194\) | 5 | 121 | 115 | 227 | 7 | 4 | 4 | \(4/7\) | 32/32 |
| \(8,337,191\) | 7 | 64 | 64 | 125 | 5 | 6 | 1 | \(1/5\) | 16/16 |
| \(16,47809,21588\) | 8 | 1,956 | 1,955 | 3,907 | 2 | 8 | 2 | \(1\) | 32/32 |
