# Exact conductor descent for a rank-one ideal lattice

Let $n\ge4$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $F=\mathbb Q(\eta)$ with $\eta=\zeta_{2n}^2$, and $\sigma(\zeta_{2n})=-\zeta_{2n}$. Write $R,S$ for the two integer rings and $\zeta=\zeta_{2n}$. Let $I$ be a fractional $R$-ideal with positive integral metric $q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n$. Such a chart can be computed from $(G,J)$ by taking the $J$-orbit of any nonzero basis vector as a rational power basis. Here $\mu(I)=\min_{x\in I\setminus\{0\}}q(x)$.

**Theorem.** There is a deterministic polynomial-time test for an integral isometry of $I$ inducing $\sigma$. On success it constructs a rank-one $S$-lattice $C\subset I$ with $\mu(C)=\mu(I)$. On a chain of successful tests down to degree two, this gives a deterministic polynomial-time exact SVP algorithm for every metric height and polarization slack.

A single generator test also recognizes a whole chain to the Gaussian field. If only a larger ideal has the symmetry, the number of its cosets modulo the input ideal bounds how many blocks a shortest original vector needs. The support cut and the exact search both retain original ideal membership. [Recognizing the tower and using artificial symmetry](ISOMETRY_TOWER_RECOGNITION.md)

## Recognizing the edge

Put $P=\alpha I\bar I$. Check $\sigma P=P$. In that case $D=I/(\sigma I)$ satisfies $D\bar D=wR$ for the totally positive $w=\sigma\alpha/\alpha$. The prescribed-generator test decides whether $(c)=D$, $c\bar c=w$, and constructs $c$ on success. These conditions are necessary and sufficient for $T=c\sigma$ to preserve $I$ and its metric. Every $\sigma$-semilinear map at rank one has this form. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

The unit $c\sigma c$ has absolute value one at all embeddings and belongs to $F$, so it lies in $\mu_n$. Since $N_{K/F}(\zeta)=-\eta$ generates $\mu_n$, multiplying $c$ by a root of unity gives $T^2=1$. Compute the actual child $C=I\cap\ker(T-1)$ by an integer kernel. Multiplication by $\zeta$ carries $C$ isometrically onto the negative eigensublattice. Both use the restricted metric and child action $J^2$.

## Why the fixed child contains a minimum

Write $c=v/\sigma v$, taking $v=1+c$ for $c\ne-1$ and $v=\zeta$ otherwise. Then $I'=v^{-1}I$ is $\sigma$-stable and $\alpha'=\alpha v\bar v\in F$. Away from two the extension $K/F$ is unramified, so the valuations of a stable ideal there descend. The unique prime above two has relative ramification index two. Thus $I'=\pi^s A R$ for an $S$-ideal $A$, $s\in\{0,1\}$ and $\pi=1-\zeta$. This classification proves the extraction property. The algorithm obtains $C$ directly from $T$.

Write $x/v=a+\zeta b$ and $Q(a)=\operatorname{Tr}_{F/\mathbb Q}(\alpha' a\bar a)/(n/2)$. Then $q(x)=Q(a)+Q(b)$. For $s=0$ either nonzero component gives a fixed-line vector of energy at most $q(x)$. For $s=1$ the exact membership rule is

$$a,b\in A,\qquad a+b\in N=(1-\eta)A,\qquad C=vN.$$

Indeed $(1-\zeta)(t+\zeta u)=(t-\eta u)+\zeta(u-t)$, with inverse $u=(a+b)/(1-\eta)$, $t=u-b$. A pure nonzero component of an admissible pair lies in $N$. If both components are nonzero, choose the one of smaller energy, say $z$. The child contains $i=\zeta^{n/2}$ and $1-\eta$ divides $1-i$. Therefore

$$0\ne(1-i)z\in N,\qquad Q((1-i)z)=2Q(z)\le Q(a)+Q(b).$$

Inclusion gives the reverse inequality for minima. This proves the edge at degree four as well. At degree two, $(1-i)\mathbb Z[i]$ has minimum two while its real fixed line $2\mathbb Z$ has minimum four. Solve that leaf directly by binary quadratic reduction. For a prescribed primitive search the equality on ordinary SVP applies on the index-two module where the kernel promise places every nonzero point of energy at most $B$ in the required class. [Primitive reduction](TOTAL_COOLING_BOUND.md)

The Lean file proves nonzero extraction, bounded-decision equivalence and minimizer lifting in the split and glued models. It derives energy doubling from the parallelogram law and a quarter turn. The ideal classification and the recognition and complexity arguments in this note are mathematical proofs. Run `python3 lean/check.py ConductorFold.lean` to check the formal part and its axioms. [Lean proof](../formalization/ConductorFold.lean)

## Residual slack and total cost

For **any** nonzero $v\in K$, let $C=I\cap vF$, $m=n/2$, $e=[I:C+\zeta C]$. The two copies of $C$ are rationally independent and have the same Gram matrix $A$. The Gram determinant on their sum is $e^2\det G$. If $B_0$ denotes their cross matrix and $D_0=A^{-1/2}B_0A^{-1/2}$, the Schur complement gives

$$ e^2\det G=(\det A)^2\det(1-D_0^{\mathsf T}D_0),\qquad \det A\ge e\sqrt{\det G}. $$

Consequently for a common energy threshold $B$ the raw rank-one slack satisfies

$$\log_2(B^m/\det A)\le \tfrac12\log_2(B^n/\det G)-\log_2 e.$$

A negative right side excludes this entire line by arithmetic-geometric mean. The bound also applies to nonorthogonal candidate lines, including the cancellation lines below. On the detected isometry edge the cross matrix vanishes and $e=1$ or $2$, respectively. In the glued case the quotient is $A_{\rm ideal}/(1-\eta)A_{\rm ideal}$, of order two, where $A_{\rm ideal}$ is the coefficient ideal used above.

After $j$ successive isometry edges, the first unsupported child can be solved by polarization decoding. Minimum preservation and the determinant identity give the expected bound

$$\operatorname{QP}(S_{\rm in})\exp\!\left(O\!\left(1+2^{-j}h_*\right)\right),\qquad h_*=\left\lceil\log_2(\mu(I)^n/\det G)\right\rceil .$$

Here $S_{\rm in}$ is the original input length. Recursive matrix sizes stay polynomial in $S_{\rm in}$. In fact $\log\det G_j\le 2^{-j}\log\det G+2\log 2$. In an exact size-reduced $3/4$-LLL basis of a $d$-dimensional child, squared Gram–Schmidt lengths are at least $2^{1-i}$ at position $i$ because the first vector has positive integral energy. Their product is $\det G_j$, so each is at most $2^{O(d^2)}\det G_j$. This bounds both the Gram height and, by the determinant lower bound, the logarithm of its condition number. The integral scalar isometry therefore has polynomial-bit entries. Kernel, inclusion and basis-conversion matrices at each step have polynomial bit length on these refreshed inputs. Products along $O(\log n)$ steps retain polynomial bit length. [Polarization decoder and error schedule](POLARIZATION_DECODING.md)

## A cover on asymmetric metrics

Suppose a specified field chart gives $v^{-1}I=AR$ or $\pi AR$, with arbitrary totally positive $\alpha'=\alpha v\bar v$. The split or parity membership formula above is an exact HNF check in that chart. Set $A_0=(\alpha'+\sigma\alpha')/2$ and

$$p=\frac{\alpha'\zeta+\sigma(\alpha'\zeta)}{2 A_0}\in F,\qquad Q(a)=\operatorname{Tr}_{F/\mathbb Q}(A_0a\bar a)/m.$$

Now $q(v(a+\zeta b))=Q(a)+Q(b)+2\langle a,pb\rangle_Q$. Test whether $p$ belongs to the convex hull of the $n$ roots of unity of $F$. This is exactly the rational test $\|\mathrm{coeff}(p)\|_1\le1$. For each pair, at least one root $u$ has $Q(a+ub)\le q(v(a+\zeta b))$. Its sum $a+ub$ belongs to the fixed child even in the glued case, since $u\equiv1\bmod(1-\eta)$. When the sum vanishes, the parent vector itself belongs to $v(\zeta-u)A$. This proves an exact cover by the fixed child and at most $n$ cancellation lines with their original restricted metrics.

If these tests succeed in inherited coordinates at all nodes, the entire tree has $\exp(O(\log^2 n))$ nodes. Along it, coefficient ideals are intersections or projections. Bounds $M R\subseteq I'\subseteq D^{-1}R$ propagate to children with the same positive integers $M,D$. Trace weights pass to the even part of $\alpha'$ or of $\alpha'|\zeta-u|^2$, with unchanged common denominator and at most fourfold increase of coefficient sup norm per level. These bounds charge all HNF and field arithmetic by polynomial bit costs. The determinant slack bound applies at each covered child when stopping at a bounded-search leaf.

The missing unrestricted step is to construct a small covering family on inputs that fail both tests. In particular, a lattice-preserving semilinear isometry would force $[I]=[\sigma I]$, which already fails on an explicit nonfree ideal. An index bound alone also leaves infinitely many possible field lines as metrics and height budgets vary. [Nonfree class obstruction](SEMILINEAR_DESCENT.md)

An artificial sign change on an integral direct sum gives repeatable cuts using the original metric. A positive semidefinite matrix certificate can reduce the search to the union of several half-degree children. On a degree-64 prime ideal two such splits find a minimum, while the fractional relaxation survives every first-edge lower-field-linear comparison. [Artificial symmetry cuts](ARTIFICIAL_SYMMETRY_CUTS.md)

An artificial conjugation reflection gives a second route. A bounded-height argument selects its phase from a small space of input vectors, and a new phase search can be made at every subsequent real conductor edge. The total search is quasipolynomial when one path covers an original minimum using sufficiently sparse guides. [Reflection targets and the real tower](CM_REFLECTION_TARGETS.md)

A rotation-invariant quartic tag recovers the signed orbit from its integral coefficients. Each truncated dyadic tag gives an explicit list of cosets, with polynomial width at every depth. Sorting tags over an added reflection lets a scalar search respect that reflection on the orbit union. Pricing the union and obtaining coverage remain separate from the quadratic fixed-child theorem. [Rotation-invariant tag and dyadic inverse](ROTATION_INVARIANT_QUARTIC_TAG.md)
