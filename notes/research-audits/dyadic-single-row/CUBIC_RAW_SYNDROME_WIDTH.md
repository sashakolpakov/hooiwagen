# Exact syndrome width of the cubic real-arm chart

Alexander Kolpakov

For the cubic presentation of a canonical unitary ideal in degree \(n=2m\ge8\), the optimal binary tree on its \(2m\) individual integer coordinates has maximum syndrome-group order exactly \(q^2\), where \(q>1\) is the odd matching modulus. Every cut with at least two coordinates on each side contains a subgroup isomorphic to \((\mathbb Z/q)^2\). Both assertions hold for repeated prime factors. The statements concern the entire group of syndromes completable across the cut. A bound on the number of states occupied through a physical energy cap would require a separate argument. [Construction of the cubic chart](CUBIC_REAL_ARM_GLUE.md#cubic-coordinates-and-the-matching) · [Finite abelian separator groups](../../ABELIAN_SEPARATOR_RECOVERY.md)

## The group at one cut

Write \(R_q=\mathbb Z/q\), \(\rho(j)=m+1-j\), and use indices \(1,\ldots,m\). The two congruences on the raw coordinates are
\[
 y\equiv Hx\pmod q,\qquad y_j\equiv x_{\rho(j)}\pmod2,\qquad
 H=\gamma(I-2\lambda dd^{\mathsf T}).
\]
Here \(r^n=-1\bmod q\), \(\gamma=-r^m\), \(\lambda=(1+r)^2/(nr)\), and \(d_j=(r^j+r^{1-j})/(1+r)\). The chart gives \(\lambda\sum d_j^2=1\). All \(d_j,\gamma,2\lambda\) are units in \(R_q\). Indeed \(r\) has exact order \(2n\) modulo every \(p\mid q\), as \(n\) is dyadic and \(p\) odd. The numerator of \(d_j=r^{1-j}(1+r^{2j-1})/(1+r)\) is a unit because \(2j-1\) is odd and cannot be congruent to \(n\bmod 2n\). This proves the required unit condition at every prime power.

For a cut, write \(U,V\subseteq[m]\) for its indices on the \(x,y\) tracks. The check maps a point to \((y-Hx\bmod q,\ y-\rho x\bmod2)\). Let \(\mathcal H\) be the intersection of the images of the coordinates on the two sides. An element of this intersection can be canceled by a syndrome on the opposite side. Chinese remaindering the integer coefficients independently at each coordinate splits \(\mathcal H\) into an odd component and \((\mathbb Z/2)^c\), where \(c=|U\mathbin{\triangle}\rho(V)|\). Precisely the parity pairs cut in two contribute a bit.

In the odd component the selected \(y\)-columns give all of \(R_q^V\). Hence the left image, in the coordinates \(V,V^c\), is \(R_q^V\times\operatorname{im} H[V^c,U]\). The right image is \(\operatorname{im} H[V,U^c]\times R_q^{V^c}\). In particular the intersection is the direct product of the two displayed rectangular images. Put
\[
 B=U\cap V,\qquad D=[m]\setminus(U\cup V),\qquad k=|U\mathbin{\triangle}V|.
\]
The exact full order is \(2^c\) times the entry below.

| Condition | Odd order |
| --- | --- |
| \(B,D\) both nonempty | \(q^{k+2}\) |
| Exactly one of \(B,D\) nonempty | \(q^k\) |
| \(B=D=\varnothing\) | \(q^m/g^2\), where \(g=\gcd(q,1-2\lambda\sum_{i\in U}d_i^2)\) |

To see the first two rows, put \(A=U\setminus V\). Up to the unit \(\gamma\), the block \(H[V^c,U]\) has rows \(A,D\) and columns \(A,B\). It is the identity on the common coordinates \(A\), extended by zero elsewhere, plus the rank-one matrix \(-2\lambda d_{A\cup D}d_{A\cup B}^{\mathsf T}\). A column in \(B\) generates the whole correction direction, allowing the diagonal columns to be cleared. A row in \(D\) detects that direction with a unit coefficient. If both \(B,D\) are nonempty this gives a free image of rank \(|A|+1\). With \(B\) alone the columns span the \(|A|\)-dimensional target. With \(D\) alone the map has a left inverse on its \(|A|\)-dimensional source, by using one \(D\)-row to cancel the correction. The other block has the same calculation with \(A\) replaced by \(V\setminus U\) and \(B,D\) exchanged. The odd component in both table rows is free over \(R_q\).

In the last row \(V=U^c\), so the two blocks are principal. For a nonempty \(T=U\) or \(V\), the column \(d_T\) extends to an \(R_q\)-basis, since it has a unit entry. In this basis \(I-2\lambda d_Td_T^{\mathsf T}\) acts by \(s_T=1-2\lambda\sum_{i\in T}d_i^2\) on \(R_qd_T\) and by the identity on the quotient. Invertible row additions remove the remaining entries above the identity block. Since \(s_V=-s_U\), the combined image is
\[
 R_q^{\,m-2}\ \oplus\ (\mathbb Z/(q/g))^2.
\]
If one block is empty, the other is an invertible reflection, and \(g=1\) gives the same formula. This uses integer divisibility at the full modulus.

## Optimal trees

A singleton side has order \(2q\). For a cut with both sides of size at least two, the first case of the table gives at least two free odd coordinates. In the second case \(k\) is the size of one full side, hence at least two. The last case has at least \(m-2\ge2\) free coordinates. Every binary tree with individual-coordinate leaves has a cut with both sides of size at least two, proving the lower bound \(q^2\).

For equality, pair each \(x_i\) with \(y_{\rho(i)}\), and combine the pair at \(i\) with the pair at \(\rho(i)\) into a quartet. Combine complete quartets in any binary tree. Here \(m\) is even and the reversal has no fixed index. Every two-leaf cut has \(B=\varnothing,\ D\ne\varnothing,\ k=2,\ c=0\). Every proper union of complete quartets has \(U=V=\rho(V)\), \(B,D\ne\varnothing\), \(k=c=0\). Thus every nonsingleton cut of this tree has order \(q^2\), apart from a possible cut with singleton complement, and \(2q\le q^2\).

For \(m\ge8\) the order also restricts the shape of optimal trees. A cut with at least three coordinates on either side and order at most \(q^2\) must have both \(B,D\) nonempty. The other two cases give at least \(q^3\). The first row then forces \(k=c=0\), precisely a union of complete reversal quartets. These constraints apply to trees on the raw coordinates of this presentation. The outer-label rounding algorithm for a sufficiently enlarged pencil gives an independent way to search the same class of lattices. [Direct completion of one cyclic label](CUBIC_GLUE_PROJECTED_LABELS.md)

## Independent integer check

The replay fixes \(n=8\) and uses \((q,r)=(17,3)\) from the original cubic fixture, and \((289,224)\) from lifting the same root modulo \(17^2\). It constructs \(H\) by evaluating the four real cube axes at \(r,r^3,r^5,r^7\), flipping just the first real site, and interpolating back. It combines this matrix with the parity reversal modulo \(2q\). This construction of the full check matrix uses the original real-site matching. [Reproducible Python and SymPy script](../../../code/research-audits/dyadic-single-row/check_cubic_raw_syndrome_width.py) · [Original ideal and chart check](../../../code/research-audits/dyadic-single-row/check_cubic_real_arm_glue.gp)

For each coordinate subset \(S\), integer column HNF computes the preimage \(L_S\) of its generated subgroup in \(\mathbb Z^m\), after adjoining \(2qI_m\) to the selected check columns. The two subgroup orders divided by the full ambient order give the intersection order. Independently its invariant factors are the Smith factors of the sum \(2q(L_S^\#+L_{S^c}^\#)\) in \(\mathbb Z^m\), by duality of lattice intersection and sum. The script compares each order to the cut formula and verifies that at least two invariant factors are multiples of \(q\) at every interior cut. A subset recursion tries every unordered binary partition to minimize the maximum measured order, and also checks the explicit quartet tree.

| \(q\) | Oriented nontrivial cuts | Singleton-side cuts of order \(2q\) | Interior cuts | Interior cuts of order \(q^2\) | Distinct full orders | Subset splits tried | Optimal order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 254 | 16 | 238 | 10 | 9 | 3,025 | 289 |
| 289 | 254 | 16 | 238 | 10 | 9 | 3,025 | 83,521 |

Complementary cuts are counted separately. The checks measure additive syndrome groups before any coefficient range or energy cutoff.
