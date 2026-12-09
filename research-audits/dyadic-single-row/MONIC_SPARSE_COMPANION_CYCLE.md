# Sparse integral companions in a monic cycle

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) at dyadic \(n\ge2\). At fixed rank \(k\ge1\) consider integer words satisfying
\[
      (\gamma+X)x+c\cdot z=0,\qquad x\in R,\quad z\in R^k .
\]
Use the ordinary sum of coefficient squares. **Each fixed integer \(\gamma\) admits deterministic polynomial-bit exact SVP for arbitrary binary constant columns \(c\).** Their gcd can be arbitrary. More generally, \(|\gamma|=O(\sqrt{\log n})\) suffices for strict quasipolynomial time at fixed \(k\). [Unrestricted monic reduction](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md) · [Equal endpoint magnitudes](BALANCED_UNIT_LAG_CYCLES.md)

## Integral support at the true minimum

Compute the fixed-dimensional lattice minimum
\[
   G(u)=(1+\gamma^2)\|u\|^2+(c\cdot u)^2,\qquad
   \lambda=\min_{0\ne u\in\mathbb Z^k}G(u).
\]
The two-site impulse \(x=-c\cdot u,\ z=(\gamma+X)u\) has energy \(G(u)\), giving an incumbent of grade \(\lambda\). Conversely every legal word through \(B\) satisfies
\[
 \sum_i G(z_i)=(1+\gamma^2)\|z\|^2+\|(\gamma+X)x\|^2
          \le (1+|\gamma|)^2 B .
\]
Every occupied site costs at least \(\lambda\) in this sum. A word with \(z=0\) has \(x=0\) because \(\gamma+X\) is invertible over the rationals. Thus a winner has at most
\[
 s_*=\min\{n,\lfloor(1+|\gamma|)^2\mu/\lambda\rfloor\}
\]
occupied companion sites, where \(\mu\) is the true first grade.

For a named support \(T\), impose \(z_i=0\) off \(T\) together with the full signed equation. Integer kernel computation gives all such words. Projection to \(z_T\) is injective, so the ordinary rank is at most \(k|T|\). Exact SVP in this section costs \(2^{O(k|T|)}\operatorname{poly}(\beta,n)\) in the binary input size \(\beta\), with zero-rank sections discarded. One can alternatively list local vectors in the \(G\)-ball through \((1+|\gamma|)^2B\) and test exact division by \(\gamma+X\). [Single-exponential exact Euclidean lattice algorithms](https://doi.org/10.1137/100811970)

To attain \(s_*\) without knowing \(\mu\), start from the impulse incumbent, then try cardinalities \(j=1,2,\ldots\) in order. At each \(j\) test all supports containing site zero and keep the best word of grade \(U\). Signed rotation puts every nonempty support in this list. Stop when \(j=n\) or \(\lfloor(1+|\gamma|)^2 U/\lambda\rfloor\le j\). Then the tested sections contain a rotated global winner. At \(j=s_*\) the incumbent has reached \(\mu\), so the test succeeds by that stage. All calls, including unsuccessful ones, cost in total at most
\[
       \operatorname{poly}(\beta,n)\sum_{j=1}^{s_*}{n-1\choose j-1}2^{O(kj)} .
\]
At a supplied decision cap use its support bound directly. A zero bound rejects and a bound of \(n\) allows one unrestricted section. These statements include \(\gamma=0\) and zero constant columns.

## An arbitrary integral direction

In site dimension \(D\ge2\) write \(aw=Xbw\) for integer rows \(a,b\), with \(b=e_1^{\mathsf T}\). Put \(G_0=I+(a^{\mathsf T}a-b^{\mathsf T}b)/2\). Its sum equals the physical grade on legal words, and it dominates both \(a^{\mathsf T}a/2\) and \(b^{\mathsf T}b/2\). Choose any integral \(h\) with \(q=ah,p=bh\) not both zero. Let \(\pi\) be \(G_0\)-orthogonal projection off \(h\) and \(P=\pi\mathbb Z^D\). Define
\[
 g(v)=(q^2+p^2)\|v\|_{G_0}^2+\|h\|_{G_0}^2[(av)^2+(bv)^2],
 \qquad \lambda_h=\min_{0\ne v\in P}g(v).
\]
For \(v=\pi u\), \(u\) integral, use the consecutive site values \(qu-hau,-pu+hbu\). Their outer boundary readings vanish and the shared reading is \(qbu-pau\). They give a legal word also with the signed seam. Writing \(u=v+t h\) cancels both occurrences of \(t\). Orthogonality gives combined energy \(g(v)\), hence \(\mu\le\lambda_h\). HNF lifts a minimizing projected vector to \(u\). Projection and the two dual norm bounds yield
\[
 \sum_i g(\pi w_i)\le M_h q_0(w),\qquad
 M_h=q^2+p^2+4\|h\|_{G_0}^2=3q^2-p^2+4\|h\|^2.
\]

Projection is injective on legal rational cycles: its kernel would have \(w=h t\) with \((q-pX)t=0\), impossible for nonzero \(t\) since \(q^n+p^n>0\). An explicit projected tape \(v\) reconstructs as \(w=v+h(q-pX)^{-1}(Xb-a)v\), subject to integrality. For a support of \(j\) sites it suffices to impose \(aw=Xbw\) everywhere and \(w_i\in\mathbb Q h\) off that support. The resulting saturated integer section has rank at most \((D-1)j\). The previous cutoff and runtime apply with \(s_*=\min(n,\lfloor M_h\mu/\lambda_h\rfloor)\) and \(k=D-1\). Rational projection, HNF and all section bases have polynomial bit size; no seam residue list is needed.

One can acquire \(h\) minimizing \(M_h\) at fixed \(D\). Its quadratic form is positive definite. By sign symmetry try \(ah\ge1\) and \(bh\ge1\) separately, skipping impossible conditions. A coordinate vector supplies an incumbent for each feasible halfspace. Binary search and fixed-dimensional convex integer feasibility recover a minimizing \(h\). The resulting estimate uses the actual \(\lambda_h\) at that direction. A separate supplied direction may have a smaller support ratio.

## A two-dimensional join for sparse tapes

For the scalar track \(x\) in the first section, take \(B\le\lambda\), \(s=\min(n,\lfloor(1+|\gamma|)^2 B/\lambda\rfloor)\). Let \(L\) count nonzero single-site companions through the \(G\)-budget \((1+|\gamma|)^2B\). Packing gives \(1+L\le(1+2(1+|\gamma|)\sqrt{B/\lambda})^k\). They can be listed by fixed-dimensional CVP in the cosets of \(J\mathbb Z^k\), where \(J\) is the least positive integer strictly exceeding \(2(1+|\gamma|)\sqrt{B/\lambda}\). Each coset contains at most one ball point. This charges \(J^k\) tests including empty cosets.

Try every prefix cut. Some cut of any support through \(s\) puts at most \(\lceil s/2\rceil\) occupied sites on each side. Enumerate half-tapes through these individual limits and their own local budget. Each side has at most
\[
          H=\sum_{j=0}^{\lceil s/2\rceil}{n\choose j}L^j
\]
candidates. With \(t=c\cdot z\), group each by \(t(-\gamma)\bmod N\), \(N=\gamma^n+1\). Opposite residues give precisely the pairs with integral \(x=-(\gamma+X)^{-1}t\), since \(R/(\gamma+X)\cong\mathbb Z/N\). Their total physical price is \(\|z\|^2+t^{\mathsf T}Mt\) for \(M=[(\gamma+X)(\gamma+X)^*]^{-1}\).

Only two cycle edges cross a prefix, so the crossing block of \(M^{-1}\) has rank at most two. The block inverse formula gives the same bound for the crossing block of \(M\). Factor it over the rationals once per cut. Inside each pair of complementary residue groups, the full price is the sum of two known half-prices and a two-dimensional bilinear term. Form the lower envelope of the left halves' affine functions on the plane and query it at the right halves. A planar power diagram with point location costs \(O(H\log(2H))\) rational operations in total per cut, including the group sort. Keep a nonzero-use bit for each half; ties and coincident planes need only an attaining witness. All factorizations, affine coefficients and intersections have polynomial bit length. Extra pairs whose combined local budget exceeds the bound cannot furnish any true score below \(B\). Reprice the selected word and compare to \(B\).

After the \(J^k\) local CVP calls, the decision time is \(H\operatorname{poly}(n,\beta,\log(2H))\). Doubling \(B\) from one with a final cutoff at \(\lambda\) uses caps at most \(\min(2\mu,\lambda)\) before success. The join halves the explicit support exponent. Variable binary \(\gamma\) can still make \(s\) large. [Planar power diagrams](https://doi.org/10.1137/0216006) · [Earlier phase-frontier computation](ONE_DELAY_BOUNDARY_PHASES.md)

## The order of a winner's fractional seam can be large

Take even \(S\ge6\), \(m=S^n+1\), \(\xi=S^{-1}\bmod m\), and \(\omega=S\). The cyclic numerator \(m\mathbb Z^n+\mathbb Z(1,\xi,\ldots,\xi^{n-1})\) equals \(F R\) for \(F=m/(S-X)=\sum_{j=0}^{n-1}S^{n-1-j}X^j\). The coefficient recurrence gives containment, and both ideals have index \(m^{n-1}\). The ratio of the largest to the smallest squared embedding magnitude of \(F\) is at most \(((S+1)/(S-1))^2<2\). Thus its only shortest words are the signed rotations of \(F\).

Use the exact unary three-track packing with an even \(t\) satisfying \(t^2=-1\bmod m^2\). Here \(K=(1+t^2)/m^2\), and the packed first coefficient is \(\gamma=S t^2+WmKtS\equiv-S\bmod m\). Every actual first word retains \(x=\pm X^jF\) and includes the companion \(v=(X+S t^2)x/m\). Since \((X-S)F=-m\), one has \(v\equiv\mp X^j\bmod mR\). Its evaluation at \(S\bmod m\) is a unit. If the fractional seam \(v/(\gamma+X)\) has additive order \(d\) modulo \(R\), reducing \(dv=(\gamma+X)[d v/(\gamma+X)]\) modulo \((m,X-S)\) forces \(m\mid d\). With \(S=2^n\) this order is at least \(2^{n^2}\) for polynomial-bit data. The original principal source has an explicit shortest generator. The bound concerns the actual orders a search over fractional seams would face. [Exact three-track packing](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md)

## Finite verification

Run \(\texttt{python3 -B experiments/monic_sparse_companion.py}\) with python-flint. The replay enumerates integral half-tapes through the proxy budget and directly reprices the matching residues. An independently constructed saturated HNF kernel, unimodular LLL change and exact rational LDL enumeration certify its entire physical first shell. The replay compares all ties; the planar envelope and arbitrary-direction theorem above are analytic results. [Replay](../../experiments/monic_sparse_companion.py)

| \(n\) | \(\gamma\) | constant columns | \(\lambda\) | physical minimum | ties |
|---:|---:|---|---:|---:|---:|
| 2 | 2 | \(2,3\) | 9 | 4 | 4 |
| 2 | −3 | \(6,9\) | 29 | 12 | 4 |
| 4 | 2 | \(4,10\) | 21 | 10 | 8 |
| 4 | 3 | \(0,0\) | 10 | 1 | 16 |
| 4 | 3 | \(2^{60}+37,2^{57}-9\) | 12531 | 12531 | 8 |
| 16 | 2 | \(10,20\) | 25 | 5 | 32 |

The six comparisons agreed on all 72 minimizing words.
