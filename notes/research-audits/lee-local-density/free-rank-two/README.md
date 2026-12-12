# Two generators and the cost of a fractional tag

These exact finite checks use \(R=\mathbb Z[X]/(X^{128}+1)\), \(p=257\), and \(\omega=3\) of order 256 modulo \(p\). For a divisor \(Q\mid128\), let \(I\) be the homogeneous ideal defined by even coefficient sums in every class modulo \(Q\) and \(k\) zero evaluations at \(\omega,\omega^3,\ldots,\omega^{2k-1}\). Its index is \(2^Qp^k\), since these distinct odd-prime checks are independent and the binary quotient has order \(2^Q\).

## A free basis

Set \(c=2p\) and choose \(g\) reducing to \(1-X^Q\) modulo two and to the product of the \(k\) selected linear factors modulo \(p\). Then \(I=(c,g)\). Indeed the two ideals agree modulo \(2pR\), using the binary and odd Chinese-remainder factors, and both contain \(2pR\). As ideals \((c)I^{-1}+(g)I^{-1}=R\). Decomposing 1 in this sum gives \(A,B\in I^{-1}\) such that \(cA+gB=1\). The matrix
\[
   M=\begin{pmatrix}c&g\\-B&A\end{pmatrix},\qquad
   M^{-1}=\begin{pmatrix}A&-g\\B&c\end{pmatrix}
\]
therefore identifies \(R^2\) with \(I\oplus I^{-1}\). For the reverse inclusion every entry of \(M^{-1}(z,y)\) is integral when \(z\in I\) and \(y\in I^{-1}\). For a prescribed rational shear \(S(z,y)=(z-\lambda y,y)\), the basis becomes \(SM\), with inverse \(M^{-1}S^{-1}\).

PARI/GP computes both ideals from the given polynomials, independently forms the local-factor product, solves the decomposition by ideal arithmetic, and verifies both matrix identities. For \(\lambda=(1+X)/2\), it also checks integrality and reconstruction for every one of the 256 ordinary basis vectors of the sheared module in each of the first two cases below. This shear tests the general algebraic formula. The actual metric and integer-tag first shell are separate computations. [Basis check](../../../../code/research-audits/lee-local-density/free-rank-two/check_basis.gp)

## Exhausting fractional tag classes

In the coefficient inner product \(R\) is its own dual and \(I^\#=\overline{I^{-1}}\). Conjugation preserves the coefficient norm. A dual vector modulo \(R\) has the coordinate formula
\[
  y_j=\frac{b_{j\bmod Q}}2
       +\frac1p\sum_{t=0}^{k-1} u_t\omega^{(2t+1)j}\pmod 1,
\]
with \(b_i\in\{0,1\}\) and \(u_t\in\mathbb F_p\). These are the duals of the independent defining checks, giving all \(2^Qp^k\) classes exactly once. For a fixed odd label \(u\), multiply the coordinate residues by \(2p\), and let \(z_j\) be their distances to \(2p\mathbb Z\) when all binary offsets are zero. Toggling one binary offset replaces each \(z_j\) in that block by \(p-z_j\). Thus the optimal binary offsets are found by comparing two exact integer sums of squares in each of \(Q\) blocks. This also accounts for all integral translations. With \(u=0\), the least nonzero binary class costs \(128/(4Q)\).

The replay enumerates all odd labels and certifies the minimizing fractional word by conjugating its coordinates and testing multiplication by \(c\) and \(g\). It uses \(p^k\), rather than \(2^Qp^k\), iterations up to batching. The computation is specific to the written low-degree fixtures. [Fractional tag check](../../../../code/research-audits/lee-local-density/free-rank-two/check_fractional.py)

| \(Q,k\) | \([R:I]\) | Pure dyadic minimum | Minimum with odd component | Minimum on \(I^{-1}\setminus R\) |
|---|---:|---:|---:|---:|
| \(2,1\) | 1,028 | 16 | \(2556/257\) | \(2556/257\) |
| \(4,2\) | 1,056,784 | 8 | \(2017/257\) | \(2017/257\) |
| \(32,2\) | 283,678,294,933,504 | 1 | \(1460/257\) | 1 |

The first case excludes every fractional tag through squared base cost three when its tag weight is one; the second does so through cost five. Both gaps also exceed the next integer base grade. In the last case the fractional tag cost alone cannot exclude the old degree-128 cutoff of five. The table neither determines that fixture's whole sheared first shell nor claims a growing-degree enumeration algorithm.

From the repository root run

~~~sh
gp -q -s 256000000 research-audits/lee-local-density/free-rank-two/check_basis.gp
python3 -B research-audits/lee-local-density/free-rank-two/check_fractional.py
~~~
