# Exact replay of a hidden binary coefficient metric in ring rank two

The replay recovers the coefficient Gram on two scrambled lattices from the physical Gram \(G\) and the integral matrix \(J\) for multiplication by \(\zeta_{2n}\). Both physical metrics mix the two ring coordinates. At degree eight the shortest vectors span only half the space, so the second successive-minimum grade requires a separate rank increase. [Graph theorem](SCALAR_GRAPH_CODE_SVP.md) · [Binary hull frames](BINARY_HULL_FRAME_RECOVERY.md) · [Executable](../code/experiments/hidden_binary_metric_graph.gp)

Run from the repository root with PARI/GP. The only local dependency is the [rational ellipsoid enumerator](../code/experiments/exact_gram_ball.gp).

```sh
gp -q -f -s 256M experiments/hidden_binary_metric_graph.gp
```

| Field degree \(n\) | Code dimension / hull dimension | Signed roots of the hull | Physical cap / vectors through cap, including zero | Squared minimum / signed minimizers | Squared successive minima |
|---:|---:|---:|---:|---:|---|
| 4 | 4 / 4 | 240 | 100 / 209 | 90 / 32 | 90 eight times |
| 8 | 5 / 3 | 32 | 396 / 33 | 384 / 16 | 384 eight times, 396 eight times |

## What the recovery checks

In written primal and dual bases, the code enumerates the integer ball through \(c=1/10\) in the pair Gram

\[
\begin{pmatrix}G/(2s)&-\rho I\\-\rho I&2sG^{-1}\end{pmatrix},\qquad \rho=63/64.
\]

The scale trials start from a rational approximation to \((\det G)^{1/(2n)}/2\), and move in both directions by powers of \(33/32\). When the span has dimension \(2n\) and projects isomorphically to the primal space, twice its slope gives a candidate coefficient Gram \(C\). In a native written-basis matrix \(B\), the two coefficient coordinates in the graph are \(u=Bx\) and \(z=2B^{-t}y\), so \(u=z\) gives \(2y=B^tBx\).

The binary hull in written coordinates is \(D=\{x\in\mathbb Z^{2n}: Cx\equiv0\pmod2\}\). The program enumerates all its squared-length-four vectors in \(C\) and selects mutually orthogonal \(J\)-orbits. Halving the vectors gives a frame \(F\). It verifies \(F^t C F=I\), integrality of \(2F\) and \(F^{-1}\), and that \(F^{-1}JF\) is a signed permutation. For \(H=F^tGF\) and \(A_s=H/s+sH^{-1}-2\rho I\), two exact checks certify the pair-ball separation

\[
2\max_i(A_s)_{ii}\le c,\qquad (1-\rho^2)I-2c A_s\succ0.
\]

Every doubled frame axis belongs to the graph and fits the cap by the first inequality. The quotient metric on the integral difference \(u-z\) is \((1-\rho^2)A_s^{-1}/2\). The second inequality excludes every nonzero difference. At degree four the first trial gives 241 points of rank eight. At degree eight one trial gives 17 points of rank eight before the eleventh gives 33 points of full graph rank sixteen. The accepted upper bounds for \(2\max_i(A_s)_{ii}\), rounded outward, are \(383/5000\) and \(199/2000\).

Every doubled frame axis belongs to the physical lattice, so \(T=4\max_i H_{ii}\) bounds all squared successive minima. An exact positive-definiteness test finds \(\ell>0\) with \(H\succ\ell I\). In both fixtures \(\lfloor T/\ell\rfloor=4\). A support recursion enumerates integer coefficient words through this bound, maintains the recovered binary parity checks, and tests the original physical energy. A separate direct enumeration in the original \(G\) verifies equality of the entire ball as sets of signed vectors. It also checks the ranks strictly below and at each reported grade. At degree eight these rank changes are \(0\to8\) at 384 and \(8\to16\) at 396. Pair-ball enumeration and the finite scale grid are substitutes for the graph theorem’s quantum filtration step in these two fixtures. Their running time does not establish an asymptotic bound.

## Fixture construction

Let \(S\) denote the signed negacyclic shift and let \(U=S+S^t\). Before a fixed unimodular change of basis, the lattice has basis \(\left(\begin{smallmatrix}D_0&0\\aD_0&2I\end{smallmatrix}\right)\). At degree four use \(D_0=I\) and \(a=I+S+S^2\). At degree eight use \(D_0=(I-S)^3\) and \(a=I+S\). The lattice indices in the hidden cube are 16 and 2048. The native physical metrics are

\[
 m\begin{pmatrix}bI+U&I+S\\ I+S^t&(b+d)I-U\end{pmatrix},
 \quad (b,d,m)=(24,0,1)\ \text{or}\ (32,1,3).
\]

They satisfy the spectral hypothesis of the theorem. For \(d=0\) the square of the perturbation from \(bI\) has diagonal blocks \(U^2+U+2I\) and zero off-diagonal blocks, hence its norm before squaring is at most \(\sqrt8\). Adding \(d=1\) costs at most one in operator norm. Both spectral condition numbers are therefore below \(9/7\). The solver sees neither these parameters nor the code, hull, native frame, or scrambling map. The program compares the recovered \(C\) to the planted \(B^tB\) only after recovery and pricing.
