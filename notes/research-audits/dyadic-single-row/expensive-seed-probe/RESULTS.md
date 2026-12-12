# An interval of expensive states whose marked coset contains a shortest vector

Alexander Kolpakov

Two adjacent rounded states of squared energies **51 and 139** generate a marked affine coset containing a source vector of squared energy **1**. The determinant guarantee with \(\gamma=3/2\) reaches the full requested cap \(B=1\). The example uses the triangular Cholesky compiler on an invariant Gram in its native dyadic power basis. The search used known affordable words to locate candidate intervals. Its output is an existence certificate for extrapolating from expensive states. [Protocol](protocol.md) · [Source](../../../../code/research-audits/dyadic-single-row/expensive-seed-probe/probe.py) · [Full ledger](../../../../code/research-audits/dyadic-single-row/expensive-seed-probe/results.json) · [Interval algorithm](../ROUNDED_RAY_INTEGER_HULL.md)

## Certificate in degree four

Let \(J\) denote the standard negacyclic shift, \(J(x_0,x_1,x_2,x_3)=(-x_3,x_0,x_1,x_2)\), and put \(S=J+J^{\mathsf T}\). Use \(G=17I+12S\). In this degree \(S^2=2I\), so \(G=(3I+2S)^2\) and \((3I+2S)^{-1}=3I-2S\) is integral. The minimum is one and its entire shell consists of the images of the eight signed axes under \(3I-2S\).

Truncating the lower Cholesky factor of \(G^{-1}\) after multiplying by \(T=16\), and adjoining the prescribed superdiagonal, gives
\[
 M=\begin{pmatrix}
 65&1&0&0&0\\
 -46&46&1&0&0\\
 0&-65&5&1&0\\
 46&46&-3&3&1
 \end{pmatrix},\qquad v=(1,-65,3036,-19405,70267)^{\mathsf T}.
\]
Here \(Mv=0\), the last four columns have determinant one, and the first entry of \(v\) is one. For \(M^+=M^{\mathsf T}(MM^{\mathsf T})^{-1}\) the largest diagonal entry of \(M^+G^{-1}(M^+)^{\mathsf T}\) is
\[
 \frac{114037529477791871}{28336743947510570896}<\frac{1}{64}.
\]
Thus \(\|M^+x\|_\infty<1/8\) for every \(G[x]\le1\). This certifies the smaller scale actually used. The universal height-based scale was outside the frozen test.

Set \(s=579/38810\), \(V=70267=\max_i|v_i|\), and \(I=(s-1/(8V^2),s+1/(8V^2))\). Any two distinct half-integer rounding walls differ by at least \(1/(4V^2)\), since their reduced denominators are at most \(2V\). Only the coordinate of velocity \(-19405\) crosses at \(s\). Evaluating \(M\operatorname{round}(tv)\) on its left and right gives, respectively,
\[
 y_- =(-1,-1,1,0),\quad G[y_-]=51,\qquad
 y_+=(-1,-1,0,-3),\quad G[y_+]=139 .
\]
These are all the strict states in \(I\). At \(g=y_+-y_-=(0,0,-1,-3)\), the marked direction is \(C\mathbb Z^4\), where \(C=[g,Jg,J^2g,J^3g]\). Its index is \(82=3^4+1\) and \(\det(C^{\mathsf T}GC)=6724\). Its real span is the full space. The squared normalized determinant is \(6724^{1/4}=\sqrt{82}>9/4=\gamma^2 B\), as required for the unary determinant radius test.

The true minimum \(w=(-3,2,0,-2)=-(3I-2S)e_0\) satisfies \(y_+=w+C(0,1,-1,0)^{\mathsf T}\). It belongs to the enlarged affine coset and has no strict representative inside \(I\). Its first coordinate differs from that of \(y_+\), whereas the unmarked jump \(g\) has first coordinate zero. Scalar closure of the jump direction is essential for this witness.

## All frozen cases

A case is one metric and one cap. The repeated cube control was prescribed twice. For each case the membership search tests \(w+Cu\) against strict cells using every affordable nonzero \(w\), eligible wall types, and \(1\le\|u\|_2^2\le4\), up to the first witness. A decline exhausts that bounded menu. Five caps had an empty nonzero source ball. In the table each successful entry gives the energy of the affordable word, followed in parentheses by the two strict-state energies.

| \(a\) | \(b\) in \(G=aI+bS\) | \(B=a\) | \(B=1\) |
|---:|---:|---|---|
| 1 | 0 | decline | decline |
| 2 | 1 | decline | empty |
| 3 | 2 | decline | decline |
| 5 | 3 | decline | empty |
| 7 | 4 | decline | empty |
| 10 | 7 | 4 (364, 270) | empty |
| 17 | 12 | 15 (943, 1209) | **1** (51, 139) |
| 3 | −2 | decline | decline |
| 10 | −7 | **2** (204, 326) | empty |
| 17 | −12 | 9 (1043, 771) | **1** (30, 47) |

All 20 cases completed. Six produced witnesses, three of which attained the true source minimum. The full run took 9.45 seconds locally, including 49 scale trials, 3,122,324 source-box points and 113 distinct wall types counted across cases. Ninety-five case/type combinations passed the determinant test. Among 1,159,327 affine proposals, 1,079,230 had an empty strict cell, 80,091 had different boundary types at both ends, and six produced the witnesses above. No timeout or execution error occurred. The ledger gives every tested scale, exact wall grid denominator, source shell count, trial count by direction and successful rational interval. No quantum computation or period sweep was used.

For a reproduction that leaves the saved ledger intact, copy protocol.md and probe.py to an empty directory and run probe.py there with Python and SymPy. The interpreter and package versions are recorded in results.json.

| File | SHA-256 |
|---|---|
| protocol.md | 260e485500199dbde95f2e1fe635c6a86264aa5e3e918818400750ad6a9eba6a |
| probe.py | 1cb5c7c0871d38ed53e8e1edc0c73e87ecb24160181dc9d09c2f5e599e93a105 |
| results.json | 6ba45e4d1bf114356ca480da8805e747f4890bfd3818de1d496176b729729502 |
