# Certifying the padding in a coupled shortest-word search

For each fixed \(m\ge1\) there is an explicitly constructed integral marked family of ring rank \(m+2\) with normalized squared minimum
\[
                   \Theta_m((N/\log N)^{m/(m+2)}).
\]
On an arbitrary oblique input a successful comparison with the public padding ideal certifies the complete original first shell. This removes the untested class-minimum promise from the previous construction at a logarithmic cost in the padding scale. Removing that promise while allowing arbitrary canonical padding has a different consequence. Even a rank-four member can return a shortest word of any original canonical unary ideal. [The two-coordinate source, its first shell, and oblique reconstruction](A_SHARED_MONOMIAL_SHIFT_AT_THE_ORIGINAL_MINIMUM.md)

## An explicit lower bound

Let \(N=k^2\) be a growing dyadic square, \(R=\mathbb Z[X]/(X^N+1)\), and \(q_0\) its squared coefficient norm. Choose the least prime \(p\equiv1\bmod 2N\) and the least positive \(\omega\) with \(\omega^N=-1\bmod p\). Linnik's theorem gives \(p=N^{O(1)}\), so both choices are found by deterministic polynomial numerical searches. Put
\[
 b=\max\{j\ge0:p^j\le2^N\},\qquad
 J=\{f\in R:f(\omega^{2i+1})=0\bmod p,\ 0\le i<b\},
 \qquad t=\left\lfloor\frac{32N}{b+1}\right\rfloor+1.
\]
The comparison defining \(b\) uses integer powers. The evaluations are distinct and CRT gives \([R:J]=p^b\). Thus the squared determinant scale \(g(J)=[R:J]^{2/N}\) is at most four. Moreover \(b=\Theta(N/\log N)\) and \(t=\Theta(\log N)\). [Least-prime bound and the same odd-evaluation ideals](NEAR_DETERMINANT_DUAL_FRAMES.md)

Every nonzero member of \(J\) has grade at least \(b+1\). If its support modulo \(p\) has size \(s\in[1,b]\), its first \(s\) zero evaluations give a square Vandermonde system on the \(s\) distinct values \(\omega^{2a}\) for occupied positions \(a\), with nonzero column factors \(\omega^a\). This is impossible. A nonzero member of \(pR\) costs at least \(p^2>b\). Consequently \(t\mu(J)>32N\). The established negacyclic Lee bound even gives \(\mu(J)\ge2b+1\). Earlier split-window constructions certify complete shells at unary normalized minimum of order \(N/\log N\), and reciprocal windows also give canonical unimodular examples above the square-root scale. Here the elementary integral ideal serves as a guard on a different, coupled source whose first words need not be known in the written basis. [Odd-syndrome distance](../../NEGACYCLIC_LEE_GRAPH.md) · [Two-scale split ideals](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md) · [Canonical two-window ideals](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)

## The coupled certificate

Use the previously proved binary source \(T_D\), with \(D\subseteq[0,k)\), \(k/2\le|D|\le k\), and at least two even members. Write \(\eta=X^k\), \(d=|D|+1\), and \(M=8d^2-2d\). Its firsts are \((\eta^jz,z)\) for \(j\in D\), \(z\in\mu_{2N}\). Its squared first canonical slope exceeds \(32d^2/9\) for \(d\ge17\). On the orthogonal product \(P=J^m\) use the metric \(tq_0\) on each coordinate. Write \(\varepsilon(X)=1\) for reduction to \(\mathbb F_2\) and choose a nonzero \(R\)-linear \(\chi:P\to\mathbb F_2\). For example, reduction of the first coordinate is onto since \([R:J]\) is odd. Form
\[
 L=\{(w,z,u)\in T_D\oplus P:
               \varepsilon((w-z)/(1-\eta))=\chi(u)\}.
\]
Both readings are onto. The projection onto the binary space is the entire \(T_D\), and the projection onto the padding space is the entire \(P\). The pure padding section is \(P_0=\ker\chi\). At large \(N\), \(M<32N<t\mu(J)\). The complete original first shell is therefore
\[
           (\eta^jz,z,0),\qquad j\in D\cap2\mathbb Z,\quad z\in\mu_{2N}.
\]
The extra index in the orthogonal product is two. Since \(g(T_D)=\Theta(N)\), \(1\le g(J)\le4\), and \(t=\Theta(\log N)\), the normalized value is as claimed. [Native determinant estimate and binary quotient computation](A_SHARED_MONOMIAL_SHIFT_AT_THE_ORIGINAL_MINIMUM.md#recovering-the-unknown-shifts-in-an-oblique-basis)

For recognition, compute the marked canonical filtration from the supplied Gram. Each unary \(J\) is semistable with scale \(g(J)\), since its canonical filtration is marked and its ring rank is one. Hence \(P\) is semistable of scale \(tg(J)\). From \(2P\subset P_0\) and duality, the last squared slope of \(P_0\) is at most \(4tg(J)\le16t\). The actual quotient metric on \(L/P_0\) is the projection metric of \(T_D\), whose first slope exceeds \(16t\) for large \(N\). Thus the canonical prefix of ring rank \(m\) spans the padding. When testing an arbitrary input, one may try each proper prefix with complementary ring rank two.

For its rational space \(W\), project **every** original basis vector orthogonally onto \(W\), and compute the image lattice by HNF. Compare this full image with \((J^m,tq_0)\) by marked isometry. The intersection \(L\cap W=P_0\) on the displayed family has index two in this image and would give a different comparison. Independently project the original lattice onto \(W^\perp\) and verify the binary \(T_D\) chart by the earlier two-first reconstruction. Generate the complete projected shell directly from the verified model formula. For every projected first, take its unique representative with zero \(W\) component and test original lattice membership. Accept a nonempty list if the verified padding floor exceeds the projected first grade. On **every** accepted input, any nonzero word with nonzero padding costs more than that grade, by the isometry on the full image. All other words are precisely the zero-padding lifts that were tested at the projected first grade. This proves soundness on arbitrary inputs and completeness on this family. It does not require verifying \(\chi\) or computing \(\mu(J)\) exactly. [Binary physical ball solver](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md#acquiring-the-complex-line-in-ring-rank-two)

The deterministic reference construction uses a Vandermonde matrix with \(bN\) entries modulo \(p\). The ideal index satisfies \(\log_2[R:J]\le N\). Rational projections, intersections and comparison of Grams have polynomial written bit length. The bounded number of canonical-filtration, marked-isometry and homogeneous binary-ball calls, and all candidate-chart checks including failures, have bounded-error expected quantum cost \(2^{O_m(\log^2(2N))}\operatorname{poly}(\beta)\). Here \(\beta\) is the original written input length. A failed comparison yields no certificate from that prefix.

At \(N=4096\) the deterministic rule gives \(p=40961,\ \omega=12,\ b=267,\ t=490\). For \(|D|=62\), the binary grade is \(31626\), the padding bound is \(490\cdot268=131320\), and the separated slope bounds are \(16t=7840\) and \(32d^2/9=14112\). These values follow by trial division in the specified progression, testing \(\omega^{4096}=-1\bmod p\), and comparing integer powers.

## Why arbitrary canonical padding is a different problem

Return to the earlier version with arbitrary canonical \(I\bar I=R\) and any fixed positive integer padding weight \(t_0\), however large. Remove only the promised lower bound on \(\mu(I)\). Start with a canonical ideal \(I_{\rm in}\) of dyadic degree \(n\) in its normalized coefficient metric. Extend it to the least dyadic square \(N\ge\max(t_0n,n)\), enlarging a bounded number of initial cases if necessary. This increases the degree by at most a fixed factor. The extended ideal \(I=I_{\rm in}R_N\) is canonical, and the relative integral power basis splits its metric orthogonally into copies of \(I_{\rm in}\). Consequently \(\mu(I)=\mu(I_{\rm in})\le n\) by the unimodular Minkowski bound, and every first occupies just one original packet.

Use \(m=2\), \(\chi(u_1,u_2)=\varepsilon_I(u_1)\) for the nonzero mark-invariant residue on the first copy, and a public admissible \(D\), for instance all offsets. The second canonical copy is unrestricted. The binary projection has minimum \(M>t_0n\), while the unrestricted copy attains \(t_0\mu(I_{\rm in})\). Positivity and orthogonality now force every original first to have zero binary projection and precisely one nonzero padding coordinate of grade \(t_0\mu(I_{\rm in})\). Extracting its nonzero lower packet gives a shortest word of the original canonical ideal. In an oblique input basis the scalar extension is built as the indicated direct sum with the original mark at the wrap, and HNF on \(I/(1-X)I\) computes the required binary reading. The reduction uses no first word or first grade. It is deterministic polynomial in the original binary input, and still works if the entire binary chart and its first shell are supplied to the solver. This proves a one-call reduction of canonical unary SVP to this promise-free rank-four family, without asserting a complexity lower bound for either problem.
