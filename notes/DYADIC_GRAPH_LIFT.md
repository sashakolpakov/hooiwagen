# Exact SVP reduces to one free graph over a power-of-two modulus

Write \(R=\mathbb Z[X]/(X^n+1)\), with \(n\) a power of two, and \(q(x)=\sum_{ij}x_{ij}^2\) in its coefficient basis. A **systematic graph lattice** is
\[
 \Gamma_H(Q)=\{(x,e)\in R^r\oplus R^r:e\equiv Hx\pmod {QR^r}\}.
\]
Its basis over \(R\) is given by the columns of \(\left(\begin{smallmatrix}I&0\\H&QI\end{smallmatrix}\right)\).

**Theorem.** At fixed \(r\), a deterministic polynomial-time reduction sends any integral invariant exact-SVP instance of ring rank \(r\), including a nonfree module, to one \(\Gamma_H(Q)\) of ring rank \(2r\) with the ordinary coefficient norm. The conductor stays fixed, \(Q\) is a power of two, and \(H\equiv I\pmod {2R}\). In particular \(H\) is invertible over \(R/QR\). Every output shortest vector decodes to an input shortest vector. For any fixed \(\varepsilon>0\) one can also require \(\lambda_1(\Gamma_H(Q))< Q^\varepsilon\), where \(\lambda_1\) denotes length. All these bounds charge the bits of \(Q\).

Thus a uniform quasipolynomial exact solver for this graph family would prove the unrestricted statement. A solver of cost \(n^{O(\log^*n)}\operatorname{poly}(S)\), for fixed rank and input length \(S\), would transfer with the same type of bound. The reverse reduction is inclusion. In ring rank one the output is a standard rank-two NTRU lattice with a unit multiplier.

## Encode the module with \(r\) checks

First use the deterministic [coefficient reduction](COEFFICIENT_REDUCTION.md). It gives a full submodule \(L\subset R^r\) with the coefficient metric and a decoder for its shortest vectors. All value identities below refer to this coefficient instance. Put \(D=[R^r:L]\), \(T=L^*/R^r\), where the star denotes Euclidean dual. Then \(|T|=D\), \((D)T=0\), and the dual is scalar-stable. For \(D=1\) use zero checks. Otherwise put \(N=rn\) and take the \(N\) vectors \(v_i\) of an integer basis of \(L^*\).

For each \(r\)-subset \(J\) of these vectors form
\[
 V_J=R^r+\sum_{j\in J}Rv_j,\qquad
 \mathfrak a_J=\{a\in R:aL^*\subseteq V_J\}.
\]
At every prime ideal \(\mathfrak p\), the localization of \(L^*\) is free of rank \(r\) over the discrete valuation ring \(R_\mathfrak p\). The fiber of \(T\) has dimension at most \(r\). Some \(J\) spans it and generates \(T_\mathfrak p\) by Nakayama's lemma. Equivalently, \(\mathfrak p\nmid\mathfrak a_J\). We glue these possibly different choices without factoring \((D)\).

Start with \(\mathfrak h=(D)\). For each \(J\) split the unassigned ideal into
\[
 \mathfrak h_{\rm bad}=\mathfrak h+\mathfrak a_J^{\,b},\qquad
 \mathfrak h_{\rm good}=\mathfrak h/\mathfrak h_{\rm bad},\qquad
 b=n\lceil\log_2 D\rceil .
\]
Every valuation of \(\mathfrak h\mid(D)\) is at most \(b\). Hence the bad factor keeps precisely the full primary powers of \(\mathfrak h\) at which \(J\) fails; the two factors are coprime. Assign the good factor to \(J\) and continue with the bad factor. Every prime is eventually assigned. The Chinese remainder idempotents of the assigned factors modulo \((D)\) glue the tuples coordinatewise to \(r\) elements \(\beta_1,\ldots,\beta_r\) generating \(T\).

All tests are integer-lattice computations in the power basis. Generate \(V_J\) by Hermite normal form from the scalar rotations. Compute \(\mathfrak a_J\) by imposing \(av_i\in V_J\) for each \(i\). Likewise the integral quotient of the nested invertible ideals above is obtained by imposing \(a\mathfrak h_{\rm bad}\subseteq\mathfrak h\). The powers \(\mathfrak a_J^b\) contain \((D^b)\), giving polynomial bit bounds on their reduced bases. There are at most \((rn)^r\) tuples. One can verify the output by comparing \(R^r+\sum_iR\beta_i\) with \(L^*\) in Hermite normal form.

Let \(U_{ij}=\overline{\beta_{i,j}}\), using representatives in the rational coefficient space. For \(x\in R^r\),
\[
 x\in L\quad\Longleftrightarrow\quad Ux\in R^r.
\]
The coefficients of \((Ux)_i\) are precisely the pairings with the scalar rotations of \(\beta_i\), up to their order and signs. For each row put \(F_i=R+\sum_j U_{ij}R\). The row map \(R^r/L\to F_i/R\) is onto, so \([F_i:R]\mid D\). For \(0\ne y\in F_i\), inclusion \((y)\subset F_i\) gives \(|N(y)|\ge1/[F_i:R]\). The arithmetic–geometric mean inequality on the embeddings and Parseval in the coefficient basis give the separation
\[
                       \|y\|\ge D^{-1/n}.                         \tag{1}
\]

## An unscaled graph with a unit multiplier

Take an integer threshold \(B\ge1\). For exact optimization use the squared length of any supplied nonzero basis vector of \(L\) as a feasible \(B\). Define
\[
 C=rn,\qquad a=2^{\lceil\log_2(16C(B+2))\rceil},\qquad
 K=1+a^2,\qquad \Delta=2aC+C^2,\qquad T_0=K(B+1/2).
\]
Then \(\Delta(B+2)<K/4\). Choose a dyadic \(Q\) satisfying
\[
          Q>D^{1/n}(1+a+C)\sqrt{T_0}.                            \tag{2}
\]
If a short-key promise is wanted, also impose \(Q^{2\varepsilon}>T_0\), using a fixed rational lower bound for \(\varepsilon\) if necessary. All choices can use integer-power comparisons.

Round each coefficient of \(QU\) to the nearest integer of its prescribed parity so that \(A\equiv I\bmod 2R\). Set \(E=A-QU\) and \(H=A+aI\). Each coefficient error is at most one. Each negacyclic convolution error block has operator norm at most its coefficient \(\ell_1\) norm \(n\). The full operator satisfies \(\|E\|_{\rm op}\le C\). Since \(a\) is even, \(H\equiv I\bmod2R\); a finite geometric series in \(I-H\) gives its inverse modulo \(Q\).

For \(x\in L\) its intended lift is \((x,e)\) with \(e=(aI+E)x=Hx-QUx\), which is integral. Its energy satisfies
\[
       |q(x,e)-Kq(x)|\le\Delta q(x).                              \tag{3}
\]
In particular, if \(q(x)\le B\), this energy is strictly below \(T_0\).

Conversely, consider any graph vector of energy below \(T_0\) and write \(e=Hx-Qz\), \(z\in R^r\). Then
\[
  \|Ux-z\|=\|e-(aI+E)x\|/Q
       \le (1+a+C)\sqrt{T_0}/Q<D^{-1/n}.
\]
Each component lies in \(F_i\). By (1) they all vanish. Thus \(x\in L\) and the completion is the intended one. A nonzero low vector has \(x\ne0\). By (3) it also has \(q(x)\le B\), since \((K-\Delta)(B+1)>T_0\). This proves decision equivalence even for an infeasible \(B\).

If \(B\) is feasible, the new minimum \(\nu\) is below \(T_0\). Equation (3) and the strict margin put each low energy within \(K/4\) of \(Kq(x)\). The intervals for successive integer \(q(x)\) are disjoint and ordered. Hence every graph minimizer projects to a minimizer of \(L\), and
\[
                      \mu(L)=\left\lfloor\frac{2\nu+K}{2K}\right\rfloor.
\]
Different original minimizers can have different rounding errors. The construction needs only one returned witness. The bit lengths of \(a,Q,H\) are polynomial in the input size at fixed \(r,\varepsilon\). Forming and decoding the graph adds \((rn)^{O(r)}\operatorname{poly}(S)\) work to one exact solver call.

For the index-\(p\) ideal \(I_\omega=\{x:x(\omega)=0\bmod p\}\), take the check \(U=p^{-1}\sum_{j<n}(\omega^{-j}\bmod p)X^j\). Its product with \(x\) modulo integers has coefficients \(\omega^{-i}x(\omega)/p\bmod1\), with residues interpreted in \(\mathbb F_p\). For \(2^{n/4}\le p<2^{n/4+1}\), use \(B=n/4+1\) at sufficiently large \(n\). Conditions (2) and \(Q>T_0\) admit \(Q=O(n^5)\). This replaces an exponential **numerical** odd prime by a polynomial numerical power of two and preserves the exact shortest-vector answer. For general input heights the modulus bound is on \(\log Q\).

## What the published rank-two algorithm returns

For \(r=1\), enlarge \(Q\) to exceed \(T_0\). A shortest graph vector then has length below \(\sqrt Q\). All low vectors belong to the same saturated \(R\)-line
\[
       \{(x,(a+E)x):x\in L\}.
\]
Indeed the graph intersects the rational line \(e=(a+E)x\) precisely at these points. The published rank-two theorem computes generators of the saturated line in this short-key regime. A basis for that line leaves the exact minimum of its induced metric to be found. This reduction exhibits that distinction on arbitrary rank-one inputs. [Theorem D(b) and its NTRU implication](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L536)

## An exact integral Hadamard step

Because \(H\equiv I\bmod2R\), for every graph word the two coordinates
\[
                 w=(x+e)/2,\qquad z=(e-x)/2
\]
are integral. Put \(P=(H-I)/2\). This is a bijection onto the full module
\[
               (I+P)z\equiv Pw\pmod{(Q/2)R^r},                   \tag{4}
\]
with inverse \(x=w-z,\ e=w+z\). The parallelogram identity gives \(q(w,z)=q(x,e)/2\), so a shortest witness transports in either direction. The column blocks of \([-P\mid I+P]\) sum to \(I\). Over the local ring \(R/(Q/2)R\), reduction at \(1-X\) therefore has full row rank. Permute \(r\) pivot columns to the last positions and invert their unit minor. Equation (4) is again systematic, at modulus \(Q/2\), and the column permutation preserves the norm.

The child contains an odd-norm word at every rank. For a standard basis vector \(u\), take \((w,z)=((I+P)u,Pu)\). It satisfies (4) exactly, and its squared norm equals \(q(u)\bmod2\). A lattice whose coordinates are paired equally modulo two on every word has only even norms. Thus no integral isometry restores that whole-lattice condition.

An alternative rounding prescription enables a single exact step removing many bits. On an existing input, a norm-one basis test recognizes every prefix that can be divided out by a coefficient-lattice similarity. [Multi-bit fold and total cost](CYCLOTOMIC_SIMILITUDE.md)

On rank-one odd-index inputs the obstruction applies even to an **individual minimum** and a word-dependent scalar alignment. Its decoded \(x\) is nonzero modulo \(2R\), since otherwise \(x/2\in L\) by odd index. With \(4\mid Q\), (4) implies \(z\equiv Px\bmod2R\) and \(w=x+z\). For every unit \(u\in R/2R\),
\[
 w-uz\equiv [1+(1-u)P]x\not\equiv0\bmod2R .
\]
Indeed the bracket is \(1\) in the residue field \(\mathbb F_2\), hence a unit. In particular rotating either row by any scalar root cannot make a second paired half-sum integral on a shortest word. This leaves other transformations and multiword interference open.

## Lean scope

Lean checks nearest-integer recovery, the low-energy implication for (3), and the integral energy and parity identities for the Hadamard fold. It also checks a scaled variant with coordinates \((s x,e)\), \(e\equiv Ax\bmod Q\), for which \(e=Ex\) on low words. Its energy belongs to \([s^2q(x),s^2(q(x)+1))\) if \(s^2>C^2B\). The formal coordinate-separation lemma uses \(Q^2D^{-2/n}>2(s^2+C^2)(B+1)\), available by increasing the dyadic modulus. The module construction, the norm estimate (1), and the unscaled graph separation are mathematical proofs in this note. The exact replay separately enumerates complete graph balls at four thresholds, including two infeasible thresholds. [Formal proofs](../formalization/DyadicGraphLift.lean) · [Exact graph replay](../code/experiments/dyadic_graph_lift.py)
