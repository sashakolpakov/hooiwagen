# Bit cost of packing the rounded dyadic graph into one split-prime check

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), with the ordinary
coefficient norm. The coefficient reduction and dual-row construction
give a full \(L\subset R^r\) of index \(D\) and a rational field matrix
\(U\) such that \(x\in L\) exactly when \(Ux\in R^r\). In particular,
\(DU\) is integral. For any integral linear combination \(u\) of rows
of \(U\), let \(F(u)=R+\sum_j u_jR\). This fractional ideal has
\([F(u):R]\mid D\), since the map \(R^r/L\to F(u)/R\) induced by \(u\)
is surjective. [Coefficient reduction](COEFFICIENT_REDUCTION.md) ·
[Dual rows and rounding bounds](DYADIC_GRAPH_LIFT.md)

Use the feasible integer bound \(B\), coefficient error bound \(C=rn\),
and parameters \(a,K=1+a^2,\Delta,T=K(B+1/2)\) of the rounded graph,
so \(\Delta(B+2)<K/4\). Set
\[
 M=(1+a+C)\sqrt{T},\qquad
 b=\lfloor M D^{1/n}\rfloor+2,\qquad
 X>\max\{D,\ e^n,\ D(M\textstyle\sum_{j=0}^{r-1}b^j)^n\}.
\]
Integer upper bounds within a fixed factor at each root suffice for
choosing the parameters. Choose \(p>X\) with \(p\equiv1\bmod2n\)
and let \(P\) be the kernel of evaluating at a primitive \(2n\)-th
root modulo \(p\). Round \(pU\) coefficientwise to an integral matrix
\(A\) with \(E=A-pU\) of operator norm at most \(C\), and put \(H=aI+A\).
Impose on \((x,e)\in R^{2r}\) the single congruence
\[
               \sum_{i=0}^{r-1}b^i(e-Hx)_i\ \in P.
\]
This map surjects onto \(\mathbb F_p\) through the first \(e\)-track.

For a word of squared norm below \(T\), each residual
\(v_i=(e-(aI+E)x)_i\) satisfies \(\|v_i\|\le M\) and belongs to
\(F(U_i)\). Any nonzero element of that fractional ideal has
coefficient norm at least \(D^{-1/n}\), by ideal norm divisibility
and AM–GM on the embeddings. Put \(u=\sum b^i U_i\) and \(v=\sum b^i v_i\).
The congruence gives
\[
 v=\sum_i b^i(e-Hx)_i +pux\ \in P F(u).
\]
Here \(R\subseteq F(u)\) and \(pR\subseteq P\). A nonzero \(v\) would
have absolute field norm at least \(p/[F(u):R]\ge p/D\). Parseval and
AM–GM give \(\lvert N(v)\rvert\le\|v\|^n\le(M\sum b^i)^n<p/D\).
Thus \(v=0\). If \(j\) were the largest index with \(v_j\ne0\), then
\[
 b^jD^{-1/n}\le b^j\|v_j\|
       \le M\sum_{i<j}b^i < b^j M/(b-1),
\]
contradicting the choice of \(b\). Thus every \(v_i=0\).
Now \(pUx=Hx-e\) is integral. As \(DUx\) is also integral and
\(\gcd(p,D)=1\), we have \(x\in L\).

Conversely each \(x\in L\) with \(q(x)\le B\) gives the genuine word
\((x,(aI+E)x)\), since its difference from \(Hx\) is \(-pUx\).
Its squared cost lies between \((K-\Delta)q(x)\) and
\((K+\Delta)q(x)\). The original strict gap puts it below \(T\),
puts every other genuine grade above \(B\) beyond \(T\), and orders
the low integral grades strictly. Each shortest output projects to
a shortest input. The argument permits rounding to break ties.

The prime can be chosen with
\(\log p=O_r(\log D+n\log(2+M))\). Both the modulus and the
congruence are written with polynomially many bits. In particular,
\(D=\exp(O(n))\) and \(M=\operatorname{poly}(n)\) need at most
\(O_r(n\log n)\) prime bits. The fractional ideal for the *single
packed row* pays one factor of \(D\) outside the field norm. The
radix separation uses the entire norm of a nonzero row residual.

For an unconditional expected-polynomial-time prime sampler, sample
the progression \(1\bmod2n\) in \([X,2X]\), using verified primality.
Interleave an exhaustive scan of this same interval, and double it
only if the scan certifies that it is empty. The Siegel–Walfisz
theorem and \(2n=O(\log X)\) give at least
\(\Omega(X/(\varphi(2n)\log X))\) primes per interval for all
sufficiently large \(X\), uniformly. Thus \(O(\log X)\) samples
suffice in expectation there. Only finitely many small ranges can
require doubling, giving the bit bound on *every* execution without a
numerical threshold in the code. A random nonzero residue raised to
\((p-1)/(2n)\) has order \(2n\) with probability one half; check
\(\omega^n=-1\). [Prime theorem in progressions](https://kskedlaya.org/ant/chapter-11.html)

The kernel has ring rank \(2r\) and index \(p\). Removing the other
coefficients by integral column operations using the first \(e\)
coefficient gives its module type \(R^{2r-1}\oplus P\); the column
operations need not preserve the metric. All \(2r\) field weights
are nonzero, since a vanishing weight would put a coordinate monomial
of squared norm one in the kernel whereas every nonzero genuine lift
has squared norm at least \(1+(a-C)^2>1\). At \(r=1\) there are two
tracks with a nonzero evaluation slope. This leaves the coefficient
SVP for a *single track* native split-prime ideal as a distinct
problem. The result is a search reduction, and supplies no algorithm
for its exact target.
