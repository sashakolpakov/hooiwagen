# Exact CVP for a binomial modulus and a small subfield row

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[\zeta_{2n}]\), \(t\ge2\) an integer, and \(Q=t^n+1\). Given \(A,s\bmod Q\) and rational power-basis targets \(X,Y\), minimize
\[
        q(x-X)+q(y-Y),\qquad x(t)+Ay(t)=s\bmod Q,\quad x,y\in R,     \tag{1}
\]
where \(q\) is the ordinary squared coefficient norm. The homogeneous SVP variant has \(s=X=Y=0\) and requires \((x,y)\ne(0,0)\).

Choose a dyadic \(d\mid n\), set \(e=n/d\), \(\eta=\zeta_{2n}^e\), \(E=\mathbb Q(\eta)\), \(O=\mathbb Z[\eta]\). This includes \(d=1\), where \(\eta=-1\). A certificate is an \(E\)-line represented by \((a,b)\in O^2\) with \(a(t^e)\) a unit modulo \(Q\) and \(b(t^e)=A a(t^e)\bmod Q\). Write
\[
     J=aO+bO,\qquad S=a\bar a+b\bar b,\qquad
     h=\frac{N_{E/\mathbb Q}(S)^{1/d}}{N(J)^{2/d}} .
\]
The height is unchanged by nonzero \(E\)-rescaling that keeps the row integral. Also \(h\ge1\) by comparison with any nonzero entry and its principal ideal.

**Theorem.** There is a deterministic input-only exact algorithm for (1) and for homogeneous SVP whose work, for every such certificate, is at most
\[
        [C d(1+h/t)]^{O(d)}\operatorname{poly}(\beta),                 \tag{2}
\]
where \(\beta\) is the written input bit length and \(C\) is absolute. It returns the physical coefficient witness and exact squared cost. It may try all standard subfields and all relative signed track rotations within this bound. The number of states per block in the certificate algorithm is independent of the number \(e\) of blocks. In particular (2) is polynomial when \(d=O(\log n/\log\log n)\) and \(h/t\le(2d)^{O(1)}\). It is \(n^{O(\log n)}\operatorname{poly}(\beta)\) whenever \(d[\log(2d)+\log(1+h/t)]=O(\log^2 n)\). Arbitrary polylogarithmic bounds on both parameters give the more general \(\exp(\operatorname{polylog}n)\operatorname{poly}(\beta)\).

## Recover the row

Evaluation on \(O\) has kernel \(\mathfrak m=(t^e-\eta)O\), of norm \(Q\). Evaluation is onto \(\mathbb Z/Q\mathbb Z\), and the field norm of the generator is \((t^e)^d+1=Q\). Similarly evaluation on \(R\) has kernel \((t-\zeta_{2n})R\). These statements allow composite \(Q\). Since \(a\) has unit residue, \(J+\mathfrak m=O\).

Compute an integer basis of the \(2d\)-dimensional row lattice
\[
       \mathcal D=\{(c,f)\in O^2 : f(t^e)=A c(t^e)\bmod Q\}.
\]
If \((c,f)\notin E(a,b)\), its nonzero minor \(af-bc\) belongs to \(J\cap\mathfrak m=J\mathfrak m\). Hence its absolute norm is at least \(N(J)Q\). At each embedding \(\tau\), \(|\tau(af-bc)|^2\le\tau(S)(|\tau c|^2+|\tau f|^2)\). Parseval and AM–GM give \(q(c)+q(f)\ge Q^{2/d}/h\).

The saturated line \(O^2\cap E(a,b)=(a,b)J^{-1}\) lies in \(\mathcal D\), since \(b-Aa\in J\mathfrak m\). Multiplication by \(S\) has determinant \(N(S)\) on \(O\), and \(J^{-1}\) has covolume \(1/N(J)\) in the orthonormal power basis. The saturated line thus has coefficient covolume \(h^{d/2}\), and Minkowski's cube bound gives squared minimum at most \(d h\). If
\[
                             d h^2<Q^{2/d},                          \tag{3}
\]
every shortest vector of \(\mathcal D\) determines the certificate line. Find one by exact SVP, take its \(E\)-span and intersect with \(O^2\) by rational and integer linear algebra. Check that the saturated basis rows all lie in \(\mathcal D\). The gcd of their first residues together with \(Q\) is one because the line contains the original unit-residue row. An integer Bézout combination gives a representative with first residue one. A proposed line passing these two tests gives a valid decoder irrespective of (3), using only ideal bases and arithmetic modulo the given integer \(Q\). [Related projective row recovery](ONE_PLACE_SUBFIELD_SVP.md)

## Exact local prices and the cyclic states

Write \(\zeta=\zeta_{2n}\) and take \(s'=a s\) using an integer representative of \(s\). Equation (1) is equivalent to
\[
                    ax+by=s'+(t-\zeta)u,\qquad u\in JR.              \tag{4}
\]
Indeed \(JR+(t-\zeta)R=R\) by the unit residue of \(a\), so their intersection is \((t-\zeta)JR\). In the other direction, reducing (4) and cancelling \(a(t^e)\) yields (1). Expand every quantity in \(R=\bigoplus_{j<e}\zeta^j O\), for which \(JR=\bigoplus_{j<e}\zeta^j J\). Each row image \(F_j\) belongs to \(J\) and has the explicit form
\[
      F_0=s'_0+t u_0-\eta u_{e-1},\qquad
      F_j=s'_j+t u_j-u_{j-1}\quad(1\le j<e).                       \tag{5}
\]
The power-basis blocks are orthogonal in the coefficient metric.

On \(J\) and \(J^{-1}\), respectively, use the rational squared norms
\[
       q_-(z)=d^{-1}\operatorname{Tr}(z\bar z/S),\qquad
       q_+(v)=d^{-1}\operatorname{Tr}(S v\bar v).
\]
Given \(F_j\), solve \(ac+bf=F_j\) in \(O^2\) by integer linear algebra, possible by the definition of \(J\). All local solutions are \((c+bv,f-av)\) for \(v\in J^{-1}\). Their minimal squared distance to \((X_j,Y_j)\) equals
\[
  q_-(F_j-aX_j-bY_j)
       +\min_{v\in J^{-1}}q_+\!\left(v-
           \frac{\bar b(X_j-c)-\bar a(Y_j-f)}{S}\right).             \tag{6}
\]
This is the orthogonal splitting into the row and its kernel at each embedding. One degree-\(d\) exact CVP prices the edge in (5) and returns a minimizing pair. The second term in (6) always lies in \([0,\rho_+^2]\), where \(\rho_+\) is the covering radius of \(J^{-1}\) in \(q_+\).

Write \(\lambda_\pm,\rho_\pm\) for the shortest length and covering radius in the two metrics. Their covolumes are \(h^{-d/2}\) and \(h^{d/2}\), in the order \(-,+\). For \(0\ne z\in J\), the inequality \(|N(z)|\ge N(J)\) and AM–GM give \(\lambda_-\ge h^{-1/2}\). Minkowski's cube bound in either lattice gives \(\lambda_\pm\le\sqrt d\,h^{\pm1/2}\). The \(d\) rotations of any shortest vector by \(1,\eta,\ldots,\eta^{d-1}\) are independent and equally long. Nearest-plane rounding in their sublattice incurs squared error at most one quarter of the sum of the squared Gram–Schmidt lengths, each at most \(\lambda_\pm^2\). Thus
\[
              \rho_-\le\frac{d}{2\sqrt h},\qquad
              \rho_+\le\frac{d\sqrt h}{2}.                           \tag{7}
\]

## A state radius independent of the cycle length

Use the continuous center \(u^*=(t-\zeta)^{-1}(aX+bY-s')\). On the \(e\) blocks let \(V\) denote the shift in (5), including its multiplier \(\eta\) at the seam. It is an isometry in the direct sum of the \(q_-\) metrics. For \(\delta=u-u^*\), the sum of row costs in (6) is \(\|(tI-V)\delta\|_-^2\). For example, rounding all \(u^*_j\) within \(\rho_-\) gives an incumbent through \(e((t+1)^2\rho_-^2+\rho_+^2)\). Local optimality gives a tighter bound for every individual state.

Assume \(e\ge2\), and fix all states except \(u_j\) at an optimum. Since
\[
 (tI-V)^*(tI-V)=(t^2+1)I-t(V+V^*),
\]
the part of the row cost varying with \(u_j\) is \((t^2+1)\|u_j-c_j\|_-^2\), where
\[
                 c_j=u_j^*+\frac{t}{t^2+1}[(V+V^*)\delta]_j .
\]
Both neighbors are held fixed, including when \(e=2\). Replacing \(u_j\) by its nearest \(J\)-point to \(c_j\) affects at most two fiber costs in (6). Their total can increase by at most \(2\rho_+^2\). Consequently every optimal state has
\[
 \|u_j-c_j\|_-\le\sqrt{\rho_-^2+\frac{2\rho_+^2}{t^2+1}} .
\]
If \(D=\max_j\|\delta_j\|_-\), the displacement \(\|c_j-u_j^*\|_-\) is at most \(2tD/(t^2+1)\). Rearranging yields
\[
           D\le\frac{t^2+1}{(t-1)^2}
                      \sqrt{\rho_-^2+\frac{2\rho_+^2}{t^2+1}}
             \le \frac{4d(1+h/t)}{\sqrt h} .                        \tag{8}
\]
The last inequality uses (7) and \(t\ge2\). This comparison allows nearby integer changes on the actual cycle and holds for arbitrarily large rational targets.

For homogeneous SVP take \(s'=0\). At \(u=0\) the kernel splits orthogonally across the blocks, so its best nonzero value is \(\lambda_+^2\), attained in a single block. Thus at any optimum
\[
        (t-1)\|u\|_-\le\|(tI-V)u\|_-\le\lambda_+\le\sqrt{d h}.
\]
The same last radius in (8) works. During the cycle computation keep a bit recording whether some state is nonzero and compare its best final cost with the separately priced \(u=0\) witness. In fact \(u\ne0\) forces a nonzero row in (4), so ordinary local nearest points suffice on these paths.

## Enumerate, close the cycle, and account for the cost

Choose a power of two \(H\) with \(h\le H<2h\), using rational \(d\)-th-power comparisons. Enumerate each block through rational squared radius \(R_0^2=32d^2(1+H/t)^2/H\) about \(u_j^*\), covering (8). Choose a power of two \(m\ge16d(1+H/t)\) less than twice this quantity. Two points of the same class modulo \(mJ\) are separated by at least \(m/\sqrt h>2R_0\). Each class containing a point through this radius therefore has it as its unique nearest point to the target. Enumerate the \(m^d\) classes in an integer basis of \(J\), run a degree-\(d\) exact CVP per class, and test the rational radius. This gives at most \(W=[C d(1+h/t)]^d\) retained states per block.

For each starting state run a shortest-path dynamic program along the \(e\) lists, charging (6) on successive pairs and finally closing with the edge containing \(\eta u_{e-1}\). Keep backpointers and the local solutions to recover \(x,y\). This uses \(O(e W^3)\) comparisons and at most \(O(e W^2)\) distinct degree-\(d\) edge prices. Exact CVP or SVP in dimension \(m'\) has deterministic cost \(2^{O(m')}\operatorname{poly}(\beta)\). The algorithms use rational Gram products and targets. Ideal bases, a particular solution in (6), the saturated line, the center, and the dyadic radius estimates are obtained by rational or integer linear algebra with polynomial bit length. In particular coordinate magnitudes arising from an ill-conditioned Gram matrix have polynomial **logarithmic** size by determinant bounds. The input size charges \(\log Q\), every target denominator and all binary entries. [Micciancio and Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

The algorithm interleaves the verified row decoders with ordinary \(2n\)-dimensional exact CVP or SVP. If \(e=1\) the latter costs \(2^{O(d)}\operatorname{poly}(\beta)\). If (3) fails for a proposed certificate, then
\[
              \sqrt d\,h/t\ge Q^{1/d}/t>t^{e-1}\ge2^{e-1}.
\]
Hence \(2^{O(n)}\) still fits (2) for that certificate. If (3) holds, the subfield SVP finds its line and the cycle bound pays for its exact solution. Running these algorithms in parallel by round-robin simulation gives (2) for every certificate without having to recognize the least height in advance. To try track rotations, replace \(y\) by \(\zeta^j y\), rotate its target, and replace \(A\) by \(At^{-j}\bmod Q\). A change of \(j\) by \(e\) is already multiplication by the unit \(\eta\) in the lower field, which leaves the attainable heights unchanged. The polynomial overhead for all fields and rotations is absorbed in (2).

## How many public slopes have a low-height certificate?

At fixed \(E\), a line of height at most \(H_1\) has a nonzero shortest integral representative of squared coefficient norm at most \(dH_1\). Thus there are at most \((1+2\sqrt{dH_1})^{2d}\) such lines. Any two representatives on one line have zero determinant in \(O\). If their first residues are both units, reduction and division give the same \(A\bmod Q\). The particular shortest representative used for counting may itself have nonunit or zero residue.

For uniform \(A\bmod Q\), sum these bounds over at most \(n\) relative rotations and at most \(1+\log_2 n\) standard fields, then divide by \(Q\). If \(d\le D\), \(h/t\le\exp(P)\), this probability is at most
\[
 \min\!\left\{1,\ \exp\!\left(-(n-D)\log t+
          O\big(D[P+\log(2D)]+\log(2n)\big)\right)\right\}
 \quad(P\ge0).
\]
In particular fixed polylogarithmic bounds on \(D,P\) cover an exponentially small fraction as \(n\) grows. This counts slopes selected by this height criterion. It gives no time lower bound for the remaining inputs.

## A Gaussian row and three affine checks

For \(A=3+t^{n/2}\), the Gaussian row \((1,3+i)\) has \(h=11\) for all \(n\ge2\) and \(t\). Any primitive integer row \((u,v)\) representing a rotation of the same slope has \(u(3+i)\zeta^j-v\) in \((t-\zeta)R\) for some \(j\). It is nonzero because the existence of a real \((3+i)\zeta^j\) would make \((3+i)/(3-i)=(4+3i)/5\) a root of unity. Multiplication by \(t-\zeta\) expands lengths by at least \(t-1\), while Cauchy–Schwarz bounds the length of the displayed word by \(\sqrt{11(u^2+v^2)}\). Thus the best height over all rational lines and relative rotations is at least \((t-1)^2/11\). A unit first residue ensures that dividing an integral representative by its ordinary gcd preserves its congruence.

The PARI/GP replay recovers the Gaussian line from the public data, prices the actual cyclic Gaussian states, and checks the witness and distance against an independent full-dimensional rational CVP enumeration. All three instances have nonzero affine syndrome and a unique closest word. At \(n=4,t=9\), one optimal carry is strictly farther from its continuous center than the nearest Gaussian integer, so rounding each image independently would lose the winner. [Exact cycle and physical CVP replay](../code/experiments/subfield_height_cycle_cvp.gp)

| \(n\) | \(t\) | Syndrome | Largest block state list | Exact squared distance |
|---:|---:|---:|---:|---:|
| 4 | 9 | 7 | 10 | \(156677795279989/30318238440000\) |
| 4 | 257 | 31 | 1 | \(41229611099109/231072490000\) |
| 8 | 65537 | 4711 | 1 | \(8352570464793800647136593849/4141045975700448360000\) |

## A balanced integer slope and its first theta coefficient

Let \(l=n/2\), \(m=t^l\), \(Q=m^2+1\), and \(A=H(1+m)\) with integers \(H\ge2,\ H\mid t,\ t-1>1+2H^2\). Here \(A\) denotes the scalar multiplier, not a lifted row. Over the Gaussian subfield it has the lift \(H(1+i)\), \(i=\zeta^l\); the row \((1,H(1+i))\) has squared projective height \(1+2H^2\).

All ordinary integer slopes in all rotations are nevertheless balanced in the following precise sense. The smallest squared length \(M_{\mathbb Q}\) of a primitive representative satisfies
\[
                 (Q-1)/16\ \le M_{\mathbb Q}\ \le 2(Q-1).
\]
Each rotated multiplier has the form \(dH(m+\varepsilon)\bmod Q\) with \(d=t^j,\ 0\le j<l,\ \varepsilon=\pm1\). In both halves of the rotation range \(dH\mid m\). Suppose that two integers \(|u|,|v|<m/4\) satisfy \(dH(m+\varepsilon)u=v+kQ\). Then \(|k|\le dH/2\) by division by \(m^2+1\). The integer \(v+k-\varepsilon dHu=m(dHu-km)\) is divisible by \(mdH\). Its absolute value is at most \(m/4+dH/2+dHm/4<mdH\). Thus \(dHu=km\), and \(v=(\varepsilon m-1)k\); the bound on \(v\) forces \(k=u=v=0\). Conversely \((m/H,m-1)\) is a primitive representative at rotation zero and proves the upper bound.

In the physical two-stream graph, every feasible pair through squared length \(E=1+2H^2\) satisfies \(x=-H(1+i)y\) exactly. Its residual belongs to \((t-\zeta)R\) and has squared length at most \((1+2H^2)E\) by Cauchy–Schwarz and \((1+i)(1-i)=2\). Every nonzero element of that ideal has length at least \(t-1\), so the residual vanishes. The squared length is then \(E q(y)\). There are precisely \(2n\) words on the first shell, with \(y\) a signed monomial. In particular for \(n=4^j,\ j\ge2,\ H=\sqrt n/2,\ t=8H^2\), the first squared length is \(n/2+1\), and the squared rational row height remains within constant factors of \(Q\).

This example separates the true scalar return from its simplest Fourier estimator at the *first* occupied grade. Write \(c_s\) for the number of ambient shell words of syndrome \(s\), \(0\le s<Q\). For uniform \(k\bmod Q\), the character sum \(Y(k)=\sum_s c_s\exp(2\pi i k s/Q)\) has expectation \(c_0\) and variance \(\sum_{s\ne0}c_s^2\), by character orthogonality. This is at least the size of the ambient shell minus \(c_0\). Signed unit-coordinate words alone give at least \(2^E\binom{2n}{E}\) at the grade \(E=n/2+1\). Since \(c_0=2n\), the relative mean-square error of the average of \(N\) independent samples is at least
\[
       \frac{2^E\binom{2n}{E}-2n}{N(2n)^2}.
\]
Getting even bounded relative mean-square error by this particular estimator takes exponentially many samples. The arithmetic answer for the same scalar is exactly \(2n\). The estimate applies to an independent uniform-character sample mean, with no implication about coherent algorithms, tail probabilities alone, or estimators exploiting the subfield row.

The finite replay tests exact 2D Gauss minima in all rotations at degrees 4, 16 and 256. At degree four it enumerates the full physical shell of 12,112 ambient words and finds eight feasible words and character-sum variance 19,016. At degree 256 the modulus has 2,305 bits, the true minimum is 129, and the integer lower bound on single-sample relative variance has 524 bits. The last bound uses the signed-unit count, not full enumeration in degree 256. [Balanced-slope and variance replay](../code/experiments/balanced_cycle_return.py)
