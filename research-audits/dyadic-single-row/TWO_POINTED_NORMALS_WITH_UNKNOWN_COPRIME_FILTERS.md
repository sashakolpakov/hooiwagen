# Two pointed normals with unknown coprime filters

Alexander Kolpakov

Let \(L\) be a positive integral unimodular lattice of ordinary dimension \(D=rn\) and fixed ring rank \(r\), with isometric mark \(J\) for \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge2\) is dyadic. The input includes two words \(u_1,u_2\in L\), a dyadic modulus \(M\), and bounds \(d,H,B\), with \(2d<n\) and \(B\le(M/2)^2\). Suppose an ordinary primitive \(z\in L\) through squared grade \(B\) satisfies
\[
  u_i\equiv c_i(J)z\pmod{ML},\qquad
  \deg c_i\le d,\qquad \|c_1\|_2^2+\|c_2\|_2^2\le H^2 .
\]
Throughout, the polynomial norm is the Euclidean norm of the ordinary coefficient vector. Require \(c_1,c_2\in\mathbb Z[X]\) coprime in \(\mathbb Q[X]\), with gcd one for the combined list of integer coefficients. These two normalizations are separate. A zero filter is allowed if the other is \(\pm1\).

When \(M>2H^2\), the filters and a list containing every such \(z\) can be recovered in \(2^{O(d)}\operatorname{poly}(D,\beta)\) classical preprocessing plus a bounded-error expected quantum \(\exp(O_r(\log^2(2D)))\operatorname{poly}(\beta,\log(1/\epsilon))\) list-decoding cost for total omission probability at most \(\epsilon\). Here \(\beta\) includes all written bit lengths. This is strict quasipolynomial for \(d=O(\log^2 D)\). Polynomial classical preprocessing suffices at any \(d<n/2\) if \(M>2^{d+2}H^2\), or under the measured Smith test below. In particular the latter needs only \(M>2H^2\) when the reductions of the filters modulo two are coprime and their maximum degree is preserved. None of the costs enumerates the numerical modulus or the coefficient box.

One covered first word suffices to recover the original minimum by repricing. A public cap \(B=D\) suffices on integral unimodular inputs if the modulus permits it. The two congruences are a coverage hypothesis on the written normals. The source Gram, mark and normal coordinates determine the tests.

## An exact polynomial relation from a modular one

For a trial degree \(s\le d\), form the integer matrix \(W_s\) with the \(2s+2\) columns \(J^i u_1,J^i u_2\), \(0\le i\le s\), grouped by normal and expressed in a basis of \(L\). Compute by normal forms the full lattice
\[
 \Lambda_s=\{(a,b)\in\mathbb Z^{2s+2}: a(J)u_1+b(J)u_2\in ML\}.
\]
Polynomials \(a,b\) here have degrees at most \(s\). Try every \(s\) or use a supplied true maximum degree. For \(s=\max(\deg c_1,\deg c_2)\), the nonzero vector \((c_2,-c_1)\) belongs to \(\Lambda_s\) and has length at most \(H\).

Take a nonzero relation with length at most \(F\) times the shortest length. At the correct degree,
\[
                  (ac_1+bc_2)(J)z\in ML .
\]
At the unique prime \(\pi=1-X\) over two, \(v_\pi(2)=n\), and the least coordinate valuation of \(z\) in a local free module basis is below \(n\). Otherwise \(z\in2L\), contradicting primitivity. Hence \(ac_1+bc_2\in(M/2)R\). Its ordinary polynomial degree is at most \(2s<n\), so each ordinary coefficient is divisible by \(M/2\). Each has absolute value at most \(FH^2\), by Cauchy on the shifted, truncated coefficient vectors of the two filters. Thus \(M>2FH^2\) forces the literal polynomial identity \(ac_1+bc_2=0\).

Divide \((b,-a)\) by its polynomial gcd in \(\mathbb Q[X]\), clear rational denominators, and remove the joint integer content. Coprimality of the actual pair implies that the result is exactly \(\pm(c_1,c_2)\). This also works for a zero component. Exact SVP on \(\Lambda_s\) gives \(F=1\) in deterministic \(2^{O(s)}\operatorname{poly}(D,\beta)\) time. Ordinary three-quarter LLL gives \(F\le2^{(2s+1)/2}<2^{s+1}\) in polynomial bit time. [Exact ordinary SVP](https://doi.org/10.1137/100811970)

For each reconstructed pair and both signs, check the degree, normalization and norm bound and solve its two original linear congruences simultaneously by Smith form. Skip inconsistent systems. One filter has an odd coefficient and therefore valuation less than \(n\). The difference between two solutions belongs to \((M/2)L\), by the same dyadic argument, without any condition on the solution's valuation. If \(z_0\) is one solution, list the closed unit ball on the original \(L\) at center \(-2z_0/M\), map \(y\mapsto z_0+(M/2)y\), and check both congruences, primitivity, nonzero grade and the original cap. Reduce \(z_0\) modulo \((M/2)L\) before listing if desired. Compute short dual advice once and divide the omission budget among all calls. With feasible checks and deduplication this lists all covered words, including ties. Without a covered first the returned words do not certify the unrestricted optimum. [Integral closed-ball interface](FILTERED_CYCLIC_RESIDUES_AT_A_LINEAR_FIRST_MINIMUM.md#reading-a-cyclic-residue-line) · [One normal with unknown numerator and denominator](SPARSE_QUOTIENT_CONGRUENCES_FROM_AN_ORDINARY_PRIMITIVE_NORMAL.md)

## Recovering a projective kernel by Smith form

Let \(h=\log_2M\), \(N=2s+2\), and let \(0\le v_1\le\cdots\le v_N\le h\) be the dyadic valuations of the Smith diagonals of \(W_s\), truncated at \(h\). Pad with \(h\) for zero diagonal entries. Use the actual unimodular change of variables on the domain. The presence of a primitive relation modulo \(M\) requires \(v_N=h\). If also \(\tau=v_{N-1}<h\), all modular solutions belong to a single free line modulo \(Q=M/2^\tau\), obtained from the last column of the Smith change of variables. Indeed all the other transformed coordinates are multiples of \(Q\), and the last is unrestricted. Any primitive relation reduces to an odd multiple of that column. A column with an odd entry is available since the change of basis is unimodular.

Normalize the column at one odd coordinate \(j\), obtaining \(r_j=1\bmod Q\). For each other coordinate \(i\), use the two-dimensional integer lattice
\[
               \{(p,t):p=r_i t\bmod Q\},\qquad \det=Q .
\]
The true primitive relation \(v=(c_2,-c_1)\) gives \((v_i,v_j)\) through squared radius \(H^2\), with \(v_j\) odd. If \(Q>H^2\), any two pairs through that disk are collinear: their determinant is divisible by \(Q\) and has absolute value at most \(H^2\). Exact two-dimensional Gauss reduction finds a shortest nonzero pair. Reject if its grade exceeds \(H^2\) or its second coordinate vanishes. Otherwise its ratio is the required rational \(v_i/v_j\). Clear denominators jointly, remove integer content, translate back to the two filter polynomials and perform all original checks. The recovered object was already the primitive relation, so the returned pair is checked directly for polynomial coprimality as well. All computations in this test are polynomial in the written size.

On a true degree, let \(\bar c_i\) be reduction modulo two. If these are coprime and \(\max\deg\bar c_i=s\), the polynomial map \((a,b)\mapsto a\bar c_1+b\bar c_2\) on the degree-\(s\) boxes has a one-dimensional kernel over \(\mathbb F_2\): every relation is a polynomial multiple of \((\bar c_2,-\bar c_1)\), and the surviving top degree permits only constant multiples. A vector in \(\ker(W_s\bmod4)\) gives such a relation after reduction modulo two, using primitivity of \(z\) and \(4\mid M\). In Smith coordinates the mod-two image of this mod-four kernel has dimension exactly \(\#\{i:v_i\ge2\}\). It contains the true primitive direction, so \(v_{N-1}\le1\). This gives polynomial computation with \(M>2H^2\). If the least coordinate valuation \(j_z\) of \(z\) obeys \(2s+j_z<n\), multiplication by \(z\) is already injective modulo two on polynomials of degree at most \(2s\): no nonzero such polynomial contains \((1-X)^{n-j_z}\) as a factor. In that case \(v_{N-1}=0\) and \(M>H^2\) suffices for the measured line method. In this last statement take \(M\ge4\) or use the same mod-two rank directly. A single unknown odd anchor coefficient of known absolute value one also allows direct coordinate centering at \(Q>2H\). One may try all odd pivot positions and both signs.

## A measured determinant test when several directions survive

Compute the ordinary Smith factors \(s_1'\mid\cdots\mid s_N'\) of the inclusion \(\Lambda_s\subset\mathbb Z^N\). Suppose some \(t\le N\) has \(\prod_{i\le t}s_i'>H^t\). Then in every coordinate prefix of \(\Lambda_s\) the span of the points of length at most \(H\) has dimension below \(t\). A nonzero \(t\)-row minor from \(t\) independent prefix points would be divisible by that product: extend each point to a lattice vector, and apply the determinantal divisor of the inclusion. Hadamard bounds this minor by \(H^t\).

The affordable-prefix method therefore finds a least nonzero vector of \(\Lambda_s\) through \(H\), or certifies that there is none, in deterministic \(t^{O(t)}\operatorname{poly}(D,\beta)\) bit operations. At each coordinate intersect the actual projected lattice with the preceding short span times a free coordinate. This is an integral lattice of rank at most \(t\). Repeated convex integer feasibility with the squared cap and a signed integral violation of one span equation finds witnesses until they span all affordable points. At the final prefix optimize over this restricted lattice, excluding zero by signed coordinate tests. Rebuild each span from witnesses through \(H\) so their bit sizes stay polynomial. No global short-relation oracle is needed in this branch. [Affordable-prefix reconstruction and its complexity](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md#searching-at-either-modulus-size)

For one sufficient price put \(u=\#\{i:v_i\ge2\}\). All but at most \(u\) of the ordinary factors \(s_i'\) are at least \(M/2\), by the Smith description of the modular kernel. At \(M>2H^2\), if \(t=2u+1\le N\), the determinant test passes there. If \(2u+1>N\) use the full dimension \(N=O(u+1)\) instead. At the true degree one has
\[
        u\le 1+\deg\gcd(\bar c_1,\bar c_2)
                      +s-\max\deg(\bar c_1,\bar c_2).
\]
Indeed this is the full dimension of the polynomial syzygies of the reduced filters in the degree box, which contain the mod-two reductions of the lifted mod-four kernel. At least one reduced polynomial is nonzero. Thus a combined common-factor and leading-degree defect \(O(\log^2(2D)/\log\log(3D))\) still permits strict quasipolynomial preprocessing independently of the full degree. When using this measured route under a fixed budget, skip any trial degree whose measured dimension exceeds budget before attempting the integer programs. Only the correct degree needs to pass. The recovered exact short relation is used under the same precision \(M>2H^2\) as in the first method.

## Sparse filters with large exponents

The exact relation method also applies when the allowed exponent sets \(S_1,S_2\subseteq\{0,\ldots,n-1\}\) have an ordinary sumset \(S_1+S_2\) on which reduction modulo \(n\) is injective. It permits degrees above \(n/2\). Use only the \(S_2\) columns of the first normal and the \(S_1\) columns of the second, so the true relation still belongs to the lattice. Every distinct ordinary exponent of \(ac_1+bc_2\) occupies a different signed coefficient slot. The earlier divisibility and Cauchy estimates give the exact polynomial identity at \(M>2H^2\). Polynomial gcd, the support checks and the original affine decoder apply as before. For example, \(S_1=S_2=\{0,n-1\}\) passes for \(n\ge4\).

For written supports, the exact preprocessing is \(2^{O(|S_1|+|S_2|)}\operatorname{poly}(D,\beta)\). For unknown supports of size at most \(k\) each, test all support pairs and retain those whose sumset passes the stated test. This takes \(n^{O(k)}\) times the per-trial cost, including any ensuing list calls with a shared omission budget. This is strict quasipolynomial at \(k=O(\log D)\) whenever a correct support pair passes.

As a finite Smith check take \(n=16,\ z=1,\ u_1=c_1+MX^5,\ u_2=c_2+MX^9\) on the cubic \(R\). The trial \(s=3\) gives clipped Smith valuations \(0,0,0,0,0,0,0,5\) for \((c_1,c_2,M)=(1+2X+X^3,2+X^2,32)\), consistent with the polynomial-time line branch. For \((1+X^3,5+X^3,64)\) the valuations are \(0,0,0,0,2,2,2,6\). Here the measured line precision is \(16\) and the true combined squared norm is \(28\). The disk criterion does not apply, while the exact relation criterion still does. Both computations take the ordinary Smith form of the sixteen-by-eight signed-shift matrix and truncate its two-adic valuations.
