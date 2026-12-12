# Two cubic real lattices for every canonical unitary ideal

Alexander Kolpakov

Let \(n=2m\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(R=O_K\), \(S=O_F\), and \(i=\zeta^m\). Write \(q_0(w)=\operatorname{Tr}(w\bar w)/n\). Given a fractional ideal \(I\) with \(I\bar I=R\), deterministic polynomial bit time constructs an odd integer \(q\) and an isometric presentation in which **both real projected lattices are scaled ordinary cubes**. Every named coset minimum is obtained by coordinate rounding. Their coupling consists of a fixed parity permutation and one ordinary cyclic correction to a scalar modulo \(q\). An exact joint algorithm returns an original shortest vector in \(q^2\operatorname{poly}(n,\text{input bits})\) bit operations. The bound charges \(q\) numerically.

An integral unimodular rank-one marked Gram is also accepted via its deterministic conversion to a canonical unitary ideal with explicit isometry. The general real-arm construction already joins two copies of the same real module. The additive-cyclic pencil already gives an all-class Gram differing from the identity by rank two. Here both complete marginal cost functions and the exceptional part of the matching are explicit. [Canonical conversion and exponent](DETERMINISTIC_HALF_FIELD_FACTORS.md) · [General real arms](REAL_IDEAL_PARITY_GRAPH.md) · [Low-rank Gram presentation](CANONICAL_UNITARY_LOW_RANK_GRAM.md)

The outer reflection coordinate labels a coset of \(B\) in \(B/\bar B\). A sufficiently large choice in the same deterministic pencil allows direct coefficient rounding at every label. This gives classical work linear in its new numerical modulus and bounded-error quantum work proportional to its square root, up to polynomial bit factors. A separate joint projection test prunes entire label intervals and prices every surviving address. [Exact decoding and common projected lifts](CUBIC_GLUE_PROJECTED_LABELS.md)

## Constructing the isometry

Put \(D=I\cap R\). Since \(I\bar I=R\), the positive parts of the valuations of \(I\) give \(I=D/\bar D\). Apply the deterministic additive-cyclic pencil to \(D^{-1}\), retaining the first representative of the progression avoiding its exceptional primes. It gives \(b\in D^{-1}\) and \(B=bD\subset R\) with \(R/B\simeq\mathbb Z/q\), \(q\) odd. Indeed \(B\) annihilates the cyclic additive quotient \(D^{-1}/bR\), and rational integers already supply all its scalar endomorphisms. Put \(I'=B/\bar B=(b/\bar b)I\). Integer linear algebra gives \(r=\zeta\bmod B\). At each \(p^e\Vert q\), \(p\) splits completely in \(K\) and exactly one prime \(P\mid p\) occurs in \(B\), with exponent \(e\). The pencil and subsequent computations have deterministic polynomial bit cost. [Pencil and exceptional-prime scan](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md) · [Ordinary cyclic quotient](CANONICAL_UNITARY_LOW_RANK_GRAM.md#one-ordinary-cyclic-quotient)

Put \(j_0=r^m\bmod q\). The Gaussian ideal \((q,i-j_0)\) has norm \(q\), and a Euclidean gcd gives a generator \(a\) with \(a\bar a=q\). This ideal and its conjugate are coprime since \(q\) is odd. Its local Gaussian prime lies below the unique \(P\) in \(B\) at each \(p\mid q\). Different rational primes can select different orientations. These are exactly the local factors of the one global Gaussian ideal defined by \(j_0\). Define
\[
               W=\bar a\,I'=\bar a\,B/\bar B,\qquad
               \tau=\frac{\bar b}{b\bar a}.
\]
At each other conjugate pair above \(p\), \(\bar a\) has valuations \(0,e\), with zero where \(i\) takes the value \(j_0\bmod p^e\). At \(P,\bar P\), the factor \(B/\bar B\) exchanges these valuations. Thus \(W\) is integral, \(W\bar W=qR\), \(I=\tau W\), and \(\tau\bar\tau=1/q\). Multiplication by \(\tau\) is a marked isometry from \((W,q_0/q)\) onto \((I,q_0)\), with inverse multiplication by \(\tau^{-1}\). For \(q=1\) this already gives a cube. The rational adjustment of the metric avoids taking a square root in an ideal class group. Integer factoring and a principal-ideal oracle are unnecessary.

There is also a normalization keeping the coefficient metric exactly \(q_0\) on the new fractional ideal. Compute the odd relative class number \(h^-\) by its explicit Bernoulli resultant, and take a reduced unitary representative \(V\) of \([I]^{(h^--1)/2}\) by repeated squaring with ideal LLL. Apply the same pencil to \(V\) to obtain \(B/\bar B\) in its class. Then \(W'=(a/\bar a)(\bar B/B)^2\) is unitary with class \([V]^{-2}=[I]\). The prescribed-generator algorithm recovers a norm-one generator of \(I/W'\) in deterministic polynomial bit time. The valuations of \(W'\) over \(p^e\Vert q\) are \(+e,-e\) on each pair, with one exchanged pair. The real projection is \(q^{-1}S\) and the pure real ideal is \(2qS\). Thus the odd matching modulus after clearing the projection denominator is \(q^2\). The integral polarized presentation above has the smaller modulus \(q\). The cited construction prices the resultant, the reduced ideal powers and the prescribed generator. [Class arithmetic and bit costs](DETERMINISTIC_HALF_FIELD_FACTORS.md#an-explicit-exponent)

## Cubic coordinates and the matching

Assume \(q>1\), and use \(M=q\) for the odd matching modulus. Write
\[
                  w=\frac{1+\zeta}{2}(X+iY),\qquad X,Y\in S .
\]
At odd \(p\mid q\), the factors of \(2W/(1+\zeta)\) in each conjugate pair are \(p^e\mathbb Z_p,\mathbb Z_p\), in one order. Both coordinates range over \(S_p\), with pure-axis ideal \(p^eS_p\). At two, \(W_2=R_2\) and \(q\) is a unit. Writing \(w=u+\zeta v\) in \(R=S+\zeta S\) gives real-arm coordinates \(u+v,c(u-v)\), for \(c=(1-\zeta)/(i(1+\zeta))\in S^\times\). The full condition at two is \(Y\equiv cX\bmod2S\). Away from \(2q\) the two coordinates are unrestricted since \(R_p=S_p+iS_p\) and \(1+\zeta\) is a unit there. The local conditions determine \(W\). The real projection is \(S\), with pure sublattice \(2qS\).

For \(z\in S\), the integral word \(v=(1+\zeta)z\) satisfies \(v=\zeta\bar v\). Its coefficients form \(m\) disjoint signed pairs \(j,1-j\bmod n\), with representatives \(1\le j\le m\). Conversely, every such integral \(v\) has even coefficient sum, hence is divisible by \(1+\zeta\), which generates the prime of norm two. Its quotient is real and integral. Recording the representative coefficients therefore gives a \(\mathbb Z\)-isomorphism \(\psi:S\to\mathbb Z^m\). For \(x=\psi(X),y=\psi(Y)\) the exact energy is
\[
                         q_0(\tau w)=\frac{\|x\|^2+\|y\|^2}{2q}.          \tag{1}
\]
Indeed \(X,Y\) are real and the coefficient norm of either fixed-pair word is twice the squared norm of its representatives. Modulo two, \((1+\zeta)cz=i^{-1}(1-\zeta)z\equiv i^{-1}(1+\zeta)z\). On unsigned pairs the shift by \(m\) gives the reversal \(\rho(j)=m+1-j\). Thus \(y_j\equiv x_{\rho(j)}\bmod2\), including the fixed position when \(m=1\).

The pencil root \(r\bmod M\) satisfies \(r^n=-1\). Set \(t=r+r^{-1}\), \(\gamma=-r^m\bmod M\), and \(\theta=\zeta+\zeta^{-1}\). The map \(\ell:S/MS\to\mathbb Z/M\) evaluates \(\theta\) at \(t\). For the minimal polynomial \(f\) of \(\theta\) put
\[
 E=\bigl(f(Z)/(Z-t)\bigr)\big|_{Z=\theta}\,/\,f'(t)\quad\bmod M .
\]
The polynomial division is taken modulo \(M\), where the remainder is zero. The derivative is a unit because the real discriminant is a power of two. Therefore \(E\) is an idempotent, \(\ell(E)=1\), and \(Ez=E\ell(z)\) for every \(z\). It selects the exceptional real site above every \(p\mid q\) at once. At a positive complex valuation the condition is \(X+jY=0\bmod p^e\), with \(j\) the local value of \(i\), giving \(Y=jX\) since \(j^2=-1\). The positive-valuation site has \(j=\gamma\) on the ordinary pairs and \(j=-\gamma\) on the exceptional pair. Thus the odd matching is
\[
                         Y\equiv\gamma(1-2E)X\bmod MS.                 \tag{2}
\]
Together (1), (2) and the parity reversal describe all source words. From a feasible integer pair recover \(X=\psi^{-1}(x),Y=\psi^{-1}(y)\) and return \(\tau(1+\zeta)(X+iY)/2\). Conversely decomposing \(2 w/(\tau(1+\zeta))\) into its real and imaginary parts maps every original word into the graph. The mark is transported by these maps. All coordinate matrices have polynomial bit length.

## Exact joint optimization

For \(b\in(\mathbb Z/(2M))^m\) either marginal has coset minimum \(\|\operatorname{center}_{2M}b\|^2/(2q)\), including either nearest representative at a tie. Its theta series is the product of the \(m\) one-variable sums over \(b_j+2M\mathbb Z\) at this scale. To combine the two marginals one can avoid scanning all \((2M)^m\) labels.

Let \(v=\psi(E)\bmod M\), and let \(d_j\) be the row of \(\ell\circ\psi^{-1}\) modulo \(M\). For a fixed \(h\in\mathbb Z/M\), impose
\[
        y_j-\gamma x_j=-2\gamma h v_j\bmod M,\qquad
                    \sum_j d_jx_j=h\bmod M .                          \tag{3}
\]
In fact only one explicit row is necessary. The real basis element for the \(j\)-th cube axis is \((\zeta^j+\zeta^{1-j})/(1+\zeta)\), so
\[
 d_j=\frac{r^j+r^{1-j}}{1+r},\qquad
 v_j=\lambda d_j,\qquad \lambda=\frac{(1+r)^2}{nr}\quad\bmod M .
\]
For the column identity, the idempotent in \(R/MR\) is
\(E=n^{-1}\sum_{a=0}^{n-1}(r^a+r^{-a})\zeta^a\). Its evaluations are one at the two selected roots \(r,r^{-1}\) and zero at the other roots, by the geometric sum at each split prime power. The coefficient at \(j\) after multiplication by \(1+\zeta\) gives the formula for \(v_j\). All displayed denominators are units. In particular \(\lambda\sum_j d_j^2=\ell(E)=1\). The odd matching in cube coordinates is the scalar \(\gamma\) times the orthogonal reflection \(I_m-2\lambda d^{\mathsf T}d\).

For each site the first condition is a translate of the square Gaussian ideal \((M,i-\gamma)\) in the coordinates \(x_j+iy_j\). Its norm is \(M=q\), so a Gaussian gcd gives an orthogonal basis with spacing \(\sqrt q\). Start, for example, at \((0,-2\gamma h v_j)\) and center it in that basis. A covolume-one canonical unitary ideal contains a nonzero word of squared length at most \(n\) by Minkowski's cube argument. Therefore each site need only list the points of its translated grid in the disk of radius \(\sqrt{2qn}\). There are \(O(n)\) candidates, obtained by scanning \(O(\sqrt n)\) integer grid coordinates in each direction and checking exact integer squares.

Group sites into the cycles of \(\rho\), of size at most two. Enumerate the at most \(O(n^2)\) local choices per cycle and enforce both paired parities. A dynamic program keeps the minimum accumulated integer energy \(\sum_j(x_j^2+y_j^2)\) for each residue \(\sum_jd_jx_j\bmod M\) and a flag recording whether the partial word is nonzero. Initialize the zero residue and false flag. After the last cycle take the entry at \(h\) with true flag. Costs above \(2qn\) may be dropped. Recover a predecessor chain and take the cheapest result over the \(M\) choices of \(h\). Keeping every equality gives a predecessor graph for all ties, with explicit output charged separately. All attempts, including failed ones, the \(M\) guesses and the \(M\) inner states are included in \(q^2\operatorname{poly}(n,\text{input bits})\).

Bounded-error quantum minimum finding reduces the number of outer-label evaluations to \(O(\sqrt q)\) for constant success probability, giving \(q^{3/2}\operatorname{poly}(n,\text{input bits})\) gates for one winner. A coherent evaluation pads the per-cycle menu to its polynomial bound. Each item shifts the two arrays of \(q\) costs by its syndrome increment, adds its local cost and contributes to pointwise minima. Controlled cyclic shifts by the powers of two implement a variable shift with \(O(q\log q)\) word operations. The resulting reversible circuit computes and then uncomputes a fixed-label cost without a random-access oracle. Run the classical predecessor search once at the selected label. Repetition raises the success probability in the usual way. [Dürr and Høyer, *A Quantum Algorithm for Finding the Minimum*](https://arxiv.org/abs/quant-ph/9607014)

One can test precisely which part of the remaining row follows from physical grade integrality. Under the coordinate equations in (3),
\[
 \|x\|^2+\|y\|^2\equiv4\lambda h(d\cdot x-h)\pmod M .
\]
The parity equations already make this numerator even. If \(g=\gcd(h,M)\), integrality requires \(d\cdot x=h\bmod M/g\). The remaining residue \(d\cdot x-h\) lies in \((M/g)\mathbb Z/M\), a group of order \(g\). For a unit \(h\), selecting an integer grade imposes the whole row. It still requires combining the local energies. In the degree-eight test below the smallest local sum fails integrality for every winning unit label. At \(h=0\) integrality imposes no row at all. Omitting it gives precisely the unflipped principal ideal \(\bar aR\) with metric \(q_0/q\), including its grade-one roots. The degree-32 check gives an original first grade of three.

One may choose the optional rough pencil with all \(p\mid q\) larger than \(n^{n/2}\) using its expected polynomial-time quantum preprocessing. For every original nonzero word through \(n\), the integral cofactor in its unitary ideal has norm at most \(n^{n/2}\) by the arithmetic-geometric mean inequality. Therefore the transported word in \(W\) realizes the exact local exponents \(e,0\) on the exceptional pair at every \(p\mid q\). Its real projection \(X\), the half-sum of its two normalized local coordinates, is a unit at that real site. This guarantees unit \(h\) for every affordable genuine word. It gives no method here to find the cheapest integral sum of the parity-paired local menus. [Rough pencil and verification](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md#rough-values-in-any-translated-interval)

This bound still depends on the numerical modulus. The unitary ideal \(I'=B/\bar B\) is isometric to \(I\) in the original metric and contains \(B\), of index \(q\) in \(R\). If two distinct weight-\(s\) binary coefficient vectors have the same residue modulo \(B\), their difference gives a nonzero word of squared length at most \(2s\). Consequently
\[
                       q\ge {n\choose s}\qquad(2s<\mu(I,q_0)).
\]
There are polynomial-bit canonical unitary inputs with \(\mu\ge c n\). Every representation of the indicated type needs \(q=2^{\Omega(n)}\) on those inputs. One can instead use the general exact lattice algorithm whenever it is cheaper. The cubic marginals eliminate the half-dimensional affine CVP calls on this entire canonical class. Selecting the cheapest matched label in quasipolynomial time in the written size remains open. [High-minimum canonical classes](../../IDEAL_CLASS_MINIMUM.md) · [Exact general lattice algorithms](https://doi.org/10.1137/100811970)

## What extends to arbitrary unary metrics and classes

Given a fractional ideal with an arbitrary positive invariant metric, deterministic unitary-class separation writes the ideal as \(z C\,JR\), for unitary \(C\), a fractional real ideal \(J\) and a known scalar \(z\). The possible odd dyadic valuation is absorbed into \(z\). Apply the construction above to \(C\), write \(C=\tau W\) as above and put \(\alpha'=\alpha z\bar z\) for original input weight \(\alpha\). The weight on \(WJR\) is \(\alpha'/q\). Define \(\beta=\alpha'|1+\zeta|^2/4\), \(q_\beta(u)=\operatorname{av}_F(\beta u^2)\). Now \(X,Y\in J\), equation (2) holds in \(J/MJ\), the dyadic relation is \(Y\equiv cX\bmod2J\), and the physical energy is \((q_\beta(X)+q_\beta(Y))/q\). These follow by tensoring the two local descriptions with the invertible real ideal \(J\). The resulting real metric on \(J\) can be noncubic. [Deterministic class separation](DETERMINISTIC_HALF_FIELD_FACTORS.md)

The image \(E(J/MJ)\) is still an ordinary cyclic group of order \(M\), since \(J\) is locally free of rank one and the selected component ring is \(\mathbb Z/M\). Smith form supplies a generator with lift \(\xi\in J\), and the surjective row \(l_J:J\to\mathbb Z/M\) such that \(EX=l_J(X)\xi\bmod MJ\). Let \(J_0=\ker l_J\), a real ideal computed by an integer kernel. Fix \(h=l_J(X)\), put \(Y_0=-2\gamma h\xi\), and take a Gaussian generator \(\delta=A+iB'\) of \((M,i-\gamma)\). All solutions of the odd local equation at this \(h\), before enforcing its row, have
\[
                     X+iY=iY_0+\delta(U+iV),\qquad U,V\in J .
\]
This follows by writing coordinates in any integral basis of \(J\) and using the scalar Gaussian ideal at each site. Both \(A,B'\) are units modulo \(M>1\): any prime of \(M\) dividing one divides the other by \(A^2+(B')^2=M\), whereas the Gaussian ideal and its conjugate are coprime. Consequently guessing \(l_J(U)\) uniquely fixes \(l_J(V)\) by \(A l_J(U)-B'l_J(V)=h\). Modulo two, precisely one of \(A,B'\) is odd, \(Y_0\) is even, and \(c^2=-1\bmod2S\), so guessing \(U\bmod2J\) fixes \(V\equiv cU\bmod2J\).

For each of the \(M^2 2^m\) joint guesses the two arms now belong to computable, independent translates of \(2J_0\), since \(M\) is odd. The energy separates as \(q_\beta(U+\Delta_U)+q_\beta(V+\Delta_V)\), where \(\Delta_U+i\Delta_V=iY_0/\delta\). Two exact ordinary shifted CVPs of dimension \(m\) give the best pair on this branch. On the branch containing the origin, take a shortest nonzero pure vector of \(2J_0\) instead. When \(q=1\) the two odd guesses disappear and the original parity graph on \(J/2J\) applies. This gives the unrestricted unary bound \(q^2 2^{O(m)}\operatorname{poly}(\text{input bits})\), with every failed guess charged. Ordinary exact SVP on the full input remains available. Only the one cyclic odd correction and the finite separation of the joint optimization hold here for all metrics.

## Exact checks

The PARI replay constructs the ideal independently, computes the power-basis HNF of the cubic graph image, and checks equality, the coordinate isometry, the reflection and unimodularity. The five pairs \((n,q)=(4,17),(8,17),(4,697),(4,289),(32,193)\) cover a composite modulus, a repeated prime and a degree-32 nonprincipal example. Certified rational sphere enumeration gives respective squared minima \(1,1,1,1,3\). At \((8,17)\), the two-cycle residue dynamic program separately reports an empty nonzero cap at zero and minimum one at cap one, visiting 2 and 598 residue transitions. For each of its sixteen unit labels, the squared numerators through 34 passing all coordinate and parity equations are exactly \(24,26,30,32,34\). Only 34 passes the remaining row. At degree 32, the replay checks an integral grade-one point passing the \(h=0\) relaxation and failing the row, and independently certifies the true minimum by exact sphere enumeration. [PARI replay](../../../code/research-audits/dyadic-single-row/check_cubic_real_arm_glue.gp) · [Rational sphere enumeration](../../../code/experiments/exact_gram_ball.gp)
