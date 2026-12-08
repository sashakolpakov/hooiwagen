# An ordinary Euclidean floor with every Boolean assignment

Density challenged the inference that a sparse choice of coefficients must leave some assignments without a completion. Trace gave an ordinary Euclidean counterexample. The follow-up question was whether a change of integral basis could give that example the dyadic symmetry required for the shortest-vector problem. Its ordinary isometry group answers this question.

For \(s\) bits, the construction uses polynomially many integer coordinates. With probability \(1-d^{-\Omega(d)}\), one congruence fiber simultaneously realizes every assignment at its exact closest grade. A scalar tag puts this whole fiber on the first nonzero shell. Already on the homogeneous coefficient lattice, every isometry embeds into a cyclic group of order \(p-1\), where \(p\equiv3\bmod4\). There is no integral isometry \(J\) with \(J^n=-I\) for any dyadic \(n\ge2\).

## The locations and the exact floor

Put \(d=8s\), \(a=d/3\), \(k=\lceil(d+a)/2\rceil=\lceil 2d/3\rceil\), and \(f=d-s=7d/8\). For sufficiently large \(s\), choose a prime \(p\equiv3\bmod4\) in \([d^{32},2d^{32}]\). The prime number theorem in the fixed progression modulo four guarantees one. Scanning this interval and even using trial division costs polynomial time in \(s\). Put \(H=\lfloor(p-1)/(2d)\rfloor\), \(D=dH\), and partition the integers \(1,\ldots,D\) into \(d\) consecutive intervals of length \(H\). The field label at position \(z\) is \(t_z=z^2\bmod p\). The labels are nonzero and distinct up to sign. Indeed the positions lie in the first half of the nonzero residues, and \(-1\) is a nonsquare. [Prime number theorem for a fixed progression](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)

Let \(V\) be the \(k\times D\) matrix over \(\mathbb F_p\) with columns
\[
        v(t_z)=(t_z,t_z^3,\ldots,t_z^{2k-1})^T.
\]
For an integral coefficient vector \(x\), let \(C_i(x)\) be the sum of its entries on block \(i\). The homogeneous lattice and the affine fiber with syndrome \(b\in\mathbb F_p^k\) are
\[
\begin{split}
 K&=\{x\in\mathbb Z^D: Vx=0,\quad C_i(x)=0\bmod3\ \text{for all }i\},\\
 F_b&=\{x\in\mathbb Z^D: Vx=b,\quad C_i(x)=1\bmod3\ \text{for all }i\}.
\end{split}
\]
The first equations are in \(\mathbb F_p\). The matrix \(V\) has full row rank by the Vandermonde determinant on the distinct parameters \(t_z^2\). The block equations have full row rank at 3. The Chinese remainder theorem makes every \(F_b\) a translate of \(K\).

Every \(x\in F_b\) has \(\|x\|^2\ge d\). Equality forces exactly one \(+1\) on each block. For the homogeneous part, every nonzero integral word in \(\ker V\) has coefficient one-norm at least \(2k+1\), and hence squared norm at least \(2k+1\). To see this, form a multiset with \(|x_z|\) copies of the signed label \(\operatorname{sgn}(x_z)t_z\). If its size is at most \(2k\), its odd power sums through \(2k-1\) vanish. Newton's identities successively make every odd elementary symmetric function vanish, since the integers through \(2k\) are invertible modulo \(p\). The polynomial \(\prod_c(1-cT)\) is even. For a nonempty multiset this requires an opposite pair of labels. The distinct-up-to-sign property and the single sign used at each occupied position exclude such a pair.

## One syndrome for every assignment

Choose two distinct positive sites in each of the first \(s\) blocks for false and true. For each fixed assignment, choose one site uniformly and independently in each of the \(f\) remaining intervals. All the resulting words lie at the physical floor \(d\). We only have to match their moment syndrome.

For \(u\in\mathbb F_p^k\setminus\{0\}\), the character of a single filler choice has phase
\[
 P_u(z)=\sum_{j=1}^k u_j z^{4j-2}.
\]
Its largest occupied degree is between \(2\) and \(4k-2<p\). Every twist \(P_u(z)+c z\) retains that degree. The complete additive Weil bound, followed by interval completion, bounds the absolute single-block character mean by
\[
              B\le C k\sqrt p\log p/H.
\]
Indeed the normalized Fourier coefficients of an interval have total absolute value \(O(\log p)\), by the geometric progression formula and the harmonic sum. Multiplying the complete-sum bound by this factor and dividing by \(H\) gives the estimate. Squaring the consecutive integer labels gives even the first moment a quadratic phase. [Weil bound in *Moment subset sums over finite fields*, Theorem 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10941333/)

Write \(\phi_i(u)\) for the single-block means. Distinct choices in any \(k\) filler blocks have different moment sums. Their difference would otherwise be a nonzero kernel word of one-norm at most \(2k\). Character orthogonality on the sum of the first \(k\) choices gives
\[
        \sum_{u\in\mathbb F_p^k}\prod_{i=1}^k|\phi_i(u)|^2=p^k/H^k.
\]
For uniform \(b\), let \(N_b\) count the completions of the fixed assignment. The payload adds a constant to the syndrome. Parseval and the remaining \(f-k\) blocks give
\[
 \mathbb E N_b=H^f/p^k,\qquad
 \frac{\operatorname{Var} N_b}{(\mathbb E N_b)^2}
       \le (p/H)^k B^{\,2(f-k)}.
\]
Here \(p/H\le3d\), \(B=O(d^{-14}\log d)\), and \(f-k\ge5d/24-1\). For sufficiently large \(d\) the relative variance is at most \(d^{-4d}\). Chebyshev's inequality and a union bound over \(2^s\) labels show that every assignment has at least \(H^f/(2p^k)\) completions with probability \(1-d^{-\Omega(d)}\). This uses the same variance argument as the dyadic block-floor proof, with ordinary consecutive intervals providing the character estimate. [Two-sided block-floor reduction](TWO_SIDED_BLOCK_FLOOR.md)

## The corresponding ordinary first shell

Take the full lattice
\[
 \Gamma_b=\{(x,y)\in\mathbb Z^D\oplus\mathbb Z:
      Vx=yb,\quad C_i(x)=y\bmod3\ \text{for all }i\}
\]
with squared length \(Q_0(x,y)=\|x\|^2+a y^2\). Its Gram is rational and multiplying by three makes it integral. For \(y=0\), every nonzero word costs more than \(d+a\) by the homogeneous bound. For \(|y|=2\), every block is nonzero modulo three and the cost is at least \(d+4a\). For \(|y|\ge3\), the tag alone costs at least \(9a>d+a\). Thus whenever the floor is populated, the minimum is exactly \(d+a\), and the full first shell is
\[
          \{\ \pm(x,1): x\in F_b,\ \|x\|^2=d\ \}.
\]

An ordinary quadratic score can read the payload independently of every filler. Write \(A_0\) for all nominated sites, \(u_i\) for the true site of vertex \(i\), and \(E\) for a graph on the \(s\) vertices. For \(W=s+1\) use
\[
  S_E(x,y)=-Wy\sum_{z\in A_0}x_z-y\sum_i x_{u_i}
                   +2\sum_{\{i,j\}\in E}x_{u_i}x_{u_j}.
\]
On the normalized first shell, a word missing a nominated site costs strictly more than \(-Ws\). The all-false completion has score \(-Ws\). On permitted words with true set \(U\), the score is \(-Ws-|U|+2|E(U)|\). Removing an endpoint of an edge strictly decreases this expression, so its minimum over all completions is \(-Ws-\alpha(E)\) whenever all assignments occur. A sufficiently small positive rational perturbation \(Q_0+\epsilon S_E\) puts these winners first. The base grades are multiples of \(1/3\). For example \(|S_E|\le C_0 Q_0\) with \(C_0=(W+2)(2s+1)+2|E|\) by Cauchy–Schwarz, so \(\epsilon C_0<1/(10(d+a+1))\) keeps every higher grade above \(d+a\). The unperturbed ordinary floor itself already gives the counterexample to a sparsity-only obstruction.

## The homogeneous lattice has no dyadic marking

The dual axes identify the integer coordinate system intrinsically. Every element of \(K^\#\) has coordinates
\[
        u_z+\widetilde{P(t_z)}/p+c_i/3 \qquad (z\text{ in block }i),
\]
where \(u_z\in\mathbb Z\), \(c_i\in\mathbb Z\), \(P(t)=\sum_{j=1}^k b_jt^{2j-1}\) over \(\mathbb F_p\), and the tilde denotes any integer lift. This follows by taking the additive characters of the full congruence image. If \(P\ne0\), the interval estimate bounds the mean cosine on each block by \(B\), also after multiplication of its character by the constant phase \(e^{2\pi i c_i/3}\). From \(1-\cos(2\pi v)\le2\pi^2\operatorname{dist}(v,\mathbb Z)^2\), even one block costs at least \(H(1-B)/(2\pi^2)>1\). A nonintegral pure block character costs at least \(H/9>1\). Thus the only shortest dual vectors are the ordinary signed axes.

Every linear Euclidean isometry of \(K\) is consequently a signed coordinate permutation. Reducing \(K\) modulo \(p\) gives exactly \(\ker V\), since each solution lifts with the independent mod-three checks by CRT. A signed permutation preserving this code induces an invertible row operation on \(V\). There are a permutation \(\pi\), signs \(\epsilon_z\), and \(A\in{\rm GL}_k(\mathbb F_p)\) with \(A v(t_z)=\epsilon_z v(t_{\pi(z)})\).

Let \(F(t)\) and \(G(t)\) be the first and last entries of \(A v(t)\). They are odd polynomials of degree at most \(2k-1\). At each label,
\[
              G(t_z)=F(t_z)^{2k-1}.
\]
The equality also holds at \(-t_z\). There are \(2D>(2k-1)^2\) distinct test points. The identity holds as a polynomial, so \(F(t)=\kappa t\) with \(\kappa\ne0\), since \(k\ge2\) and \(F\) is nonzero. Each \(\epsilon_z t_{\pi(z)}=\kappa t_z\) now determines both the site and its sign. The signed permutations act faithfully by these multipliers on the signed labels, giving
\[
                       {\rm Aut}(K)\hookrightarrow\mathbb F_p^\times .
\]
If \(n\) is dyadic and \(J^n=-I\), the order of \(J\) is exactly \(2n\). Here \(4\nmid p-1\), so no such \(J\) exists for \(n\ge2\). The dual-axis and signed Reed–Solomon column strategy follows the earlier planted-mask audit. The polynomial identity above suffices for the present number of sites. [Planted-mask symmetry and the projective-curve proof](PLANTED_MASK_SYMMETRY.md)

The tagged lattice retains this obstruction. Its projection onto \(y\) is \(\mathbb Z\), by CRT. In dual covector coordinates an element \((z,u)\) has \(z\in K^\#\) and cost \(\|z\|^2+u^2/a\). The unique shortest dual line is the tag line, with shortest covectors \((0,\pm1)\). Its annihilator in \(\Gamma_b\) is \(K\oplus0\), so every marked isometry would restrict there. One may also preserve this conclusion after scoring. Set \(M=3p\), so \(M\) times every coordinate vector and every pair sum belongs to \(\Gamma_b\). Choose in addition \(\epsilon C_0<1/[100 M^2(a+1)]\). For a scored isometry \(T\) and any of these test vectors \(v\),
\[
 |Q_0(Tv)-Q_0(v)|\le\frac{2\epsilon C_0}{1-\epsilon C_0} Q_0(v)<1/3.
\]
Both values belong to \(\tfrac13\mathbb Z\), so they agree. Polarizing the pair sums shows that \(T\) already preserves \(Q_0\). All coefficients and the needed inverse precision have polynomial numerical size in \(s\).

## A necessary prime window even without an interval estimate

The same conclusion about hidden markings has a version for arbitrary distinct-up-to-sign nonzero labels in \(\mathbb F_p\). Keep \(D=dH\) sites, equal blocks, and their mod-three equations. Take \(2d/3\le k\le d\), \(f\le d\), and suppose a fixed payload independent of uniform \(b\) has a completion with probability at least a fixed \(\delta>0\). There are at most \(H^f\) filler choices. Thus
\[
      2D+1\le p\le H^{f/k}\delta^{-1/k}
                     \le H^{3/2}\delta^{-1/k}.
\]
In particular \(H\ge 4d^2\delta^{2/k}\). For all sufficiently large \(d\), this gives \(H/9>1\), \(D\ge 8(2k-1)\) and \(2D>(2k-1)^2\).

One can now identify the dual axes without any Fourier mixing. For a dual vector \(z\) with nonzero moment polynomial \(P\), the integers \(3p z_j\) reduce modulo \(p\) to \(3P(t_j)\). A fixed integer value occurs at at most \(2k-1\) sites, by the ordinary root bound. Put \(l=2k-1\). Fewer than \(D/2\) sites can satisfy \(|3p z_j|<D/(8l)\), since the interval contains at most \(D/(4l)+1\) integers and \(D\ge8l\). Therefore
\[
     \|z\|^2\ge \frac{D^3}{1152\,p^2(2k-1)^2}
                   \ge \frac{d\,\delta^{2/k}}{4608}>1
\]
for all sufficiently large \(d\). Pure block characters are handled as before. The signed-column identity again injects \({\rm Aut}(K)\) into \(\mathbb F_p^\times\). Consequently, if this same kernel has a dyadic mark of degree \(n\) and ring rank \(r\), then \(D=rn\) and necessarily
\[
                  2n\mid p-1,\qquad
                  p\le (rn/d)^{f/k}\delta^{-1/k}.
\]
These restrictions use success for just one prescribed assignment at a uniform syndrome. Concentrating the syndrome on a specially selected fiber changes the counting premise. The construction establishes an ordinary Euclidean separation and a necessary condition for marking this particular family. The complexity of unrestricted dyadic exact SVP remains open.
