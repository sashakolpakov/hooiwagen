# Counting native sections with two synthesis filters

Let \(R=\mathbb Z[X]/(X^n+1)\), let \(P\) be the kernel of evaluation at the specified root of an odd prime \(p\), and let the energy be squared coefficient norm. Choose \(g,h\in P\) with \(gR+hR=P\). Both tests are integral matrix computations. One input menu scans bounded coefficients in an interval of powers of each odd root generator. The cost of constructing this menu is included. Write \(G,H\) for the two negacyclic multiplication matrices and set

\[
 M=[G\ H],\qquad K=\begin{bmatrix}H\\-G\end{bmatrix},\qquad
 S=K^tK=MM^t.
\]

For a physical word \(f\), its integral representations are \(r=(u,v)\) with \(Mr=f\). The full kernel consists of \((hz,-gz)\) for \(z\in P^{-1}\), since integrality requires \(z(g,h)\subset R\). Its subgroup \(K\mathbb Z^n\) has index \([P^{-1}:R]=p\). Thus each native fiber consists of exactly \(p\) such cosets. The following signed local measurement counts one per coset simultaneously.

## An integer multiplicity for each physical word

Put \(b=K^tr\), let \(H_0(z)=\mathbf1_{z\ge0}\), and define

\[
 W(r)=\sum_{\sigma\in S_n}\operatorname{sgn}(\sigma)
 \prod_{j=1}^n\big[H_0(c_j+S_{j,\sigma(j)})-H_0(c_j)\big],
 \qquad c_j=b_j+\sum_{i<j}S_{j,\sigma(i)} .
\]

Every nonzero summand uses only edges \(S_{j,\sigma(j)}\ne0\). For each fixed native \(f\),

\[
                         \sum_{Mr=f} W(r)=p.
\]

To verify the identity on a single coset, write \(r=r_0+Kt\), \(t\in\mathbb Z^n\). Triangulate the unit cubes by their staircase simplices with consecutive steps \(e_{\sigma(1)},\ldots,e_{\sigma(n)}\). The oriented contribution is exactly the product of consecutive edge differences of the vertex functions \(F_j(t)=H_0((K^tr_0+St)_j)\), times the permutation sign. This is the simplicial cup product of the coboundaries \(\delta F_1,\ldots,\delta F_n\) evaluated on the oriented simplices.

One may replace \(F_j\), in increasing order of \(j\), by \(H_0(t_j)\) without changing the total. The difference is a coboundary, by using the difference of the two vertex functions at factor \(j\), keeping the other edge-difference factors. Its primitive has finite support. On a simplex contributing to that primitive, earlier coordinates \(t_i\), \(i<j\), stay bounded, as do the later readings \((St)_i\), \(i>j\), because those step functions changed sign on a unit simplex. Solving the later rows expresses \((St)_j\) as \(\gamma t_j+O(1)\) for this fixed coset, where \(\gamma>0\) is the Schur complement of the later principal block. For large \(|t_j|\) the two vertex functions at factor \(j\) agree. All coordinates are therefore bounded wherever the primitive contributes. The sum of its coboundary vanishes by interior face cancellation on a sufficiently large box. After all replacements only the identity permutation at \(t=(-1,\ldots,-1)\) contributes, with sign and value one. This also proves the signed formula with arbitrary ties at zero under the stated half-open convention.

## Bounded, local contraction

For each row every contributing simplex satisfies the inclusive integer bounds

\[
 -\sum_i\max(S_{ji},0)\le b_j\le -1-\sum_i\min(S_{ji},0).
\]

Indeed the starting and ending readings of its selected edge lie among the subset sums of the row added to \(b_j\), and occur on opposite sides of zero. From \(MK=0\) and the full ranks,

\[
                  r=M^tS^{-1}f+KS^{-1}b.
\]

Consequently any physical cap \(\|f\|^2\le B\) gives explicit coordinate intervals for every contributing \(r\) by rational arithmetic. For example take the interval image of the displayed \(b\) box and add the symmetric interval of radius \(\lceil\sqrt B\rceil\) times the row one-norm of \(M^tS^{-1}\). Let \(D\) be the largest resulting alphabet size.

Suppose both filters have support in a common cyclic interval of \(w+1\) degrees after their separate monomial rotations, using the same root generator. Multiplying either generator by a signed monomial preserves its ideal and merely reindexes its synthesis variables. In the aligned matrices each \(f_i\) and \(b_j\) is a local sum, and \(S_{ji}=0\) outside cyclic distance \(w\). At each row choose \(\sigma(j)\) among its at most \(2w+1\) permitted columns. Ensure each nearby column gets used exactly once. To compute \(c_j\), each contributing column is within \(w\) of \(j\) and its unique assigned row is within \(w\) of that column. All assignments needed lie within distance \(2w\) of \(j\). Condition on the first and last \(O(w)\) assignments to handle the seam. The sign of a permutation is the parity of its inversions. Pairs involving a seam-crossing assignment can be tested against each assignment when it is read. Other inverted pairs have row separation at most \(2w\). All remaining data are local with memory \(O(w)\).

The signed transfer accumulates the integer grade from the actual \(f_i^2\). Time per count is \((D(1+w))^{O(w+1)}\operatorname{poly}(n,B,\text{input bits})\), with signed integer bit lengths included since the number of assignments is bounded by \(D^{2n}(2w+1)^n\). A physical coordinate restriction can be imposed where its local sum is checked. The total equals \(p\) times the genuine count at that grade and on that restricted physical prefix. Division by \(p\) gives ordinary counts, and reduction modulo two directly gives physical parity. At the first occupied positive grade, exact prefix counts give uniform rank and unrank on all physical minima. A physical hash can instead be an additive sum of local digit weights of polynomial total range.

The individual cofactor indices \([P:gR]\) and \([P:hR]\) do not occur as enumeration factors. A word can need both generators in its representation. The quantity controlling this transfer is the measured width and alphabet of the chosen synthesis. Arbitrary native inputs have no current guarantee of such a pair. For bounded coefficients and short intervals, existence alone restricts the possible large primes by cyclotomic norms.

## Dense columns with local quadratic and kernel data

More generally let a full-row-rank integer matrix \(M\) synthesize the physical lattice, and let the independent integer columns of \(K\) span its real kernel, of dimension \(k\). Compute the finite index \(c\) of \(K\mathbb Z^k\) in the integral kernel by saturation. The same formula with \(S=K^tK\) sums to \(c\) on each physical fiber. Use \(M^t(MM^t)^{-1}\) in the representation bound. Integer division gives physical counts even for even \(c\).

Locality of \(M^tM\), \(K\), and \(S\) can suffice for selecting a minimum when individual physical digits are dense linear readings. Add independent integer weights \(a_i\in[1,4nD_0]\), with \(D_0=\lfloor\sqrt B\rfloor\). On a nonempty shell in \([-D_0,D_0]^n\), fixing every weight except \(a_i\) gives the lower envelope of at most \(2D_0+1\) distinct slopes. There are at most \(2D_0\) exceptional ties between different \(i\)-digits. A union bound proves a unique minimum of the weighted score with probability at least one half. Track \(a^tMr\) modulo an integer greater than \(8n^2D_0^2\); every score on a physically affordable word is then uniquely centerable. Compute signed first moments of \(Mr\) using linear moment transfers. A score of genuine count one gives its entire physical word from these moments. The Gram energy is a sum of produced local quadratic terms. A residue modulus larger than twice a certified bound on the absolute sum of these terms, or an explicit signed counter of that range, charges cancellations among them. The cost includes this energy counter; dense columns with enormous partially canceling energy terms need an additional estimate. This version can output the signed-rotation orbit of a found native minimum. Uniform preparation of the complete shell follows in the original banded setting, which admits physical-prefix counts.

## Replay

On the degree-four input \(p=41,\omega=3\), a bounded degree-two scan selected \(g=X^2-2X-3\) and \(h=4X^2+2X-1\). Their energies are 14 and 21. Their respective cofactor indices are four and nine, hence the generated ideal has index one inside \(P\). The cap 14 comes from the first word. Nine permutations of the four gradient rows can contribute. The replay enumerates 50,625 coefficient choices in the \(v\) box and 4,100,625 bounded \((u,v)\) probes using the physical ellipsoid to restrict \(u\). It evaluates 840,204 local signed degree terms. The signed weight on each of the 33 physical words through cap 14 is exactly 41. After zero there are eight words at each of energies 7, 10, 13 and 14. The resulting rank/unrank state is uniform on all eight minimizers. A separate full physical enumeration agrees. This low-dimensional audit uses a batched box implementation for the signed contraction. [Executable replay](../code/experiments/banded_fiber_degree.py)
