# Constructing large grades from eleven short directions

Let \(q(x)=\langle x,x\rangle\) be a positive definite form on a lattice \(L\) of rank \(D\ge11\) with **integral bilinear pairing**. Suppose a written basis \(b_1,\ldots,b_D\) has lengths at most \(B_0\). Given an integral full-rank sublattice \(K\), a representative \(c\in L\), and an integer \(m\ge1\) satisfying \(mL\subseteq K\), consider the grade equation
\[
                         x\in c+K,\qquad q(x)=g,\qquad g>0.
\]
There is a deterministic local feasibility test that is exact at every finite prime. There is an absolute, effective exponent \(C\) such that for every locally feasible \(g\ge (2DB_0m)^C\) the algorithm constructs an original word \(x\). Its expected bit cost is \((2DB_0m)^{O(1)}\operatorname{poly}(\beta,\log(2+g))\), where \(\beta\) is the written input length. All exponents are independent of dimension and of the index of \(K\). The randomized step represents one potentially binary-large integer by four squares. At any smaller grade the same procedure returns a verified word whenever its computed offset fits.

This extends the perpendicular-frame construction for a Gaussian residue of a unimodular lattice. The argument below uses the determinant of eleven selected directions. The remaining dimensions may contribute arbitrarily many additional prime factors to the full determinant. A set of \(D\) independent input words of length at most \(B_1\) also suffices, using the saturated prefix basis of length at most \(DB_1\). For fixed marked rank, the existing compact-basis acquisition on unimodular sources is an application. On general sources the numerical bound on the supplied basis is part of the price. [Gaussian construction and saturated prefix basis](CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md)

## A bounded local test in the original coset

Take \(U=\sum_{j=1}^{11}\mathbb Z b_j\), let \(\Delta=\det(\langle b_i,b_j\rangle)_{1\le i,j\le11}\), and let \(\pi_U\) denote rational orthogonal projection to \(U_{\mathbb Q}\). Hadamard gives \(1\le\Delta\le B_0^{22}\). Trial division of \(2m\Delta\) takes polynomial numerical time. At every \(p\mid2m\Delta\) put
\[
 e=v_p(m),\quad h=v_p(\Delta),\quad \delta=v_p(2),\quad
 T_p=e+2h+\delta,\qquad a_p=T_p+\delta+1 .
\]
For \(x\in L_p=L\otimes\mathbb Z_p\), write \(t(x)=\min_{j\le11}v_p\langle x,b_j\rangle\), allowing infinity. If the coset has a local solution, it has one with \(t(x)\le T_p\).

To see this, start with any local solution \(x\) with \(t(x)>T_p\). The adjugate of the Gram of \(U\) gives
\[
 x_U=\pi_U x\in p^{e+h+\delta+1}U_p,\qquad
 q(x_U)/p^{2e}\in p^{2h+2\delta+2}\mathbb Z_p .
\]
The form on \(U_{\mathbb Q_p}\) has a primitive integral isotropic vector \(u\), since every rational \(p\)-adic form of rank at least five is isotropic. Some \(v=b_j\) has \(j_0=v_p\langle u,v\rangle\le h\) by the adjugate bound and primitivity. Put \(b=h+\delta+1\). The polynomial
\[
 p^{-b-\delta-j_0}q(u+p^b z v)
 =\frac{2}{p^\delta}\frac{\langle u,v\rangle}{p^{j_0}}\,z
       +p^{b-\delta-j_0}q(v)z^2
\]
has unit linear coefficient and quadratic coefficient divisible by \(p\). It takes every value in \(\mathbb Z_p\) by ordinary Hensel lifting, including at two. Since \(b+\delta+j_0\le2h+2\delta+1\), choose \(z\) making \(u'=p^e(u+p^b z v)\) have grade \(q(x_U)\). The difference \(u'-x_U\) belongs to \(p^e U_p\subseteq K_p\). Replacing \(x_U\) by \(u'\) preserves the grade and the coset, and gives \(t\le e+j_0\). The case \(x_U=0\) allows \(z=0\). This proof requires no algorithm for locating \(p\)-adic isotropic vectors. [Finite-field and local-field isotropy, §§5.2–5.3](https://perso.pages.math.cnrs.fr/users/diego.izquierdo/media/Polytechnique/Notes_de_cours.pdf)

For each such \(p\), find \(x_p\in c+K\) with
\[
          q(x_p)\equiv g\pmod {p^{2a_p}},\qquad t(x_p)\le T_p.          \tag{1}
\]
Use a true integral basis \(V\) of \(K\), obtained by HNF if necessary. In the variables \(z\bmod p^{2a_p}\) compute the polynomial \(q(c+Vz)\) modulo \(p^{2a_p}\). For each of the eleven choices of \(j\), include the affine linear reading \(\langle c+Vz,b_j\rangle\bmod p^{T_p+1}\) and seek a nonzero value of this reading. A local solution with bounded \(t\) gives a finite solution of (1).

Here is the finite search, including singular Gram matrices. Put \(A=V^{\mathsf T}\operatorname{Gram}(L)V\bmod p^{2a_p}\). In the remaining Gram block factor the smallest valuation \(v<2a_p\). At odd \(p\), an invertible diagonal entry in the divided block can be brought to the first position. If necessary add two coordinates with unit mutual pairing and both diagonals zero modulo \(p\). At two, use a unit diagonal if available, and otherwise use a two-by-two off-diagonal pivot of odd determinant. Clear its pairings with all other columns by its inverse modulo \(p^{2a_p-v}\). This congruence transformation annihilates all cross terms with that pivot in the original Gram modulo \(p^{2a_p}\). Continue until the remaining Gram is zero. Keep its coordinates as single linear blocks. Apply the same invertible variable changes to both original affine linear terms, with their respective moduli. No coefficient of an affine linear term is divided by \(p^v\).

Enumerate each block's pairs of local contributions to the norm and the one linear reading. A block has at most two coordinates. A scalar-pair sumset dynamic program stores reachable states and predecessor choices. For \(P=p^{2a_p}\), each state set has size at most \(P^2\), the contribution list costs at most \(P^2\) trials per block, and even direct convolution costs \(O(DP^4)\) operations, in addition to polynomial matrix operations. Backtracking gives \(z\) in the original \(K\)-basis. The finite cost is independent of \([L:K]\). If (1) fails at any prime, the local argument proves impossibility.

## One simultaneous correction and four squares

Set
\[
    M=\prod_{p\mid2m\Delta}p^{a_p}
       =4m\Delta^2\operatorname{rad}(2m\Delta)
       \le8m^2\Delta^3 .
\]
Use CRT in the original basis of \(L\) to choose \(y\equiv x_p\bmod p^{2a_p}L\) at all listed primes, with coefficients centered modulo \(M^2\). This gives \(y\in c+K\) because its image modulo \(mL\) lies in \(K/mL+c\) at each primary part. In particular \(q(y)\equiv g\bmod p^{2a_p}\) and \(t(y)=t(x_p)=t_p\le T_p\) at \(p\). Matching modulo \(M^2L\) here covers all the cross terms involving coordinates outside \(U\).

For each such \(p\) choose a basis vector of \(U\) at which \(t_p\) is attained. Choose a single \(u_0\in U\) congruent to this vector modulo \(pU\) at every listed prime by CRT. Center its eleven coordinates modulo \(\operatorname{rad}(2m\Delta)\), and put \(w=Mu_0\). Then \(v_p\langle y,w\rangle=a_p+t_p\). The difference polynomial
\[
           q(y+\ell w)-q(y)=2\ell\langle y,w\rangle+\ell^2q(w)
\]
divided by \(p^{a_p+t_p+\delta}\) has unit linear coefficient and quadratic coefficient divisible by \(p\), since \(a_p\ge t_p+\delta+1\). Its image is exactly \(p^{a_p+t_p+\delta}\mathbb Z_p\) before division. The target difference \(g-q(y)\) lies there by (1). These claims also prove sufficiency of the finite local test at the listed primes. At every remaining prime \(p\), \(p\) is odd, \(m\) is a unit, and \(U_p\) is unimodular of rank eleven. A nonsingular ternary subspace represents all \(p\)-adic integral grades, by a finite-field hyperbolic plane and a smooth lift. The real constraint is \(g>0\).

In \(MU\), orthogonal to \(y,w\), take seven short independent vectors. The space has dimension at least nine. In the eleven coordinates of \(MU\), there are at most two independent linear equations and their entries are bounded by a fixed power of \(2DB_0m\). A pivot minor and Cramer's rule supply an independent integral kernel list with fixed-power coordinate bounds. On the rational span of seven chosen vectors, successively represent one by four mutually orthogonal rational words. At each step the remaining positive form has rank at least four. Subtracting a square gives an indefinite rational form of rank at least five, isotropic over \(\mathbb Q\) by Meyer's theorem. Its final coordinate at a nonzero zero is nonzero by positivity. Clear the rational Gram before finding such a zero. Cassels' explicit bound for a small integral zero permits deterministic exhaustion of a fixed-dimensional box polynomial in the numerical coefficient bound. Divide by the last coordinate, take the rational orthogonal complement, and repeat. Four steps with fixed-size minors preserve fixed-power numerical heights. Clearing the four denominators gives
\[
      e_1,\ldots,e_4\in MU,\qquad
      \langle e_i,e_j\rangle=s\,\delta_{ij},\quad s>0,\qquad
      e_i\perp y,w.
\]
[Meyer's theorem, §5.4](https://perso.pages.math.cnrs.fr/users/diego.izquierdo/media/Polytechnique/Notes_de_cours.pdf#page=102) · [Cassels' explicit small-zero bound, equation (1.1)](https://arxiv.org/pdf/math/0603358#page=2)

Put \(S=MU\cap\langle e_1,\ldots,e_4\rangle^\perp\), a saturated rank-seven submodule of \(MU\). Compute a true small basis by HNF. For the bound, apply the pivot-minor kernel construction to four linear equations in eleven variables, then take a saturated prefix basis in this rank-seven subspace. Thus \(s\), \(\|y\|\), and an integer upper bound \(b_S\) on the maximum basis length of \(S\) are bounded by fixed powers of \(2DB_0m\).

Factor the numerical \(s\) by trial division. For each \(p^v\parallel s\) construct \(z_p\in S/p^vS\) with \(q(y+z_p)\equiv g\bmod p^v\). At a listed prime, use \(z_p=\ell w\); the bounded search of \(\ell\bmod p^v\) succeeds by the previous slope calculation. Otherwise \(S_p\) is the saturated codimension-four orthogonal section in unimodular \(U_p\). Its reduction modulo \(p\) has Gram rank at least \(7-4=3\), since its radical is contained in the four-dimensional orthogonal complement. Choose three columns, taking field linear combinations when needed, on which the restricted Gram is nonsingular. The projection \(y_U=\pi_U y\) belongs to \(S_p\), with \(\Delta M y_U\in S\). In these three columns exhaust residues modulo \(p^v\) to represent \(g-q(y-y_U)\); a nonsingular ternary subspace has a smooth solution for every target, including zero. Subtract \(y_U\) in the coordinates of \(S\) modulo \(p^v\), using the inverse of \(\Delta M\). This gives \(z_p\) in the original correction lattice.

CRT in the single basis of \(S\) gives \(z\in S\) with coefficients centered modulo \(s\). A measured upper bound is
\[
                     U_{\rm off}=(\lceil\|y\|\rceil+7s b_S)^2 .
\]
For \(g\ge q(y+z)\), apply Lagrange's theorem to the nonnegative integer \((g-q(y+z))/s=\sum_{j=1}^4 t_j^2\), and return \(y+z+\sum_j t_j e_j\). All grade, coset and integrality claims are checked on that original word. Pollack–Treviño give an unconditional randomized algorithm with expected polynomial bit cost in \(\log(2+g)\); zero uses the all-zero representation. [Pollack and Treviño, *Finding the Four Squares in Lagrange's Theorem*](https://campus.lakeforest.edu/trevino/finding4squares.pdf)

The representative, frame and measured threshold can depend on \(g\)'s small congruences. They obey a *uniform* fixed-power bound for every successful finite local branch. Centered \(y\) has \(\|y\|\le D B_0 M^2\). Each local state modulus is at most \(M^2\). All subsequent enumeration or factorization involves only fixed powers of \(2D B_0m\), with ambient \(D\) appearing in polynomial linear algebra. The four Cassels searches involve at most eight variables apiece. Effective constants follow directly from the displayed small-zero bound, minor bounds and four fixed repetitions. When precomputation of one numerical all-input cutoff is desired, use those worst-case bounds in \(U_{\rm off}\) before computing the residues. There is no need to enumerate the possible addresses or the possible residues of \(g\) jointly. Coordinate changes on the original \(L,K\), the final HNF membership test, and verification of a binary-large answer require polynomial written bits. The running-time exponent on the original bit length stays fixed.

## A finite check and the first grade

In dimension \(D\ge12\), take the diagonal lattice with eleven entries one and the other \(D-11\) entries seven. Prescribe \(x_j\equiv1\bmod2\) for \(j\ge12\) and \(x_1+x_{12}\equiv2\bmod3\). The exponent divides six, even though the index is \(3\cdot2^{D-11}\) and the Gram determinant is \(7^{D-11}\). The selected eleven-vector determinant is one. At \(D=27\) the first grade in this coset is \(112\), attained with \(x_{12}=-1\), the remaining tail entries one, and the first eleven entries zero. Every word has tail cost at least \(112\). At grade \(142\), take all tail entries one and the first three entries \(1,5,2\). These imply \(x_1+x_{12}\equiv2\bmod3\) and give \(112+1+25+4=142\). This example also admits direct four-square completion by free coordinates.

For any affine coset with positive closest grade, a returned closest word must have all four completing variables zero. Indeed \(y+z\) already belongs to **that same coset**, the completing sum is orthogonal to it, and its grade increment is nonnegative and is positive if any completing variable is nonzero. For a homogeneous coset, interpreting “first” as the first positive grade, \(\mu(K)\le m^2\mu(L)\) and \(s\ge M^2\mu(L)>m^2\mu(L)\), since \(e_i\in MU\) and \(M>m\). Thus the same zero-arm conclusion holds even if the offset could be zero. In particular at an original first grade the offset must already be a first word. The method supplies actual witnesses at large locally feasible grades and a direct test for any attained smaller offset. The general acquisition of a first offset remains open.
