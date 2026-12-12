# Every fixed-rank instance as an intersection of two symmetric lattices

There is a deterministic polynomial-time reduction from arbitrary integral fixed-ring-rank exact SVP to the intersection of two similar rectangular coefficient lattices. Each factor has an explicit integral isometry tower and inexpensive exact dyadic-coset decoding. The intersection retains the original congruences. Each branch costs polynomial time at fixed rank. The unresolved cost is the number of branches that survive.

Put $R=\mathbb Z[\zeta_{2n}]$, where $n$ is a power of two, and give $R^\ell$ its standard squared coefficient norm. The involution $*$ on matrices is conjugate transpose, equivalently adjoint for normalized trace $\operatorname{Tr}_{K/\mathbb Q}/n$. All matrices below have expanded rational or integer descriptions. The ordinary fixed-dimensional case $n=1$ may also be solved directly.

## A congruence kernel is an exact symmetric intersection

Let $d\ge1$, $k\ge1$, $Q\ge2$, and let $A\in\operatorname{Mat}_{k\times d}(R)$ be supplied. Define

$$
 L_A=\{x\in R^d:Ax\in QR^k\},\qquad \ell=d+k,
 \qquad s=2Q,\qquad C=2sQ=4Q^2.
$$

On $R^d\oplus R^k$ form the skew-adjoint integral operator

$$
 T=\begin{pmatrix}0&-A^*\\ A&0\end{pmatrix},\qquad T^*=-T,
 \qquad S_0=\begin{pmatrix}I_d&0\\0&-I_k\end{pmatrix}.
$$

The real coefficient matrix of $I-sT$ is invertible. Its determinant

$$
 D=\det_{\mathbb Z}(I-sT)>0
 \quad\hbox{satisfies}\quad D\equiv1\pmod s.             \tag{1}
$$

Positivity follows from the imaginary conjugate eigenvalue pairs of a real skew-symmetric matrix. The congruence follows by expanding the integer determinant. In particular $D$ is coprime to $Q$. Write $J=\operatorname{adj}_{\mathbb Z}(I-sT)$ and define the Cayley transform

$$
 U=(I+sT)(I-sT)^{-1}.
$$

This is a rational $K$-linear unitary operator. The integral adjugate $D(I-sT)^{-1}$ commutes with the scalar action and is therefore $R$-linear. From $J=DI+sTJ$ we obtain the exact identity

$$
 DU=DI+2sTJ=DI+2sDT+2s^2T^2J.                          \tag{2}
$$

Since $S_0TS_0=-T$, one has $S_0US_0=U^*$. Thus

$$
                   V=U^*S_0=S_0U
$$

satisfies $V^*=V$ and $V^2=I$, making it a rational orthogonal involution. Set

$$
 E_1=E=R^d\oplus CR^k,\qquad E_2=D^{-1}VE.
$$

These two lattices are similar copies of the same rectangular lattice, and

$$
             M:=E_1\cap E_2=L_A\oplus CR^k.             \tag{3}
$$

To prove (3), take $(x,Cy)\in E$. It lies in $E_2$ exactly when $DV(x,Cy)\in E$. As $S_0$ preserves $E$, this is equivalent to $DU(x,Cy)\in E$. All coordinates are integral by (2). Its last $k$ coordinates are, modulo $CR^k$,

$$
                           2sDAx.
$$

Indeed the $DI$ term is already divisible by $C$, while $2s^2/C=s/Q=2$ is an integer. Divisibility of $2sDAx$ by $C=2sQ$ is equivalent to $Q\mid DAx$, hence to $Q\mid Ax$ by (1). No condition is added to $y$.

The auxiliary coordinates cannot occur in a minimum. The vector $(Qe_1,0)$ belongs to $M$ and has energy $Q^2$, whereas any nonzero auxiliary coordinate costs at least $C^2>Q^2$. Consequently

$$
 \mu(M)=\mu(L_A),\qquad
 \text{every minimum of }M\text{ has auxiliary part zero}.       \tag{4}
$$

The matrix replay checks (3) on whole lattices via an integral difference of congruence matrices. Five examples with moduli two and three give squared minima $2,2,3,3,2$ in both the original and enlarged spaces. [Exact replay](../code/experiments/symmetric_graph_intersection.py)

## Why both factors have full symmetry towers

The standard rectangular lattice $E$ has the coefficientwise Galois isometries at every dyadic subfield. They preserve its integral module because its weights are the rational numbers $1$ and $C^2$. Their fixed children are the corresponding rectangular lattices over the lower ring. Conjugate these maps by the explicitly supplied similarity $D^{-1}V$ to obtain integral semilinear isometries of $E_2$. The scalar action commutes with $V$, so the ring degree remains $n$ and the ring rank of each factor is $\ell$.

The presentation sizes remain polynomial. In integer dimension $n\ell$, determinant and adjugate bounds give polynomial bit length for $D,J,U,V$. One may first reduce the coefficients of $A$ modulo $Q$. A rational basis for $E_2$ has denominator dividing $D^2$. A common energy scaling by $D^2$ gives integral Gram matrices if desired.

## Applying the construction to the full input problem

Start with any integral invariant metric of ring rank $r$, including a nonfree module and an arbitrary integer basis. The deterministic [coefficient reduction](COEFFICIENT_REDUCTION.md) produces one full submodule $L\subset R^r$ in the standard coefficient metric. Every shortest image vector decodes to an original shortest vector by its verified integer-energy gap.

Put $Q=[R^r:L]$. If $Q=1$, the coefficient instance is the whole $R^r$ and a signed coordinate unit solves it. Otherwise the finite-dual construction produces $r$ rows $B_i\in K^{1\times r}$ with $QB_i\in R^{1\times r}$ such that

$$
 x\in L\quad\Longleftrightarrow\quad
 Bx\in R^r
 \quad\Longleftrightarrow\quad
 (QB)x\equiv0\pmod{QR^r}.
$$

This construction has polynomial bit cost at fixed $r$ and includes the local-generator gluing for nonfree modules. [Encoding with $r$ checks](DYADIC_GRAPH_LIFT.md#encode-the-module-with-r-checks)

Apply (3) with $d=k=r$ and $A=QB$. The total ring rank is therefore **$2r$**, with the same conductor. Project a returned minimum to its first $r$ coordinates using (4), then apply the coefficient-reduction decoder.

Alternatively, first use the systematic dyadic graph $e\equiv Hx\pmod Q$ of ring rank $2r$. Its check matrix is $[-H\mid I]$, so $d=2r$, $k=r$ above gives total rank $3r$. This alternative retains the systematic power-of-two modulus. The direct finite-dual construction already gives rank $2r$.

## Intrinsic dyadic branches, including even indices

Use the known intersection lattice $M$ in (3). Compute its integer basis by HNF on the congruence kernel. For a representative $\rho\in M$ and any $j\ge0$,

$$
 (\rho+\pi^jE_1)\cap(\rho+\pi^jE_2)
                  =\rho+\pi^jM.                       \tag{5}
$$

The identity follows by translation and multiplication by the nonzero scalar $\pi^{-j}$. In particular these branches retain the actual intersection, even when the indices between the ambient factors and their sum are even. The pair of ambient tags identifies the intrinsic tag.

The quotient $M/\pi M$ has $2^\ell$ elements by the determinant of multiplication by $\pi$. It is killed by two, hence has binary dimension $\ell$. Compute representatives $\delta_\nu\in M$ by Smith normal form on the multiplication-by-$\pi$ map. The children of an intrinsic branch $(j,\rho)$ are

$$
             (j+1,\rho+\pi^j\delta_\nu),
                    \qquad 1\le\nu\le2^\ell.           \tag{6}
$$

They partition $\rho+\pi^jM$. All centers remain in $M$, and the branching is constant at fixed original ring rank. Representatives can be stored as sums of the original digits times powers of $\pi$, so their bit lengths grow polynomially in the depth and input length.

## Exact pricing in either chart

For $E_1$, write the branch center in rectangular coordinates as $(\rho_x,\rho_y/C)\in R^\ell$. Its coset is a product of affine cosets of $\pi^jR$, with scalar energy weights $1$ or $C^2$.

For $E_2$, apply the similarity $DV$. The center becomes $DV\rho\in E$, the coset becomes $DV\rho+\pi^jE$, and energies in the original space are the rectangular energies divided by $D^2$. All operations are exact rational arithmetic.

Here the affine coefficient decoder needs no residue enumeration. For one coordinate coset $r+\pi^jR$, write $j=nq+e$, $0\le e<n$. Since $\pi^nR=2R$, write $x=r+2^qz$. For each bit $v_i=z_i\bmod2$, the allowed integer coefficient is in

$$
                  r_i+2^qv_i+2^{q+1}\mathbb Z.
$$

Compute its least squared cost separately for a zero and a nonzero coefficient. The nonzero cost in a progression containing zero is achieved at $\pm2^{q+1}$. The binary word $v$ must be divisible by $(1+X)^e$ modulo $(1+X)^n$.

At length $2h$, write $u+X^hv=(u+v)+(1+X)^hv$. If $e<h$, pair local costs with prescribed XOR $u+v$ and recurse at cutoff $e$. If $e\ge h$, require $u=v$ and recurse at cutoff $e-h$. Add costs and OR the nonzero flags. At length one allow either bit and retain the requested flag. Across the $\ell$ rectangular coordinates, combine flags by OR. Backpointers recover the actual least nonzero vector of each affine chart coset, including when that coset contains zero. This takes polynomial work in $n\ell$, the depth and coefficient bit lengths. [Affine decoder and two-cube case](SYMMETRIC_INTERSECTION_SEARCH.md#exact-affine-decoding-of-one-tag-including-nonzero-vectors)

For a threshold $B$, discard a branch if either chart's exact nonzero minimum exceeds $B$. Every true nonzero intersection point of energy at most $B$ survives. If either returned chart minimizer belongs to $M$ and has energy at most $B$, return it as an early checked witness.

## Terminal uniqueness and a charged exact search

Use $U=Q^2$ from (4), or any other integer upper bound on $\mu(M)$. Choose $q_*$ with $4^{q_*}>4U$ and set $J=nq_*$. Then

$$
 \pi^JE_1=2^{q_*}E_1,
 \qquad \lambda_1(\pi^JE_1)>2\sqrt U.                 \tag{7}
$$

Every $E_1$ branch at level $J$ has at most one point of energy at most $U$. If its decoder returns $v$ of energy at most $B\le U$, test $v\in M$. Success gives the required original vector. Failure rejects the branch since any desired point in (5) would give a second such $E_1$ point, contradicting (7). Both chart bounds may pass on a terminal branch that the original membership test rejects.

Without an external work cap this is a finite deterministic decision algorithm, with no sampling or projection assumption. For optimization, use the same $J$ for all integer thresholds $0\le B\le U$.

Let $\mathcal T_j(B)$ be the complete set of intrinsic nodes surviving both chart bounds at level $j$, before terminal membership checks, and put $W(B)=\sum_{j=0}^J|\mathcal T_j(B)|$. It is monotone in $B$. Generate only children of retained nodes. The number of chart-pricing calls is at most $1+2^\ell W(B)$, and the bit work is

$$
           (1+2^\ell W(B))\operatorname{poly}(S+J).      \tag{8}
$$

The storage is bounded by the largest retained level times a polynomial bit factor. Here $S$ includes the coefficient reduction, check matrix and symmetric-chart descriptions. Since $J=O(n\log(U+1))$, all height and precision costs are polynomial.

A cap produces three possible statuses. YES includes a checked nonzero witness. A completed NO certifies infeasibility. CAP, after more than a supplied number of retained nodes, is inconclusive. The non-NO predicate is exactly $(B\ge\mu(M))$ or $(W(B)>T)$. Doubling $T$ and binary-searching the first non-NO threshold, accepting only a genuine YES with a completed NO just below it, gives total $(1+2^\ell W(\mu(M)))\operatorname{poly}(S+J)$ work. This is the same monotone capped-search argument as [joint syndrome search](JOINT_SYNDROME_SEARCH.md#a-total-bound-at-the-optimum).

The reduction proves that two individually symmetric, exactly decodable factors suffice to represent every original instance at fixed ring rank. What remains for the unrestricted quasipolynomial claim is a uniformly efficient way to handle their joint width or perform a different global matching operation. The [native two-cube analysis](SYMMETRIC_INTERSECTION_SEARCH.md#exponential-false-width-including-jumps) already shows exponential false width for plain matching of individual chart bounds.
