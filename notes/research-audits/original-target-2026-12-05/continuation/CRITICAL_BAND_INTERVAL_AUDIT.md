# The endpoint for interval shortest vectors

Let $n$ grow through powers of two. In a generating power basis take the negacyclic shift $J$, the energy $q(x)=A\|x\|^2-B\langle x,(J+J^{-1})x\rangle$, $B>0$, and $\delta=A-2B\cos(\pi/n)>0$. Put $r=32/9$. If $A<2B$ and a noninterval vector has $q(x)≤2B$, then

$$
B/\delta\ \ge\ \left(64/(e\pi^2r)+o(1)\right)n r^{n/16}.
$$

The error is uniform in $A,B$. This covers the exponential endpoint $2^{cn}$ for $c=\log_2(32/9)/16$ and every linear prefactor below $64/(e\pi^2r)$ for sufficiently large $n$. The parameter $B/\delta$ is invariant under scaling the Gram.

## The lightest block

Write $y=(1-J)x$, $\lambda_j=2-2\cos(j\pi/n)$ and let $s$ be the real first harmonic of $y$. Every $q(x)≤2B$ satisfies

$$
R^2:=\|y-s\|^2\le 2/(1-\lambda_1/\lambda_3)=9/4+O(n^{-2}).
$$

Indeed $q=B(\|y\|^2-\lambda_1\|x\|^2)+\delta\|x\|^2$, and each higher harmonic contributes at least $B(1-\lambda_1/\lambda_3)$ times its $y$-energy. Write $s_i=Y\cos(i\pi/n+\phi)$. Then $\|s\|^2=nY^2/2$ and $\|x\|^2≤2B/\delta$ give $Y≤2\sqrt{B\lambda_1/(n\delta)}$.

The sum of the integer coefficients of $y$ is even. A nonzero $y$ of squared norm two has two signed unit coefficients. Up to signed rotation it equals $1-J^k$ for $1≤k<2n$, $k\ne n$, identifying polynomials with their coefficient vectors. Dividing by $1-J$ gives an interval of length $1,\ldots,n-1$ after cancellation with $J^n=-1$. Conversely every signed rotation of such an interval has difference of squared norm two.

A noninterval thus has $\|y\|^2≥4$. Integrality gives $\|y\|_1≤\|y\|^2$, whence $R^2≥(1-2Y)\|y\|^2$. For all sufficiently large $n$, any noninterval through the cap has $Y>1/8$. This excludes a zero first harmonic.

Take the lightest of the eight residual blocks on coefficient positions $j+8k$, of length $d=n/8$, and call its residual norm $\epsilon$. Then $\epsilon^2≤R^2/8≤r^{-1}+O(n^{-2})$. On this block the first harmonic has squared norm $dY^2/2$ by orthogonality. A zero integer block would force $dY^2/2=\epsilon^2$, contradicting $Y>1/8$ for large $n$. Its polynomial $f\in\mathbb Z[X]$ is therefore nonzero of degree less than $d$.

At the primitive $2d$-th roots the absolute product of the evaluations of $f$ is a positive integer since $X^d+1$ is irreducible. The two first-frequency values each have magnitude at most $dY/2+\sqrt d\,\epsilon$. On the other $d-2$ bins the harmonic vanishes, and Parseval bounds their total squared magnitude by $d\epsilon^2$. Consequently

$$
1≤(dY/2+\sqrt d\,\epsilon)^2
       \left(d\epsilon^2/(d-2)\right)^{(d-2)/2}.
$$

For $d>2$ this implies $\epsilon>0$. Rearranging gives

$$
Y\ge(2/d)\left[\left((1-2/d)/\epsilon^2\right)^{(d-2)/4}
                        -\sqrt d\,\epsilon\right]
 \ge\left(2e^{-1/2}/\sqrt r+o(1)\right)r^{d/4}/d.
$$

Here $(1-2/d)^{(d-2)/4}\to e^{-1/2}$ and the $O(n^{-2})$ error in the bound on $\epsilon^2$ contributes a factor $1+o(1)$. Comparing with $Y≤2\sqrt{B\lambda_1/(n\delta)}$, using $\sqrt{\lambda_1}\sim\pi/n$ and $d=n/8$, proves the endpoint.

## Full shell and hidden chart

An interval of length $k$ has energy $2B+(A-2B)k$. For $A<2B$ a unit vector supplies the cap $2B$. In the interval regime the minimizing length is $n-1$ and the entire shell is its $2n$ signed rotations. For $A>2B$, the identity $q=B\|y\|^2+(A-2B)\|x\|^2$ gives the $2n$ units as the whole shell without a ratio restriction. For $A=2B$ every interval minimizes. The odd-power relabeling $\zeta\mapsto-\zeta$ reverses the sign of the lag coefficient.

If the generating basis is hidden, the [geometric-mean version of profile recovery](TWO_INDEX_BAND_SPECTRAL_FLOOR.md#the-determinant-suffices-for-the-chart-search) supplies a chart in polynomial time here. Put $D=n/2$, $\beta=2\cos(\pi/n)$, and $\Psi(X)=2T_D(X/2)$. Factoring $\Psi$ and replacing $A/B$ by the smaller largest root $\beta$ in all factors except the first gives

$$
N_+(h)\ge\delta B^{D-1}\Psi'(\beta)\ge\delta B^{D-1}D.
$$

Thus for $A<2B$, the ratio $A/N_+(h)^{1/D}≤2[B/(D\delta)]^{1/D}$ is bounded absolutely in the endpoint regime. For $A≥4B$ that ratio is at most two by the spectral floor. For $2B≤A<4B$, the conjugatewise bound $h≥B(2-\zeta-\zeta^{-1})$ and $\Psi(2)=2$ give a bound of four. One enumerates the chart list at constant geometric-mean cap, selecting a verified width-one chart satisfying the proved interval criterion. The finite initial degrees may use the generic exact solver. This concludes exact SVP. Neither arbitrary-target CVP nor the constant-$\delta$, $B=2^n$ family follows from the argument.
