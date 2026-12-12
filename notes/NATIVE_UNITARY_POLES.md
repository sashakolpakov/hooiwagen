# Native poles of lower-field unitary maps

Let $n=2m\ge 8$ be a power of two, $X=\zeta_{2n}$, $Y=X^2$, $K=\mathbb Q(X)$ and $F=\mathbb Q(Y)$. Write $R=O_K=S+XS$ and $S=O_F$. Use the ordinary coefficient metric on $R$. At an odd split prime $p$, fix a primitive $2n$-th root $\omega$ and put $P=\{f\in R:f(\omega)=0\}$. A lower-field unitary $U$ acts on the two coefficients of $a+Xb$ by a matrix over $F$ satisfying $U^\dagger U=1$. Its input and output have the same physical energy. Its admissible input lattice is $P\cap U^{-1}P$.

**Two conclusions.** If the native congruence saves any index for $U$, every admissible word also vanishes at the input-determined root $-\omega^{-1}$. For a mixed shortest word, this second zero is necessary whenever both $U$ and $U^{-1}$ have a pole at the defining lower place. Independently, on $2^{m/2}\le p<2^{1+m/2}$ a genuinely mixing unitary with a pole above $p$ has denominator ideal of norm at least $5^{m/4}$. These tests cover arbitrarily dense coefficient arms.

## When the native congruence absorbs a denominator

Put $\theta=\omega^2$, let $\mathfrak q$ in $S$ be the prime for evaluation at $\theta$, and identify the completion there with $\mathbb Q_p$. The place $\bar{\mathfrak q}$ corresponds to $\theta^{-1}$ and is distinct. At $\mathfrak q$ write

$$\Lambda=\mathbb Z_p^2,\qquad A=P_{\mathfrak q}=\{(a,b)\in\Lambda:a+\omega b=0\pmod p\},\qquad G=U_{\mathfrak q}^{-1}.$$

At every other lower place $P$ agrees locally with $S^2$. Define $C=\Lambda\cap G\Lambda$ and $C'=A\cap GA$. The ratio of the two **global integer indices** is

$$\frac{[P:P\cap U^{-1}P]}{[R:R\cap U^{-1}R]}=\frac{[C:C']}{p}\ \in\ \{p^{-1},1,p\}.$$

Indeed $C/C'$ injects into $(\Lambda/A)\oplus(G\Lambda/GA)$ by the two quotient maps. All factors away from $\mathfrak q$ cancel.

Suppose the ratio is $1/p$. Then $C\subseteq A$ and $C\subseteq GA$. Neither $\Lambda$ nor $G\Lambda$ contains the other, since either inclusion makes one of these conditions impossible. In a Smith basis of $\Lambda$ we can therefore write $G\Lambda=p^s\mathbb Z_p e_1+p^{-t}\mathbb Z_p e_2$ with $s,t>0$. The reduction of $C$ is exactly the line of $e_2$, so $A=p\mathbb Z_p e_1+\mathbb Z_p e_2$. In particular $\Lambda+G\Lambda\supset p^{-1}A$.

Conjugation identifies the two completed scalar fields. Under that identification $U_{\bar{\mathfrak q}}^{-1}=G^{-\mathsf T}$, and $\vee$ denotes the local dot-product dual. Thus

$$(P\cap U^{-1}P)_{\bar{\mathfrak q}}=\Lambda\cap G^{-\mathsf T}\Lambda=(\Lambda+G\Lambda)^\vee\subseteq p A^\vee.$$

Modulo $p$, $pA^\vee$ is the span of $(1,\omega)$. An admissible $f=a+Xb$ satisfies $a(\theta^{-1})-\omega^{-1}b(\theta^{-1})=0$. Equivalently $f(-\omega^{-1})=0$. The two upper primes are distinct, so $p^2$ divides $|N_K f|$ for every nonzero admissible $f$. In particular a word with $v_p(N_K f)=1$ receives no index saving, at any pole order or auxiliary denominator.

**A restriction independent of index saving.** If a physical shortest vector $f=a+Xb$ in $P$ has both components nonzero, its reduction $(a(\theta),b(\theta))$ spans $A\bmod p$. If the reduction were zero, the two nonzero pure components would both belong to $P$ and each would have strictly smaller energy. If both $U$ and $U^{-1}$ have a pole at $\mathfrak q$, the Smith exponents again have opposite signs. An admissible mixed minimum is in $C$, so its nonzero reduction identifies $\langle e_2\rangle=A\bmod p$. The same dual calculation gives the second zero. This applies to every $p$-polar reflection at $\mathfrak q$ (and every pole there with $v_{\mathfrak q}(\det U)=0$). If $U$ is integral at $\mathfrak q$, admitting even one mixed minimum implies that its reduction maps $A\bmod p$ into itself.

A relative index smaller than $p$ rules out a pole at either $\mathfrak q$ or $\bar{\mathfrak q}$. In that range $U$ preserves $A$ and the conjugate cube by inclusion. The latter yields $U^{-1}_{\mathfrak q}\Lambda\subseteq\Lambda$ by duality. The two inclusions bound the determinant valuation on opposite sides of zero. Both inclusions therefore are equalities and the maps at both places are invertible integral. At each other place over $p$, the native and ambient lattices already agree, so index smaller than $p$ also rules out a pole there.

## The first possible one-sided pole

Assume the whole denominator at places over $p$ is $\mathfrak q$ with exponent one, and one mixed minimum is admissible. The reduction of $pU_{\mathfrak q}$ kills its nonzero residue in $A\bmod p$. Hence $U$ maps **all** of $P\otimes\mathbb Z_p$ into $R\otimes\mathbb Z_p$. This selects the $p$-part of $U^{-1}R$ uniquely from the original input.

Indeed the self-dual lattice $(U^{-1}R)\otimes\mathbb Z_p$ contains $P\otimes\mathbb Z_p$. The coefficient dual is $P^*=\bar P^{-1}$, since $R^*=R$ and the pairing is the constant term of $x\bar y$. The discriminant group $P^*/P$ has order $p^2$ and is killed by $p$, as $P$ and $\bar P$ are distinct split factors. The lattices $R$ and $V=P/\bar P$ give two different isotropic lines for the induced nondegenerate symmetric pairing valued in $p^{-1}\mathbb Z_p/\mathbb Z_p$. In these line coordinates the quadratic form is a nonzero multiple of $xy$ over $\mathbb F_p$. These are all the isotropic lines, and every self-dual extension determines one. A genuine pole excludes the local cube, leaving $(U^{-1}R)_p=V_p$.

If there are auxiliary denominators, this argument determines only the $p$-part. With no other denominator, unitarity and conjugation make $U$ and its inverse integral away from $p$, so $U^{-1}R=V$. Equivalence of $V$ to the coefficient cube in this case can be tested by its integral norm-one routine. Indeed if $V$ contains a norm-one element $z$, then $z\bar z$ is totally positive integral and its normalized trace is one. The norm bound forces $z\bar z=1$, and $zR=V$ by equal covolumes. Conversely any cube isometry supplies a norm-one element. The same neighbor arises in orthogonal conductor charts. [Unimodular neighbor](UNIMODULAR_NEIGHBOR_FOLD.md)

## The denominator gap for mixing both arms

Let $D=\{s\in S:sU\in M_2(S)\}$ and $H=N_F D$. A nonmonomial $2\times2$ unitary has all four entries nonzero, by orthogonality. Select a column $(u,v)$ containing a pole over $p$. Write $A_0=u\bar u$, $B_0=v\bar v$, and $t_u=N_F((u)D)$, $t_v=N_F((v)D)$. Both $t$'s are positive rational integers and $A_0+B_0=1$.

If $A_0\ne B_0$, the nonzero ideal $(A_0-B_0)D\bar D$ is integral, whence $|N_F(A_0-B_0)|\ge H^{-2}$. At every embedding,

$$1=(A_0-B_0)^2+4A_0B_0.$$

Taking geometric means gives $1\ge H^{-4/m}+4(t_ut_v/H^2)^{2/m}$, so $H^4\ge5^m$. The product inequality used here follows by expanding $\prod(x_i+y_i)$ and applying AM–GM separately to the terms with each fixed number of $y$ factors. This argument applies to the column itself. An earlier conductor-index bound uses the same arithmetic inequality on two orthogonal projected axes. [Orthogonal conductor index](ORTHOGONAL_CONDUCTOR_INDEX.md)

If $A_0=B_0=1/2$, a pole of $u$ at a prime above $p$ forces a zero at its conjugate prime, since $p$ is odd. Thus $t_u\ge p$ if $u$ has the pole and likewise for $v$. The inequality $1=A_0+B_0\ge2|uv|$ at all embeddings gives $H\ge 2^{m/2}\sqrt{t_ut_v}\ge2^{m/2}\sqrt p$. On $p\ge2^{m/2}$ this exceeds $5^{m/4}$.

Consequently $H\ge5^{m/4}$ for every nonmonomial unitary having a pole over a native prime in the stated interval. If $D$ contains a designated prime of norm $p$, any remaining denominator must have norm at least $5^{m/4}/p>\tfrac12(5/4)^{m/4}$. For dyadic $m\ge16$ this exceeds one throughout the interval. The bound concerns the absolute norm of the auxiliary ideal. A fixed small rational auxiliary prime can already have a large residue degree.

**The exact remaining menu at one prime.** For any specified prime $\mathfrak l\mid p$ and $D\mid\mathfrak l$ in this range, every unitary is monomial. A nonzero entry $c$ has $c\bar c=1$. Its ideal is either $S$ or $\bar{\mathfrak l}/\mathfrak l$. The first case gives the roots of unity in $F$. In the second case, test the displayed fractional ideal for a generator of prescribed norm one, then multiply any generator obtained by all $2m$ roots of unity. Two placements and two columns give at most $2(4m)^2$ matrices for this place. All $m$ places and all matrices are therefore available in polynomial time with the prescribed-generator algorithm, before testing any target. For each listed matrix the affordable lifts still have to lie in $P\cap U^{-1}P$. [Prescribed generator test used in the conductor fold](CONDUCTOR_FOLD.md)

## Which cuts this gives

The second zero yields the input-defined ideal $J=P_\omega\cap P_{-\omega^{-1}}$. Write $\rho(X)=-X^{-1}$. This involution preserves $J$, the coefficient metric and the set of signed rotation orbits in $J$. If an odd number of original minimum orbits is contained in $J$, one orbit is fixed by $\rho$. A word on it satisfies $\rho f=X^k f$ with $k$ even (apply $\rho$ twice). All $n$ even exponents modulo $2n$ can be tried. The resulting rational kernels are lines over $K^\rho$, since two nonzero solutions have fixed ratio; $X^{-k/2}$ times a scalar of prescribed $\rho$-sign yields a nonzero solution. More explicitly, $\rho(X^{-k/2})=(-1)^{k/2}X^kX^{-k/2}$, and $i$ has $\rho(i)=-i$. HNF intersects each line with $J$ in the original coordinates. This gives a half-degree cover under the odd-orbit condition. The indices and the denominator gap alone guarantee neither a winning orbit in $J$ nor subsequent coverage down the tower.

The replay checks the local index ratio, primitive reductions and conjugate annihilators in finite local charts, including every combination of the two Smith exponents from $-1,0,1$. It also checks the exact native interval bound without logarithms. Run `python3 experiments/native_unitary_poles.py`. [Local arithmetic replay](../code/experiments/native_unitary_poles.py)

The known neighbor also lets one list every lower-field unitary whose remaining denominators are cleared by a polylogarithmic rational integer. The construction works even when the corresponding ideal has exponential norm. [Transported rotation and complete unitary search](NATIVE_UNITARY_NEIGHBOR_SEARCH.md)
