# Pricing a cycle without listing its residues

Let $p$ be an odd prime, $n$ a power of two, and $\omega$ of order $2n$ modulo $p$. A native word has integer coefficients $x_i$, energy $\sum_i x_i^2$ and syndrome $\sum_i x_i\omega^i\bmod p$. The problem is to find the smallest positive energy at syndrome zero.

## Which long tensor powers can we contract directly?

In a commutative group algebra over $\mathbb Z/2^a$, let $A$ be a homogeneous $k$-state transfer matrix with at most $S$ explicit weighted monomials per entry. Coefficients can carry several additive labels, including an exact residue modulo $p$ and integer energy or score tags. Write $m$ for the number of steps. There is an exact contraction independent of the numerical group order. With $L=1+\lfloor\log_2 m\rfloor$ for $m\ge1$, its cost is bounded by
$$
  2^{O(a)}\big((2k(S+1))^{O(k)}(L+1)\big)^{O(a+L)}
  \operatorname{poly}(\text{input bits},L).
$$
This is quasipolynomial when $k,a,\log(m+1)$ and $\log(S+1)$ are polylogarithmic in the input size. Here $k$ is the number of states.

To see the compression, introduce a clock $T$. Expand the adjugate and determinant of $I-TA$ by permutations and put $H=1-\det(I-TA)$. Its constant term in $T$ is zero. The coefficient of $T^m$ in the following formal series is precisely $A^m$:
$$
    \operatorname{adj}(I-TA)\sum_{j\ge0}H^j.
$$
Keep the numerator and $H$ as explicit signed sums. For multiplicities $b_i$ of the monomials of $H$, with $\sum_i b_i=j$, the valuation of their multinomial coefficient is
$$
    v_2\!\binom{j}{b_1,\ldots,b_u}
       =\sum_i\operatorname{popcount}(b_i)-\operatorname{popcount}(j).
$$
This follows by summing $v_2(h!)=h-\operatorname{popcount}(h)$. A contribution surviving modulo $2^a$ has at most $a-1+L$ set bits across all $b_i$, since $j\le m$. Enumerate subsets of at most that many pairs (monomial, bit position). Their clock degrees select the requested term, their exponents give the exact group labels, and their multiplicities determine $j$. There is no scan through all $j$. Compute odd factorial parts modulo $2^a$ by separating the even arguments recursively and using a prefix table of the odd residues modulo $2^a$. The argument also works over a commutative characteristic-two field for parity, including arbitrary field tags. It requires the same matrix at every step.

There is an exact limitation when each transition emits at most one physical coefficient. Carry out the expansion with physical Laurent exponents retained before mapping to the syndrome. Each monomial of $H$ touches at most $k$ physical sites, and each numerator term at most $k-1$. Binary scaling changes coefficient magnitudes but introduces no new sites. Every word with a nonzero formal coefficient therefore has support at most $k-1+k(a-1+L)$. For polynomial $m$ and bounded polynomial-size physical increments, a word on polylogarithmically many sites belongs to a set of size $\exp(\operatorname{polylog}n)$. Each nonzero word's cyclotomic norm has only $O(\log n)$ prime divisors in the native interval $[2^{n/4},2^{1+n/4})$. Thus for almost all split primes there, even input-chosen controls of this kind have no surviving nonzero physical word of zero syndrome. A division by $2^b$ needs $b$ extra precision bits. Physical energy must be checked when repeated increments can hit the same site.

The replay compares full group slices for signed two- and three-state matrices and a 97-step scalar power. It also checks a native specialization. At power $2^j$ modulo four, for $j\ge1$, the coefficient at $s$ is exactly the number modulo four of ordered pairs of signed roots summing to $2^{1-j}s$. Only the all-equal and half-and-half multiplicity patterns can contribute, with weights one and two respectively per unordered choice. The specialization passed 582 comparisons against group-algebra squaring. [Transfer and native replay](../code/experiments/dyadic_transfer_contraction.py)

## Can the position-dependent native tensor itself become one scalar power?

Yes. For a native bound $B=O(n)$ put $d=\lfloor\sqrt B\rfloor$ and $D_z(X)=\sum_{|b|\le d} z^{b^2}X^b$. Use an auxiliary prime $r>\max(2,nd^2)$ which is a quadratic nonresidue modulo $p$. Then $r^{(p-1)/(2n)}$ has order $2n$ modulo $p$. By checking the odd exponents below $2n$, find $\ell$ with $r^\ell=\omega\bmod p$, with $O(\log p+\log n)$ bits. In $\mathbb F_r[X]/(X^p-1)$, for $z\in\mathbb F_r$ and a contiguous suffix of length $u$ after recentering its target,
$$
   \prod_{i=0}^{u-1}D_z(X^{\omega^i})=D_z(X)^{M_u},\qquad
   M_u=\sum_{i=0}^{u-1}r^{i\ell}.
$$
This uses Frobenius on each factor. Store the base-$r$ digit positions of $M_u$. Its ordinary binary expansion can have exponential length.

One may construct enough auxiliary primes in expected quantum polynomial bit complexity. Initialize $S$ with $\max(2,nd^2)!$ after removing its $p$-power. Take uniform $k\bmod p$ until $1+Sk$ is a quadratic nonresidue. Factor this integer. At least one prime factor is a nonresidue, and it is fresh and exceeds the initial cutoff. Multiply $S$ by that prime and repeat until the product of the **new** primes exceeds $(2d+1)^n$. Each trial before factoring succeeds with probability $(p-1)/(2p)$ and every factored integer has polynomial bit length. Factorizations can be checked. For a fixed residue $s$, interpolation from $ud^2+1$ values of $z$ recovers every energy coefficient of the suffix modulo $r$. CRT gives integer counts. Choosing a next digit $b$ changes the remaining target to $(s-b)/\omega$ and reduces the energy by $b^2$. Testing the digits and recurring gives a verified word. This is a reduction to special-index coefficients, with all other costs paid.

**What can be evaluated without a residue table?** Put $R_s(T)=[X^s](1-TD_z(X))^{-1}$ in the group algebra, with $0\le s<p$. Its time-$M_u$ coefficient is the required scalar return. For a regular numerical $T$ with nonzero extreme coefficients, let $G=X^d(1-TD_z(X))$. By binary powering modulo $G$, compute
$$
   A = X^d\big((X^p-1)\bmod G\big)^{-1}\bmod G .
$$
For $2d<p$, the polynomial $(X^d-A(X)(X^p-1))/G$ has degree below $p$ and represents the inverse. Therefore $R_s(T)=[X^s](X^d+A)/G$. Since $G(0)\ne0$, this spatial coefficient uses a recurrence of order at most $2d$ and binary powering at index $s$. Numerical cost is $\operatorname{poly}(d,\log p,\log r)$; a constant $D_z$ is immediate, and $2d\ge p$ allows a table of size $O(d)$. This computation is in the spatial index $s$.

In the time variable, for $z\ne0$ and $d>0$ with $2d<p$, the denominator of $R_0(T)$ has degree at least $\lceil p/(2d)\rceil-1$ when $r>2d$. Indeed $R_0$ is the average of $(1-TD_z(\xi))^{-1}$ over all $p$th roots $\xi$ in a splitting field. Each spectral value has at most $2d$ preimages by the Laurent degree. Each nonzero value gives a distinct pole with nonzero weight in characteristic $r$. This rules out short ordinary linear recurrence interpolation of this resolvent. It leaves extraction at the specified index open.

There is also a degree test for replacing the full product by a low-degree spatial rational function. Suppose $V(X)$ has denominator nonzero on all $p$th roots and takes nonconstant values there invariant under raising $X$ to $\omega$, with $\omega\ne\pm1$. Pigeonhole gives nonzero $u,v$ of absolute value at most $\lceil\sqrt p\rceil$ with $u=\omega v\bmod p$: partition the residues of $j\omega$, $0\le j\le\lceil\sqrt p\rceil$, into $\lceil\sqrt p\rceil$ intervals. Then $V(X^u)-V(X^v)$ vanishes on all $p$ roots. If $\deg V\,(|u|+|v|)<p$, the cleared numerator vanishes identically by its exponent width. Nonconstant rational maps have degrees $\deg V\,|u|$ and $\deg V\,|v|$, unequal since $\omega\ne\pm1$. Consequently $\deg V\ge p/(2\lceil\sqrt p\rceil)$. This test concerns preservation of the full spectrum, whereas pricing one return asks only for a trace.

The scalar-power replay compares 1,139 small-input coefficients with independent word enumeration. On the degree-128 input it checks nine numerical resolvent values against their defining equation, including indices above two billion. These nine checks do not extract the special time coefficient. [Scalar-power and resolvent replay](../code/experiments/native_scalar_return.py)

## Can the input certify just the trace?

Let $F\in\mathbb Z[X]/(X^p-1)$ encode the shell being priced, including the factor $X^{-s}$ for a target $s$. Its augmentation $A=F(1)$ is a one-dimensional energy count. For a primitive complex $p$th root $\xi$, set $v=F(\xi)$ and take a generator $\sigma:\xi\mapsto\xi^g$ of the Galois group. Factoring $p-1$ quantumly and checking a primitive generator have polynomial bit cost. The desired coefficient is
$$
    [X^0]F=\frac{A+\operatorname{Tr}_{\mathbb Q(\xi)/\mathbb Q}(v)}{p}.
$$
At any requested conjugate, compute $v$ by multiplying the one-coordinate theta factors truncated at the energy in question. A shift of the target multiplies by the corresponding phase. Coefficient counts bound all conjugate magnitudes by a known $H$ with polynomial bit logarithm. Standard rigorous complex arithmetic computes absolute precision $2^{-b}$ in time polynomial in $b$ and the native input size. For example, bound every intermediate coefficient by $(2d+1)^n$ and carry guard bits for these products and the number of terms. This uses classical arithmetic on the input.

Here is one explicit search. Choose a work parameter $K$, try subgroup orders $h\mid p-1$ through $K$, and put
$$
  S_h=\sum_{i=0}^{h-1}\sigma^{i(p-1)/h},\qquad
  P_K(Z)=\prod_{\substack{1<j\mid p-1\\\varphi(j)\le K}}\Phi_j(Z).
$$
All candidate orders satisfy $j\le2K^2$, by the elementary bound $\varphi(j)\ge\sqrt{j/2}$, so $\deg P_K\le2K^3$. Its coefficient one-norm is at most $2^{\deg P_K}$ by its unit-modulus roots. Form the evaluations of $u=P_K(\sigma) S_h v$. If any rational polynomial of degree at most $K$, nonzero at one, takes $S_h v$ into the fixed field $\mathbb Q$, this universal choice does too. Indeed every nontrivial eigenvalue remaining in the cyclic span must have its entire cyclotomic factor in that polynomial. Smaller factor subsets can be tried first.

**Fixedness test.** Put $w=(\sigma-1)u$ and let $D=\max(2,2h\,2^{\deg P_K}H)$. This is an upper bound for all conjugate magnitudes of $w$. If $w\ne0$, its absolute field norm is a nonzero integer, so at least half its conjugates have magnitude greater than $1/(2D)$. Otherwise the product of all magnitudes would be smaller than one. Evaluate at independent uniform primitive conjugates with rigorous absolute error below $1/(8D)$ and reject if the estimate exceeds $1/(4D)$ in magnitude. Exact fixedness never causes rejection. The probability of accepting a nonfixed value is at most $2^{-b}$ after $b$ trials. On acceptance round $u$ at one conjugate to its nearest integer with error below $1/4$, rejecting an incompatible interval. If fixed, $u$ is an algebraic integer in $\mathbb Q$ and hence an integer. Then the recovered trace is $(p-1)u/(hP_K(1))$. Check divisibility and the physical count bounds. Charge fresh samples and a union bound across all adaptive calls.

The cost is polynomial in $K$, the requested confidence bits and the shell input size. It is a bounded-error pricing algorithm under the stated filter condition. Exhausting the filters gives an inconclusive result. An empty shell conclusion uses a true unsigned count, and finding a witness by prefix counts requires pricing those prefixes separately. [Orbit-filter replay, including a prefix](../code/experiments/native_orbit_trace.py)

## Can we learn a subtraction from cheaper shells?

Yes, for a given menu. Let $F_0,\ldots,F_{k-1}\in\mathbb Z[C_p]$ have known augmentations. Assume we can bound the absolute values of every conjugate of $u_i=F_i(\xi)$ by $H\ge2$ and evaluate those conjugates to $b$ bits of absolute accuracy in polynomial time in $b$ and the input size. We can recover a basis for **all rational linear relations** among the $u_i$ in time polynomial in $k,\log H,\log p,\log(1/\delta)$ and the evaluation cost, with failure probability at most $\delta$. This allows the coefficients of a subtraction to depend on the input prime.

1. For the height analysis, the Gram matrix $\operatorname{Tr}(u_i\bar u_j)$ has integer entries of absolute value at most $(p-1)H^2$. Its rational kernel is the desired relation space, by positivity. Write $r$ for its rank. Choose $r$ independent columns and solve by Cramer's rule for each dependence on these columns. Determinant bounds give $k-r$ rationally independent integral relations of maximum coefficient at most $A=(k+1)!(p\lceil H\rceil^2+1)^{k+1}$. This argument requires no evaluation of the Gram matrix.
2. Choose an integer $m\ge2$ by doubling until $m\ge k\log_2(2R+1)+\log_2(1/\delta)+1$, where $R=2^{2k} k m A$. This requires polynomially many samples. Choose $m$ independent uniform $t\in\{1,\ldots,p-1\}$ and use the embeddings $\xi\mapsto\xi^t$. For every integer vector $c$ with $\|c\|_\infty\le R$, the conjugates of $\sum c_i u_i$ have magnitude at most $J=\max(2,kR\lceil H\rceil)$. If the sum is nonzero, its integer norm shows that at least half the embeddings have magnitude greater than $1/(2J)$. A union bound over the $(2R+1)^k$ possible vectors shows that, except with probability $\delta$, the samples detect every nonrelation in this box.
3. Choose integer $Q>32J kR$. Build a rank-$k$ row lattice. Row $i$ starts with the $i$th coordinate vector. Append the real and imaginary parts of $Q u_i$ at each sampled embedding, rounded to integers with coordinate error at most one. A true relation of height at most $A$ lifts to a lattice vector of Euclidean length at most $kA\sqrt{2m+1}$. On the simultaneous detection event, every lattice vector of length at most $R$ projects in its first $k$ coordinates to a true relation. Otherwise some sampled real or imaginary coordinate before rounding would have magnitude greater than $Q/(2\sqrt2 J)$, and the accumulated rounding error is at most $kR$.
4. Apply ordinary LLL with parameter $3/4$. The first $k-r$ basis vectors have length at most $2^{k}kA\sqrt{2m+1}\le R$ by the successive-minima bound. Take the rational span of the first-coordinate blocks of **all** output rows of length at most $R$. It contains $k-r$ independent relations and consists entirely of relations on the detection event. All matrices, precisions and integer bit lengths have the claimed cost.

A relation $\sum_i c_i u_i=0$ implies that $\sum_i c_i F_i$ is a rational multiple of $1+X+\cdots+X^{p-1}$, by the minimal polynomial of $\xi$. Hence
$$
   p\sum_i c_i [X^0]F_i=\sum_i c_i F_i(1).
$$
Solve this linear system using already known counts. A target is priced when the system determines its count uniquely. Useful inputs include lower-energy shells whose zero counts have already been proved, their Galois translates, and differences $G-\sigma^jG$ with known count and augmentation zero. If the count is free, the result is inconclusive. When choosing new menus adaptively, use fresh samples and allocate the error budget over the actual calls.

**An input where subtraction helps.** For $n=4,p=73,\omega=10$, write $F_b$ for the unrestricted shell of energy $b$ and let $\sigma(\xi)=\xi^5$. LLL found the primitive-root identity
$$
      F_9(\xi)=7-(\sigma^5F_1)(\xi)+(\sigma^5F_3)(\xi).
$$
The four augmentations, in the order $1,F_1,F_3,F_9$, are $1,8,32,104$. The lower shells have count zero at residue zero. The augmentation correction in the displayed trace equation therefore gives $[X^0]F_9=8$. The replay certifies the identity at all 72 embeddings and independently enumerates the shell. The target by itself has period nine with multiplicative modes of orders three and nine both present. Any shift-only rational filter that prices this target by mapping it to $\mathbb Q$ with nonzero coefficient sum must use all nine offsets modulo the period, since the discrete Fourier transform of its nine aggregate coefficients must vanish in every nontrivial mode. A separate four-site prefix at $p=17$ recovers count four using learned rational coefficients. [LLL and exact count fixtures](../code/experiments/native_orbit_trace.py)

## Can shifts of the target always supply such a relation?

There are dense native inputs on which even an **empty** shell defeats quasipolynomially many arbitrary target shifts. Take an odd square $e$ of order $n$, below $n/64$, for instance the largest odd square below $n/128$ at sufficiently large dyadic $n$. Almost all split primes in $[2^{n/4},2^{1+n/4})$ give minimum energy above $e$. Write $\zeta=\zeta_{2n}$ and, for $j\ge1$, put
$$
    I_j=\frac{1}{2n}\sum_{q(f)=e} f(\zeta)^{2nj}.
$$
Signed rotation acts freely on this nonzero shell, and each summand is constant on its orbit. Thus $I_j$ is an algebraic integer. Galois invariance makes it rational. Modulo $1-\zeta$ every summand is one since $q(f)$ is odd. The number of orbits is odd: support one contributes exactly $2n$ words. For support size $s\ge3$, the count is divisible by $2^s\binom ns$, which is divisible by $4n$ because $v_2\binom ns=\log_2 n-v_2(s)$. For $s=2$ the two nonzero magnitudes differ by parity, supplying a further factor two in the count. Consequently $I_j$ is an odd integer. Its absolute logarithmic height is $O(n(j+1)\log n)$ by Cauchy–Schwarz and the ambient shell count. At most $O(K^2\log n)$ primes in the interval divide some $I_j$ with $1\le j\le K$. [Native prime count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

For each remaining split prime let $a_s=[X^s]F_e$ and $m=(p-1)/(2n)$. Evaluation at $\zeta\mapsto\omega$ gives
$$
   \sum_{s\ne0}a_s s^{2nj}=2n I_j\ne0\bmod p,\qquad 1\le j\le K .
$$
Choose a complex multiplicative character on $\mathbb F_p^\times$ of order $m$ that reduces to $s\mapsto s^{2n}$ at a prime over $p$; this follows by lifting the image of a generator to its root of unity. Its first $K$ powers have nonzero multiplicative Fourier coefficients in characteristic zero. These are genuine modes of $F_e(\xi)$ under $\sigma$. Indeed the $\xi^s$, $s\ne0$, form a rational normal basis. Substituting $1=-\sum_{s\ne0}\xi^s$ subtracts the same $a_0$ from each coefficient and preserves every nontrivial mode.

Suppose a rational combination of at most $K<m$ shifts maps $F_e(\xi)$ to a rational value. Aggregate coefficients $c_t$ over the offsets that give the same node $z_t=\theta^t$, where $\theta$ is the primitive $m$th eigenvalue, choosing its inverse if needed for the Fourier convention. The nonzero consecutive modes force $\sum_t c_t z_t^j=0$ for $1\le j\le K$. The first as many equations as distinct nodes form an invertible Vandermonde system multiplied by a nonsingular diagonal. Every aggregate coefficient is zero. In particular the coefficient sum is zero, so this relation supplies no target trace. This argument allows prime-dependent offsets and rational coefficients, and counts the total shifts after expanding a subgroup average. For $K=\exp(\operatorname{polylog} n)$ the prime exceptions are negligible. The result concerns linear combinations of evaluated shifts of the same shell; the lower-shell identity at $p=73$ uses different inputs.

There is a complementary input-only test for histograms with few changes under an unknown affine action. It uses finite-field moments to discover the direction of the action. [Unknown jump directions](NATIVE_JUMP_DIRECTION_SEARCH.md)

The uniform proof still needs a way to select reference shells and windows whose learned relations determine each required count, or an algorithm for extracting the sparse time coefficient with the same total complexity.
