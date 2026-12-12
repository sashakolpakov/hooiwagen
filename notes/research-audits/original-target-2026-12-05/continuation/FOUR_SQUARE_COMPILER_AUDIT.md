# Constructing four squares in the real dyadic tower

**Compiler theorem.** Let $F=\mathbb Q(\zeta+\zeta^{-1})$ for a primitive dyadic root of unity $\zeta$. Given a totally positive $a\in F$ in rational field coordinates, one can return $x_0,x_1,x_2,x_3\in F$ with $\sum_j x_j^2=a$ in unconditional classical Las Vegas polynomial bit time, with the field degree charged. When $a$ is integral, the output has one ordinary integer denominator of $O(d^2+d\log(d+1))$ bits, independent of $a$, where $d=[F:\mathbb Q]$. Both the quaternion construction and its normalization below are deterministic after the base cases over $\mathbb Q$. The result applies to exact conversion of an invariant positive Hermitian metric to a coefficient metric. It supplies no algorithm to find short vectors in that metric.

## What the external algorithms prove

Hilbert's four-square statement for totally positive elements of number fields was proved by Siegel. Decompositions here are over the **field**: a totally positive algebraic integer need not be a sum of integral squares. Koprowski gives algorithms for finding representations of minimal length over global fields. In Algorithms 3 and 4 the auxiliary prime search terminates by positive density, and the method also uses $S$-singular square classes and relative norm equations. The paper supplies no uniform polynomial bit bound in the growing field degree. Explicit existence bounds for small isotropic vectors likewise control output height without giving the search cost required by the compiler. [Siegel's theorem and integral distinctions](https://doi.org/10.1007/s13163-026-00582-8) · [Koprowski, Algorithms 3–4 and Remark 1](https://arxiv.org/pdf/2111.08558#page=9) · [Chan, Fukshansky and Henshaw, Theorem 1.1](https://arxiv.org/pdf/1307.0564#page=2)

Over $\mathbb Q$, Pollack and Treviño's §4 gives an unconditional randomized algorithm for the four-square representation of a positive integer $N$. It uses $O((\log N)^2/\log\log N)$ expected arithmetic operations on polynomial-in-$N$ integers and hence polynomial expected bit time. Every output is verified by summing the four squares. Their final section also describes a deterministic polynomial algorithm when the factorization of $N$ is supplied. The construction here does not assert an unconditional deterministic polynomial bound on arbitrary unfactored base inputs. Neither the factorization nor any quantum computation or GRH assumption is needed for the stated Las Vegas bound. [Pollack and Treviño, §§4 and 5](https://math.colgate.edu/~integers/sjs15/sjs15.pdf)

## Deterministic normalization of a supplied representation

Suppose $a\in O_F$ is totally positive. Let $w=(P,D)\in O_F^4\times O_F$ be a supplied solution with $D\ne0$ and $\|P\|^2=aD^2$, where $\|P\|^2=\sum P_j^2$ is field-valued. In degree $d>1$, use the integral basis $1,\zeta^k+\zeta^{-k}$, $1\le k<d$. These elements are monic triangular polynomials in $\zeta+\zeta^{-1}$, and their conjugates have magnitude at most 2. For $d=1$ use the basis $1$. Write $v\in\mathbb Q^{m}$, $m=4d$, for the coefficients of $P/D$.

Find integers $q>0$ and $p\in O_F^4$ with $q\le N$ and $|\sigma(qP_j/D-p_j)|<1/8$ for every $j$ and embedding $\sigma$. Here one may take $N=(2^m 100d)^{m+1}$. Apply rational LLL to the full rank lattice
$$
          \{(q/N,\ qv-z): q\in\mathbb Z,\ z\in\mathbb Z^m\}.
$$
Its covolume is $1/N$. The standard first-vector bound is $2^{m/4}N^{-1/(m+1)}<1/(16d)$. An output vector this short must have $q\ne0$, since a nonzero vector with $q=0$ has length at least one. Adjust the sign. The coordinate errors and the basis conjugate bound give the required archimedean inequalities. Rational LLL is implemented by clearing a common denominator; the bit size of that denominator, computed from $P/D$, is polynomial in the written data and $d$. [Lenstra, Lenstra and Lovász, §1](https://doi.org/10.1007/BF01457454)

If $qP=Dp$, output $p/q$. Otherwise take $z=(p,q)$, the field quadratic form $Q(P,D)=\|P\|^2-aD^2$ and its symmetric bilinear form $B$. Replace $w$ by
$$
       w'=Q(z)w-2B(w,z)z,\qquad
       D'=D\|p-qP/D\|^2 .
$$
The second identity follows by expanding the last coordinate of the first formula using $Q(w)=0$. The first formula shows $w'$ is integral and has $Q(w')=Q(z)^2Q(w)=0$, including when $Q(z)=0$. Since at least one error is a nonzero field element, its value at every embedding is nonzero. Total reality gives $0<|\sigma D'|<|\sigma D|/16$ at every embedding. Therefore $D'\ne0$ and the positive absolute norm of this integral denominator shrinks by at least $16^d$ in every nonterminal step. The process must return a solution with ordinary denominator at most $N$ after $O(1+\log|N_{F/\mathbb Q}(D)|)$ steps.

No coefficient growth is hidden in this count. All successive $|\sigma D|$ are bounded by their initial maxima, and $|\sigma P_j|\le|\sigma D|\sqrt{\sigma a}$. The real conjugate matrix of the displayed integral basis has Gram matrix $\operatorname{diag}(d,2d,\ldots,2d)$ from cyclotomic orthogonality. Thus an embedding bound on an integral element bounds its integer coordinates up to a polynomial factor, and exact division to form $P/D$ is a polynomial-bit linear solve. The returned numerator satisfies $|\sigma p_j|\le N\sqrt{\sigma a}$. The full normalization is deterministic polynomial bit time in $a,P,D,d$. The proof gives an effective descent from the given solution, rather than an enumeration up to a height bound.

## Building the initial point by quadratic descent

First take integral $a$. The successive maximal real dyadic fields form an explicit quadratic tower. At $F/F_0$ let $\tau$ be the nontrivial involution. If $a=\tau(a)$, recurse in $F_0$ on the same input. Otherwise, define
$$
                 t=a+\tau(a),\qquad v=a\tau(a).
$$
The two quantities are integral and totally positive in $F_0$. In Hamilton quaternions over $F_0$ write $N_H$ for the reduced norm. Recursively construct $Z/Q$ with $Z\in O_{F_0}^4$, $Q$ a positive ordinary integer of the bounded size above, and $N_H(Z)=Q^2v$. Define
$$
             X=Qa+Z,\qquad b=Q^2t+2QZ_0\in O_{F_0}.
$$
The quadratic equation $a^2-ta+v=0$ gives $N_H(X)=ab$. At every real embedding of $F_0$, the two conjugates of $a$ over it are distinct positive reals, so $t>2\sqrt v$. Since $|Z_0|\le Q\sqrt v$ at that place, $b$ is strictly positive there. Recursively represent $b=N_H(Y)$ in $F_0$, say $Y=P/q$ with integral $P$ and ordinary $q$. The quaternion $X\overline P/(qb)$ has norm $a$, since $N_H(P)=q^2b$. Its integral numerator and integral nonzero denominator start the normalization above. For rational field input $a$, choose a common positive integer denominator $c$ first, represent the integral $c^2a$, and divide by $c$.

Let $S(a)=\log\max(2,\max_\sigma\sigma a)$. The first child has $S(v)\le2S(a)$. The second has $S(b)\le S(a)+2\log Q+O(1)$ because $|\sigma Z_0|\le Q\sqrt{\sigma v}$. At degree $e$, the normalized ordinary denominator has $\log Q=O(e^2+e\log(e+1))$. The depth is $\log_2d$ and there are at most $2d-1$ nodes. Consequently all node input heights and normalized output heights are polynomial in $d$ and the original bit length. There are only a fixed number of quaternion products before each normalization; their initial data have the same polynomial-bit property. Field arithmetic, transfer between neighboring bases, the reflection loop and verification are polynomial per node. The integer leaves use the unconditional base algorithm cited above.

For instance $a=3+\sqrt2$ has $t=6$ and $v=7$. Take $Z=2+i+j+k$, $Q=1$, $b=10$ and $Y=3+i$. Then $X\overline Y/b$ yields the four coordinates
$$
 \frac{16+3\sqrt2}{10},\quad \frac{-2-\sqrt2}{10},\quad
 \frac{2}{10},\quad \frac{4}{10}.
$$
Their squares sum to $3+\sqrt2$.

## Number of coefficient tracks

Hermitian elimination over $K=\mathbb Q(\zeta)$ of an invariant rank-$r$ metric gives $r$ totally positive diagonal elements in $F=K^+$. Decompose each into four real squares as above. Because $i\in K$ when the conductor is divisible by four, $x_0^2+x_1^2+x_2^2+x_3^2$ is the sum of two Hermitian squares $|x_0+ix_1|^2+|x_2+ix_3|^2$. Hence the diagonalized metric has an exact representation by $2r$ coefficient tracks over $K$, up to its fixed trace normalization. An ordinary common denominator gives an integral coefficient module at a known squared scale. These metric tracks alone need not give a saturated image. The first saturated construction used $12r$ tracks. Pairing the four scalar padding squares into the matrix $W=\left(\begin{smallmatrix}a&c\\-\bar c&\bar a\end{smallmatrix}\right)$, where $|a|^2+|c|^2=D^2-1$, gives $W^*W=(D^2-1)I$. Applied in pairs to the $2r$ membership tracks, this reduces the complete saturated construction to $6r$: $2r$ original membership tracks, $2r$ padding tracks and $2r$ exact metric tracks. This refinement was independently checked after the initial audit. [Saturated compiler proof](../../../SATURATED_COEFFICIENT_EMBEDDING.md) Priority of the quadratic-tower formula and the simultaneous-approximation descent as a combined algorithm has not been established. [Repository's coefficient-space formulation](../../../COEFFICIENT_REDUCTION.md)

## Exact finite check

The replay constructs four-square witnesses for both $3+\sqrt2$ and $5+2\sqrt2$ from their integer trace and norm data. Multiplication by a unit-norm quaternion gives the first witness a nonrational denominator of 1,453-bit absolute norm. Twelve LLL-selected reflections each reduced its absolute norm by more than 256 while preserving the field-valued quadratic identity. The final exact approximation returned ordinary denominator 1,746,410. All checks use rational arithmetic and integer LLL. [Replay](../../../../code/research-audits/original-target-2026-12-05/continuation/four_square_descent_replay.py) · [Output](../../../../code/research-audits/original-target-2026-12-05/continuation/four_square_descent_results.json)
