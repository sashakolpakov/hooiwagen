# Acquire a Gaussian radix for the fixed native pivot

Let \(n=2m\), \(X^n=-1\), and let the native prime check be evaluation at the specified primitive \(2n\)-th root \(\omega\bmod p\). The ordinary coefficient metric permits the fixed antipodal pivot at \(0,m\), with a nonzero pivot pair and two light side caps. This decoder keeps the two physical sides as the real and imaginary coordinates of the same packet. It needs neither half labels nor a small integer primitive lift. [Fixed Gaussian pivot](FIXED_GAUSSIAN_PIVOT.md) · [Integer radix alternative](QUOTIENT_STENCIL_PIVOT_JOIN.md)

## Acquire a small complex base and the actual prime ideal

For an odd \(k\), relabel \(Y=X^k\), and write \(I=Y^m\) for the Gaussian unit. The word now has physical packets \(F_j=u_j+Iv_j\in\mathbb Z[I]\), \(0\le j<m\), and squared cost \(\sum_j|F_j|^2\). The map back to original sites is the signed permutation of the exponents \(kj\) and \(k(j+m)\) modulo \(2n\). Packet zero always belongs to the same two original pivot sites. For other packets the original left or right arm of each component is determined by that permutation, regardless of the new packet order.

Put \(\rho=\omega^k\bmod p\) and \(i_\rho=\rho^m\). Integer Gaussian Euclid on \(p,I-i_\rho\) returns a generator \(\pi\) of their ideal. The evaluation \(\mathbb Z[I]\to\mathbb F_p\), \(I\mapsto i_\rho\), identifies this ideal with its kernel, so \(|\pi|^2=p\). One only needs the two congruence choices \(k\bmod4\) to compute the relevant Gaussian kernels.

Given a numerical norm budget \(A\), enumerate all Gaussian integers \(a\) with \(1<|a|^2\le A\) and \(p\nmid |a|^2\). Match their evaluation modulo each of the two degree-one Gaussian places to the written odd-power orbit of \(\omega\), checking orientation. This acquires candidate complex bases in \(O(n+A)\) field operations up to dictionary factors. It is not necessary to find a small integer representative of \(\rho\). At each accepted base, the original native condition becomes
\[
                         \sum_{j<m} F_j a^j=\pi K
                           \quad\text{for an unknown }K\in\mathbb Z[I].
\]
This equivalence is exact. A multiple of \(\pi\) in the evaluated Gaussian integer is exactly zero at the original prime. No cofactor of \(a^m-I\) is enumerated.

## A finite canonical Gaussian expansion, including base \(1+I\)

For any \(z\in\mathbb Z[I]\), let \(Q_a(z)\) round the real and imaginary parts of \(z/a\) to the nearest integers using one fixed half-open convention. Set \(D_a(z)=z-aQ_a(z)\). The possible remainders constitute the half-open parallelogram of \(\mathbb Z[I]/a\mathbb Z[I]\) described by \(\Re(D_a(z)/a),\Im(D_a(z)/a)\in[-1/2,1/2)\). It contains one point per class, with \(|D_a(z)|\le|a|/\sqrt2\), and the selected remainder depends only on the class.

Since \(|Q_a(z)|\le |z|/|a|+1/\sqrt2\), after \(J\) reductions with \(|a|^J\ge\max(1,|z|)\) the remaining magnitude is at most \(1+(\sqrt2-1)^{-1}<4\). Thus every \(K\) in a written bounded ball has a fixed-length representation with \(J\) regular digits from that tile and one last Gaussian digit in the disk of radius four. No assumption of a terminating complex number system with only the regular digit alphabet enters. The representation is unique at fixed length because each regular remainder is unique. An encoding representing a \(K\) outside the a priori radius cannot give a false solution to the exact physical equation.

For cap \(B\), a safe radius is
\[
            R_K=\left\lceil
             \frac{\lceil\sqrt B\rceil\sum_{j<m}\lceil|a|\rceil^j}
                  {\lfloor\sqrt p\rfloor}\right\rceil .
\]
Find \(J\) by integer comparison \((|a|^2)^J\ge R_K^2\). This does not count or inspect candidate quotient points. The same repeated Gaussian division gives a short digit description \(\pi=\sum_t \pi_t a^t\), stopping when the remainder is an affordable last digit. One may also try the four unit associates of \(\pi\) and other exact stopping rules. This trades the width of the written modulus stencil against the carry radius. All such trials are priced from their actual digits.

## Exact local transfer and cost

At row \(j\), the exact equation is
\[
                  F_j-\sum_t\pi_t k_{j-t}+c_j=a c_{j+1},
                                    \qquad c_0=c_N=0 ,
\]
with outside digits zero and \(N\) the combined tape length. If \(T=\max(4,\lceil|a|\rceil)\), the magnitude of every carry is at most
\[
                          C=\frac{\lceil\sqrt B\rceil+
                                        T\sum_t|\pi_t|}{|a|-1},
\]
using an outward integer bound for the algorithm. The bound follows by induction from the local equation and \(|a|>1\). Conversely the local equations telescope to the original Gaussian equality. On the exact original native cap no genuine word is lost.

Since \(p\nmid|a|^2\), the modulus \(\pi_0\) is a unit modulo \(a\). In the natural digit order, a trial physical packet, the incoming carry and previously reached quotient digits determine the new regular quotient digit uniquely, by one Gaussian modular division. The outgoing carry is then forced. At the single final quotient position, try only its matching radius-four digits. Gaussian integers of norm at most \(B\) give \(O(1+B)\) local trial packets. Require \(F_0\ne0\), and track the two original arm grade counters, including when the reordered packet places its components in the opposite arms. Store the minimum accumulated physical energy and a backpointer per identical carry, live quotient digits and side grades. The fixed pivot orbit theorem gives coverage for at least one original minimum.

For a modulus stencil of degree \(d\), at most \(d\) older quotient digits remain live. One safe state bound is
\[
              O\!\left((1+B)^2(1+C)^2
                       \max\{1,|a|^2\}^{d}\cdot 49\right).
\]
The factor 49 pays the single final radius-four Gaussian digit, while a regular digit has \(|a|^2\) choices. Each row and state pays its \(O(1+B)\) trial packets and at most 49 tail choices. Charge the number of rows, the ordinary bit arithmetic, and all bases and stencil descriptions tested. Capped sparse propagation can be used instead of expanding this upper bound. A refusal is unresolved. All cap and grade factors here are numerical, as in the original light-side problem. The needed small Gaussian radix and a useful actual width are conditions on the input. A quasipolynomial menu of small complex bases likewise only hits a quasipolynomial set of hard rational primes by the necessary norm divisor condition \(p\mid |a^m-I|^2\).

## Verified original native inputs

At \(n=16,p=1153,\omega=194\), the input LLL ceiling is four, and the smallest positive integer primitive lift is 194. Searching the Gaussian norm ball through 64 acquires \(a=-6-2I\) of norm 40 with the correct orientation. The chosen \(\pi\) has radix digits \((3-2I,1+2I,1)\). The permitted Gaussian quotient radius is 58,231. The transfer does not list those quotient points. It reaches 3,524 peak states and uses 108,297 physical trial packets, returning the original minimum of four at the fixed antipodal pivot. An independent original primal enumeration checks every lower grade. The finite scalar ratio scan also finds no positive rational primitive lift with numerator at most eight.

At \(n=8,p=337,\omega=191\), the acquired \(a=-2+I\) has norm five, compared with smallest positive integer primitive lift 30. The transfer returns original minimum six. It uses 30,990 peak states and 57,576 physical trials. At \(n=8,p=17,\omega=3\) it acquires the norm-two radix \(-1-I\) and returns original minimum three using 2,084 peak states. These checks also use the original LLL ceilings and separate lower-grade audits. None of the replays forms a left or right catalogue. [Exact replay](../code/experiments/gaussian_radix_pivot.py)
