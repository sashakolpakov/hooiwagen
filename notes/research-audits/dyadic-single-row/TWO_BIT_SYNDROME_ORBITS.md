# A two-bit selector for signed syndrome orbits

Alexander Kolpakov

Let \(b=2^s,\ n\ge2\) dyadic, and \(Q=b^n+1\). Use \(m\) tracks of \(n\) integer coordinates, simultaneous negacyclic rotation, squared coefficient energy, and one check \(S(x)=\sum_{i<n}b^iu_i=0\bmod Q\), where \(u_i=\sum_{\ell=1}^m a_\ell x_{\ell i}\). At positive grade \(e\), let \(A_e\) count ambient words and \(N_e(a)\) those of syndrome \(a\). The free signed rotation action has order \(2n\). Two bits of the syndrome recover the parity of \(N_e(0)/(2n)\) without enumerating Fourier orbits. The older signed-cycle formula marks a transition of the physical carry. [Single-insertion theta formula](../original-target-2026-12-05/continuation/CYCLE_NECKLACE_RETURN.md)

## Two binary digits

For \(1\le a<Q\), write \(z=a-1\) as an \(sn\)-bit integer. Let \(\gamma(a)\) indicate that bits \(0,s\) of \(z\) are zero and one respectively, and put \(\gamma(0)=0\). Doubling \(a\bmod Q\) shifts \(z\) left and inserts the complement of the outgoing top bit. This follows by subtracting \(Q\) if \(a>2^{sn-1}\). Multiplication by \(b\) shifts each of the \(s\) bit columns one position, complementing its wrap. Along the resulting cycle of \(2n\) bits the back half complements the front. The first \(n\) edges contain an odd number \(m(a)\) of changes, since the last endpoint complements the first. The full cycle has \(2m(a)\) changes, half of them rises. Therefore
\[
 \sum_{j<2n}\gamma(b^ja)=m(a)\equiv1\pmod2.
\]
Every nonzero syndrome orbit is free, since a proper orbit repeats an even number of times. An affine Boolean predicate cannot have this property for even \(n\): summing its value at complementary strings gives a constant \(n\) times.

The counts \(N_e(a)\) are constant on rotation orbits. Subtracting nonzero-syndrome orbits from ambient ones gives
\[
 N_e(0)/(2n)\equiv A_e/(2n)+\sum_{\|x\|^2=e}\gamma(S(x)\bmod Q)\pmod2.
\]
The same formula applies to a cumulative ball after removing the origin. For even \(m\) the ambient term vanishes. Generally its series is \((m\bmod2)(U+U^2)\), \(U=\sum_{j\ge1} Z^{j^2}\). In \(((1+2U)^{mn}-1)/(2n)\) the coefficients of powers one and two have parity \(m\). For \(k\ge3\) use \(\binom{mn}{k}=(mn/k)\binom{mn-1}{k-1}\).

For an exact integer count, weight each rise by \(1/m(a)\). Its sum over each nonzero orbit is one. Read \(m(a)\) as the changes in the \(n\) low base-\(b\) digit bits, closing at the complement of the first bit. Subtract the rational sum from \(A_e/(2n)\). The common denominator divides \(\operatorname{lcm}(1,\ldots,n)\).

## Graded carry computation

Take any integral lifts of the steps. At cap \(T\), set \(U_0=\lceil\sqrt{T\sum_\ell a_\ell^2}\rceil\), \(K=\lceil U_0/(b-1)\rceil+2\). Try every \(c_0\in[-K,K]\). For each tuple \(v\in\mathbb Z^m\) of squared cost at most \(T\), perform Euclidean division \(c+a\cdot v=b c'+d_i,\ 0\le d_i<b\). Add its cost to the grade and discard grades above \(T\). Require an even digit at position zero, an odd one at position one, and close at \(c_n=-1-c_0\). Telescoping gives
\[
 S(x)=1+\sum_{i<n}d_i b^i+c_nQ .
\]
The canonical part ranges from 1 through \(Q-1\). At each nonzero syndrome the true quotient \(c_n\), hence \(c_0\), is unique and the divisions recover its digits. The bound \(|S|\le U_0(b^n-1)/(b-1)\) gives \(|c_n|,|c_0|\le K\), and the update preserves it. For exact rise weights retain the first and previous low bits and the running change count, including the complementary closing endpoint.

The graded table takes \(O(n(2K+1)^2(T+1)(2\lfloor\sqrt T\rfloor+1)^m)\) updates including rejected choices. Exact rise weighting adds a factor \(O(n)\). Counts have \(O(mn\log(2+T))\) bits before the final rational sum, whose common denominator adds \(O(n\log(2+n))\) bits. Each update has polynomial bit cost. The carry range is controlled by the one-site exponent width divided by \(b-1\). Large lifts or numerical grade can make this exceed quasipolynomial time. For exact kernel membership and a witness one can also require every remainder to be zero, close at \(c_n=-c_0\), and retain predecessors. A zero orbit parity by itself can occur on an occupied grade.

## Torus norm and the primal row

In characteristic two the Fourier polynomial of the selector at \(z^Q=1,\ z\ne1\) satisfies
\[
 \sum_a\gamma(a)z^a=z^{1+b}\prod_{\substack{0\le j<sn\\ j\notin\{0,s\}}}(1+z^{2^j})
 =\frac{z^b}{(1+z)(1+z^b)} .
\]
The product sums the free bits of \(a-1\). Put \(u=1/(1+z)\). Then \(u^{b^n}=1+u\), and the mark is \(u(1+u^b)\). Its sum over \(2n\) rotations is one, since pairing positions \(i,i+n\) gives \(u^{b^i}+u^{b^{i+1}}\). In Fourier inversion multiply the histogram transform by this mark at \(z^{-1}\) and sum over all \(Q\)-th roots, with \(Q=1\) in the field. The trivial character contributes zero at a positive grade since \(A_e\) is even.

For \(t\in\mathbb F_b\), put \(W_t(z)=\sum_{|j|\le\sqrt T}t^{j^2}z^j\). Here \(W_t(z)^{b^n}=W_t(z^{-1})=W_t(z)\). Multiplying the \(n\) local evaluations for a track indeed gives its norm down to \(\mathbb F_b\). The sum of the unmarked norm products sees only the ordinary kernel theta modulo two, since nonzero kernel words have signed mates. One numerical value of \(t\) can combine grades. The carry calculation works in the formal variable modulo \(Z^{T+1}\). Interpolating untruncated point evaluations would require accounting for the full polynomial degree, including grades above \(T\).

For the actual primal binary compiler put \(D=rn\) and let \(b_0=2^{s_0}\) be its radix. Use \(b=b_0^r,\ m=2r\) above. The scalar row is \((-\chi H,\chi)\), \(\chi(x)=\sum_{j<D}b_0^jx_j\bmod Q\). The integral matrix \(H\) commutes with the native shift \(J=S^r\). Its \(2r\) track steps in interleaved coordinates are \(-\chi(H e_\ell), b_0^\ell\), \(0\le\ell<r\), each progressing by \(b_0^r\). The least digit grade transfers to an original source winner under the compiler's integer-gap inequalities. The measured orbit bit alone need not detect ties. [Primal row, commutator correction and grade transfer](BINARY_RADIX_PRIMAL_DIGITS.md)

## Individual nonzero field traces at the native grade

Take the published balanced family \(H\) dyadic, \(n=8H^2,\ m_0=n/2,\ b=16H^2=2^s,\ h=H(1+b^{m_0})\), steps \(1,h\). Use the infinite subsequence with \(s=4+2\log_2 H\) dyadic. Its first grade is \(T=1+2H^2\) with one signed orbit. Through \(T\), \(x+H(1+X^{m_0})y=0\bmod(b-X)\) forces literal coefficient equality, since each coefficient has magnitude at most \((1+2H)\sqrt T<b-1\). The energy is then \(T\|y\|^2\). The earlier control gives a direct scalar solution. [Balanced input and Fourier-value bound](../../BALANCED_BINARY_THETA_SECTIONS.md)

Let \(f(Y)=\sum_a (N_e(a)\bmod2)Y^a\bmod(Y^Q-1)\), or use the cumulative positive ball. Take \(e=T\) or \(T-1\). Every nontrivial \(Q\)-th root has a doubling orbit of length \(2sn\), since its odd order divides \(2^{sn}+1\) and \(sn\) is dyadic. At such a root \(z\), rotation gives \(f(z)\in\mathbb F_b\). The contribution after normalization is the actual binary trace \(G(z)\), \(G(Y)=\sum_{j<s}f(Y^{2^j})\bmod(Y^Q-1)\). Indeed lift a primitive root to the unramified 2-adic extension and apply Fourier inversion to the integral histogram. Each nontrivial Frobenius orbit repeats its first \(s\) conjugate evaluations \(2n\) times, since rotation fixes the evaluation under the \(s\)th Frobenius power. The trivial root contributes \(A_e\). Divide by \(2n\) before reducing modulo two. The inverse of \(Q\) reduces to one.

Choose \(e\) distinct sites \(S\subset[0,m_0)\), and write \(V=\sum_{i\in S}X^i\). The syndrome \(V(b)\) has a unique realization through \(e\). Each of its \(e\) occupied pairs \(i,i+m_0\) needs one axis and only the indicated first-track axis gives \((1,0)\). For \(0<j<s\) the inverse under \(2^j\) is \(dX^{-1}V\bmod(b-X)\), \(d=2^{s-j}\). Each occupied pair has one nonzero entry of absolute value \(d\ge2\), so costs at least two. Any unit second-track axis contributes both entries of magnitude \(H\). These comparisons are literal since \(b/2+(1+2H)\sqrt T<b-1\). Thus \(G\) has coefficient one at \(V(b)\), for both shell and prefix. Its support has size \(\le s2^e\binom{2n+e}{e}=\exp(O(n))\) by the bounded \(\ell_1\) norm of integer words. The supports of a basis of cyclic translates of \(G\) cover all \(Q\) positions. Their rank is at least \(Q/|\operatorname{supp}G|\) and equals the number of nonzero Fourier values since \(Q\) is odd. These values are trace bits. At least \(Q/[2sn\exp(O(n))]\ge(c n)^n\) nontrivial Frobenius orbits contribute one, for an absolute \(c>0\), even at the last empty positive ball. This prices per-orbit enumeration. The earlier direct scalar formula combines the cancellations on this same input.

## Finite check

Set \(n=r=2,\ b_0=4,\ Q=257\), and take \(H=\left(\begin{smallmatrix}1&X\\2&0\end{smallmatrix}\right)\) on \(\mathbb Z[i]^2,\ X=i\). Its primal row has base steps \((-9,-16,1,4)\) and progression \(b=16\). This checks the actual finite graph congruence. The compiler's large parameters for source transfer are a separate hypothesis. Direct enumeration of the eight-coordinate ball through grade five and the graded carry return gave the following counts.

| Grade | Kernel words | Signed orbits | Ambient words passing the mark | Recovered parity |
|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 4 | 0 |
| 2 | 4 | 1 | 27 | 1 |
| 3 | 0 | 0 | 112 | 0 |
| 4 | 4 | 1 | 283 | 1 |
| 5 | 0 | 0 | 504 | 0 |

The following block runs with standard Python and no external packages.

```python
from collections import Counter
from itertools import product
from math import isqrt

n, base, cap = 2, 16, 5
steps = (-9, -16, 1, 4)
Q = base**n + 1
choices = []
for v in product(range(-isqrt(cap), isqrt(cap) + 1), repeat=len(steps)):
    energy = sum(x*x for x in v)
    if energy <= cap:
        choices.append((sum(a*x for a, x in zip(steps, v)), energy))

zero, ambient, rises, orbits = (Counter() for _ in range(4))
for (u, e), (v, f) in product(choices, repeat=n):
    k = e + f
    if not 0 < k <= cap:
        continue
    residue = (u + base*v) % Q
    ambient[k] += 1
    if residue == 0:
        zero[k] += 1
    elif (residue-1) % 2 == 0 and ((residue-1)//base) % 2 == 1:
        rises[k] += 1

U = isqrt(cap*sum(a*a for a in steps)) + 1
bound = (U + base-2)//(base-1) + 2
for start in range(-bound, bound+1):
    current = Counter({(start, 0): 1})
    for position in range(n):
        following = Counter()
        for (carry, energy), count in current.items():
            for u, e in choices:
                end, digit = divmod(carry+u, base)
                if energy+e <= cap and digit % 2 == position:
                    following[end, energy+e] += count
        current = following
    for k in range(1, cap+1):
        orbits[k] += current[-1-start, k]

assert rises == orbits
for k in range(1, cap+1):
    assert ambient[k] % (2*n) == zero[k] % (2*n) == 0
    recovered = (ambient[k]//(2*n) + orbits[k]) % 2
    assert recovered == zero[k]//(2*n) % 2
    print(k, zero[k], zero[k]//(2*n), orbits[k], recovered)
```

## One canonical remainder for an arbitrary split prime

Let \(p\) be odd, \(\omega\in\mathbb F_p^\times\) of order \(2n\), and \(S(Jx)=\omega S(x)\) for the written scalar row and signed rotation \(J\). Let \(R(a)\) be the parity of the representative of \(a\) in \([0,p)\). Thus \(R(0)=0\) and \(R(-a)=1-R(a)\) for \(a\ne0\). In a fixed coordinate order let \(B(x)\) indicate that the first nonzero physical coordinate is positive, with \(B(0)=0\). Write \(\oplus\) for addition modulo two. At every positive grade the normalized native bit is
\[
 \frac{N_e(0)}{2n}\equiv\frac{A_e}{2n}+
 \sum_{\|x\|^2=e}\bigl(B(x)\oplus B(Jx)\bigr)R(S(x))\pmod2 .
\]
Indeed, on an orbit write \(B_i=B(J^i x)\), \(R_i=R(S(J^i x))\). For a nonzero syndrome, both sequences complement after \(n\) positions. The paired contributions from \(i,i+n\) thus give \(B_i\oplus B_{i+1}\), whose sum from \(i=0\) through \(n-1\) is \(B_0\oplus B_n=1\). For a zero syndrome every \(R_i\) vanishes. Summing grades gives the positive cumulative ball, with the origin removed from the ambient count before division. Despite its zero contribution to the weighted sum, the origin is an orbit of size one. The same proof works for an odd cyclic modulus with the stated equivariance and half-turn sign.

In ordinary dimension \(D\), \(B(x)\) is the disjoint union of at most \(D\) product boxes: fix a zero prefix and a positive first nonzero coordinate. Since \(J\) is a signed permutation, the same holds for \(B(Jx)\). In characteristic two their overlap cancels. Each term therefore counts a signed coordinate product subject to one modular remainder parity. For integer lifts \(c_j\) of the row and \(s=\sum c_j x_j\),
\[
 R(s\bmod p)\equiv s+\lfloor s/p\rfloor\pmod2.
\]
Choose centered \(c_j\). Through cap \(T\), \(|s|\le p\sqrt{DT}/2\). With \(L=\lceil\sqrt{DT}/2\rceil+1\), the floor equals \(-L+\sum_{k=-L+1}^{L}{\bf1}_{s\ge kp}\). This gives an unconditional reduction to \(O(D(1+\sqrt{DT}))\) ordinary single-inequality shell parities and elementary linear terms. On any binary split with canonical partial residues \(a,b\), \(R(a+b\bmod p)=R(a)\oplus R(b)\oplus{\bf1}_{a+b\ge p}\). The last term is a single comparison of ordered child residues, weighted by child counts at complementary energies. The identity has no factor numerical in \(p\); evaluating the exact weighted halfspace or comparison still needs a priced algorithm. [Earlier arithmetic join-tree algorithm](../../TARGET_ARITHMETIC_JOIN_TREES.md) · [Native split-prime grade selector](../../NATIVE_TARGET_SELECTION.md)
