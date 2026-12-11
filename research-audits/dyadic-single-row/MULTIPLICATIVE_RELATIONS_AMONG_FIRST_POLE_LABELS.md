# Multiplicative relations among the short pole labels of a unitary prime ideal

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q R\), and \(P=(p,\zeta_{2n}-a)\) a written degree-one prime over a completely split odd prime \(p\). Put \(U=P/\bar P\) and give \(K\) its squared coefficient norm \(q(x)=n^{-1}\operatorname{Tr}(x\bar x)\). The ordinary lattice \(U\) is integral unimodular. For a cap \(B\ge1\), suppose
\[
                                  p>(2B)^n.                              \tag{1}
\]
On the full nonzero ball of \(U\) through \(B\), residues at the pole preserve and reflect **every equality of two products of two words**. On any nonempty rotation-invariant subset of that ball, the multiplicative stabilizer of its set of labels is exactly the group of signed roots, of order \(2n\). This includes an entire occupied shell, regardless of its multiplicity. There is also a strict quasipolynomial test for sufficiently long equal-grade runs of a **named** multiplicative ratio. Its starting label is free.

The named-label decoder and the block search address the cost after a pole label or a set of offsets is given. Here the arithmetic conclusions apply simultaneously to all the unknown labels. For an arbitrary canonical unary class the prescribed-class split-prime construction may increase the lower cutoff to \(p>(2n)^n\) at polynomial bit cost. The canonical coefficient minimum \(E\) is at most \(n\) by Minkowski, so this cutoff covers every first word. [Named labels and blocks](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md) · [Class-preserving prime transport](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md)

## Equality of products

Use the linear map \(t(x)=(px)(\bar P)\in\mathbb F_p\), where the residue of \(\zeta_{2n}\) at \(\bar P\) is \(a^{-1}\). Its kernel on \(U\) is \(P\). Indeed killing the polar residue makes \(x\) integral at \(\bar P\), and \(U\cap R=P\). Its image has order \([U:P]=p\). Multiplying this convention by any fixed nonzero field scalar preserves every homogeneous relation used below.

If \(v\in P\setminus\{0\}\), then \(\sqrt{q(v)}\ge |N_{K/\mathbb Q}(v)|^{1/n}\ge p^{1/n}\). By (1) the zero label represents only zero through the cap, and two distinct affordable words cannot have the same label, since their difference has length at most \(2\sqrt B\). In particular every nonzero affordable word has valuation exactly \(-1\) at \(\bar P\).

If \(t(x)t(y)=t(z)t(w)\), then \(D=xy-zw\in U^2\bar P=P^2/\bar P\). Cancellation of the residues of \(p^2xy,p^2zw\) gives precisely the extra \(\bar P\) factor. A nonzero element of this fractional ideal has absolute norm at least \(p\). At each embedding apply Cauchy–Schwarz to \(xy-zw\), bounding its absolute value by \(\sqrt{|x|^2+|z|^2}\sqrt{|y|^2+|w|^2}\). Taking geometric means and then bounding them by arithmetic means gives
\[
              |N D|^{1/n}\le \sqrt{q(x)+q(z)}\sqrt{q(y)+q(w)}\le2B .
\]
Consequently \(xy=zw\). Conversely this physical equality implies equality of the label products by reducing after multiplication by \(p^2\). The same proof for products of \(h\ge2\) words uses \(U^h\bar P=P^h/\bar P^{h-1}\), still of ideal norm \(p\). Hölder on two terms bounds the difference of the two products placewise by \(\prod_{i=1}^h\sqrt{|x_i|^2+|y_i|^2}\). Thus \(p^{1/n}>(2B)^{h/2}\) suffices for each such homogeneous relation.

Let \(V\) be any nonempty rotation-invariant subset of the nonzero ball and \(S=t(V)\). The subgroup \(H=\langle a\rangle\subset\mathbb F_p^\times\) preserves \(S\). If \(\lambda S=S\), choose \(x,y\in V\) with \(t(y)=\lambda t(x)\). For every \(v\in V\) its image \(v'\) with \(t(v')=\lambda t(v)\) satisfies \(xv'=yv\). Multiplication by \(s=y/x\) therefore permutes the finite set \(V\). It has finite order in \(K^\times\), hence \(s\in\langle\zeta_{2n}\rangle\), and its residue at \(\bar P\) is \(\lambda\in H\). More generally for any fixed \(\lambda\), even on a partial overlap of two sets, all physical pairs realizing that ratio have the same field quotient.

## Equal-grade geometric progressions

Suppose the labels \(t,\lambda t,\ldots,\lambda^{L-1}t\) occur at one positive grade \(e\le B\). From the product identities their unique lifts are \(x,sx,\ldots,s^{L-1}x\) for a single \(s\in K^\times\). For \(L\ge3\), subtract twice the middle grade from the sum of the first and third. The result is
\[
              \frac1n\sum_\sigma|\sigma x|^2\bigl(|\sigma s|^2-1\bigr)^2=0,
\]
so \(s\bar s=1\). If \(\lambda\notin H\), this phase is a nonroot. Write \(\mathfrak d(s)=\{r\in R:rs\in R\}\). Both endpoints belong to \(U\), so \(\mathfrak d(s)^{L-1}\) divides the integral ideal \((x)U^{-1}\), as seen at each pole of \(s\). The latter's norm is \(|Nx|\le e^{n/2}\). The universal nonroot phase gap \(N\mathfrak d(s)\ge5^{n/8}\) now gives
\[
                               L\le1+\frac{4\log e}{\log5}.                \tag{2}
\]
Also, a complete cycle of any order \(d>1\) modulo \(H\) cannot lie in a rotation-invariant affordable set. Rotation supplies the next term \(\lambda^d t\), and the lifted progression gives \(s^d x=\zeta_{2n}^j x\) for the corresponding rotation. This would make \(s\) a root. In particular ratios of order two modulo \(H\) never occur between two nonzero affordable words. This last conclusion uses the full rotation-invariant ball even if the two words have different grades. [Norm-one denominator gap](NORM_ONE_PHASE_GAP_AND_REAL_DESCENT.md#the-universal-norm-one-gap)

There is an input-only algorithm to recover all starts for a **given** \(\lambda\notin H\) and \(L\ge3\) in the following range. Construct by HNF the marked rank-two lattice
\[
       \Gamma_\lambda=\{(x,y)\in U^2:t(y)=\lambda t(x)\}.
\]
Its index in \(U^2\) is \(p\), so its squared determinant scale is \(p^{1/n}\). Any nonzero pair with both grades through \(B\) generates a field line of squared determinant scale at most \(2B\), by applying Hadamard to its \(n\) rotations and saturating. Two distinct field lines in \(\Gamma_\lambda\) have squared scales with product at least \(p^{2/n}\), by taking their sum and its finite index. Therefore the exact canonical filtration, which is invariant under multiplication by \(\zeta_{2n}\), yields this unique proper line whenever such a pair exists. If there is no proper prefix, or the prefix is a coordinate axis, reject. Read \(s=y/x\) on the line. Check that \(s\) is a unit at \(\bar P\) of residue \(\lambda\), and that \(s\bar s=1\), before proceeding. These checks and the filtration include the case of a line having no pair within the cap. [Canonical line extraction in a prime graph](RECOVERING_A_PRIME_TWIST_FROM_ONE_SHORTEST_WORD_RESIDUE.md#recovering-the-masked-family-at-modulus-four)

With these tests passed, the possible physical starts are **exactly** the nonzero ball through \(B\) in
\[
             J=\bigcap_{i=0}^{L-1}s^{-i}U=U\,\mathfrak d(s)^{L-1}.
\]
The identity follows by comparing local valuations. All powers of \(s\) preserve the physical norm, and unit reduction at the pole gives the required changes of label. The squared determinant scale is \(g(J)=(N\mathfrak d(s))^{2(L-1)/n}\). Hence when \(B\le(5/2)g(J)\), the homogeneous unary ball theorem lists all starts, with all ties and no supplied \(t\), in bounded-error quantum time \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) for original bit length \(\beta\). Filter by an exact prescribed grade if desired. If \(5^{L-1}>B^4\), (2) already gives emptiness. Otherwise \(L=O(1+\log B)\), so all ideal powers and output entries have polynomial bit length, including on rejected trials. The measured scale inequality holds automatically when \(5^{L-1}\ge(2B/5)^4\). Integer powers implement both comparisons. A shortest word in such a run is returned if one exists. The method requires a named ratio or a charged collection of ratios and does not force a nonroot progression on a first shell. [Homogeneous unary ball through \(5g/2\)](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

## Finding the ratio as well as the start

Fix a rational \(1<T<\sqrt2\,3^{4/27}\), and write \(g_s=(N\mathfrak d(s))^{2/n}\). From just \(U,B,L\), one can list **all nonroot runs** in the preceding equal-grade problem whose phases satisfy
\[
                  g_s\le T,\qquad 2B/5\le g_s^{L-1}\le B.                \tag{3}
\]
In this statement neither the ratio \(\lambda\) nor the pole label of an endpoint is supplied. Apply the phase-list algorithm with the fixed center \(R\): for a norm-one \(s\), the sum of the absolute finite valuations weighted by log prime norms is exactly \(2\log N\mathfrak d(s)\). Thus the output contains all phases with \(g_s\le T\) at zero-error expected quantum cost \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\). Discard roots, and test (3) and the unit condition at \(\bar P\). On each remaining phase list the ball in \(U\mathfrak d(s)^{L-1}\) using the homogeneous \(5g/2\) theorem. The output gives the actual words and their ratio \(s(\bar P)\); one can record a run by its start, ratio and length. Direct exact membership, cost and evaluation tests preserve soundness on every trial. Amplify the bounded-error ball calls over the computed list. If \(5^{L-1}>B^4\), use (2) before powering. This gives the same strict quasipolynomial complexity with a fixed polynomial exponent in the input length. [Complete phase list around the given center](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

In particular for each phase in this list the largest length permitted by the denominator inequality is \(1+\lfloor\log B/\log g_s\rfloor\). Whenever this length is at least three it passes the second test in (3), since \(g_s<5/2\). It can be found by integer comparisons in \(O(1+\log B)\) steps. Its attainability is decided by the actual word search. For one prescribed \(L\ge3\), the two input inequalities \(B\le T^{L-1}\) and \(5^{L-1}\ge(2B/5)^4\) place **every** possible nonroot equal-grade run through \(B\) in (3), by the upper bound from endpoint membership and the lower phase gap. These tests allow an empty output. They establish no existence of a nonroot run on a first shell.

## One Fourier value and the mass of low-degree filters

Let \(\xi=\exp(2\pi i/p)\), write \(K_S=|S|\), and keep the nonempty rotation-invariant set \(V\) above. The single value \(\sum_{b\in S}\xi^b\) generates **exactly** \(\mathbb Q(\xi)^H\) over \(\mathbb Q\), of degree \((p-1)/(2n)\). In fact if its conjugate under \(u\in\mathbb F_p^\times\) agrees, the difference of the indicator polynomials of \(S\) and \(uS\) vanishes at \(\xi\). It has degree at most \(p-1\) and zero constant coefficient. Since \(\Phi_p=1+X+\cdots+X^{p-1}\), this difference is zero, and the physical stabilizer computation applies. Dividing by \(2n\), adding the zero word, or changing the nonzero frequency does not alter the field. The empty set has rational Fourier value and is excluded. The polynomial argument was used previously for specified Cayley step multisets. Here the point is that the geometric stabilizer of the *unknown physical shell* is known exactly. This is a degree bound for a field representation, without a corresponding general lower bound for circuits or numerical evaluation. [Cayley multisets and Fourier conjugates](JOINT_LOCAL_CAYLEY_PEAK_RECOVERY.md)

There is also a concentration bound for approximate Fourier selection. Let \(F:\mathbb F_p\to\mathcal H\) be nonzero with values in a complex Hilbert space. If it uses \(M\) additive-character frequencies, Parseval and Cauchy–Schwarz give \(\max_t\|F(t)\|^2\le (M/p)\sum_b\|F(b)\|^2\). In particular,
\[
               \frac{\sum_{t\in S}\|F(t)\|^2}{\sum_t\|F(t)\|^2}
                         \le \min(1,K_S M/p).
\]
For a vector-valued Laurent polynomial of total absolute degree at most \(d\) in the \(n\) native tones \(\xi^{t a^j}\), every frequency is the reduction of \(\sum_j e_j a^j\) with \(\sum |e_j|\le d\). There are at most \(2^n\binom{n+d}{n}\) such integer vectors, counting absolute values by stars and bars and allowing both signs even at zero. The same bound holds after any common rescaling of the taps or translation of their argument. It permits arbitrary input-dependent coefficients. If \(V\) is the first shell, disjoint balls of half the shortest length give \(K_S\le3^n\). To put mass at least \(\eta\) on first labels one needs
\[
                 d\ \ge\ n\left(\frac{(\eta p/K_S)^{1/n}}{2\mathrm e}-1\right).
\]
In particular \(d=\Omega(n p^{1/n})\) at sufficiently tall primes for \(\eta\ge\exp(-O(\log^2(2n)))\). This concerns concentration of normalized squared mass by filters of bounded expanded degree. It supplies no lower bound on the time to compute a single value by repeated squaring, no bound for discontinuous rounding, and no mechanism for choosing a winning label. [Previous exact Fourier exclusion on sign families](../../ONE_PLACE_ORBIT_PARITY.md#why-an-exact-fourier-gate-can-still-be-large-on-the-acquired-plane)

## Exact finite check

Take \(n=4,\ p=257,\ a=4\), so \(4^4=-1\bmod257\). With \(f=4-\zeta_8\) one has \(N(f)=257\), \(P=(f)\), and \(U=uR\) for \(u=f/\bar f\). Normalize the label by \(t(u)\), making \(t(uz)/t(u)=z(a^{-1})\). The cap \(B=2\) passes (1) by one. The following enumeration exhausts both shells since multiplication by \(u\) is an isometry and every integral coefficient at this cap is \(0,1\), or \(-1\).

| Parts of the ball | Words | Distinct products | Multiplicative stabilizer order |
|---|---:|---:|---:|
| Grade 1 | 8 | 8 | 8 |
| Grade 2 | 24 | 48 | 8 |
| Both grades | 32 | 72 | 8 |

~~~python
from itertools import product

p, b = 257, pow(4, -1, 257)
H = {pow(b, j, p) for j in range(8)}

def label(v):
    return sum(x * pow(b, j, p) for j, x in enumerate(v)) % p

def multiply(v, w):
    result = [0] * 4
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            result[(i+j) % 4] += x*y * (1 if i+j < 4 else -1)
    return tuple(result)

for low, high in [(1, 1), (2, 2), (1, 2)]:
    words = [z for z in product((-1, 0, 1), repeat=4)
             if low <= sum(x*x for x in z) <= high]
    labels = {label(z) for z in words}
    assert len(labels) == len(words)
    products = {}
    for v in words:
        for w in words:
            value = multiply(v, w)
            key = label(v) * label(w) % p
            assert products.setdefault(key, value) == value
    assert {t for t in range(1, p) if {t*s % p for s in labels} == labels} == H
    print(len(words), len(products), len(H))
~~~
