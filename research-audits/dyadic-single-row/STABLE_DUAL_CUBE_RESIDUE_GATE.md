# Covering a prescribed ideal quotient with binary cube tracks

Alexander Kolpakov

Let \(O=\mathbb Z[\eta]\) in dyadic degree \(m\), with its orthonormal power basis. For any nonzero integral ideal \(A\) of norm \(q=[O:A]\), a deterministic binary coefficient map using
\[
                a\le \frac{\log_2 q}{m}
                          +\tfrac32\log_2(2+\log_2 m)+O(1)              \tag{1}
\]
copies of \(O\) maps onto \(O/A\). This supplies a randomized affine closest-point gate to exclude a forbidden value over any simple quotient. For \(q=p^f\) at an odd prime ideal one may sharpen the additional rank to
\[
           O\!\left(1+\log_2\log_2\log_2(16p)+\frac{\log_2 q}{m}\right).
                                                                         \tag{2}
\]
In particular a prescribed split prime of \(O(m)\) bits uses \(O(1+\log\log m)\) extra tracks. The supports and track weights are computed from the input; generating the support image is unnecessary. [Affine cube gate and finite-module reduction](AFFINE_FORBIDDEN_RESIDUE_BY_CUBE_HASH.md)

## A coefficient box for every ideal

The coefficient lattice of \(A\) has covolume \(q\). Its dual \(A^\#\) has covolume \(q^{-1}\) and is preserved by the signed rotation. Thus \(q^{1/m}A^\#\) is a stable determinant-one lattice. A proper first destabilizing subspace would be rational, nonzero and invariant under the rotation, whose minimal polynomial \(X^m+1\) is irreducible of degree \(m\). Put \(t=10(\log m+2)\), with natural logarithms in the Gaussian estimates. The reverse Minkowski theorem gives
\[
                \sum_{0\ne y\in A^\#}e^{-\pi s^2\|y\|^2}\le\tfrac12,
                \qquad s=tq^{1/m}.
\]
[Regev–Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

For any real offset \(c\), Poisson summation puts the unnormalized mass of \(A+c\) under \(e^{-\pi\|x\|^2/s^2}\) between \(s^m/(2q)\) and \(3s^m/(2q)\). Completing the square in the moment-generating function of any coordinate \(X_i\) of the corresponding discrete Gaussian gives
\[
  \mathbb E e^{uX_i}\le3e^{s^2u^2/(4\pi)},\qquad
  \Pr(|X_i|>R)\le6e^{-\pi R^2/s^2}.
\]
In particular every integral residue coset has a representative in \([-R,R]^m\) once \(R\ge s\sqrt{\log(12m)/\pi}\). This is an existence proof for the whole box. It requires no Gaussian sampling or closest-point preprocessing. As an integer implementation take \(b=\lceil\log_2(12m)\rceil\) and \(R=20\lceil q^{1/m}\rceil(b+1)\lceil\sqrt b\rceil\). Bit lengths are polynomial in \(m,\log q\), and integer root comparisons suffice.

Set \(a=\lceil\log_2(2R+1)\rceil\). At each coefficient take \(a\) bits with weights \(1,2,\ldots,2^{a-1}\). Their sums run through the whole box \([0,2^a-1]^m\). Translating \([-R,R]^m\) by the coefficient vector \(R{\bf 1}\) gives \([0,2R]^m\), still surjective modulo \(A\), since translation merely permutes residues. Equivalently one can subtract its reading from the public hash shift. Since \(\lceil q^{1/m}\rceil\le2q^{1/m}\), this proves (1).

## The affine gate and its cap

Order the \(am\) coefficient bits in any fixed order. At prefix \(j\), the image \(T_j\) of their binary choices has \(|T_0|=1\), \(|T_{am}|=q\), and \(|T_{j+1}|\le2|T_j|\). When \(q\ge8\), the first prefix reaching \(q/4\) has density between \(1/4\) and \(1/2\). The algorithm tries all \(am+1\) prefixes, so it needs no test of their cardinalities.

Subtract the named forbidden value from the physical reading to obtain an affine reading \(v(x)\) into \(O/A\). Impose
\[
               \sum_{\nu=0}^{a-1}2^\nu z_\nu=c+h\,v(x)\pmod A
\]
with \(c,h\) independent uniform residues. At the active coefficient positions set the auxiliary target to \(1/2\); at inactive positions set it to zero. Use identical squared-coefficient weight \(W>B\), where \(B\) is a feasible physical squared cap. The unrestricted auxiliary floor \(Wj/4\) permits exactly the selected bits. The next auxiliary grade is at least \(W\) higher. Thus only floor tuples occur through \(Wj/4+B\). If an alternative implementation retains a fixed affine auxiliary target corresponding to a translated digit box, translate the right side by the same public image; the uniform shift \(c\) absorbs it. The normalized threshold always uses the floor of the actual target at that prefix.

For any fixed **unit** reading \(v\), \(c\) and \(c+hv\) are independent uniform elements, including over a composite quotient. At the intermediate-density prefix, \(c\notin T_j\) and \(c+hv\in T_j\) with probability at least \(3/16\). On this event all physical minimizers through the cap avoid the forbidden value zero, and the fixed optimum with reading \(v\) lifts at the common floor. For a field, this covers every nonzero reading. A search implementation verifies and reprices every returned physical witness. A decision implementation first calibrates the auxiliary-only right side \(c\) at the same floor, discarding occupied trials. For exact optimization obtain the cap from any verified feasible word; such a word for a single forbidden class is found by trying an affine origin and adding one basis direction at a time. Small fields can instead use their finitely many nonzero named fibers directly. Each trial has polynomial preprocessing and at most two affine oracle calls over the same field.

## Reducing the rounding dimension at a prescribed prime

For \(\mathfrak p\mid p\) with \(p\) odd, write \(q=p^f\), \(g=m/f\), and \(\omega=\eta\bmod\mathfrak p\). Take the largest dyadic \(d\le\min(g,\lceil\log_2 p\rceil)\), putting \(\xi=\eta^{m/d}\). The residue degree \(e\) of the contraction to \(\mathbb Z[\xi]\) is at most two. If \(f=1\), then \(p\equiv1\bmod 2m\). Otherwise \(f\) is a power of two and
\[
 v_2(p^f-1)=\max(v_2(p-1),v_2(p+1))+\log_2 f
                      \ \ge\ 1+\log_2 m .
\]
Thus \(p\equiv\pm1\bmod 2g\). Take \(e=1\) for \(d=1\). The smaller quotient is a field \(k_0\) of size \(p^e\). Apply the coefficient-box proof in its degree \(d\), using at most
\[
                 a\le e\log_2(p)/d+
                            \tfrac32\log_2(2+\log_2 d)+O(1)
\]
tracks to realize every value of \(k_0\). Use these *same* \(a\) tracks for shifted groups of positions
\[
         j+t\,m/d,\qquad 0\le t<d,\quad 0\le j<f/e .
\]
They are disjoint and less than \(m\), since \(f/e\le m/d\). The groups set their inner digit readings independently. Since \(\omega\) generates the residue extension of degree \(f/e\) over \(k_0\), the resulting sum of independent values times \(1,\omega,\ldots,\omega^{f/e-1}\) is all of \(O/\mathfrak p\). The same prefix procedure therefore applies just on the active positions. The inequalities \(d\ge\frac12\min(g,\log_2 p)\) and \(d\le\lceil\log_2 p\rceil\) give (2). Only \(q=2\) arises at the dyadic prime.

For a nonunit \(v\in O/A\), \(hv\) is uniform on the ideal \((v)\). Surjectivity of the *full* digit map proved in (1) remains valid, but an intermediate set can be a union of \((v)\)-cosets, so its global density alone gives no separation of \(v\) from zero. To exclude arbitrary nonzero differences in a finite \(O\)-module, take a composition series. On each branch use normal forms to impose that the given reading lands in that step, and test its nonzero image in the corresponding simple quotient by the field gate. A specified optimum lies on exactly one first nonzero step. At most \(\log_2|\mathcal G|\) such branches suffice, and the extra rank is the maximum of the simple-layer bounds. For a factored quotient, ordinary prime-power layers and finite-field polynomial algebra construct the series; unknown integer prime factors require a separate factoring charge (quantum polynomial time). [Finite-module algorithm and verification](AFFINE_FORBIDDEN_RESIDUE_BY_CUBE_HASH.md#pricing-and-all-prime-powers)

## When one track suffices, and its information limit

At a prescribed split prime put \(H=\langle\omega\rangle\subset\mathbb F_p^\times\), of order \(2m\). If \(2\in H\), take \(l=\lfloor\log_2(p/4)\rfloor\) for \(p\ge8\). Each of \(1,2,\ldots,2^{l-1}\) is a signed power at a different power-basis site: these positive integers are less than \(p/4\), so none coincide up to sign modulo \(p\). A table of the \(2m\) powers finds all positions. Replacing a desired signed digit by its positive-site bit translates its two-point set whenever the sign is negative. The sum of these public translations merely changes \(c\). The active image is a translate of \([0,2^l-1]\), giving density between \(1/8\) and \(1/4\). If the desired powers occupy several cosets of \(H\), use one track scaled by a representative of each occupied coset. The same verification yields exactly \(2^l\) values.

For any positive definite metric on an ordinary rank-\(D\) lattice, an affine target has at most \(2^D\) nearest lattice points. Two distinct nearest points congruent modulo twice the lattice would have an integral midpoint strictly closer by the parallelogram identity. Thus \(a\) degree-\(m\) auxiliary tracks give at most \(2^{am}\) readings at that target's common floor, even with a different invariant Gram. A uniform ordered-pair hash has probability at most \(2^{am}/q\) of placing its second value there. For inverse-polynomial success this requires \(am\ge\log_2 q-O(\log m)\) when the input length is polynomial in \(m\). In particular one track cannot cover the full prescribed regime \(\log p=O(m)\) by this equal-floor argument: split primes near \(4^m\) exist at every large dyadic degree by the effective progression estimate. For \(p\le2^m\) this counting argument leaves open a one-track construction at an arbitrary prescribed place. [Effective split-prime intervals](PROJECTIVE_SAMPLING_OF_AFFORDABLE_FIELD_LINES.md#one-projective-filter)
