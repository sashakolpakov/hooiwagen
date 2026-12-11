# A constant number of affine cube tracks at a prescribed prime of linear bit length

Alexander Kolpakov

Let \(O=\mathbb Z[\zeta_{2m}]\) have dyadic degree \(m\), let \(\mathfrak p\) be a supplied prime over an odd \(p\), and write \(k=O/\mathfrak p\), \(q=|k|=p^f\). A randomized affine closest-vector reduction can exclude one forbidden value of a supplied \(k\)-reading with at most

\[
                  \left\lceil\frac{\log_2 q}{m}\right\rceil+O(1)
\]

additional degree-\(m\) tracks. Preprocessing and the number of affine oracle calls are polynomial in the written input. Each trial has constant success probability for a specified affordable word with a permitted reading. Calibration gives exact NO soundness. In particular the auxiliary rank is bounded for **every prescribed prime** with \(\log q=O(m)\). The earlier binary-box construction obtained surjectivity with an additional \(O(\log\log m)\) tracks. Here a count of the discarded high coefficient digits suffices. [Full-box construction and the information bound](STABLE_DUAL_CUBE_RESIDUE_GATE.md) · [Affine oracle interface](AFFINE_FORBIDDEN_RESIDUE_BY_CUBE_HASH.md)

## Counting the discarded digits

First work in any dyadic degree \(d\) with a prime quotient \(k_0\) of order \(q_0\ge2^d\). Write \(h=(\log_2q_0)/d\). The coefficient lattice of the kernel ideal has covolume \(q_0\) and is stable after scaling by \(q_0^{-1/d}\). Indeed a proper destabilizing subspace of smallest determinant root and maximal rank would be unique, hence shift-invariant and rational. The shift has irreducible minimal polynomial \(X^d+1\). The Euclidean covering radius of a stable determinant-one lattice is at most \(C_0\sqrt d\) for a universal constant \(C_0\), by Regev–Stephens-Davidowitz and the proved slicing bound. Thus every class has an integer representative \(z\) of squared length at most \(C_0^2d q_0^{2/d}\). The algorithm only uses this existence statement. [Rothvoss, Theorem 3.4](https://epubs.siam.org/doi/10.1137/25M1795546) · [Regev–Stephens-Davidowitz, Theorem 6.7](https://annals.math.princeton.edu/2024/199-1/p01) · [Klartag–Lehec, Theorem 1.2](https://arxiv.org/abs/2412.15044)

Fix a sufficiently large absolute integer \(C\), set \(a=\lceil h\rceil+C\), and put \(M=2^a\). Divide each coefficient as \(z_i=x_i+Me_i\), with \(-M/2\le x_i<M/2\). A nonzero quotient satisfies \(|e_i|\le2|z_i|/M\). Consequently \(\|e\|^2\le4C_0^2 4^{-C}d\). The number of possible integer error vectors is at most \(\exp(\delta d)\), where one can take

\[
              \delta=4C C_0^2 4^{-C}+4e^{-C} .
\]

Indeed multiply \((\sum_{j\in\mathbb Z}e^{-Cj^2})^d\) by \(\exp(4C C_0^2 4^{-C}d)\), using \(\log\sum_j e^{-Cj^2}\le4e^{-C}\) for \(C\ge1\). Fix \(C\) so that \(\delta(C+3)<\ln2\).

Let \(T\) be the image of the integer box \([0,M-1]^d\), and let \(S\) be the image of \(\{0,1\}^d\). Translation by a fixed integer vector converts the centered box to this box, preserving cardinality. Every residue is a sum of a centered-box reading and \(M\) times an error reading. Therefore

\[
           |T|\ge q_0e^{-\delta d},\qquad
           |T|\le |S|^a,\qquad
           \log |S|\ge d\,\frac{h\ln 2-\delta}{h+C+1}>\delta d .       \tag{1}
\]

The middle inequality follows from binary expansion in every coefficient. The last inequality uses \(h\ge1\) and the choice of \(C\). Thus \(|T||S|\ge q_0\). The first set uses \(a\) ordinary binary tracks with weights \(1,2,\ldots,2^{a-1}\), and the second uses one more. Neither set nor the error representatives need to be listed.

## Independent blocks at an arbitrary residue degree

If \(q\ge2^m\), take \(d=m\), \(k_0=k\) and put \(T'=T,\ S'=S\). This uses \(\lceil(\log_2 q)/m\rceil+C+1\) tracks. For \(q<2^m\), write \(g=m/f\), let \(d\) be the largest dyadic integer at most \(\log_2 p\), and put \(\omega=\zeta_{2m}\bmod\mathfrak p\). Here \(d\le g\). Write \(e=f_d\) for the degree of \(\omega^{m/d}\) over \(\mathbb F_p\). If \(f=1\), this degree is one. Otherwise \(f=\operatorname{ord}_{2m}(p)\) is a power of two greater than one, and

\[
 v_2(p^f-1)=\max\{v_2(p-1),v_2(p+1)\}+\log_2 f\ \ge 1+\log_2m .
\]

Hence \(p\equiv\pm1\bmod 2g\), which gives \(e=\operatorname{ord}_{2d}(p)\le2\), with \(e=1\) at \(d=1\). The kernel ideal for the smaller degree has index **\(p^e\)**, the size of \(k_0=\mathbb F_p(\omega^{m/d})\). Therefore \(1\le h=e\log_2(p)/d<4\) and the construction of (1) needs a constant number of tracks. In particular \(|T|\ge(p^e)^{3/4}\) upon taking \(\delta\le(\ln2)/4\).

Use the same tracks at coefficient positions

\[
          j+t\,m/d,\qquad 0\le j<f/e,\quad 0\le t<d .
\]

They are disjoint and lie below \(m\) since \(f/e\le m/d\). Each \(j\)-block can select its digits independently. The elements \(1,\omega,\ldots,\omega^{f/e-1}\) are a basis of \(k\) over \(k_0\). Thus the \(a\) weighted tracks give the image \(T'=\sum_j\omega^jT\), and one further binary track gives \(S'=\sum_j\omega^jS\), with

\[
                 |T'||S'|=(|T||S|)^{f/e}\ge q.                  \tag{2}
\]

Draw the multiplier for the last track in the **full field** after taking these products. The success calculation then uses a single collision probability in the full field.

## Affine queries and their cost

Choose \(b\) uniformly in \(k\). Distinct pairs \((t,s)\in T'\times S'\) collide under \(t+bs\) with probability at most \(1/q\). Set \(N=|T'||S'|\), and let \(Z_b\) count ordered collisions, including the diagonal. Cauchy–Schwarz and Jensen's inequality give

\[
       \mathbb E|T'+bS'|\ \ge\frac{N^2}{\mathbb E Z_b}
             \ \ge\frac{N}{1+(N-1)/q}\ \ge q/2 .
\]

In particular \(|T'+bS'|\ge q/4\) with probability at least \(1/3\). In any fixed ordering of the active coefficient bits, prefix images start at \(\{0\}\) and at most double in size at each step. For \(q\ge8\), on the preceding event some prefix image \(V\) has density in \([1/4,1/2]\). Try every prefix with this same \(b\). Subtract the forbidden value from the physical reading and denote the resulting affine map by \(v(x)\). Choose \(c,h_1\) independently uniformly in \(k\), independently of \(b\). For any fixed \(v(x)\ne0\), the pair \(c,c+h_1v(x)\) is independent uniform. Conditional on a prefix of the stated density, \(c\notin V\) and \(c+h_1v(x)\in V\) hold together with probability at least \(3/16\). The full trial thus retains any specified permitted word with probability at least \(1/16\).

For a prefix of length \(l\), give the \(l\) active coefficient positions target \(1/2\) and all others target zero. Impose the affine congruence with track weights \(1,2,\ldots,2^{a-1},b\) and right side \(c+h_1v(x)\). Give the auxiliary squared coefficient norm weight \(W>B\), where \(B\ge0\) is the physical cap. The auxiliary floor \(Wl/4\) is attained exactly by the prefix bits, and all other integral vectors cost at least \(W\) more. An auxiliary-only query at the floor with right side \(c\) discards prefixes with \(c\in V\). In every retained branch a physical-plus-auxiliary query through \(B+Wl/4\) can return only permitted physical words. On the success event the specified feasible word lifts at that floor. Taking it to be a minimum gives the same exact optimization guarantee, with arbitrary oracle ties. For \(q<8\) use the named nonzero fibers directly. [Physical pricing, upper-cap acquisition and finite-module composition series](AFFINE_FORBIDDEN_RESIDUE_BY_CUBE_HASH.md#pricing-and-all-prime-powers)

There are at most \((a+1)m+1\) prefixes and two exact affine calls per prefix. The field and the prime ideal are supplied. The active sites, congruence preimages, integer track weights of at most \(a\) bits and rational cap all have polynomial bit cost. One computes \(\lceil(\log_2 q_0)/d\rceil\) by comparing powers of two with \(q_0\). Uniform sampling in the supplied field takes expected polynomial bit time, or can be truncated with an arbitrary constant loss in success. Independent trials amplify the success probability. For a bounded-error affine oracle, amplify each call before simultaneous calibration and readout.

An ordinary rank-\(am\) auxiliary lattice has at most \(2^{am}\) nearest points to any fixed target, by the strict midpoint improvement for two distinct nearest points in the same class modulo twice the lattice. Constant acceptance of a uniform prescribed residue by an exactly tied auxiliary floor therefore requires \(am\ge\log_2q-O(1)\). This explains the leading coefficient of the track bound. The reduction prices an affine congruence and its physical energy. Using it to find a first homogeneous marked vector still requires control of the zero-tag competitors introduced by homogenization. [Homogeneous comparison](AFFINE_CUBE_HOMOGENIZATION_AUDIT.md)
