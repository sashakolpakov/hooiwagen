# Removing several dyadic modulus bits with one exact scalar transformation

Let \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge4\) a power of two. Write \(q\) for squared coefficient length and \(\Gamma_H(Q)=\{(x,e)\in R^{2r}:e=Hx\bmod Q\}\), where \(Q\) is dyadic. There are explicit multipliers for which one integral change of variables divides **every** energy and the modulus by \(M=2^k\), for \(k=2,4,8,\ldots\). There is also a quasipolynomial quantum test for whether a given modulus prefix, with an arbitrary multiplier, admits such a scaled isometry onto a standard coefficient lattice.

## Explicit cyclotomic integers

Put \(\xi=\zeta_{2n}^{n/4}\), \(i=\xi^2\), and \(\tau=\xi+\xi^3\). Then \(\bar\tau=-\tau\) and \(\tau^2=-2\). Set
\[
 \gamma_2=1+\tau,\qquad
 \gamma_{2k}=\gamma_k(2^{k/2}+i).
\]
The base has \(\gamma_2\bar\gamma_2=3\). The new factor has squared absolute value \(2^k+1\) at every embedding. Consequently
\[
                    1+\gamma_k\bar\gamma_k=2^k=M .
\]
The computation takes \(O(\log k)\) ring multiplications on polynomially many bits in \(n,k\). Each \(\gamma_k\) is a unit modulo \(M\).

For \(M\mid Q\) and \(H=\gamma_k I+MP\), apply the matrix
\[
 \binom{x}{e}=
 S_\gamma\binom wz,\qquad
 S_\gamma=\begin{pmatrix} I &-\bar\gamma I\\ \gamma I &I\end{pmatrix}.
\]
Its adjoint times itself is \(M I\). Its image is **exactly** \(\Gamma_{\gamma I}(M)\): given \(e-\gamma x\in MR^r\), take \(z=(e-\gamma x)/M\) and \(w=x+\bar\gamma z\). Substitution gives
\[
       e-Hx=M\bigl((I+\bar\gamma P)z-Pw\bigr).
\]
Thus the child at modulus \(h=Q/M\) has check row \([-P\mid I+\bar\gamma P]\). This row has a right inverse since a linear combination of its two blocks is \(I\). For \(h>1\), reduction at the unique dyadic maximal ideal gives \(r\) pivot columns with a minor invertible modulo \(h\). Permute coordinates and solve for those \(r\) entries to write a systematic graph again. For \(h=1\) the child is all of \(R^{2r}\). In either case
\[
                    \mu(\Gamma_H(Q))=M\,\mu(\text{child}),
\]
with exact transport of every minimizing witness. The ring norm identity, integral inverse, and graph-image equivalence have Lean proofs. [Formalization](../formalization/CyclotomicFold.lean)

**Total solver with a small remaining modulus.** A systematic graph at modulus \(h\) contains a nonzero vector of energy \(h^2\). Enumerate the ordinary coefficient vectors in dimension \(2rn\) with at most \(h^2\) nonzero entries, each between \(-h\) and \(h\), check the graph condition, and retain a minimizer. On the explicit family the full cost, including witness recovery, is
\[
              (2rn(h+1))^{O(h^2)}\operatorname{poly}(S).
\]
Thus \(h=\operatorname{polylog}(S)\) gives quasipolynomial total time. At fixed rank, \(h^2=O(\log^* n)\) gives \(n^{O(\log^* n)}\operatorname{poly}(S)\), even when \(Q\) has many more bits than \(h\). The certificate \(H\equiv\gamma_k I\bmod M\) is checked directly on an existing input. Trying every eligible \(k\le\log_2 Q\) costs polynomial time.

For example, take \(n=4,\ M=16,\ Q=32,\ H=\gamma_4+16\), where \(\gamma_4=2+X+X^2+3X^3\). The child satisfies \(w=(1+X+X^2+X^3)z\bmod2\). No signed coordinate unit in either row satisfies it, but \((w,z)=(0,1-X)\) does. Thus the child minimum is \(2\), the original minimum is \(32\), and \((-\bar\gamma_4(1-X),1-X)\) attains it. Here \(H\not\equiv1\bmod2R\), so the one-bit paired-coordinate criterion would miss the four-bit fold.

## Recognizing a fold already present in the input

For any \(M=2^b\mid Q\) let \(\Lambda=\Gamma_H(M)\). In its displayed systematic basis, \(q/M\) has integral Gram matrix exactly when \(I+H^\dagger H\equiv0\bmod MR\); here the dagger is conjugate transpose. This follows by expanding the Gram matrix in power-basis multiplication blocks, including the columns \((0,M e_j)\). The Euclidean covolume of \(\Lambda\) is \(M^{rn}\), so the rescaled lattice is unimodular in dimension \(2rn\).

When the test passes, run the released quantum norm-one algorithm on the rescaled integral Gram matrix. Verify the returned vectors and their pairings and keep one vector per antipodal pair. A complete collection of \(2rn\) orthogonal unit directions spans the normalized lattice, by its covolume. Scalar rotation permutes these directions. Each projective orbit has length \(n\), since \(X^n+1\) is irreducible and no power of the rotation strictly between \(0\) and \(n\) acts as \(\pm1\) on a nonzero vector. Pick one vector per orbit and order its successive scalar rotations. In physical coordinates these form the columns of an \(R\)-linear integral matrix \(S_0\) with image \(\Lambda\) and \(S_0^\dagger S_0=MI\). Conversely, such a matrix supplies an entire unit basis. [Norm-one algorithm and its complexity](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Cases.lean#L447)

Now \([-H\mid I]S_0/M\) is integral and surjective onto \(R^r\), because \((0,My)\in\Lambda\) for every \(y\). Pivoting gives the child graph at \(Q/M\) as above. Given a desired upper bound \(h_0\) on the remaining modulus, test all prefixes with \(Q/M\le h_0\), amplifying across \(O(1+\log Q)\) calls. If a qualifying prefix exists, bounded-error exact recovery takes
\[
  2^{O(\log^2(2rn))}\operatorname{poly}(S)
   +(2rn(h_0+1))^{O(h_0^2)}\operatorname{poly}(S).
\]
Return failure if no certified prefix is found. This accounts for the successful class without implicitly running a costly fallback after a failed quantum test. When an explicit \(S_\gamma\) applies the quantum preprocessing is unnecessary.

## What transfers to unrestricted SVP

In the [full graph reduction](DYADIC_GRAPH_LIFT.md), one may prescribe \(H\equiv\gamma_k I\bmod M\) instead of \(H\equiv I\bmod2R\). Round each coefficient of \(QU\) to the required residue for \(A=H-aI\); take \(C=rnM\) for the error bound. The deterministic threshold and minimizer proofs apply unchanged. One may take
\[
 a=O(rnM(B+2)),\qquad
 Q=O\bigl(D^{1/n}(rnM)^2(B+2)^{5/2}+M\bigr)
\]
when an extra short-key promise is not imposed. Choose \(Q\) divisible by \(M\). For the one-prime input, choosing \(k\) as the largest power of two at most \(\log_2 n\) gives a polynomial numerical \(Q\) and an exact fold crossing \(\Theta(\log n)\) bits. For fixed input data and growing \(k\), \(\log_2 Q=2k+O_{r,n,B,D}(1)\) with these choices. The compiler introduces those bits: its rounding-error bound grows with \(M\). The ratio \(k/\log_2 Q\) is therefore **not** an amortized progress bound for the original instance.

The child also contains an odd-norm word. Take \(u\) a standard coordinate unit, \(w=(I+\bar\gamma P)u,\ z=Pu\). The child relation holds exactly. Reducing the sum of all coefficients modulo two is evaluation at \(X=1\); \(\bar\gamma\) evaluates to \(1\) there. Hence \(q(w,z)\equiv1\bmod2\). Another integral change dividing every child energy by an even integer is impossible. A uniform total bound still requires optimizing the remaining graph, which may have large modulus, or selecting smaller sublattices containing a minimum with controlled total branching.
