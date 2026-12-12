# Strict affine minima from a signed lane difference

Let \(R=\mathbb Z[\zeta]\) for a primitive \(2n\)-th root with dyadic \(n\ge4\), let \(\pi=1-\zeta\), and fix \(P=(p,\zeta-a)\) of prime norm \(p\), with \(a\) of order \(2n\bmod p\). Use the sum of squared power-basis coefficients \(q_0\) on every lane. For \(\epsilon=0,1\) consider the rank-three row
\[
        c\,y(a)+d\,h(a)+x(a)=\epsilon/(1-a)\pmod p.                \tag{1}
\]
Exclude the zero word when \(\epsilon=0\). The determinant scale of the homogeneous lattice is \(p^{2/(3n)}\). Headless dialogue round 306, acquisition side, supplied the signed-difference selector and the random third-lane construction. It finds every minimum with probability \(1-\exp(-\Omega(n))\) over the constructed rows, at **every sufficiently tall split modulus**, with affine and homogeneous normalized minima both \(\Theta(n)\). A deterministic version below certifies both shells on individual rows at polynomially growing normalized grade. [Named residue decoding](DECODING_ONE_RESIDUE_ON_A_BINARY_LARGE_PRIME_TWIST.md) · [Original strict affine flag and decoding](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

## A finite selector and a probabilistic family

Set \(N=3n\), \(T=p^{1/N}\) and \(H=\sqrt N\,T\). When \(c+1\ne0\), try \(h=0\) and the \(2n\) signed monomials \(v=x-y\). Each trial fixes \(y(a)=(\epsilon/(1-a)-v(a))/(c+1)\). Minkowski gives the homogeneous squared cap \(H^2\), which also covers a strictly cheaper affine minimum. Since \(\lambda_1(P)\ge p^{1/n}\) by the field norm bound, a \(3/4\)-LLL basis of \(P\) has every Gram–Schmidt length at least \(2^{-(n-1)/2}p^{1/n}\). If this exceeds \(2H\), nearest plane in the named coset recovers any \(y\) of length at most \(H\). Reconstruct \(x=y+v\), check (1) and price the full physical word. The price per row is polynomial in \(n,\log p\), including every rejected trial. The selector by itself supplies candidates on arbitrary rows.

For the family take
\[
       M=\left\lfloor\sqrt N\,T/100\right\rfloor,\qquad
       c=(M(1-a))^{-1}-1\pmod p ,
\]
and draw \(d\) uniformly in \(\mathbb F_p^\times\). Choose \(p\) tall enough that \(M\ge2,\ 10M^2<p^{1/n}\), \(T\ge10\), and the preceding nearest-plane inequality holds. A sufficiently large prescribed bound \(\log p\gg n^2+n\log n\) suffices. In particular \(M<p\). The row coefficient \(c\) is nonzero, since otherwise the nonzero polynomial \(M\pi-1\) would lie in \(P\) with norm length below \(p^{1/n}\).

Every triple of length at most \(2M\) with \(h\ne0\) has \(h(a)\ne0\). Such a triple rules out at most one \(d\) for each right-hand side in (1). Counting all integral triples by disjoint unit cubes in the enlarged \(N\)-ball bounds the probability that any such triple passes by
\[
 \frac{2}{p-1}\left[\sqrt{\frac{2\pi\mathrm e}{N}}
              \left(2M+\frac{\sqrt N}{2}\right)\right]^N
 \ \le\ \frac{2p}{p-1}\left[\sqrt{2\pi\mathrm e}\left(.02+\frac1{2T}\right)\right]^N .
\]
The right side is \(\exp(-\Omega(n))\). The argument uses the same \(d\) for both flags. It does not give a test for the absence of all competing triples on an individual random draw.

## The original shells on the two surviving lanes

On the event above, through squared grade \(4M^2\) set \(h=0\). Multiplying (1) by \(M(1-a)\) gives
\[
                  Z_\epsilon=M\pi(x-y)+y-\epsilon M\in P .
\]
Its coefficient length is at most \(4\sqrt2 M^2+3M<10M^2<p^{1/n}\). Hence \(Z_\epsilon=0\). Thus \(y=M\lambda\) with \(\lambda\in R\) and \(x=M\lambda+(\epsilon-\lambda)/\pi\); an integral pair of this form satisfies (1).

For the homogeneous query \(\lambda\in\pi R\). Since \(1/\pi+1/\bar\pi=1\), its grade is
\[
      (2M^2-M)q_0(\lambda)+q_0(\lambda/\pi).
\]
For a nonzero word the second term is at least one and \(q_0(\lambda)\ge2\). A signed root is a unit, while \(\pi R\) is the dyadic prime. Equality holds precisely when \(\lambda=\pi\eta\) with \(\eta\) a signed root. The homogeneous minimum is \(4M^2-2M+1\), attained on the \(2n\) words
\[
             (y,h,x)=\eta(M\pi,0,M\pi-1).
\]

For the affine query, \(\lambda\equiv1\bmod\pi\). The witness \(\lambda=\zeta^{-1}\) costs \(2M^2-2M+1\). Any competitor through this grade has \(M^2q_0(\lambda)<2M^2\), so \(\lambda\) is a signed root. Write \(\lambda^{-1}=\zeta^t\), \(0\le t<2n\), and \(z_t=(\zeta^t-1)/\pi\). Its constant coefficient and squared length are \((0,0)\) at \(t=0\), \((-1,t)\) for \(1\le t\le n\), and \((0,2n-t)\) for \(n<t<2n\), by summing the geometric series with \(\zeta^n=-1\). The joint grade is \(2M^2+2M(z_t)_0+q_0(z_t)\). Its unique minimum is attained at \(t=1\), with original word
\[
                 (y,h,x)=\zeta^{-1}(M,0,M-1).
\]
Both minima are within the cutoff, and the affine one is strictly smaller. Every minimizing difference \(x-y\) is a signed root, and its \(y(a)\) is nonzero. Since \(M=\Theta(\sqrt n\,p^{1/(3n)})\) at the prescribed height, both normalized grades have order \(n\).

The homogeneous ratio \(x/y=1-1/(M\pi)\) also excludes a zero projected value for every lift of the nonzero check row over a common proper subfield, even after independently rotating the lanes. Indeed \(2M x/y=2M-\sum_{j=0}^{n-1}\zeta^j\) has a unique coefficient of magnitude \(2M-1\). For any root multiple of this element, that coefficient pins the signed root multiplier under every fixing automorphism. The automorphism must then fix \(1-1/(M\pi)\), hence \(\zeta\). Consequently the ratio lies in no root multiple of a proper subfield. The affine winner has the different ratio \((M-1)/M\). [Earlier nonzero projected first words](ACQUIRING_NONZERO_PROJECTED_FIRST_WORDS.md)

## A deterministic test using a certified prime minimum

Use any verified rational \(L\le\mu(P)\). When \(c+1\ne0\), recover \(M\) as the least nonnegative residue of \(((1+c)(1-a))^{-1}\). Require \(M\ge2\), \(d=8M\bmod p\), \(8M<p\), and
\[
                             1600M^6<L.                            \tag{2}
\]
On either flag the integral element \(M\pi(x-y+8Mh)+y-\epsilon M\) belongs to \(P\). For a physical word of length at most \(2M\) its length is at most \(32M^3+4\sqrt2 M^2+3M\le40M^3\). By (2) it vanishes. If \(h\ne0\), transferring the other terms to the right gives
\[
           8M^2\|\pi h\|\le4\sqrt2 M^2+3M.
\]
This contradicts \(\|\pi h\|\ge\sqrt2\) for \(M\ge2\). The two-lane calculation now applies to every physical competitor through \(4M^2\) on this individual input. Either the displayed words or the named-residue selector, when its own height guard holds, gives both complete shells.

A deterministic polynomial-bit certificate for \(L/p^{2/n}=\Theta(n^{1/2+\delta})\), for some absolute \(\delta>0\), is available on the recognized cofactor family. Choose \(M=\lfloor(L/3200)^{1/6}\rfloor\) there, with \(p\) sufficiently tall. Then (2) holds, \(2\le M<p/8\), and both normalized minima are \(\Theta((L/p^{2/n})^{1/3})=\Theta(n^{(1/2+\delta)/3})\). All tests and original outputs are polynomial in the written input, including competing cofactor trials. The generation of the underlying primes uses the cited constructions. [Bare cofactor lower bound](USING_RECOVERED_COFACTORS_TO_SOLVE_THE_CHECK_ROW.md#transporting-a-certified-lower-bound)

There is a ceiling on this uniform operator-norm certificate. Let \(f\) be any integral lift of \(d\) and \(B=4M^2-2M+1\). If \(B\) is the true homogeneous minimum, the actual homogeneous word \((y,h,x)=(0,\pi,-\pi f)\) gives \(q_0(\pi f)\ge B-2\). For \(A_f(y,h,x)=M\pi(x-y+fh)+y\) its squared operator norm is at least \(M^2\max_\sigma|\sigma(\pi f)|^2\ge M^2(B-2)\). A test \(B\|A_f\|_{\mathrm{op}}^2<\mu(P)\) forcing this whole linear image to vanish must therefore satisfy
\[
          \frac{B}{p^{2/(3n)}}<
                2\left(\frac{\mu(P)}{p^{2/n}}\right)^{1/3}\le2n^{1/3}.
\]
Here \(M^2>B/4,\ B-2>B/2\), and the last inequality is the ordinary Hermite bound on \(P\). The same argument covers \(f\) with \(\pi f\in R\) and the prescribed local residue. It explains the difference between the deterministic certificate and the linear normalized grade from counting random free-lane residues. The deterministic coverage of that whole random-row regime remains open.
