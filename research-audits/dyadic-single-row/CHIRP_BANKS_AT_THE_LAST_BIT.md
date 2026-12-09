# What a positive quadratic-chirp bank reveals at the last bit

Alexander Kolpakov

Suppose a linear combination of \(m\) quadratic phases on affine cosets detects the first grade of a native dyadic graph by its exact squared-energy test. One of the written cosets, reduced modulo \(Q/2\), then contains a winning residue and has only \(O(\log m+\log n)\) ordinary additive generators. Testing these projected cosets directly recovers an actual shortest word in deterministic quasipolynomial time for polynomial \(m\), at every binary modulus height. The coefficients of the successful combination and the minimum grade are unnecessary for this search.

The subsequent [multi-bit polynomial-phase theorem](POLYNOMIAL_PHASE_SUPPORTS_AT_THE_FIRST_MINIMUM.md#several-high-bits-give-a-smaller-projected-rank) strengthens this conclusion when \(Q\ge n^{1+\eta}\), for fixed \(\eta>0\): even a strict quasipolynomial-size additive-support bank admits strict quasipolynomial recovery under its first-shell mass or positive-test hypothesis. It also permits the stated growing additive degree. That proof uses larger residue cubes to reduce the projected rank and avoids a numerical-modulus cost in fine lifting. The present note retains the one-bit argument at every dyadic modulus. [Exact spectral shell pencils](EXACT_SPECTRAL_SHELL_PENCILS.md) separately price the moment tests and give their low-reading limitation. None of these results supplies a qualifying bank from unrestricted input.

At sufficiently high precision, the same argument gives [a singleton coarse support](POLYNOMIAL_PHASE_SUPPORTS_AT_THE_FIRST_MINIMUM.md#at-high-precision-only-a-singleton-can-contribute-enough). For a positive test on \(m\) quadratic chirps, choose an integer \(s>\log_2(2m)\). If \(Q\ge32n\,2^{4s}\), one support is constant modulo \(q=Q/2^{2s}\) at the parent of a shortest label. Centering that singleton gives the exact winning input, because \(q\ge4\sqrt{2nQ}\). Thus at most \(m\) support tests and original graph evaluations suffice, in polynomial written-bit time. This requires a passing bank on the actual graph at that precision; enlarging the modulus does not transfer a bank's coverage automatically.

## The energy and the signed test

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge2\), \(Q\ge2\) a power of two and \(G=R/QR\) as an additive group. For any written multiplier \(H\), define \(L_H=\{(x,y)\in R^2:y=Hx\bmod QR\}\). Write \([\,\cdot\,]_Q\) for coordinatewise centering in the power basis and \(\bar H\) for the conjugate. The residual-frequency label \(a\in G\) has integer grade
\[
 E(a)=\|[a]_Q\|^2+\|[\bar H a]_Q\|^2.
\]
A nonzero label gives an actual graph word by conjugating the two centered arms. Either centering choice at a tie gives the same grade. The zero-label class has least nonzero grade \(Q^2\), attained by a signed \(Q\)-axis. Thus \(\mu=\min(Q^2,\min_{a\ne0}E(a))\) is the squared first minimum. Minkowski's theorem on the cube, with graph covolume \(Q^n\) in dimension \(2n\), gives the public cap \(B=\min(Q^2,2nQ)\). [Residual characters and physical graph words](NATIVE_RESIDUAL_SYNDROME_TRANSFERENCE.md#the-finite-group-and-the-energy-bound)

Write \(e(s)=\exp(2\pi i s)\). A bank entry is supported on a written coset \(C_i=c_i+K_i\) of an additive subgroup of \(G\). On that coset it equals \(\alpha_i e(q_i(a-c_i))\), where \(q_i:K_i\to\mathbb Q/\mathbb Z\) has symmetric biadditive polar form
\(\beta_i(u,v)=q_i(u+v)-q_i(u)-q_i(v)+q_i(0)\).
Allow any complex linear combination \(h\) of these entries. The positivity condition considered here is
\[
        \sum_{a\in G\setminus\{0\}}
             \bigl(1-(E(a)-\mu)^2\bigr)|h(a)|^2>0.                 \tag{1}
\]
This is exactly the quadratic-form test from the zeroth, first and second energy moment matrices of the bank. The label measure is counting measure, up to an overall normalization. Functions are defined on all of \(G\) even though (1) omits the origin. The bank may depend on all of \(H\). If the minimum occurs only at a \(Q\)-axis, comparison with the axis already returns it.

## Fourier support inside a last-bit cube

Set \(T=G[2]=(Q/2)G\simeq\mathbb F_2^n\), and let \(p:G\to G/T=R/(Q/2)R\) be reduction. Define
\[
 W_i=(2K_i)\cap T,\qquad
 r_i=\dim_{\mathbb F_2}W_i
     =\text{minimum number of additive generators of }p(K_i).      \tag{2}
\]
In a decomposition of \(K_i\) into cyclic \(2\)-groups, both sides count the cyclic factors of order at least four. Indeed, \(p(K_i)=K_i/K_i[2]\), and \(W_i=(2K_i)[2]\).

Fix a cube \(D=a_0+T\). Each support \(C_i\) meeting \(D\) cuts out a translate of \(K_i[2]\) in it. For \(w=2u\in W_i\) and \(t\in K_i[2]\), biadditivity gives \(\beta_i(w,t)=\beta_i(u,2t)=0\). Thus translating the restricted chirp by \(w\) multiplies every nonzero value by the same phase. Its zeros are preserved as well. The resulting translation factors form a character of \(W_i\). After identifying \(D\) with \(T\), the Walsh transform of this entry is supported on a coset of \(W_i^\perp\), with at most \(2^{n-r_i}\) characters. For a plain indicator the same statement uses the larger subgroup \(K_i[2]\) in place of \(W_i\).

The Walsh support of a sum is contained in the union of the supports. Cauchy–Schwarz in Fourier inversion and Parseval therefore give, for every \(a\in D\),
\[
 |h(a)|^2\ \le\
 \left(\sum_{i:\,C_i\cap D\ne\varnothing}2^{-r_i}\right)
                 \sum_{b\in D}|h(b)|^2.                            \tag{3}
\]
The bound holds for dependent features and arbitrary coefficients, including cancellations. It measures concentration on an individual physical cube.

## A winning cube has few neighboring grades

Some cube \(D\) contributes positively to (1). It contains a nonzero label \(a_*\) with \(E(a_*)=\mu\), because all other summands have nonpositive sign. Let \(Y\subset D\) consist of the labels of grades \(\mu-1,\mu,\mu+1\) and the omitted origin if present. Outside \(Y\) the weight in (1) is at most \(-3\). Inside \(Y\) it is at most one, assigning the origin weight zero. Hence
\[
              \sum_{a\in Y}|h(a)|^2>\tfrac34\sum_{a\in D}|h(a)|^2. \tag{4}
\]
For a label \(a\) of one of those three grades, \(\|[a]_Q\|\le\sqrt{B+1}\) and \(\|[a_*]_Q\|\le\sqrt B\). Distinct residues in a given coordinate of this cube differ by \(Q/2\) modulo \(Q\), so their lifted coordinates differ by at least \(Q/2\). The Hamming distance from \(a_*\) is consequently at most \(4(\sqrt{B+1}+\sqrt B)^2/Q^2\le16(B+1)/Q^2\le20\). Put
\[
        M_n=1+\sum_{j=0}^{\min(20,n)}\binom nj .
\]
Then \(|Y|\le M_n\), including the separately counted origin. Equations (3) and (4) imply that for at least one active support
\[
      p(a_*)\in p(C_i),\qquad r_i\le\left\lceil\log_2(4m M_n/3)\right\rceil .
                                                                    \tag{5}
\]
The intersection with the winning cube gives the projected containment. The original support can miss \(a_*\) itself.

When \(Q>32n\), the two dyadic sizes imply \(Q\ge64n\). The cube of a winning label excludes the origin, because every nonzero element of \(T\) already costs at least \(Q^2/4>B\) on the first arm. Any other label of this cube costs at least \((Q/2-\sqrt B)^2\) on that arm. This exceeds \(B+1\), since \(Q^2/4-Q\sqrt B\ge Q^2(1/4-1/\sqrt{32})>1\). Thus \(Y=\{a_*\}\) on the positive cube, and (5) holds with \(M_n\) replaced by one.

## Pricing the projected supports

Compute \(p(C_i)\) and its invariant factors by integer normal forms. For each family meeting the rank cutoff (5), optimize over all **fine** graph words with first arm modulo \(Q/2\) in \(\overline{p(C_i)}\); the bar converts the frequency label to the physical first arm. Keep the least verified nonzero result and compare the \(Q\)-axis. The affine-family algorithm applies with modulus ratio two and cap \(B\). When \(k\) is the cutoff in (5), the total deterministic bit cost, including empty families, is
\[
     m(1+n)^{O(k+1)}(k+2)^{O(k+1)}
                   \operatorname{poly}(\text{written input and bank bits}).
\]
For \(m=\operatorname{poly}(n)\) this is \(\exp(O(\log^2 n))\) times polynomial bit cost, including binary-written \(Q\). Under (1) the result is globally shortest, since one tested family contains a true winning label. This test uses the support data alone. Construction costs of the supplied bank are additional. [Exact optimization after deleting the last bit plane](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md#a-family-supplied-at-an-earlier-level-of-the-tower)

There is a sharper conclusion for **ideal indicators** on \(G\). With \(\pi=1-X\) and \(e_0=n\log_2 Q\), the ring \(R/QR=R/\pi^{e_0}R\) has its ideals in a chain. Each \(K_i\) either contains \(T\), so its indicator is constant on every cube, or is contained in \(T\), so its affine support occupies the single cube named by \(p(c_i)\). If a winning positive cube contains no support of the second kind, then \(h\) is constant there. This contradicts (4) whenever \(M_n<3\cdot2^n/4\), and at every \(Q>32n\) by the singleton conclusion. In this range **one written offset already agrees modulo \(Q/2\) with a winning label**. Testing all offsets takes polynomial bit cost per offset by the same fine-lift algorithm with zero generators. In particular a bank of unshifted ideal indicators cannot give (1) when \(Q>32n\).

For quadratic chirps on ideal cosets, the phase on a large support can vary. Equation (5) still has a useful consequence: \(p(K_i)\) is itself an ideal in the coarse chain ring. If its size is \(2^s\), then its generator rank is \(\min(s,n)\), by multiplication by \(2\), which has valuation \(n\). Whenever the cutoff \(k<n\), each tested projection has at most \(2^k\) offsets. Enumerating these separately uses \(O(m2^k)\) zero-generator fine-lift calls. This covers even a strict quasipolynomial-size ideal-chirp bank for all sufficiently large \(n\).

## Physical quadratic phases give the same spectral supports

These conclusions also apply if the bank starts on the physical group \(G^2\) and its entries are first Fourier transformed and restricted to residual frequencies \(\xi=(-\bar H a,a)\). Suppose a physical entry on \(z_0+P\) is \(\alpha e(q(z-z_0))\), zero elsewhere, with \(\alpha\ne0\). Use the positive-exponent Fourier convention. Let \(\beta\) polarize \(q\), and let \(R_0\) be its radical in \(P\). Orthogonality after squaring the Fourier sum gives the support equations
\[
                   \xi(r)=-q(r)+q(0)\quad(r\in R_0),               \tag{6}
\]
where character exponents take values in \(\mathbb Q/\mathbb Z\). All Fourier magnitudes on this affine support are the same and nonzero. [Quadratic phase support and radical computation](BROAD_RESIDUAL_FOURIER_AUDIT.md#quadratic-phases-have-explicitly-computable-flat-support)

The Fourier phases on (6) are also quadratic. Fix \(\xi_0\) on the support and write another point as \(\xi_0+\eta\). Since \(\eta|_P\) vanishes on \(R_0\), it equals \(\beta(t,\cdot)\) for some \(t\in P\): the image of the polar map is contained in the annihilator of \(R_0\) and both have order \(|P|/|R_0|\). Changing variables by \(t\) in the Fourier sum gives the ratio of the two coefficients as
\[
                 e\big(\eta(z_0)-q(t)+q(0)-\xi_0(t)\big).
\]
Equation (6) makes this independent of the lift of \(t\bmod R_0\). Its polar form in two increments, represented by \(t,t'\), is \(-\beta(t,t')\), which descends to the quotient. Restriction to the linear residual-frequency map therefore gives a spectral quadratic chirp or the zero function. With affine supports and rational phase and polar data given on generators in binary, computing the polar kernel and solving (6) on that map require polynomial-bit integer normal-form operations. Empty restrictions are discarded. The extraction above does not require evaluating the Gauss phases or forming any energy moment matrix.

The result describes a necessary feature of a successful supplied bank and how to use it. Finding such a bank from \(H\) with guaranteed coverage is still open. A known shortest word trivially supplies a singleton bank, so the rank restriction alone cannot give a lower bound against arbitrary bank selection.
