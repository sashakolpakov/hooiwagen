# Products of inactive digits on a prime cyclic endpoint

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(K=\mathbb QR\), with \(n\ge4\) dyadic. Let \(p\equiv1\bmod 2n\) be prime, let \(\xi\) have order \(2n\) modulo \(p\), and let \(c_1,\ldots,c_m\) be units modulo \(p\). The integral numerator lattice \(\Lambda\subset R^m\) consists of the words with coefficients \(z_{j,i}\equiv t c_j\xi^i\bmod p\) at one common \(t\in\mathbb F_p\). Write \(B\) for a squared numerator cap, with \(B<p^2/2\). Every nonzero word through \(B\) has nonzero \(t\) and nonzero entries on every track. The [prime cyclic compiler](PRIME_CANONICAL_FIRST_MINIMUM.md) supplies a cap of this form for every source minimum.

Modulo \(p\), each track polynomial vanishes at every root except \(a=\xi^{-1}\), where it equals \(nc_jt\). For each other root \(b\), let \(\tilde b\) be its unique lift as a root modulo \(p^2\). Its first inactive digit is \(d_b(z)=z(\tilde b)/p\bmod p\). These definitions use the written power-basis representative. Hensel lifting and all finite-field evaluations have polynomial bit cost.

## Two product readings give a field section of degree at most four

Take \(\sigma(X)=X^s\) of maximum order \(n/2\), for example \(s=5\), and write \(s^{-1}\) modulo \(2n\). For a single track \(z=z_j\), put \(h=z\sigma(z)/p\). The two factors have disjoint active roots, hence \(h\in R\). At all roots except \(a,a^{s^{-1}}\) both factors vanish modulo \(p\), so \(h\) vanishes there modulo \(p\). At the two exceptions its values are, respectively,
\[
      nc_jt\,d_{a^s}(z),\qquad nc_jt\,d_{a^{s^{-1}}}(z).
\]
This evaluation uses the same Hensel lifts in both factors; raising \(\tilde b\) to \(s\) gives the specified lift at \(b^s\). Thus the two **products** \(t\,d_{a^s}(z),t\,d_{a^{s^{-1}}}(z)\) suffice without knowing either factor. Inverse Fourier evaluation gives \(h\bmod p\). Every integer coefficient has absolute value at most \(\|z\|^2/p\le B/p<p/2\) by Cauchy–Schwarz for negacyclic convolution and the signed coefficient permutation \(\sigma\). Centering gives \(h\) exactly.

When \(h\ne0\), solve the rational linear equation
\[
                   \sigma^2(u)=(\sigma h/h)u .
\]
The desired \(z\) satisfies it. The ratio of any two nonzero solutions belongs to \(K^{\langle\sigma^2\rangle}\), so the solution space has ordinary dimension at most four. Given proposed product readings on every track, discard inconsistent residues, zero profiles and zero solution spaces. Intersect the direct sum of the recovered spaces with the **original common-label** lattice by integer normal forms and solve ordinary nonzero SVP there in dimension at most \(4m\). An arbitrary list of \(L\) proposed joint readings costs \(L\,2^{O(m)}\operatorname{poly}(\text{input bits})\), including rejected proposals. If one proposal comes from a shortest word, its section contains that word, and the cheapest returned original word is a global minimum. The section can contain words with different product readings. This operation prices the source minimum under the stated coverage condition; testing every proposed product as an equality on the returned word would discard some tied solutions. The linear reconstruction is a multiplicative Galois equation. [Related semilinear descent](../../SEMILINEAR_DESCENT.md) · [Earlier exact lifting of square profiles](../../SQUARE_PROFILE_WINDOWS.md)

There is a direct input-only list supplier with a numerical cost. For each track, the coefficient residues of \(h\) lie in the known two-dimensional inverse Fourier space supported at \(a,a^{s^{-1}}\). Select two independent coefficient rows in that space and enumerate their integer values in \([-\lfloor B/p\rfloor,\lfloor B/p\rfloor]\). This costs \((1+2\lfloor B/p\rfloor)^{2m}\) trials for all tracks. Any single nonzero numerator is divisible by the \(n-1\) inactive prime ideals, so \(\|z\|\ge |N_{K/\mathbb Q}z|^{1/n}\ge p^{1-1/n}\). Hence \(B/p\ge p^{1-2/n}\) at even the first possible grade. The rectangular supplier has large numerical cost on the compiled primes. Similarly a nonzero \(h\) as above is not in \(pR\). Dividing by its rational coefficient content preserves divisibility at its \(n-2\) forced roots, so its primitive coefficient height is at least \(p^{1-2/n}/\sqrt n\). For \(n\ge8\) and sufficiently large \(p\), ordinary projective rational reconstruction with coefficient bound \(\sqrt{p/2}\) does not apply.

## A named grade determines the Hermitian profile

For conjugation, the two exceptional roots are \(a,a^{-1}\). Put \(g_j=\|z_j\|^2\), \(g=\sum_j g_j\), and \(M_{ij}=z_i\overline{z_j}/p\in R\). The constant coefficient of \(M_{jj}\) is \(g_j/p\), so every \(g_j\) is divisible by \(p\). Write \(u_j=t\,d_{a^{-1}}(z_j)\). The evaluations of \(M_{ij}\) at \(a,a^{-1}\) are \(n c_i u_j,n c_j u_i\), respectively. Every other evaluation vanishes modulo \(p\). Taking the constant coefficient of \(M_{jj}\) gives \(g_j/p\equiv 2c_j u_j\bmod p\).

Consequently the **total grade alone** gives the full integral polynomial \(\sum_j M_{jj}\). Its coefficient at power \(\ell\) is the centered representative of
\[
                \frac{g/p}{2}\,(\xi^\ell+\xi^{-\ell})\pmod p.
\]
Indeed the uncentered coefficient has absolute value at most \(g/p<p/2\). The individual track grades give every \(u_j\), hence the whole Hermitian matrix by inverse Fourier evaluation and centering: \(|(M_{ij})_\ell|\le\sqrt{g_i g_j}/p<p/2\). Both reconstructions take polynomial bit time. All words at the same total grade have the same total Hermitian profile, including ties.

For a nonzero word \(M_{11}\ne0\), and \(M_{i1}/M_{11}=z_i/z_1\). Thus named track grades determine the entire \(K\)-line containing every word with those grades. Intersect the line with \(\Lambda\) by HNF. Its ordinary rank is \(n\) for a genuine word. Under the first-coordinate identification, one obtains a unary ideal with the positive weight \(1+\sum_{i>1}|M_{i1}/M_{11}|^2\) at the embeddings. An ordinary dimension-\(n\) SVP there recovers a global minimum if the line contains a winner. If the total grade is named, trying all nonnegative compositions of \(g/p\) costs at most \(\binom{g/p+m-1}{m-1}\) such calls, with inconsistent candidates discarded. For unary input the named grade already gives the exact relative norm equation \(z_1\overline{z_1}=pM_{11}\); realizing that equation in the prescribed ideal is a separate step. The size of \(g/p\) can be large even at the true minimum, as quantified above. [Relative norm realization and allocation](SHORTEST_PROFILE_ALLOCATION_AUDIT.md)

The total grade can be shared by distinct winning lines on an actual input. Take \(p\equiv1\bmod 4n\), choose \(c\) of order \(4n\), and use \(\xi=c^2\) and two slopes \((1,c)\). The isometry \((z_1,z_2)\mapsto(Xz_2,z_1)\) takes label \(t\) to \(t/c\). Its square is multiplication by \(X\), which has no square root in \(K\). Thus every shortest word and its image belong to different \(K\)-lines. The lattice has index \(p^{2n-1}\), so for fixed \(n\) and sufficiently large \(p\) its squared minimum is at most \(\gamma_{2n}p^{2-1/n}<p^2/2\). These distinct lines have exactly the same reconstructed total profile.

## A named interval and its active equivalent

One named *linear* inactive digit on any track already has a strong decoder. Its additive map \(d_b:\Lambda\to\mathbb F_p\) is onto because a \(pR\)-shift changes the digit by an arbitrary residue. Its kernel has minimum length at least \(p\): a nonzero observed track in the kernel has ideal norm divisible by \(p^n\), and a zero track forces the common active label zero and every track in \(pR\).

Put \(D=mn\), choose a nonzero probe \(v\in\Lambda\) of length less than \(p\), and prescribe \(d_b(z)/d_b(v)=c+u\) with \(|u|\le E\) integral. If \(R_0+E\|v\|<p/2^{D/2+2}\), where \(R_0=\sqrt B\), every feasible \(z-uv\) is the same short point \(w_c\) of the named kernel coset. LLL–Babai finds it in polynomial bit time if present: its approximation factor is at most \(2^{D/2}\), so any returned competitor would differ from the short point by a nonzero kernel vector of length less than \(p\). Test the returned norm. Then \(z=w_c+uv\) is an ordinary line, and a binary interval quadratic minimization costs polynomial time. On the prime compiler \(p\ge T^{2r(r+1)n},\ m=2r,\ T>2^{rn}\), the compiled norm cap is \(O(p\sqrt{B_{\rm source}}/T^{2r+1})\), below the decoding radius. An LLL probe in \(\Lambda\) has length at most \(2^{(D-1)/4}p^{1-1/D}<p\) at these parameters.

Writing \(t(w)\) for the active label, the single active interval centered at \(t(w_c)/t(v)\), with the same probe and offsets, contains exactly the same affordable words. Indeed a competitor with that active label differs from \(w_c+uv\) by a word of \(pR^m\) and has difference length less than \(2(R_0+E\|v\|)<p\). Thus named inactive intervals can be converted individually to active intervals; the conversion does not supply their centers. [Active-label pivot and interval search](CYCLIC_PIVOT_PREFIX_SEARCH.md)

## What interpolation sees on centered words

Before imposing centering, a fixed active label permits arbitrary simultaneous first inactive digits: adding \(pf\) changes them by the evaluations of \(f\), which are independent by split CRT. On actual centered words the digits are deterministic but can have large polynomial degree. Write \([u]\) for the centered integer representative and put \(\Delta(u)=([u]-[u]^p)/p\bmod p\). The power \([u]^p\bmod p^2\) is its Teichmüller lift. At the conjugate inactive root \(\xi\), the digit on the centered track is
\[
                     d_\xi(t)=\sum_{i<n}\xi^i\Delta(c_j\xi^it).
\]
The Teichmüller contributions cancel by the geometric sum at \(\xi^2\). The unique polynomial of degree less than \(p\) for \(\Delta\) is odd. Its forward difference as a function of \(u\in\mathbb F_p\) is
\[
 -1_{\{u=-1/2\}}-\sum_{h=1}^{p-1}(-1)^{h-1}u^h/h .
\]
The indicator accounts for the centered wrap. In degree \(p-3\) this gives \(1/4-1/3=-1/12\), so the coefficient of \(u^{p-2}\) in \(\Delta\) is \(1/24\). Consequently \(d_\xi(t)\) has exact degree \(p-2\), with leading coefficient \(nc_j^{p-2}/24\). This excludes low-degree ordinary polynomial interpolation on **all centered labels**. Evaluation at one label is easy, and the degree calculation leaves open succinct circuits and selections restricted to a winning shell. No quasipolynomial supplier of the joint product readings on arbitrary inputs is established here.
