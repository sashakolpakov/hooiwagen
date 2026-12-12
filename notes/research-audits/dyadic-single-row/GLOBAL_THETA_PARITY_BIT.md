# A fixed parity observation sufficient for unrestricted exact SVP

Use dyadic \(R=\mathbb Z[X]/(X^n+1)\), and write a coefficient graph in physical lanes as \(v=(v_1,\ldots,v_a)\), with \(v_a=\sum_{i<a}H_iv_i\bmod QR\). The following observable uses one fixed temperature and a fixed bit of the word. On the graph with its zero word removed give each word weight \(2^{-\|v\|^2}\), normalize to a probability law, and let
\[
                          p=\Pr[v_1(1)=1\bmod 2].
\]

**Theorem.** For fixed ring rank, unrestricted exact dyadic SVP decision reduces in deterministic polynomial time to distinguishing \(p<1/100\) from \(p>99/100\) on one coefficient graph. The output has a dyadic modulus written in binary and an all-ones congruence row modulo \(2R\). Every shortest word on the query graph has the more probable bit. The reduction adds one track to an input already in graph form. For arbitrary marked integral input first use the general one-row reduction. Exact search then follows by the existing search-from-values reduction. Conversely an exact shortest word decides this promised bit problem on inputs where all shortest words have the predominant bit. [One-row reduction](REDUCTION.md) · [Recovering a word from values](../../INVARIANT_SEARCH_TO_VALUE.md)

For ordinary lattices, Stephens-Davidowitz already observed the equivalence between SVP and sampling a nonzero Gaussian vector with a selectable width. Here a single fixed physical parity suffices at a single fixed temperature after a transformation that retains the dyadic graph structure. [Stephens-Davidowitz, §1.2, footnote 2](https://arxiv.org/pdf/1506.07490#page=5)

### Placing the decision in a physical bit

Start with a free coefficient graph of \(m\) tracks with its standard basis \(G=\left(\begin{smallmatrix}I&0\\ H&Q\end{smallmatrix}\right)\), and an integer squared cutoff \(B\ge1\). Use \(a=m+1\) free parameters \(z=(y,u)\) in the following real metric:
\[
                 E(z)=(2B+1)\|y\|^2+2\|Gu\|^2 .
\]
Let \(e\) be its positive minimum. On YES it is even, \(e\le2B\), and every shortest word has \(y=0\). On NO it is \(2B+1\), attained only with \(u=0\) and \(y\) a signed monomial. These cases give opposite readings of \(y(1)\bmod2\). Every nonzero word with the other bit costs at least \(e+1\) by integrality.

Put \(D=an\), \(D_0=\operatorname{diag}(\sqrt{2B+1},\sqrt2 G)\), and \(\sigma=(\sqrt{2B+1}\,2^{m/2}Q)^{-1/a}\). The real coefficient matrix \(A=\sigma D_0\) has field determinant one, i.e. determinant one at every embedding. All the real scalar roots occurring here can be enclosed by rational bisection to any required polynomial number of bits. The triangular matrix \(G\) is the product of a unitriangular matrix and a diagonal matrix with entries \(1,\ldots,1,Q\). Accordingly \(A\) factors into elementary unitriangular matrices using only scalar diagonal pairs \(w,w^{-1}\) and the written entries of \(H\). The determinant-one diagonal is a product of \(a-1\) such pairs, each a constant-length product of elementary shears. The factor norms and inverse norms have logarithms polynomial in the input length at fixed rank.

Let \(C\) be the identity with ones added in the last row before its diagonal. Factor \(C^{-1}A\) into alternating upper and lower unitriangular matrices, padding by identities to start upper and end lower. Their number \(h\) is even and bounded at fixed rank. Round their strict entries to the grid \(2^{-b}R\). Prescribe the *whole numerator* of each adjacent off-diagonal entry to be \(1\bmod2R\) and each other strict entry to be \(0\bmod2R\). This just specifies the parity of each integer coefficient and costs at most two grid units per coefficient even with rational enclosures. Cleared upper and lower factors then reduce exactly to \(U\) and \(U^{\mathsf T}\), where \(U\) is the upper Jordan shift of size \(a\). Their even alternating product is \((UU^{\mathsf T})^{h/2}=\operatorname{diag}(I_{a-1},0)\) modulo \(2R\).

Let \(\widehat A\) be \(C\) times the product of the rounded factors, \(T=2^{bh}\), \(M=T\widehat A\), and \(\lambda=T^2\sigma^2\). Then \(MR^a\) is a single coefficient graph of modulus \(T^a\). Indeed its top-left \((a-1)\)-minor is a unit modulo the modulus, its determinant is \(T^a\), and the pivot solution gives the graph equation with the same integer index. The final \(C\) gives an all-ones row modulo two. More precisely
\[
                         (Mz)_1=y\bmod 2R
\]
for every free parameter word. This last identity is why the measurement is fixed in the physical coordinates.

### The mass of the incorrect answer

Set \(S=2B+1\). Choose \(b\) large enough for
\[
 \|(\widehat A-A)A^{-1}\|\le 1/[100(S+2)],\qquad
 \lambda\ge 4D+16 .
\]
The telescoping bound in the one-row reduction prices the first condition. Increasing \(b\) by one multiplies \(\lambda\) by \(2^{2h}\). Both conditions hold for \(b\) at most polynomial in the input bit length. Outward rational bounds with slack suffice to determine \(b\). If \(Q,B\) are polynomial numerically in \(n\) at fixed rank, \(b=O(\log n)\) suffices.

At least one correct-bit word has physical grade at most \(\lambda(e+1/16)\). Every wrong-bit nonzero word has grade at least \(\lambda(e+15/16)\): apply the upper relative squared-norm bound at \(E=e\) and the lower one at \(E=e+1\), using monotonicity for all higher grades. This also proves that every actual shortest word has the claimed bit after rounding.

The integer grades of the *unrounded* metric give a dimension-only tail bound. For integer \(t\ge1\), at most \((1+2\sqrt{1+t/e})^D\le4^{Dt}\) source words have \(E\le e+t\), by disjoint balls of radius \(\sqrt e/2\) in this metric. A word at source grade \(e+t\) costs at least \(\lambda(1-\varepsilon)^2(e+t)\) in the physical graph, while a chosen source minimizer costs at most \(\lambda(1+\varepsilon)^2e\). Their difference is at least \(\lambda t/2\), since \(e\le S\) and \(\varepsilon\le1/[100(S+2)]\). Summing the resulting ratios bounds the total weight from *all* higher source grades, divided by the weight of that one minimizer, by
\[
     \sum_{t\ge1} (4^D\,2^{-\lambda/2})^t\le1/255.
\]
Every word at the minimum source grade has the correct bit. Thus the conditional wrong-bit probability is below \(1/100\). No estimate on an input outside the promise is used. A sampler returning this single conditional bit to constant total-variation error, or an additive-\(1/4\) estimate of its probability, suffices with bounded repetitions.

The normalization is the computational issue. One can freely check the bit of a given word. In the ordinary centered distribution the zero word alone has weight one, whereas the total nonzero mass of the compiled graph is at most \(2^{-\mu+3D}\), with \(\mu\) its physical squared minimum. Rejection of zero can therefore cost exponentially many ordinary samples, even when the conditional bit is almost deterministic. The direct reduction has no quasipolynomial procedure for producing the conditional bit on all of its query graphs. [Leading-exponent bound and two exact graph realizations](LEADING_THETA_EXPONENT.md) · [Cost of separately estimating a prescribed parity mass](FIRST_DIGIT_THETA_HARDNESS.md)

Two finite implementations check the basis conversion and parity in actual graph coordinates. For a degree-two input with minimum two, the compiled cases \(B=1,2\) give predominant bits one and zero, and each has four shortest words. An independent degree-two replay uses an input of minimum four and tests \(B=3,4,5\). The verification uses rational bounds and exact shortest shells; neither implementation samples the thermal law. A separate two-lane calculation prices classical and coherent Gibbs updates for this particular observable. [Two-cutoff replay](../../../code/research-audits/dyadic-single-row/check_global_theta_parity.py) · [Independent three-cutoff replay](global-sentinel-replay/AUDIT.md) · [Two-lane transport and a joint move](TWO_LANE_THERMAL_PARITY.md)

### Sampling words with unit module content gives the opposite bit

A lattice-preserving invertible \(R\)-linear change of free coordinates preserves the ideal generated by all entries of a word. This ideal is its module content. In the following inputs the true minimum is primitive as an ordinary integer vector, while its module content has index \(2^{n/8}\). Even a perfectly normalized Gaussian restricted to words of unit module content gives the opposite answer to the prescribed global parity question.

Take dyadic \(n\ge16\), \(h=n/8\), \(Q=16\), \(C_0=X^h-1\), and the scalar graph \(H=1+8C_0\bmod16R\). Use this written lift in the free basis \(G\). A physical pair \((a,b)\) of grade at most eight has \(b-a\in8R\) and \(\|b-a\|^2\le16\), so \(b=a\). The congruence now gives \(X^h a=a\bmod 2R\). A nonzero residue has periodic coefficient support of weight at least \(n/h=8\), incompatible with \(\|a\|^2\le4\). Hence every nonzero word through grade eight is of the form \(a=b=\pm2X^j\), and each such word belongs to the graph. Its free parameters are \(\pm X^j(2,-C_0)\). The ideal they generate is \(\pi^h R\): \(1-X^h\) has absolute norm \(2^h\) by taking the relative norm from the subfield generated by \(X^h\), and two is totally ramified. The coefficients of \(C_0\) include a unit integer, so these words are primitive over \(\mathbb Z\).

Apply the decision construction at \(B=8\). Its true minimum source grade is 16, reached with zero sentinel and these even-bit words. Among words whose free coordinates generate \(R\), the source minimum is instead 17, attained by the signed sentinel roots alone. Indeed the tag-zero words through 16 all have proper content, and any nonzero tag costs at least 17, with equality requiring a signed root and zero payload. Changing the chosen lift of \(H\) is a unimodular shear of the free parameters and leaves content invariant.

For the Gaussian restricted to unit content, use the packing bound from the main proof with the actual source minimum 16: at grade \(17+t\), \(t\ge1\), the word count is bounded by \((1+2\sqrt{(17+t)/16})^D\le4^{Dt}\). The same global relative approximation gives a physical energy gap of at least \(\lambda t/2\) compared with one signed sentinel. Thus its odd probability is above \(99/100\); the genuine nonzero Gaussian has odd probability below \(1/100\). All invertible marked exchanges starting at a unit-content word stay in that sector. This result concerns replacing the full law by the Gaussian on that sector. An algorithm can use the written multiplier directly on these explicit graphs or use operations that change content. [Related squared-grade control](MODULAR_PHASE_READOUT_AUDIT.md)
