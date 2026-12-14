# A native Fourier state from a phase on the quotient

For an odd prime $p$, put $h=(1,\omega,\ldots,\omega^{n-1})\in A=\mathbb F_p^n$ and $P=\{x\in\mathbb Z^n:h\cdot x=0\bmod p\}$. Write $q(x)=\sum_i x_i^2$, and center field coordinates in $[-(p-1)/2,(p-1)/2]$. The input for the preparation is a reversible program for a unit-modulus function $F$ on $A$ satisfying $F(k+t h)=F(k)$. A product of such functions, even on overlapping coordinate sets, costs their combined evaluation time on a single register. The sufficient conditions below concern the output of those input programs. The existence of suitable programs for every native prime remains open.

## Initial state and an energy certificate

Prepare a uniform $k\in A$, apply the phase $F(k)$, uncompute its work registers and inverse Fourier transform the $n$ coordinates. The amplitude at $x$ is
$$
 \widehat F(x)=\mathbb E_k F(k) e_p(-k\cdot x),\qquad e_p(u)=\exp(2\pi i u/p).
$$
Translation by $th$ shows that each nonzero amplitude has $h\cdot x=0$. Thus every centered output is native, including the zero output. The circuit requires one reversible phase computation and $O(n)$ cyclic transforms. To obtain total variation error $\epsilon$, budget $O(\epsilon/n)$ operator error for each transform and $O(\epsilon)$ for the phase. The bit cost of each cyclic transform is polynomial in $\log p$ and $\log(n/\epsilon)$ with efficient gate synthesis. [Mosca and Zalka, *Exact quantum Fourier transforms and discrete logarithm algorithms*](https://arxiv.org/abs/quant-ph/0301093)

Use the two input expectations below.
$$
 Z=1-|\mathbb E F|^2,\quad
 R=\Big(\frac{p}{2\pi}\Big)^2\sum_i\mathbb E_k|F(k+e_i)-F(k)|^2 .
$$
The probability of a nonzero measurement is $Z$. By Parseval, $R$ is the expected value of $\lambda(x)=(p/\pi)^2\sum_i \sin^2(\pi x_i/p)$. At any integer cap $B\ge1$ with $B+1\le p^2/4$, put
$$
 L_B=(p/\pi)^2\sin^2(\pi\sqrt{B+1}/p).
$$
For $q(x)\ge B+1$, any coordinate of size at least $\sqrt{B+1}$ alone gives $\lambda(x)\ge L_B$. When all coordinates are smaller, the decreasing function $\sin u/u$ on $[0,\pi/2]$ gives $\lambda(x)\ge q(x)L_B/(B+1)$. Therefore the **unconditional** mass on $0<q(x)\le B$ is at least $Z-R/L_B$. A positive lower bound $\delta$ gives a verified bounded word with $O(\delta^{-1}\log(1/\eta))$ preparations at error $O(\delta)$, with constants chosen to leave at least $\delta/2$ success per shot. At $B=\mu(P)$ every such output is a minimum. The preparation itself uses no grade or shell count. Keeping the least verified measurement works without knowing $\mu(P)$, with the stated success if the first-shell bound holds. Certifying emptiness of lower grades requires a separate argument.

A bound $G$ on the scaled sum of squared differences at **each** $k$ allows an additive-$a$ estimate of $R$ with $O(G^2 a^{-2}\log(1/\eta))$ uniform samples, each with $n+1$ phase evaluations. For $Z$, average $1-\Re(F(k)\overline{F(k')})$ with independent $k,k'$, using $O(a^{-2}\log(1/\eta))$ pairs. Use one-sided confidence bounds in $Z-R/L_B$. Absolute errors $O(a/(np^2))$ per phase suffice in the difference estimator. The second moment $R$ alone supplies no pointwise bound for this estimate.

For example, on a written support $S$, compute $p^{-1}\operatorname{dist}(k_S,p\mathbb Z^S+\mathbb Z h_S)$ by an exact closest-vector computation of rank $|S|$. Its distance changes by at most $1/p$ on each unit coordinate step. Other invariant features follow by any written function of $k-k_0h$, using $h_0=1$. Individual phases supported on disjoint sets enforce a native check separately on each set. Overlap allows their Fourier frequencies to add across the common coordinates.

## Original grade from a bounded Fourier direction

For any positive integral Gram \(G\) and nonzero original incumbent \(x\) of grade \(B\), take an odd power of three \(Q>2\max_i\lceil\sqrt{B(G^{-1})_{ii}}\rceil\). On \((\mathbb Z/Q)^N\) decode a nonzero address to its centered integral word and decode zero to \(x\). Retain the address register. Every original word strictly below \(B\) has its own address. The even Fourier symbol \(c\) is the decoded grade clipped at \(B+1\), with \(c(0)=B\). Reversible evaluation and the Fourier transform cost polynomially in the written bits and synthesis precision. The period can be kept after an incumbent improvement.

Let \(\mathcal H\) be Fourier conjugation of the diagonal symbol. The constant phase has energy \(B\). For a real reversible \(|h|\le M\), a certificate \(\langle h,(\mathcal H-BI)h\rangle\le-\gamma<0\), with uniform-input normalization, gives
\[
    \gamma\le B\sum_{z:c(z)<B}|\widehat h(z)|^2 .
\]
Load \(h/M\) into a heralded amplitude, Fourier transform, then test the decoded original grade. The joint probability of the herald and a strict improvement is at least \(\gamma/(BM^2)\). A measured certificate can be tested with a finite \(O(BM^2/\gamma)\) trial budget at constant confidence after allocating synthesis and estimation errors. A shorter address gives a negative real Fourier direction by evenness. Finding an affordable direction with a certified margin remains a separate search. [Physical variational readout](research-audits/dyadic-single-row/PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md)

## Learning a projected character before selecting a word

Let $H:A\longrightarrow\mathbb F_p^r$ be a written invariant function. Consider the phases $F_\theta=e_p(\theta\cdot H)$ for an unknown $\theta\in\mathbb F_p^r$. For each uniform base point, compute all field rows
$$
 Y_i(k)=H(k+e_i)-H(k),\qquad
 g_i(k)=\operatorname{center}_p(\theta\cdot Y_i(k)).
$$
Only the $Y_i$ require oracle calls. On $m$ base points, select a basis of the $mn$ sampled rows. Guess their centered readings in $[-T,T]$. This costs at most $(2T+1)^r$ branches and fixes the centered readings on **every sampled row**, using field linearity followed by centering. If $\mathbb E q(g)\le U$, $T=\lceil\sqrt{10mU}\rceil$ suffices with probability at least $9/10$, by Markov's inequality applied to the full sample. Under the pointwise bound $q(g)\le G$, take $T=\lfloor\sqrt G\rfloor$ deterministically. Both bounds concern the useful hidden parameter. Overcounting other parameters only adds verified trials.

If the sampled rows span all global derivative rows, each branch lifts by linear algebra to an actual parameter whose phase differs from the hidden phase by a constant on the true branch. Indeed every edge increment of their quotient vanishes, and the coordinate graph is connected. Sampled rank $r$ certifies this condition immediately. More generally, suppose that for each proper subspace of the global span a fresh base point exposes a row outside it with probability at least $b>0$. Then $r$ batches of $O(b^{-1}\log(2r/\eta))$ bases attain full global span except with probability $\eta$. Reconstruct and try each parameter, keeping the least actual native word from the preparations. This prices unknown character labels using a small measured alphabet even if $p^r$ is exponentially large. The next two procedures only require the sampled rows themselves.

### Blind global phase preparation from small average derivative energy

Full global derivative rank can also be dispensed with. Suppose one unknown parameter has $\mathbb E q(g)\le U$ and Fourier mass at least $\delta>0$ on a chosen set of native words. The following randomized circuit construction produces a list of invariant phases. With constant probability one of them puts mass at least $\delta/4$ on **the same set**. The construction receives $H,U,\delta$ and requires no membership oracle for this set. At an energy cap, use the physical check only after preparing the trials.

In particular a hidden Rayleigh certificate $Z-R/L_B\ge\delta$ gives $R\le L_B\le B+1$. For centered $g$, $\sin(\pi |g|/p)\ge2|g|/p$, hence
$$
 \mathbb E q(g)\le \tfrac{\pi^2}{4}R\le \tfrac{\pi^2}{4}(B+1).
$$
One can set $U$ from the input cap. This avoids a separate worst-case bound on any individual phase derivative. A written upper bound on $\mu(P)$ can also be used in $U$ when the effect of interest is the true first shell.

Take $r\ge1$, $0<\delta\le1$ and
$$
 \rho=\frac{1}{n(U+1)}\left(\frac{\delta}{4096\pi}\right)^2,\qquad
 M=\left\lceil4096\pi^2(U+1)/\delta\right\rceil .
$$
In $r$ batches of $\lceil\log(10r)/\rho\rceil$ bases, form the combined derivative-row span $V$ as above. Except with probability $1/10$, a new uniform $k$ has **every** $Y_i(k)$ in $V$ with probability at least $1-\rho$. At each batch, if its current failure probability exceeds $\rho$, missing a new independent row throughout that batch occurs with probability at most $1/(10r)$. There are at most $r$ strict rank increases, and failure probability only decreases. With $N$ total training bases, enumerate the basis readings up to $T=\lceil\sqrt{10N(U+1)}\rceil$. An additional failure probability of at most $1/10$ covers exceeding this bound on the true training data.

For each guessed basis reading extend its centered edge function by
$$
 \widetilde g_i(k)=
 \begin{cases}
 \operatorname{center}_p(\theta\cdot Y_i(k))&Y_i(k)\in V,\\
 0&Y_i(k)\notin V.
 \end{cases}
$$
The displayed pairing on $V$ is computed from the guesses. On the true branch $\widetilde g$ agrees with $g$ on every represented row. This extension need not be an exact gradient.

Select a uniform anchor $a\in A$. To approximate $F_\theta(b)/F_\theta(a)$, follow the coordinate path from $a$ to $b$, with positive lengths $d_i=[b_i-a_i]_p<p$. Let $k_i$ be the start of coordinate segment $i$. In cycles the exact phase is
$$
 \Phi=\frac1p\sum_i\sum_{t=0}^{d_i-1}g_i(k_i+t e_i)\pmod 1 .
$$
Every intermediate exponential telescopes, even if the *integer* increments have nonzero curl. First imagine replacing $g$ by $\widetilde g$ in this whole sum, giving $\widetilde\Phi$. For independent uniform $a,b$, conditioning on their displacement still makes $a$ uniform, so every visited site is uniform for fixed displacement and step. Therefore
$$
 \mathbb E|\Phi_{\rm raw}-\widetilde\Phi_{\rm raw}|
 \le\sum_i\mathbb E|g_i|\,1_{\{\exists j:Y_j\notin V\}}
 \le\sqrt{nU\rho}.
$$
Here the subscript refers to the displayed real sum before reduction modulo one. The lengths divided by $p$ are at most one. Using $|e^{2\pi i s}-e^{2\pi i t}|^2\le4\pi |s-t|$ bounds the expected squared phase error by $4\pi\sqrt{nU\rho}$.

There is no loop through the $d_i$ sites. Draw $M$ independent fractions $u_{il}$ per segment and use the quadrature
$$
 \Phi_*=\sum_i \frac{d_i}{pM}\sum_{l=1}^M
        \widetilde g_i(k_i+\lfloor d_i u_{il}\rfloor e_i).
$$
Skip zero-length segments. For ideal uniform fractions, this estimator is unbiased conditionally on $a,b$. Independence across segments and sample positions gives integrated variance at most $U/M$, since each $(d_i/p)^2\le1$ and each evaluated site is marginally uniform conditional on displacement. The resulting expected squared phase error about $\exp(2\pi i\widetilde\Phi)$ is at most $4\pi^2 U/M$. In the circuit freeze discrete fractions $u_{il}=J_{il}/2^{b_0}$ with independent uniform integer numerators, choosing $2^{b_0}\ge4096nMp/\delta$. Coupling to continuous fractions changes at least one sample position with probability at most $nMp/2^{b_0}$ at each fixed endpoint pair. The extra expected squared phase error is at most $4nMp/2^{b_0}$. All three squared errors combined are at most three times their sum, which is less than $\delta/64$ for the stated constants.

To retain **exact quotient invariance** for each frozen circuit, choose one more independent uniform $s\in\mathbb F_p$ and set $b=k-k_0 h+s h$ on query $k$. This endpoint is uniform over $A$ after averaging uniform $k,s$, independently of $a$. For fixed $s$ it depends only on the quotient class of $k$, and $F_\theta(b)=F_\theta(k)$. Thus the squared Hilbert-space distance from the reconstructed phase state to the true one, up to the global anchor phase, averages to less than $\delta/64$. With probability at least $15/16$ over frozen anchors, shifts and quadrature samples, this distance is at most $\sqrt{\delta}/2$. Unitarity and the triangle inequality after projecting onto the designated measurement set give mass at least $(\sqrt{\delta}-\sqrt{\delta}/2)^2=\delta/4$. The approximate circuit remains quotient-invariant even on an incorrect basis-reading branch when evaluating $\exp(2\pi i\Phi_*)$ in the ideal gate model.

There are at most $(2T+1)^r$ phases and $nM$ frozen quadrature positions per evaluation, each requiring two evaluations of $H$, a row-span test, and polynomial-bit arithmetic. The circuit computes its exponent with common denominator $pM$ and uncomputes its work registers. Its seed uses $O(nM b_0+n\log p)$ bits. Gate-synthesis and transform errors below $\delta/16$ in outcome variation leave a constant multiple of $\delta$ for measurement. At a verifiable cap take $O(\delta^{-1}\log(1/\eta))$ samples per phase and independently repeat the training and seed selection $O(\log(1/\eta))$ times for overall failure at most $\eta$. The total bit cost is quasipolynomial when $r,\log(U+1),\log(1/\delta)$ are polylogarithmic and the written feature program has quasipolynomial cost. The requisite condition is now the existence of a low-average-energy, first-shell-visible character among the written features. A proof supplying such features on every input is still needed.

### Many tower features with few active derivative directions

Concatenate all the written features across the tower into a single $H$. Their parameter dimension $r$ may now be large. For the useful parameter define the unobserved edge mass at an observation subspace $V\subset\mathbb F_p^r$ by
$$
 m(V)=\sum_i\mathbb E_k |g_i(k)|\,1_{\{Y_i(k)\notin V\}} .
$$
Suppose some unknown $s$-dimensional $V_*$ has $m(V_*)\le e=\delta/(16384\pi)$. Other derivative rows can span arbitrarily many additional directions. Retain the same mean energy bound $U$. A common trial list costs a polynomial in the written feature dimension and $(n(U+1)/\delta)^{O(s)}$, up to polynomial factors in $s,\log(1/\eta)$ and the cost of the input programs (or their corresponding powers in the branch count below).

To prove acquisition, start at $X=0$. If $X\subset V_*$ and $m(X)>2e$, rows in $V_*\setminus X$ carry more than $e$ expected absolute increment. Cauchy–Schwarz and $\sum_i|g_i|\le\sqrt{nq(g)}$ imply that a fresh base exhibits at least one such row with probability at least $e^2/(nU)$. Take $s$ independent batches of $L=\lceil n(U+1)e^{-2}\log(2(s+1)/\eta)\rceil$ bases each. At each step try every possible one-row extension from its batch, allowing the span to stay fixed. Follow the first helpful row for the existence argument. Except with probability $\eta$, some resulting span $X$ reaches $m(X)\le2e$, since at dimension $s$ it equals $V_*$. This argument does not require recognizing the useful span.

Guess only the at most $s$ basis readings for each such span, with $T=\lceil\sqrt{10sL(U+1)}\rceil$ covering the entire training pool except with probability $1/10$. The preceding path integration has expected absolute error in cycles at most $m(X)\le2e$ from omitted increments. All its quadrature, invariance and Fourier mass bounds still apply. There are at most $(1+nL)^s(2T+1)^s$ trials. For $s=0$ just apply the same clipping argument with the zero observation span. This gives a single preparation price across the features on all levels.

The same construction enforces any written family of homogeneous linear prime checks simultaneously. If $D\subset A$ is the span of their rows, require input phases to be invariant under $D$. Obtain a linear section $c$ of the quotient map by finite-field elimination and replace the endpoint by $c(k+D)+u$, $u$ uniform in $D$. Each frozen endpoint depends only on $k+D$, and the joint endpoint is uniform on $A$ before freezing. The output has support in $D^\perp$. These assertions apply to the centered physical representative and the ordinary squared coefficient norm. Verifying the small active dimension, or proving first-shell visibility for some feature family in all cases, is a further requirement for a uniform solver.

### Nonzero winding gives an integer native word

The centered gradient is integer-closed if the signed sum around every unit square is zero in $\mathbb Z$. All square sums vanish modulo $p$. The condition $|g_i(k)|<p/4$ everywhere suffices for integer closure. In the absence of closure the residue valued identity permits a nonzero multiple of $p$ around a square.

Integrate the closed gradient on the grid $\mathbb Z^n$ to an integer potential $a$. Its reduction modulo $p$ equals $\theta\cdot H$ up to a constant. Each translation by $p e_i$ changes $a$ by a constant $p d_i$, as all gradients are periodic. For an integer lift $h_0$ of $h$, invariance makes translation by $h_0$ change $a$ by another constant $p c$. Compute the change along $p h_0$ in both ways to get $p\,d\cdot h_0=p^2 c$. Thus $d\in P$. Averaging all coordinate loops gives $d=\mathbb E g$, hence $q(d)\le U=\mathbb E q(g)$.

Given an upper bound $U$, draw $m=\lceil100(U+1)\rceil$ uniform bases. The expected squared norm of the sample-mean error is at most $U/m$. With probability at least $1-9U/m$, the error is smaller than $1/3$. On the true bounded-alphabet branch all its coordinates round to $d$. Enumerate the branches, round and verify nonzero native membership and the desired cap. If $d\ne0$ and $q(d)\le B$, one run succeeds with probability at least $1-9U/m-1/10$. Independent repetitions amplify success. There is no need to fit $\theta$ on unobserved rows. A phase with a globally periodic integer potential has zero winding.

### A low-dimensional span of gradients gives a physical lattice cut

A separate readout handles phases of zero winding. Suppose some $\theta$ has Fourier mass at least $\delta>0$ on the nonzero centered words through $B$, and $q(g(k))\le G$ at every base with $G\ge1$. Let $s\ge1$, $d_0=G^{-s/2}$, $a_0=\delta d_0^2/(4G)$. Assume
$$
 \pi B/p\le d_0/4,\qquad
 \pi G/p\le \sqrt\delta\,d_0/4 .
$$
If some real linear subspace $W$ of dimension at most $s$ contains $g(k)$ with probability at least $1-a_0/2$, a blind classical algorithm finds a nonzero native word of energy at most $B$. Neither $W$ nor $\theta$ is supplied. No integer square-closure assumption enters this result.

For the proof, set $v_i(x)=p(e_p(x_i)-1)/(2\pi i)$ and $z_i(k)=p(e_p(g_i(k))-1)/(2\pi i)$. For the complexification of any real orthogonal projector $D$, vector-valued Parseval gives
$$
 \mathbb E\|D z(k)\|^2=\sum_x|\widehat F_\theta(x)|^2\|D v(x)\|^2.
$$
Indeed the phase-difference vector is $F_\theta(k)z(k)$, whose common scalar has modulus one. Taylor's inequality gives $\|z-g\|\le\pi q(g)/p$ and $\|v(x)-x\|\le\pi q(x)/p$.

Suppose $V\subset W$ is spanned by at most $s$ linearly independent sampled integer gradients. For $x\in\mathbb Z^n\setminus V$, the wedge of this integer basis with $x$ has norm at least one, whereas the basis wedge has norm at most $G^{s/2}$. Thus $\operatorname{dist}(x,V)\ge d_0$, also for $V=0$. If $V$ contains no affordable nonzero native word, take $D$ as the orthogonal projector onto $V^\perp$. The contribution from the affordable Fourier frequencies alone yields
$$
 (\mathbb E\|D z\|^2)^{1/2}\ge (3/4)\sqrt\delta\,d_0,\qquad
 (\mathbb E\|D g\|^2)^{1/2}\ge (1/2)\sqrt\delta\,d_0 .
$$
Since $q(g)\le G$, it follows that $\Pr(g\notin V)\ge a_0$, and $\Pr(g\in W\setminus V)\ge a_0/2$. This is a growth test on the original physical subspace.

Draw $s$ independent batches of $m=\lceil(2/a_0)\log(2s/\eta)\rceil$ bases. On the true branch some sequence of at most one gradient from each batch grows $V\subset W$ until an affordable native word lies in $V$, except with probability $\eta$. To see this, for the probability argument select the first qualifying point of the next independent batch after each preceding choice. At dimension $\dim W$, a failure of the affordable-word condition would force more than $a_0/2$ mass outside $W$. The actual algorithm tries every such sequence and all centered basis readings of the joint derivative table. For each rational span compute $V\cap P$ by integer linear algebra and solve exact SVP in its rank, skipping the zero lattice. Check every returned word in the original metric. The cost is
$$
 (2\lfloor\sqrt G\rfloor+1)^r (m+1)^s\,
 2^{\operatorname{poly}(s)}\operatorname{poly}(n,r,s,m,\log p,\log G,\text{feature cost}).
$$
For $s,r,\log G,\log(1/\delta)$ polylogarithmic this is quasipolynomial. Large $p$ is useful for the two explicit precision inequalities but never enters a search loop.

For an illustration of zero winding, suppose a nonzero short native direction $u$ is available, and take $F(k)=e_p(\min(t,p-t))$ for $t=[k\cdot u]_p\in[0,p-1]$. Assume $u\not\equiv0\pmod p$ with centered coordinates. Its Fourier amplitudes at $u$ and $-u$ both have modulus $1/2+O(1/p)$, by summing a geometric progression on each half interval. Its periodic integer potential has zero winding. Outside an $O(\|u\|_\infty/p)$ fraction of base points, all coordinate increments are either those of $u$ or those of $-u$. On the remaining points the Lipschitz bound gives $q(g)\le q(u)$. This example distinguishes the two readouts mathematically and uses a supplied direction. The construction for an unknown minimum requires input programs meeting the mass and gradient conditions above.
