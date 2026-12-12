# Reading a shortest-word residue by a periodic Gaussian

Alexander Kolpakov

Let \(L\) be a positive lattice of ordinary rank \(n\) with a written basis and integral bilinear Gram matrix. Write \(q(v)=\|v\|^2\), \(E=\min_{v\in L\setminus\{0\}}q(v)\), and \(L^\#\) for the metric dual. Suppose an integer \(H\ge4\), a vector \(u\in L\), and a bound \(R\ge E/H^2\) are given. If \(u+HL\) contains a first word, it contains exactly one. A classical reader returns that word with probability at least \(1-\epsilon\), given independent samples from a single discrete Gaussian on \(L^\#\). For \(0<\epsilon<1/4\), its sample and ordinary bit costs, apart from the price of the sampler, are
\[
       (n+1)^{O(1+R)}\operatorname{poly}(\beta,1+R,\log(1/\epsilon)),
       \qquad s^2=32\lceil\log_2(n+1)\rceil .
\]
Here the Gaussian assigns mass proportional to \(e^{-\pi q(w)/s^2}\), and \(\beta\) includes the bit lengths of the source, residue and cap. Consequently \(R=O(\log n)\) gives strict quasipolynomial work when the required samples can be produced within that bound. The residue is supplied. The periodic Gaussian and its gradient are the BDD method of Dadush, Regev and Stephens-Davidowitz. The integral-shell bound below gives the stated width and a cost measured by \(E/H^2\). [Periodic Gaussian BDD](https://arxiv.org/abs/1409.8063) · [Fine residues of complementary readings](SHORTER_WORDS_IN_EVERY_FINE_RESIDUE_OF_A_USEFUL_ARM.md) · [Classical projection-based reader](PROJECTED_CUBE_READOUT_FROM_A_FINE_ARM_RESIDUE.md)

## Signal and metric bias

Work in any orthonormal realization for the proof. All implementation pairings use the original rational Gram. Put \(t=u/H\). On the promised input \(t=v+z\), where \(v\in L\), \(z=x/H\), and \(x\) is the desired word. Then \(q(z)\le R\) and \(\|z\|\le\lambda_1(L)/4\). Two distinct candidates in this ball would have separation at most \(\lambda_1(L)/2\).

On the sphere of integral squared norm \(j\ge1\), each point \(b\) has the isolating polynomial
\[
       \prod_{a=-j}^{j-1}(\langle b,X\rangle-a).
\]
Integral pairings and Cauchy–Schwarz give zero at every other point. Thus the sphere contains at most \(\binom{n+2j}{2j}\le(n+1)^{2j}\) points. For \(q(\ell)=j>0\), we have \(q(\ell+z)-q(z)\ge j/2\). In particular
\[
 \sum_{\ell\ne0}(1+\|\ell\|+q(\ell)) e^{-\pi s^2q(\ell)/2}
 \le\sum_{j\ge1}(1+\sqrt j+j)(n+1)^{2j}e^{-\pi s^2j/2}
 \le (n+1)^{-60}.
\]
The last estimate follows by summing a geometric series, since \(\pi\cdot16/\log 2>72\).

Put \(F(t)=\mathbb E\cos(2\pi\langle w,t\rangle)\) over the specified dual law. Poisson summation gives the translated primal Gaussian mass divided by the mass at zero. Differentiating gives
\[
 g(t)=\frac{\mathbb E[w\sin(2\pi\langle w,t\rangle)]}{s^2F(t)}
     =\frac{\sum_{\ell\in L}(z+\ell)e^{-\pi s^2q(z+\ell)}}
             {\sum_{\ell\in L}e^{-\pi s^2q(z+\ell)}}.
\]
Consequently \(F(t)\ge e^{-\pi s^2R}/2\) and \(\|g(t)-z\|\le(n+1)^{-60}\). The inequalities also hold for any supplied class with a representative satisfying these two radius bounds, without knowing its grade. The positive lower bound for the signal governs the number of samples.

## Recovering a frame and rounding

Differentiating Poisson summation twice at zero yields
\[
   \operatorname{Cov}(w)=\frac{s^2}{2\pi}I-
                    s^4\mathbb E_{a\sim D_{L,1/s}}[a a^{\mathsf T}]
                    \succeq\frac{s^2}{4\pi}I .
\]
Completing the square on \(L^\#\) and bounding every translate's Gaussian mass by the untranslated mass gives \(\mathbb E e^{h\langle w,e\rangle}\le e^{h^2s^2/(4\pi)}\) for each unit \(e\). Thus the fourth directional moment is \(O(s^4)\), and Paley–Zygmund applied to the squared projection gives absolute constants \(c,p>0\) with \(\Pr(|\langle w,e\rangle|>cs)>p\). One can use \(p=1/128\) from integrating the two-sided Gaussian tail. Markov's inequality and \(\mathbb E q(w)\le ns^2/(2\pi)\) give \(\Pr(\|w\|>16s\sqrt n)<p/2\). At each proper rational span test a fresh sample for independence and this length bound. The conditional probability of accepting is at least \(p/2\), by taking any unit normal to the current span. In \(O(n+\log(1/\epsilon))\) trials this gives an independent frame \(w_i\in L^\#\), with failure probability at most \(\epsilon/8\). It need not be a lattice basis.

Let \(D=16s\sqrt n\), \(f_0=2^{-\lceil5s^2R+3\rceil}\le F(t)\), and use a positive rational tolerance no greater than
\[
       \eta=\frac{f_0}{1000(1+D)^2(1+\sqrt R)}.
\]
Use fresh samples and median-of-means estimates for \(F(t)\) and for all \(N_i=\mathbb E[\langle w_i,w\rangle\sin(2\pi\langle w,t\rangle)]\). The variances are at most \(1\) and \(s^2D^2/(2\pi)\), respectively. Hence \(O((1+s^2D^2)\eta^{-2}\log((n+1)/\epsilon))\) draws suffice for simultaneous absolute errors at most \(\eta\) except with probability \(\epsilon/8\). A constant factor provides room for arithmetic errors. Divide by \(s^2\widehat F\), aborting if \(\widehat F<f_0/2\). From \( |N_i|/(s^2F)\le D(1+\sqrt R)\), the resulting estimate of \(\langle w_i,g\rangle\) has error less than \(1/8\); the bias \(D(n+1)^{-60}<1/8\). Round \(\langle w_i,t\rangle-\widehat{\langle w_i,g\rangle}\) to obtain every integer \(\langle w_i,v\rangle\). Invert the full-rank rational system, check \(v\in L\) and return \(H(t-v)\) after verifying its class, nonzero status and \(q\le H^2R\). These checks certify a candidate's grade. Optimality follows on the stated promise and successful sampling event.

For an explicit bit implementation let \(M\) be the above total draw limit. Poisson summation gives \(\mathbb E\exp(\pi q(w)/(2s^2))\le2^{n/2}\). Abort on lengths greater than \(s\sqrt{2(n+\lceil\log_2(16M/\epsilon)\rceil)}\); by a union bound this costs at most \(\epsilon/8\). The retained samples have polynomial binary coordinates in the supplied dual basis by the rational Gram determinant bound. Each trigonometric argument first reduces its rational phase modulo one. Approximate sine and cosine with absolute error at most \(\eta/(10(1+D\max\|w\|))\) by rational interval arithmetic, and do median and rounding operations with these error allowances. Rational linear system sizes and all arithmetic precisions are polynomial in \(\beta,\log M,\log(1/\epsilon)\). It suffices that each of the \(M\) independent draws have total variation error at most \(\epsilon/(8M)\); coupling loses at most \(\epsilon/8\) on the entire transcript. This avoids an assumption about the size of a sample on the exceptional event. The width \(s^2=O(\log n)\) is part of the interface. The wide-state sampling theorem with width of order \(\sqrt n\) does not by itself furnish these draws. [Primary manuscript, §26](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=171)

## A priced selfdual family with radius above one

Use the even unimodular Barnes–Wall block \(A=BW_{11}\) of dimension \(b=2048\) and minimum squared norm \(32\). Supply its fixed basis and take \(L=A^{\oplus e}\), \(H=4\). Here \(R=2>1\) and the dual law is a product of \(e\) copies of the law on \(A=A^\#\). Dyadic \(e\) permits the signed cyclic shift of these blocks as a mark, of fixed ring rank \(2048\). [Barnes–Wall parameters, G. Nebe, §2](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/BW.pdf#page=3)

For a draw of total variation tolerance \(\xi\), truncate each block at \(s\sqrt{2(b+\lceil\log_2(8e/\xi)\rceil)}\). The exponential tail above costs less than \(\xi/(4e)\) per block. In a fixed basis of \(A\), enumerate the containing coefficient box using the inverse Gram, then retain its actual ball. The box size is \(O_b((1+s\sqrt{b+\log(e/\xi)})^b)\). If there are \(V\) retained points, compute their masses to absolute precision \(\xi/(32eV)\), normalize (total mass at least one), and round the cumulative probabilities using a dyadic random integer with mesh at most \(\xi/(32eV)\). Each block has variation error at most \(\xi/e\). Independent sampling of the blocks, with \(\xi=\epsilon/(8M)\), therefore meets the oracle requirement at polynomial cost on this fixed-block family. The block chart makes the dual sampling price explicit and also permits ordinary fixed-dimensional shortest-vector search.

A smaller numerical replay tests the Fourier and rounding signs at a genuinely super-unit squared radius. It uses the integral lattice \(5\mathbb Z^4\), \(H=4\), \(t=(6.25,-10,15,0)\), \(R=25/16\). For this control only take \(s=1\): the first-direction translated primal sum has next-to-first relative mass \(e^{-12.5\pi}\); the other coordinates are centered and have zero bias. Use NumPy 2.4.4, default_rng seed 20261210, and sample integers \(j\in[-20,20]\) with probabilities proportional to \(e^{-\pi j^2/25}\), returning \(j/5\) per dual coordinate. Each coordinate truncation costs less than \(1.72\cdot10^{-24}\). The first four independent integer rows were \((-4,-2,3,1),(-2,-3,1,-2),(3,-2,-3,-2),(-3,1,-2,5)\). The next \(1,048,576\) draws, in batches of \(32,768\times4\), gave cosine sum \(7056\) and integer sine-weighted vector sum \((50720,-307,374,-1547)\), using the exact fourth roots from \(j_1\bmod4\). Their ratio, divided by five, estimated \(g\). Maximum distance to the nearest integer after projection was \(0.162415\). Exact inversion of those four rounded readings returned \(x=(5,0,0,0)\). This finite replay uses ordinary sample means; the confidence guarantee above uses median-of-means.
