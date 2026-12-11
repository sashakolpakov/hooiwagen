# Coherent high-shell pairs for a superposition of short shifts

Let \(L\) be integral unimodular of even rank \(D\ge16\), with integral basis of lengths at most \(B_0\), and fix \(R\ge1\). There is one even numerical grade \(G\le[2DB_0(1+R)]^{O(1)}\) and a quantum circuit implementing, on a supplied bounded-word register, the isometry
\[
 |v\rangle |0\rangle \longmapsto |v\rangle
     \frac{1}{\sqrt{N_v}}\!
     \sum_{\substack{x\in L\\q(x)=q(x-2v)=G}}
                |x,x-2v\rangle,\qquad 0<q(v)\le R^2 ,
\]
up to norm error \(\epsilon\). The bound also holds on a superposition entangled with a reference register. The cost is polynomial in \(D,B_0,R,G,1/\epsilon\) and the written input length with fixed exponents. In particular the preparation cost is strict quasipolynomial after marked short-basis preprocessing when the numerical parameters and requested inverse error are within that budget. The calculation gives a positive lower bound on the **relative probability** of a joint completion for every input shift. It preserves the amplitudes of those shifts. [Every shortest word occurs as a single half-difference](INTEGRAL_AFFINE_HULL_OF_ONE_LARGE_PHYSICAL_SHELL.md) · [Reversible integer proposal](EXACT_UNIFORM_SAMPLING_ON_WIDE_UNIMODULAR_SHELLS.md)

## A uniform lower bound on each prescribed shift

Write \(v=dv_0\) with \(v_0\) primitive. Put \(H=L\cap v_0^\perp\), and \(E=G-q(v)\). Then \(N_v\) is exactly the number of words of grade \(E\) in \(H\), by \(x=z+v\). The covolume of \(H\) in its plane is \(\|v_0\|\): extend a basis of \(H\) by a word with pairing one against \(v_0\), using unimodularity; the perpendicular height of that last word is \(1/\|v_0\|\). A true basis of \(H\) has maximum length at most \(2DB_0^2R\). Indeed a nonzero pivot \(a_j=\langle b_j,v_0\rangle\) gives \(D-1\) independent kernel words \(a_j b_i-a_i b_j\) of lengths at most \(2B_0^2R\). Use saturated-prefix centering in their rational span.

The reduction of \(H\) at every prime has dimension \(D-1\) and Gram rank at least \(D-2\). The lattice \(H\) is even if \(L\) is even, or if \(L\) is odd and \(v_0\) is characteristic mod two. In these cases \(q(v)\) is even; in the characteristic case use \(q(v_0)=D\bmod2\). Otherwise \(H\) is odd. It follows that \(E\) is always of an allowed parity on \(H\). At any odd prime its large nonsingular part supplies a universal local ternary block; at two an odd \(H\) supplies a unit line and at least five further unimodular directions, while an even \(H\) supplies at least six even unimodular directions.

Apply the projected-fiber argument of the wide-shell proof **inside \(H\)**. Choose eleven short independent basis directions and their Gram determinant. At primes dividing twice that determinant patch in at most seven columns spanning the required universal local block. This proof uses the just-established local rank and parity properties. It does not require \(H\) itself to have determinant one. It gives a subspace of dimension \(h\le18\) and an effective relative excess \(T_H\le[2DB_0(1+R)]^{O(1)}\) above which all its projected fibers are occupied. Each fiber contains at most \((1+2\sqrt G)^{18}\) points inside the ball, by integral separation. If \(\rho_H\) denotes the covering bound from the short basis of \(H\), counting a ball tiled by its cells yields
\[
 N_v\ \ge\
 \frac{\operatorname{vol}_{D-1} B(\sqrt{G-q(v)-T_H}-\rho_H)}
      {\|v_0\|(1+2\sqrt G)^{18}}.
\]
The bounds for \(T_H,\rho_H\) are uniform in all \(v\) through \(R\).

Use the power-of-two index register of the rounded grid on \(L\) itself. Let \(|s\rangle\) be the uniform Hadamard state on this entire register, including indices outside the valid DP range. The register length is known, and its cardinality is at most twice the original grid volume bound \(\operatorname{vol}_{D}B(\sqrt{K+D}+\rho_L)\). Here \(K=G+2\lceil\sqrt{G\rho_L^2}\rceil+\lceil\rho_L^2\rceil\). Set \(P_v\) to accept exactly valid indices with \(q(x)=q(x-2v)=G\). Every paired word occurs once, and the predicate and the two reflections below are reversible integer tests. Choose \(G\) large enough that
\[
 D(R^2+\max T_H)/G\le1/100,\quad
 D\max(\rho_H,\rho_L)/\sqrt G\le1/100,\quad D^2/G\le1/100
\]
using the common worst-case polynomial bounds and including the whole-lattice wide-shell threshold for the optional zero shift. The radius shrinkage in the numerator and inflation in the denominator then lose only absolute constant factors after taking the indicated powers. Using the usual ball volumes, their remaining ratio at the common radius \(\sqrt G\) is
\[
 \frac{\Gamma(D/2+1)}
      {\sqrt{\pi G}\,\Gamma((D+1)/2)}
       \ \asymp\ \sqrt{D/G}.
\]
Thus \(p_v=\|P_v s\|^2\ge c\sqrt D/[\|v_0\|\sqrt G(1+2\sqrt G)^{18}]\) for an absolute effective \(c>0\). Take any explicit common lower bound \(p_*>0\) obtained by replacing \(\|v_0\|\) with \(R\) and rounding down. Its inverse is polynomial in the numerical parameters. For instance one may take \(p_*=[16\lceil R\rceil\lceil\sqrt G\rceil(1+2\lceil\sqrt G\rceil)^{18}]^{-1}\). Slicing the unit ball gives \(V_D/V_{D-1}\le\sqrt{2\pi/(D-1)}\), where \(V_j\) is the unit \(j\)-ball volume. Under the displayed guards the lower radius is at least \(\sqrt G(1-.02/D)\) and the upper radius at most \(\sqrt G(1+.03/D)\), which suffice for this conservative choice. This is also a way to estimate an individual high-shell shift overlap by ordinary sampling with polynomially many trials.

## Normalizing without reweighting the shift register

Let \(R_s=2|s\rangle\langle s|-I\), \(R_v=2P_v-I\), and \(t_v=P_v s/\sqrt{p_v}\). On the invariant real plane generated by \(s,t_v\), the product \(R_vR_s\) rotates through twice the angle from \(s\) to \(t_v\), of magnitude \(2\arccos\sqrt{p_v}<\pi\). Its principal square root sends \(s\) to \(t_v\) with the same positive phase for every \(v\). When \(p_v=1\) the required action on \(s\) is the identity. Other parts of the Hilbert space may have eigenvalue minus one and are never occupied by this input.

Implement this square root by controlled phase estimation on the product, multiplying an estimated principal angle \(\widehat\theta\in[-\pi,\pi)\) by its phase \(e^{i\widehat\theta/2}\), and uncomputing the estimate. The active eigenphases are at distance at least \(2\arcsin\sqrt{p_*}\) from the cut. For an angle tolerance \(\eta\le\min(\epsilon/8,\sqrt{p_*}/2)\), a phase-estimation grid of length \(M\) has tail probability \(O(1/(M\eta))\) outside that tolerance, by summing the squared geometric-series kernel. Take \(M\) a power of two sufficiently large that this probability is at most \((\epsilon/16)^2\). On the good part the phase multiplier differs from the ideal by at most \(\eta/2\); the bad part loses at most twice its norm. Inverse phase estimation preserves that error. Approximate the elementary phase gates to a total error below the remaining budget. The number of controlled reflections and precision bits are polynomially bounded as claimed. The estimates are uniform over the relevant eigenspaces and shift blocks, so the total norm error for an arbitrary superposition is bounded without summing errors over its possible \(v\). [Phase estimation](https://arxiv.org/abs/quant-ph/9708016)

A shorter circuit at high precision uses singular vector transformation. On the joint register set \(\Pi=I\otimes |s\rangle\langle s|\), \(\widetilde\Pi=\sum_v |v\rangle\langle v|\otimes P_v\), and use the identity as the intervening unitary. On the promised inputs the singular values of \(\widetilde\Pi\Pi\) are \(\sqrt{p_v}\ge\sqrt{p_*}\), and its polar isometry maps each \(|v,s\rangle\) to \(|v,t_v\rangle\). The singular vector transformation theorem approximates that same polar isometry with one common phase in \(O(p_*^{-1/2}\log(1/\epsilon))\) controlled projector calls. Use projected operator error \(O(\epsilon^2)\) to obtain full state error at most \(\epsilon\), including leakage out of the target subspace. This improvement uses the proved common lower bound and leaves the state-preparation premise on the shift register intact. [Gilyén, Su, Low and Wiebe, Theorem 26](https://arxiv.org/pdf/1806.01838#page=27)

On accepted indices use reversible unranking and subtraction, then compute the original index back from \(x\) to clear it. Extend this bijection reversibly to the unused branches with failure flags. This proves the stated clean controlled isometry. For \(v=0\) the same circuit accepts all single-shell words and duplicates the output.

With \(R=B_0\) the valid shifts include all original shortest words. If the input amplitudes on those shifts have total squared mass \(\delta\), the ideal output has the same mass \(\delta\) on pairs whose half-difference is shortest. Reading the two registers then recovers a word with no further loss. The construction does not provide an initial state with a uniform inverse-quasipolynomial lower bound on \(\delta\), or a joint closest-pair optimizer for a general marked input.

The Fourier transform of the shell state gives a concrete diagnostic. Use an integer period in the written coordinates large enough that the shell and its tested translates do not wrap onto one another; the required period has polynomial bit length from the inverse Gram. The character bias at \(2v\) is its normalized autocorrelation \(N_v/|\{q=G\}|\), at least \(p_v\). There can be exponentially many such polynomially large biases. On \(\mathbb Z^D\) with \(R=\sqrt D\), all \(2^D\) sign vectors occur at a single polynomial grade with the stated lower bound, whereas only the \(2D\) unit coordinate directions are shortest. Explicitly listing all frequencies above that bound can therefore exceed the budget. An algorithm using the Fourier state implicitly would require its own selection argument.
