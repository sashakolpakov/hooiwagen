# What an exact Hermitian grade reveals about a dyadic prefix

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(d=n/2\), and \(R=O_K\). Take a fractional ideal \(I\) with \(I\bar I=R\) in its canonical coefficient metric
\[
 Q(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(x\bar x),\qquad
 \langle x,z\rangle=\frac1n\operatorname{Tr}_{K/\mathbb Q}(x\bar z).
\]
The pairing on \(R\) has the power basis as an orthonormal basis. The dual of \(I\) is \(\bar I^{-1}=I\), so \(I\) is integral unimodular. Write \(I_2=I\otimes\mathbb Z_2\). The prime \((\pi)=(1-\zeta_{2n})\) is the unique prime above two, with \(v_\pi(2)=n\). Conjugation fixes it, so \(v_\pi(I)=0\) and \(I_2=R_2\). This also makes \(I\) odd: lift \(1\bmod 2R_2\) to an element of \(I\).

Fix \(q=2^s\ge4\). A prefix is a class \(x\bmod qI\). Call it primitive here if \(x\notin2I\). Write \(\operatorname{av}(h)=\operatorname{Tr}_{F/\mathbb Q}(h)/d\) for \(h\in F\). The first result allows \(h\) to depend on the prefix. The second uses a single prescribed \(h\) for all its prefixes.

## Exact grade and positivity at every real embedding

**Proposition.** There is an absolute \(c>0\) such that, for an integer \(T>0\) and \(4\le q\le cT/\sqrt n\), a primitive prefix satisfies the following equivalence:
\[
 \begin{split}
 &\exists\,h\in O_F\text{ totally positive},\quad
 \operatorname{av}(h)=T,\quad
 \exists\,y\in x+qI_2,\quad y\bar y=h\\
 &\hspace{36mm}\Longleftrightarrow\quad Q(x)\equiv T\pmod{2q}.       \tag{1}
 \end{split}
\]
At least
\[
    \left(\tfrac12-2^{-n/2}-2^{\,2-n}\right)q^{n-1}
      \ \ge\ \tfrac13 q^{n-1}                                      \tag{2}
\]
distinct primitive prefixes satisfy (1). The scalar congruence can be evaluated directly in any written integral Gram basis.

**Proof.** Integral polarization gives \(Q(x+qv)-Q(x)\in2q\mathbb Z_2\) for \(v\in I_2\). If \(y\bar y=h\), this local energy is the integer \(T\), proving necessity and independence of the representative.

Conversely, choose \(z\in I\) with \(a=\langle x,z\rangle\) odd, by primitivity and unimodularity. For \(x_0=x+qtz\),
\[
 Q(x_0)-Q(x)=2q\left(at+(q/2)Q(z)t^2\right).
\]
The polynomial in parentheses permutes the residues modulo eight. The difference at two arguments is their difference times an odd number. Choose \(t\) so that \(Q(x_0)\equiv T\pmod{16q}\).

Set \(h_0=x_0\bar x_0\in O_F\). A basis of \(O_F\) is \(1,c_1,\ldots,c_{d-1}\), where \(c_j=\zeta^j+\zeta^{-j}\). This follows by comparing conjugate coefficients in the power basis of \(R\). Its constant coefficient gives the normalized trace, since each \(c_j\) has trace zero. Retain the nonconstant coefficients of \(h_0\) modulo \(16q\) and set the constant coefficient of \(h\) to \(T\). We can choose the lifts so that
\[
                      |\sigma(h)-T|\le Cq\sqrt d
                    \quad\text{for every real embedding }\sigma.    \tag{3}
\]
Indeed the matrix with entries \(\sigma(c_j)\) has \(d\) rows, \(d-1\) columns and entries bounded by two. Its hereditary discrepancy is \(O(\sqrt d)\) by Spencer's theorem, padding each submatrix to a square matrix. To round the coefficient residues divided by \(16q\), remove one binary digit at a time. Sign the columns with odd numerator to round their coefficients up or down. Their discrepancy contributions carry geometric weights summing to at most one. Scaling back gives (3). A constructive coloring also suffices: rational approximations to each cosine to within \(1/d\) add at most a constant before rescaling, since each fractional coefficient changes by at most one. Choosing \(c\) small enough gives \(T/2\le\sigma(h)\le3T/2\) for all \(\sigma\). We have \(\operatorname{Tr}_{F/\mathbb Q}(h)=dT\), \(\operatorname{Tr}_{K/\mathbb Q}(h)=nT\), and \(h-h_0\in16qO_F\). [Spencer, *Six standard deviations suffice*](https://www.jstor.org/stable/2000258) · [Lovett and Meka, constructive discrepancy minimization](https://arxiv.org/abs/1203.5747)

Write \(O_{F,2}=O_F\otimes\mathbb Z_2\). The nonzero residue of \(x_0\bmod2I_2\) gives \(0\le v_\pi(h_0)\le 2n-2\). Thus \(4/h_0\in O_{F,2}\), and \(h/h_0=1+4qb\) for some \(b\in O_{F,2}\). The equation \(t+(q/2)t^2=2b\) has a solution in \(O_{F,2}\) by Hensel's lemma: modulo the maximal ideal it has a solution and its derivative is a unit. Consequently \(u=1+qt\) satisfies \(u^2=h/h_0\). The desired dyadic lift is \(y=u x_0\).

For (2), \(Q(v)\bmod4\) is well defined on \(I/2I\). Put \(S=\sum_{v\bmod2I}i^{Q(v)}\). On expanding \(|S|^2\), the inner sum at difference \(z\) is \(\sum_v(-1)^{\langle v,z\rangle}\), up to a phase. Unimodularity makes this zero except at \(z=0\), hence \(|S|=2^{n/2}\). Also \(Q(v)\bmod2\) is a nonzero linear form since \(I\) is odd. Fourier inversion modulo four now gives at least \(2^{n-2}-2^{n/2-1}\) classes with \(Q(v)\equiv T\bmod4\).

Discard zero and the characteristic class \(c_I\in I/2I\) determined by \(\langle c_I,v\rangle\equiv Q(v)\bmod2\). For every remaining \(u\), the lifts \(u+2v\bmod4I\) have
\[
 Q(u+2v)\equiv Q(u)+4\langle u+c_I,v\rangle\pmod8.
\]
Exactly \(2^{n-1}\) hit \(T\bmod8\). For each such lift \(w\), its further lifts \(w+4z\bmod qI\) hit \(T\bmod2q\) when
\[
      \langle w,z\rangle+2Q(z)\equiv (T-Q(w))/8\pmod{q/4}.
\]
Some integral basis vector pairs oddly with \(w\). Fix all other coordinates of \(z\). In the remaining variable the left side is an odd-linear, even-quadratic polynomial plus a constant and therefore permutes \(\mathbb Z/(q/4)\). There are exactly \((q/4)^{n-1}\) choices, including when \(q=4\). Multiplying the three counts proves (2).

## A single value at all places

**Proposition.** Suppose \(z\in R_2\setminus2R_2\) and \(h=z\bar z\) at the dyadic place. Then at least \(q^{d}/2^n\) distinct classes in \(I/qI\) admit a dyadic norm lift of this same \(h\). If \(z=w\) is a genuine shortest word of \(I\), all these classes represent \(h=w\bar w\) locally at every place of \(F\). The same all-place assertion holds for \(h=z\bar z\) from any \(z\in R\setminus2R\), including values whose energy is strictly below the first minimum of \(I\).

**Proof.** The unit group of \(R/qR\) has \(q^n/2\) elements. A conjugation-fixed element has an arbitrary constant coefficient, \(d-1\) free paired coefficients, and a coefficient at \(\zeta^d\) killed by two. There are \(2q^d\) such elements, half of which reduce to one in the residue field \(\mathbb F_2\). Hence the image of \(a\mapsto a/\bar a\) on units has order \(q^d/2\). Every image element lifts to an exact norm-one unit of \(R_2\) by lifting \(a\) first. Multiplying \(z\) by these units preserves \(h\). If \(v=v_\pi(z)<n\), a stabilizing unit must be one modulo \(\pi^{sn-v}\). This permits at most \(2^v\le2^{n-1}\) residues modulo \(q\). The orbit therefore has the asserted size, and \(I/qI\simeq I_2/qI_2\).

All odd prime completions of \(x+qI\) equal the full completion of \(I\). For \(h=w\bar w\) use \(w\) there. For \(z\in R\), note that \(I\) is locally a norm-one multiple of \(R\) at every place. At a conjugation-fixed finite prime the valuation of \(I\) is zero. At a split place its two valuations are opposite, and reciprocal local scalars give the isometry. At infinity the source is the full archimedean space. These local witnesses need not agree as a single element of \(I\). [Earlier marked-genus comparison](../../THETA_LOCAL_DATA_GAP.md)

**Application to an empty grade.** There are polynomial-bit canonical unitary ideals of arbitrarily large dyadic degree with squared minimum \(\mu=\Theta(n)\). Take \(T=\mu-1\) and a power of two \(q\) within a constant factor below \(cT/\sqrt n\). Then \(q=\Theta(\sqrt n)\). The first proposition gives at least \(q^{n-1}/3\) labels admitting a positive exact-mean profile and a dyadic norm lift at this empty grade. Independently, write \(T-1=\sum_{j=1}^{4}a_j^2\) by four squares and set \(z=1+\sum_{j=1}^{4}a_j\zeta^j\). Its coefficient norm is exactly \(T\) and its constant coefficient is odd. The second proposition gives at least \(q^d/2^n\) labels passing **all** local places for the single named value \(z\bar z\). No label contains a global word of energy \(T\). At \(T=\mu\), at most \(3^n\) labels can contain an actual shortest word by ordinary ball packing. The construction proves the near-full \(q^{n-1}/3\) count for the dyadic test and the separate \(q^d/2^n\) count for the all-place test. [High-minimum ideal classes](../../IDEAL_CLASS_MINIMUM.md)

Here \(qI=\pi^{sn}I\), only \(O(n)\) ramified digits before the determinant-decoder endpoint \(\lceil n\log_2(\gamma\sqrt\mu)\rceil\) at fixed \(\gamma>1\). These are statements about the physical tests on a fixed input, even with the full marked Gram available. Global class constraints or other uses of its exact entries can distinguish labels. In particular, for a named \(h\) the existing prime-allocation procedure tests global representability. A relabelling argument comparing presentations with identical modular matrices would apply only to algorithms limited to that modular information. [Determinant-radius search](HN_DECODING_INDEX.md) · [Global prescribed-value test](../../CORRELATION_ROUTE.md)
