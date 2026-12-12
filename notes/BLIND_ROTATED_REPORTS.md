# Reading a scalar from contaminated rotated observations

Fix \(Q=p^h\) and a primitive \(2n\)-th root \(\omega\bmod Q\), with \(n\) dyadic and \(p\equiv1\bmod 2n\). We seek a prefix of a scalar \(z\bmod Q\). At position \(j\) the true reading is \(\omega^j z\). A report is any written residue \(c_j\); filling in the reports is part of the cost. Suppose that on suitable positions
\[
    \omega^j z-c_j\in \left\{\sum_{\ell=1}^r g_\ell a_\ell:
                  |a_\ell|\le T,\ a_\ell\in\mathbb Z\right\}\pmod Q .
\]
The modular weights \(g_\ell\) are completely unknown. They can depend on the word. Only **one good report per used position** is needed. Every other possible path score at that position may be arbitrary. This is a partial-observation version of the hidden-number and hidden-lattice questions. The proof uses the prescribed cyclotomic multipliers to recover the target without determining the hidden lattice. [Boneh–Venkatesan](https://crypto.stanford.edu/~dabo/pubs/abstracts/dhmsb.html) · [Hidden lattice problem](https://eprint.iacr.org/2021/1491)

## A rectangle of observations

Work first in one dyadic suborbit of length \(d\mid n\), absorbing its known initial rotation into \(z\). Write \(\eta=\omega^{n/d}\), \(c_{i+d}=-c_i\), and use the corresponding signs on the unknown coefficients. Choose distinct origins \(I\subseteq\{0,\ldots,d-1\}\) and distinct shifts \(U\subseteq\{0,\ldots,d-1\}\). Assume that every position in \(I+U\bmod d\) has a good report. By translating the origins we may suppose \(0\in U\). If a position repeats, use the same chosen report there. Put \(k=|U|=2r\), \(m=|I|=2kr\). Smaller parameters satisfying \(k>r,\ m>kr\) also work with the corresponding pigeonhole bounds.

Seek a nonzero integer vector \((w_i)_{i\in I}\), \(|w_i|\le H\), such that
\[
                 \sum_{i\in I}w_i c_{i+t}
                    =\eta^t\sum_{i\in I}w_i c_i\bmod Q
                         \qquad(t\in U).
\]
Take \(H=2mT+2\) for integer \(T\ge1\). This is a known system of linear congruences. To exclude the zero solution try each coordinate of \(w\) with each strict sign. Fixed-dimensional integer programming costs \(2^{\operatorname{poly}(m+k)}\operatorname{poly}(\log Q,\log(2+T))\), with the input arithmetic included.

On a correct rectangle these tests must succeed. Choose any coefficients \(a_{j\ell}\) witnessing its reports for the common target. An integer vector orthogonal to each of the \(kr\) columns \((a_{i+t,\ell})_{i\in I}\) satisfies the congruences. Such a nonzero short vector exists since \((H+1)^m>(2mTH+1)^{kr}\). This application of the box principle is only an existence proof. The actual algorithm uses the observed \(c_j\) and never constructs the \(a_{j\ell}\).

**Every** short solution of the known congruences works, including one that fails those hidden orthogonality equations. In fact, put
\[
           D(X)=\sum_{i\in I}w_i X^i,\qquad
           B_0=\sum_{i\in I}w_i c_i,\qquad W=zD(\eta)-B_0 .
\]
For every \(t\in U\), \(\eta^t W=\sum_i w_i(\eta^{i+t}z-c_{i+t})\) belongs to the same centered progression with coefficient bound \(T'=mHT\). Therefore there is a nonzero integer vector \((b_t)_{t\in U}\), of sup norm at most \(H'=2kT'+2\), that annihilates all \(r\) coefficient columns of these \(k=2r\) representations. This gives \(W\sum_t b_t\eta^t=0\bmod Q\). The polynomial in this equation is nonzero in \(\mathbb Q(\zeta_{2d})\) because the \(t\) are distinct and below \(d\). For any nonzero such polynomial with \(k\) coefficients of absolute value at most \(H'\), Parseval and AM–GM give absolute norm at most \((\sqrt k H')^d\). The prime power dividing its value at \(\eta\) divides its rational norm, by the resultant identity. It follows that
\[
 zD(\eta)=B_0\bmod p^{h-e_1},\qquad
 e_1=\left\lfloor\log_p\big((\sqrt k H')^d\big)\right\rfloor .
\]
The same norm argument for \(D\) bounds \(v_p(D(\eta))\) through the available precision by \(e_2=\lfloor\log_p((\sqrt m H)^d)\rfloor\). Solve the one scalar congruence by gcd: it is inconsistent or returns a single prefix of depth at least \(h-e_1-e_2\) when this is positive. Dividing by \(D(\eta)\) as a unit would be incorrect. No hidden weight, feasible representative of the nonlinear model, or prime-sized search occurs in this reconstruction.

With all positions of a short orbit available, choose \(d\) dyadic between \(2kr\) and \(4kr\) and any \(I,U\) of the indicated sizes. The digit loss is \(O(r^2)\) on a hard prime \(p\ge2^{n/4}\) with \(T\le p^{O(1)}\). The initial positions themselves can each be supplied by a different sampler. If it gives a good report with probability at least \(\epsilon\) and the trials use independent randomness, then a whole rectangle is good with probability at least \(\epsilon^{mk}\). This statement allows the unobserved good sets to be unknown and imposes no distribution assumption within them.

## Arbitrarily scattered good orientations

Let at least \(\beta n\) sites have such a supplier for one word and the same unknown dictionary. Choose \(d\mid n\) dyadic with \(\beta d\ge2k\) and \(d(\beta/2)^k\ge m\). Some residue class of positions modulo \(n/d\) has at least \(\beta d\) good sites. Take \(k\) distinct shifts uniformly in its cyclic index group of order \(d\). For each origin the chance its whole translate is good is at least \((\beta/2)^k\), by sampling without replacement. Thus some shifts have at least \(m\) good origins. Translate the chosen rectangle to put zero among its shifts. Signed wrap changes only the signs of the coefficient witnesses.

Try all suborbits and all origin and shift sets of the specified sizes, at most \(n^{O(r^2+1)}\) trials. If there are lists of \(L\) candidate reports, try their entries at the at most \(mk\) positions. If they are actual samplers, one may choose a trial uniformly before reading the reports and sample independently there. At sufficiently high precision, one successful trial gives a minimizing word by the original tower decoder. The probability lower bound includes the reciprocal of the number of position trials and the factor \(\epsilon^{mk}\). All false trials have the same time cap. The same word must witness the density and the shared-dictionary condition.

Here \(e_1+e_2=O(d)\) for a hard prime and \(T\le p^{O(1)}\). Choose \(h\) *before* acquiring any report, leaving \(p^{(h-e_1-e_2)/n}>3\sqrt B\) for a native coefficient cap \(B\). Input pricing is quasipolynomial for polylogarithmic \(r,\log(1/\epsilon),\log L\), assuming the chosen dyadic \(d\le n\) exists and the report generators at that precision cost quasipolynomial time. For fixed \(r,\beta>0\) such a \(d\) exists in all sufficiently large degrees. Its dependence on \(r\) at fixed density can be exponential. Whole-language progression recovery uses a smaller suborbit and shorter precision when its stronger hypothesis holds. [Whole-language recovery and physical decoding](ROTATED_DIGIT_WINDOWS.md)

One source of the probability condition is a counted window graph. Suppose the target reading belongs to a translate of a hidden progression and at least \(\epsilon\) of the graph's path probability lies in that same translate. Subtracting any such sampled path score from the target gives a centered progression with bound \(2T\). Rank/unrank or conditional counts produce the physical sample. There is no need to identify which sample was good. This condition can hold when the entire graph language has arbitrarily high rank, and even when its frequent records do not span all the directions needed by the target.

## Rank one needs just three scattered reports

Take any three selected positions in a degree-\(d\) suborbit, with \(v_j=\eta^{i_j}\) at three distinct exponents below \(d\). For a good triple, some common \(g\) and \(a\in[-T,T]^3\cap\mathbb Z^3\) have \(c=zv+g a\bmod p^h\). Seek any nonzero integer \(a'\) in that box with \(\det(v,c,a')=0\bmod p^h\); this is a three-variable linear-congruence search. Output as a fallback the prefix \(z=c_1/v_1\bmod p^{h-e}\), \(e=\lfloor\log_p((2\sqrt3 T^2)^d)\rfloor\), when positive. This covers the cases \(a=0\) or \(v_p(g)\ge h-e\).

Otherwise \(a\) itself certifies existence of \(a'\). From the determinant equation, \(p^{h-v_p(g)}\) divides the norm of \(\det((\zeta^{i_j})_j,a,a')\), where \(\zeta=\zeta_{2d}\). Its three coefficients are \(2\times2\) minors of size at most \(2T^2\). The bound defining \(e\) forces the determinant to be zero in the field. Independence of the three powers forces **all** these minors to vanish; \(a'\) and \(a\) lie on the same rational line. Divide \(a'\) by its coefficient gcd to get a primitive \(a_0\). The integer vector \(a\) is a multiple of \(a_0\). Two rows now eliminate the unknown scalar and give
\[
        (a_{0j}v_i-a_{0i}v_j)z=a_{0j}c_i-a_{0i}c_j\bmod p^h .
\]
Choose a pair with nonzero coefficient polynomial, which exists by the distinct exponents. Its norm is at most \((\sqrt2 T)^d\). This gives a second covering prefix, losing at most \(\lfloor\log_p((\sqrt2 T)^d)\rfloor\) digits on this branch. The three unknown coefficients and the common multiplier need never be identified. For density \(\beta\), any dyadic \(d\mid n\) with \(\beta d\ge3\) suffices to contain one good triple in some suborbit. The position and center trials are fully priced as above.

The missing general step is an input source with the required probability of reports near the **same** target, or a progress bound for failures. The arguments here price precisely what happens after taking the reports, including unrecognized outliers, unknown modular weights, and possible nonunit divisors.
