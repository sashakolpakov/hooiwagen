# The second projective line of a cyclotomic lattice and the affine minimum

Alexander Kolpakov

For a dyadic degree \(n\ge2\), put \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), \(F=K^+\), and \(m=n/2\). Use the coefficient metric on \(R\), so its covolume is one. Write \(\operatorname{av}(a)=\operatorname{Tr}_{F/\mathbb Q}(a)/m\), \(\operatorname{GM}(a)=N_{F/\mathbb Q}(a)^{1/m}\) for totally positive \(a\). A rational positive invariant metric has a Hermitian profile \(h(w)\) with physical squared grade \(q(w)=\operatorname{av}(h(w))\). A field line has height \(g(U)=\operatorname{covol}(U\cap L)^{2/n}\) in its actual metric. In rank two, the next independent minimum after a known least line is the least height of any other line.

There is a complete search in a window above the *second* determinant slope, including flags with arbitrarily large slope ratio. Outside that window, exact next-line computation already recovers arbitrary unary affine CVP. Even with a split orthogonal Gram, the third distinct line recovers ordinary unary SVP. The latter equivalence uses a tie-breaking metric whose size is polynomial in the written input. [Earlier line search relative to the geometric mean of the first two slopes](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md) · [Affine tag and projective bracket bounds](ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md)

## What a two-step flag retains

Take a rank-two marked lattice with a strict two-step canonical filtration. Identify the first line and its quotient with fractional \(R\)-ideals \(I,J\). Since \(J\) is projective, the algebraic sequence splits. In written integral bases one obtains a splitting by solving the integer linear equations for a right inverse of the quotient map commuting with the scalar mark. Completing the square in the resulting Hermitian form gives
\[
          h(p,f)=\rho\,|p+\xi f|^2+\tau\,|f|^2,\qquad
          (p,f)\in I\oplus J ,
\]
with \(\rho,\tau\) totally positive in \(F\) and \(\xi\in K\). Here \(|z|^2=z\bar z\). The graded metrics give \(s_1=\operatorname{GM}(\rho)(NI)^{1/m}\) and \(s_2=\operatorname{GM}(\tau)(NJ)^{1/m}\), respectively. Once the endpoint identifications are fixed, the remaining metric information is precisely \(\xi\bmod C\), \(C=IJ^{-1}\). A different algebraic splitting adds an \(R\)-linear map \(J\to I\), hence an element of \(C\). These constructions use rational linear algebra, integer normal forms and ideal arithmetic on polynomially many written bits. The canonical filtration itself has a quasipolynomial quantum algorithm. [Canonical filtration and unary coordinates](PROJECTIVE_LINES_NEAR_THE_SECOND_SLOPE.md) · [Arithmetic extensions and closest splittings](https://arxiv.org/abs/math/0701343)

Write a nonvertical field line as \(p=tf\) with \(t\in K\). Its projected ideal is \(JD_t\), where \(D_t=\{a\in R:at\in C\}\). Indeed the projected ideal is \(J\cap t^{-1}I\), and multiplication by the invertible \(J^{-1}\) gives \(D_t\). With \(d_t=ND_t\) and \(\delta=\rho/\tau\), its exact height is
\[
       \left(\frac{g(t)}{s_2}\right)^m
         =d_t\,N_{F/\mathbb Q}\bigl(1+\delta|t+\xi|^2\bigr).       \tag{1}
\]
In particular \(g(t)\ge s_2>s_1\), so the vertical line is the unique projective minimizer. Fixing \(I,J,\rho,\tau\) leaves all graded data unchanged as \(\xi\) varies. The full marked exterior-square line is also identical for all these extensions: its ideal is \(IJ\) and its Hermitian multiplier is the determinant \(\rho\tau\). Equality \(g(t)=s_2\) occurs exactly when \(-\xi\in C\). Thus even the two graded lattices together with the metric on their exterior square can have different next heights.

## A complete search just above the second slope

Fix a rational \(\gamma>1\). For \(U\ge s_2\), let \(A=(U/s_2)^m\). If
\[
                  A\ \le\ 1+\frac{m s_1}{\gamma^2 s_2},            \tag{2}
\]
all nonvertical lines through \(U\) can be listed in zero-error expected quantum \(2^{O_\gamma(\log^2(2n))}\operatorname{poly}(\beta)\) time. Here \(\beta\) is the written bit length. One may use the endpoint in (2) directly. An empty list proves that the next height exceeds \(U\). A nonempty complete list gives the exact next height and all attaining lines.

For a candidate denominator ideal \(D\) of norm \(d\le A\), every sought \(t\) lies in \(CD^{-1}\). Expanding the product in (1) shows
\[
      q_\delta(t+\xi)=\operatorname{av}(\delta|t+\xi|^2)
          \le \frac{A/d-1}{m}.
\]
The unary lattice \(CD^{-1}\) has squared determinant scale \((s_1/s_2)d^{-1/m}\). Since \((A/d-1)d^{1/m}\le A-1\) for \(1\le d\le A\), (2) places this entire shifted ball within its determinant scale divided by \(\gamma^2\). Unary semistability identifies this scale with its least ordinary squared determinant scale. Apply the shifted marked list decoder at the rational parameter \(\gamma\) and target \(-\xi\). It returns a rational squared radius at least the guaranteed radius squared and its complete closed-radius list, or an explicit failure. Retry failures, then filter by (1) and the actual denominator \(D_t\). For the endpoint in (2), compare the rational candidate \((g(t)/s_2)^m-1\) with \(m s_1/(\gamma^2s_2)\) by taking \(m\)-th powers. Here \(s_i^m\in\mathbb Q\), and the candidate is nonnegative. [Shifted list decoder, Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Unary semistability and shifted-radius use](../lee-local-density/DIVISIBLE_PURE_GRADES_AND_PLANT_RECOVERY.md)

Every odd prime ideal has norm at least \(2n+1\), since the reduction of \(\zeta_{2n}\) has exact order \(2n\) in its residue field. As \(A\le m+1\), only powers of the unique binary prime \(\pi R=(1-\zeta_{2n})R\) occur. The search has at most \(1+\lfloor\log_2(m+1)\rfloor\) distinct decoder calls, and each successful call returns at most a constant depending only on \(\gamma\). Hence this window contains \(O_\gamma(\log(2n))\) nonvertical lines.

For instance, take \(I=J=R,\rho=1,\tau=T,\xi=1/4\), any integer \(T\ge m\), and \(\gamma=2\). The slope \(t=0\) has height \(T+1/16\) and \((1+1/(16T))^m\le 1+m/(4T)\). In this example the upper bound for \(A\) is at most \(5/4\), so \(D=R\). Every nonzero integral \(t\) satisfies \(q_0(t+1/4)\ge(1-1/4)^2>1/4\), by the coefficient-norm triangle inequality. Thus the algorithm certifies the unique next line even when \(s_2/\sqrt{s_1s_2}=\sqrt T\) is arbitrarily large.

## Time at the unknown next height

There is also a complete search at any cap, measured from the extension in (1). Put \(c_\gamma=\gamma^2s_2/(m s_1)\) and let \(A_*=(g_{\rm next}/s_2)^m\). The unknown next height and every attaining line can be found in zero-error expected quantum time
\[
 2^{O_\gamma\left(\log^2(2n)+\log_2 A_*+
           m\log_2^+\!\big(c_\gamma(A_*-1)\big)\right)}
      \operatorname{poly}(\beta),                                    \tag{4}
\]
where \(\log_2^+ x=\log_2\max(1,x)\).

At a given norm cap \(A\), enumerate the integral ideals \(D\) of norm at most \(A\) in \(\operatorname{poly}(n,A)\) time. Sieve rational primes through \(\lfloor A\rfloor\) and factor the cyclotomic polynomial over their finite fields, where polynomial time in the numerical characteristic suffices. Multiply the prime ideals in a fixed order while the norm permits. There are at most \(N\) ideals of norm \(N\). Indeed, over each odd \(p\) all residue degrees are the same \(f\), and \(p^f\ge2n+1\). For a factor \(p^{fk}\) of \(N\), the number of multisets of \(k\) primes of norm \(p^f\) is at most \((n/f)^k\le p^{fk}\). At two there is only one choice. This bounds the number of visited ideals by \(O(A^2)\). HNF entries have polynomial size in \(n,\beta,\log(2A)\).

For \(D\) of norm \(d\), subdivide \(CD^{-1}\) into the \(2^j\) cosets modulo \(\pi^jCD^{-1}\), taking the least integer \(j\ge0\) with
\[
            2^{j/m}\ \ge\ c_\gamma(A/d-1)d^{1/m}.
\]
Each new difference lattice has its squared determinant scale multiplied by \(2^{j/m}\), so the same shifted complete-list algorithm prices every fiber. The number of fibers per ideal is at most \(2\max(1,c_\gamma(A-1))^m\). This proves a uniform cap cost with the dependence on \(A\) and the last term in (4).

To search without an advised height, test integer budgets \(b=1,2,4,\ldots\), using \(A_b=\min(2^b,1+c_\gamma^{-1}2^{b/m})\). At each budget \(j\le b\) for every enumerated ideal, so one may simply use \(j=b\) in this schedule. For each list compare its rational value in (1) with both bounds defining \(A_b\), using \(c_\gamma^m\in\mathbb Q\). The first nonempty list contains the global minimum and all ties. The first sufficient budget is at most twice \(1+\max(\log_2 A_*,m\log_2^+(c_\gamma(A_*-1)))\). A public finite upper bound \(A_0=N_F(1+\delta|\xi|^2)\) comes from \(t=0\), so all required norm exponents have polynomial written size. This proves (4). When the tag is large, (4) charges the residual target distance. A tiny relative excess above \(s_2\) by itself gives no uniform bound on that charge.

## Exact affine closest-vector thresholds from a nonvertical line

Let \(c+P\) be a rational affine coset of a full rank-\(r\) marked module \(P\) in its field span, \(r\) fixed. Clear the metric so that all grades of the coset are integers. Given an integer cap \(B\ge0\), form
\[
 V=\{(f,w): f\in R,\ w-fc\in P\},\qquad q_V(f,w)=Tq_0(f)+q(w).
\]
Choose a positive integer \(T>4n(B+1)^2\) larger also than the squared grades of an explicit field basis from \(P\). It has polynomial bit length. For a line \(w=fu\) its projected tag ideal is \(D=\{f\in R:f(u-c)\in P\}\). Its squared height is
\[
                     g(u)=(ND)^{1/m}\operatorname{GM}(T+h(u)).
\]
If \(D\ne R\), this exceeds \(T+B\), since \(2^{1/m}-1>1/(2m)\). If \(D=R\), then \(u\in c+P\). For every integer \(0\le b\le B\) there is the exact equivalence
\[
                          g(u)\le T+b \quad\Longleftrightarrow\quad q(u)\le b .
                                                                    \tag{3}
\]
The forward bound follows from \(1+m q(u)/T\le(1+b/T)^m\). With \(m b/T<1/2\), the geometric bound on the binomial tail gives \(T((1+b/T)^m-1)/m\le b+2m b^2/T<b+1\). The reverse bound is AM–GM. Consequently (3) preserves every physical word at every integral threshold, with one field line per word. An attaining line yields \(u\) by dividing its physical coordinate by its nonzero tag.

The explicit vertical basis supplies \(r\) independent lines below \(T\), by Hadamard on the \(n\) rotations of each basis word. All nonvertical lines have height at least \(T\). Hence the \((r+1)\)-st independent line threshold decides the affine closest-vector threshold. In rank two this is the second distinct projective line. The graded flag for a unary source consists of its vertical unary lattice and a quotient \(R\) of squared scale \(T\), both semistable, in strictly increasing order. The missing extension parameter is just \(c\bmod P\) in this presentation.

To recover homogeneous SVP at fixed rank, use the fact that \(\pi^{n/2}P=(1+i)P\), where \(i=\zeta_{2n}^{n/2}\). This ideal scales every squared length by two. Each shortest nonzero word has some valuation depth \(0\le j<n/2\) relative to \(P\), with nonzero image in \(\pi^jP/\pi^{j+1}P\simeq\mathbb F_2^r\). Cover the nonzero residues by the \(r\) affine coordinate hyperplanes obtained by setting one bit to one. Their preimages are affine \(R\)-cosets, and a basis word gives an initial cap \(B\). Formula (3) and integer bisection compute the minimum using polynomially many independent-line decisions. A decision-only oracle also recovers a word. Refine a successful coset one binary coordinate at a time through successive \(\pi\)-layers, retaining a nonempty child by (3). After \(nk\) layers the period is \(2^k\) times the initial period. In its integral basis the coefficients of any affordable translated word are bounded using the inverse rational Gram and the known shift. Taking \(2^k\) larger than twice this bound makes ordinary centered residue reconstruction unique. All intermediate periods and tags have polynomial bit length.

## Split extension, exact values and ties

In the orthogonal tagged lattice \(R\oplus P\) for a unary \(P\), the vertical line has height \(g(P)<T\) and the horizontal line has height \(T\). Every other line has height strictly above \(T\). The **third distinct** line now gives homogeneous unary SVP by (3) with \(c=0\). The second independent line in this same example is the horizontal line. Increasing \(T\) makes the ratio of the third height to \(T\) as close to one as any prescribed binary precision, with that precision added to the written input. The gap used by the positive decoder is measured on the additive scale in (2).

Although (3) preserves ties at integer thresholds, raw heights can distinguish physical ties. For \(n=4\), \(P=2R\), \(c=1+\zeta_8+\zeta_8^2\) and the coefficient metric, all eight signed three-site words are closest, of grade three. Their profiles are \(3\) or \(3\pm2\sqrt2\), so their \(m\)-th powers of raw heights are \((T+3)^2\) or \((T+3)^2-8\). A single arbitrary closest word need not supply the exact raw second height of an unmodified input.

There is an exact two-way reduction on a family constructed from any unary source. First clear one common rational denominator of the original grade and every lag pairing on its affine lattice. Let \(B\) bound the desired minimum on this integral scale and \(J\) denote the isometric scalar mark. Choose integer \(C>2B+1\), put \(K_0=\sum_{j=1}^{m-1} C^{j-1}\), and choose \(A>4(B+1)K_0+1\). Use the invariant form
\[
 q'(w)=Aq(w)+\sum_{j=1}^{m-1}C^{j-1}\langle w,J^jw\rangle_q .
\]
The absolute value of each lag is at most \(q(w)\). Thus \(q'\) is positive, and every affordable old grade is strictly separated from every greater old grade. At a fixed grade, distinct integral lag tuples have distinct sums by base-\(C\) uniqueness. The grade and these \(m-1\) lags determine the entire weighted Hermitian profile: they are its trace pairings with the basis \(1,\zeta^j+\zeta^{-j}\ (1\le j<m)\) of \(F\), up to known factors of two. The new profile is obtained by multiplying by the totally positive element \(A+\sum C^{j-1}(\zeta^j+\zeta^{-j})/2\). All \(q'\)-minimizers thus have the same new profile and attain the same raw height. The empty sum for \(m=1\) requires no tie-break. All powers used have \(O(n\log(2+B))\) bits.

Apply the tag construction to \(q'\) with cap \((A+K_0)B\). For an affine unary input, one exact \(q'\)-closest word computes the exact raw second height of this constructed flag, and any attaining line gives an original closest word. For a homogeneous unary input, one \(q'\)-shortest nonzero word computes the exact raw third height of the constructed orthogonal flag, and an attaining third line gives an original shortest word. The unperturbed threshold construction remains available if all original ties are wanted. These are reductions of exact search or value problems. The complete line search above gives a quasipolynomial algorithm precisely on the stated, input-testable window.
