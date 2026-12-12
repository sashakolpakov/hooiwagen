# Joint energy moments select a native tower direction

On the native lattice of degree eight with $p=337$ and $\omega=191$, two jointly measured ternary coordinates suffice to select the first occupied rotation class and certify the original squared minimum six. Even applying every one-trit test separately at the same moment degree leaves all five nonzero classes on the winning grade. The two-coordinate search selects its plane using the input and exact certificates at all six grades.

## An integral box containing the shell

Write $x=a(X^2)+Xb(X^2)$ for a coefficient word in $L=\{x:x(\omega)=0\bmod p\}$. Use an integer basis matrix $U$ with columns computed by exact-Gram LLL at $\delta=.99$ on the native input basis, and put $x=Uz$, $G=U^t U$. The shortest basis column gives the squared cap $B=6$. Check $B(G^{-1})_{ii}<4$ for every $i$. Dual Cauchy–Schwarz puts all affordable words in the box $z_i\in\{-1,0,1\}$. Every box record is a genuine original word. Unsigned integer moments below omit its unique zero.

Take $\eta\in\mathbb F_9$ with $\eta^2=\eta+1$, so $\eta^4=-1$. An absolute tower key is the pair $(a(\eta),b(\eta))$. Its four base-field coordinates, in order, are
\[
  t=\big(\mathrm{Tr}(a),\mathrm{Tr}(\eta a),\mathrm{Tr}(b),\mathrm{Tr}(\eta b)\big).
\]
The two traces read any element of $\mathbb F_9$ injectively. The signed rotation $X$ sends the pair to $(\eta b,a)$. Its square multiplies both entries by $\eta$, which has order eight. Thus every nonzero absolute key has orbit length sixteen. There are five nonzero orbits and one zero key. A nonzero physical word at the zero key still has sixteen distinct rotations, all there. Compute these six multiplicity profiles from the field action before testing an energy.

## Pricing the joint readings

For a chosen linear map $A$ from $z\bmod3$ to $s$ trits, a bin $b$, and a positive trial energy $e$, compute the exact moments
\[
   m_j(b,e)=\sum_{\substack{z\ne0,\ Az=b\\ z^tGz\equiv e\bmod3}} (z^tGz)^j .
\]
The following character computation uses $3^s$ mask frequencies and keeps the integral energy. Put $\zeta=\exp(2\pi i/3)$ and $\chi_f(z)=\zeta^{f\cdot z}$. For the signed lift of a ternary digit, $i\sqrt3\,z_i=\chi_{e_i}(z)-\chi_{-e_i}(z)$. Thus the exact group-ring polynomial
\[
      C=-\sum_{i,j}G_{ij}(\chi_{e_i}-\chi_{-e_i})
                                (\chi_{e_j}-\chi_{-e_j})
\]
evaluates to $3z^tGz$. Convolve signed integer coefficients to obtain $c_j(f)$ in $C^j$.

Here $G$ modulo three is nondegenerate of square determinant. The complete sum of $\zeta^{z^tGz}$ is 81 by diagonalization: each diagonal entry contributes $i\sqrt3$ times its quadratic character. The dimension is eight. Completing the square in each of the two nontrivial additive characters of the energy gives
\[
 D_g(f)=\sum_{z^tGz\equiv g}\chi_f(z)
 =3^7\mathbf1_{f=0}+27
 \begin{cases}
  2,&g+f^tG^{-1}f=0\text{ in }\mathbb F_3,\\
  -1,&\text{otherwise}.
 \end{cases}
\]
For each $\lambda\in\mathbb F_3^s$ the shifted sum $\sum_f c_j(f)D_g(f+A^t\lambda)/3^j$ prices its mask character. Invert the Fourier transform over the $s$ trits. Opposite frequencies have equal real values, so the inversion uses the integer factors $2$ and $-1$ and a final divisor $2\cdot3^s$. Subtract the zero record once at $j=0$, $g=0$, $b=0$.

The fixture has 113 nonzero entries of $C$, and the replay uses dense storage on 6,561 Fourier modes. For sparse storage, a power through order $j$ has at most $(1+O(n^2))^j$ written frequencies before merging, each with polynomial-bit coefficients in the written input and $j$. A diagonalization prices the frequency sums without a $3^n$ table, including a linear term or a radical by ordinary ternary elimination. With $n^{O(j)}3^{O(s)}$ polynomial-bit work, the conditional pricing therefore extends to polylogarithmic moment order and pin count on an input presentation with a covering ternary box. A general input has no established guarantee of that box and an effective pair of pins. [Affine-box Gauss pricer](../code/experiments/affine_box_gauss.py)

## Certifying all losing arms and completing the winner

If a proposed orbit occurs on the trial shell, let $c_b$ be the number of its sixteen rotations that fall in bin $b$. For $v_d(y)=(1,y,\ldots,y^d)^t$ it must satisfy, in every bin,
\[
   [m_{i+j}(b,e)]_{0\le i,j\le d}-c_b v_d(e)v_d(e)^t \succeq 0.
\]
Indeed, the unmodified matrix sums the outer products of all compatible records. Remove the $c_b$ required shell records. This test remains valid for a singular moment matrix. Exact rational elimination detects a failure. If all orbits fail, the energy is empty. If a class survives, its occupancy still requires verification.

Enumerate nonzero ternary mask rows normalized to first nonzero coordinate one, take their lexicographic pairs and merge equal row spaces. Each of the 130 possible planes has nine bins. The search order and degree five were fixed for the replay after exploratory comparisons on this fixture. At each trial plane, pool its scalar moment histograms through order ten as follows. For two readings $w$ and a target $b$ in $\mathbb F_3^2$,
\[
 3\mathbf1_{w=b}=\sum_{[c]\in\mathbf P^1(\mathbb F_3)}\mathbf1_{c\cdot w=c\cdot b}-1.
\]
A nonzero displacement is perpendicular to exactly one of the four projective rows. This identity holds with every energy moment weight, so the procedure needs only single-trit prices. It combines the **moment tables before** the matrix test. Applying separate matrix tests and intersecting their decisions uses less of the available data. The replay verifies the pooled result against a direct two-trit price.

Reject the plane for selection if any lower grade remains undecided or the incumbent grade has more than one surviving orbit. The fourth distinct plane is the first to meet both conditions. Caching shared scalar rows takes 13 different scalar histograms across all four trials. Its measured coordinates are
\[
                \mathrm{Tr}(\eta b),\qquad \mathrm{Tr}(\eta a)-\mathrm{Tr}(b).
\]

| Moments used | Surviving profiles at each of grades 1–5 | Surviving profiles at grade 6 |
| --- | --- | --- |
| Both one-trit tests applied separately, degree 5 | 0 | 5 |
| All 40 projectively distinct one-trit tests applied separately, degree 5 | 0 | 5 |
| The two trits measured jointly, degree 5 | 0 | 1 |
| All four trits measured jointly, degree 3 | 0 | 1 |

Choose the lexicographically first full key of the surviving orbit, $(0,1,1,1)$. Every physical word on the shell in that orbit can be rotated to this key. Its four equations in the eight ternary coordinates of $z$ have rank four. Price all 81 solutions in the cube. One gives $(0,0,-1,0,0,0,-2,1)$ with original squared energy six and zero evaluation at $\omega$. This completes the proof from the moment exclusions and one verified affine fiber. LLL already attains six on this input. The calculation additionally certifies all smaller grades and supplies the tower key. An optional independent physical enumeration compared all 2,673 entries of the four-trit moment table, covering 81 tags, three energy residues and eleven orders. [Run the selector with the independent audit](../code/experiments/native_joint_trit_grams.py)
