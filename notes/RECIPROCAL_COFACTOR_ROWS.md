# Learning polynomial weights on a folded shell

On a native score slice use a vector of binary features $\phi(x)$, including the leading one and the digit bits. Let $r$ be its length. An isolated native word $f$ contributes $Z=\phi(f)$. A centered integer lift and carry give a residual $d_x=V(x)-pj$, with $|d_x|\le H$ and $\log(2+H)$ polynomial in the input size. The [integer lifts](ISOLATED_SHELL_READOUT.md) and the [mixed reflection equations](RECIPROCAL_FEATURE_SELECTION.md) provide all underlying digit transfers.

## Acquiring rows with unknown exceptions

First fix a single target $d_x=0$ and let $Z_0$ be the feature XOR at that target. In a binary field $K$ choose $\alpha$ of multiplicative order greater than $2H$. Write

$$
 z_y=\alpha^y+\alpha^{-y},\qquad
 v_y=\bigoplus_{|d_x|=y}\phi(x).
$$

The $z_y$ are distinct for $0\le y\le H$, with $z_0=0$. Indeed $u+u^{-1}=v+v^{-1}$ implies $u=v$ or $u=v^{-1}$. Seek **all** vector polynomials $P\in K[T]^r$ of degree at most $k$ for which $P(z_y)\cdot v_y=0$ for every $y>0$. Every such polynomial gives the equation

$$
               P(0)\cdot Z_0=\sum_x P(z_{|d_x|})\cdot\phi(x).
$$

The right side is an ordinary sum in characteristic two. Expand field equations in a binary basis and apply binary elimination. At an isolated target, verify candidate words in the original congruence, energy and score.

No masks or exception lists have to be supplied. If an unknown binary mask $a$ hits at most $k$ nonzero keys, then the polynomial $a\prod_{y:\,a\cdot v_y=1}(1-T/z_y)$ belongs to the system and has constant coefficient $a$. Hence one solve acquires the equations from every such mask, even if their union involves many keys and their fraction of the mask cube is small.

For the actual linear solve, form rows from evaluations at independent nonzero field points $\beta$ of the Laurent polynomial

$$
 \sum_x\big(\beta^{d_x}+\beta^{-d_x}\big)\,P(z_{|d_x|})\cdot\phi(x).
$$

Each column is computable before learning $P$. Expanding $(\alpha^{d_x}+\alpha^{-d_x})^\ell$ for $\ell\le k$ reduces it to ordinary transfers at shifted points $\beta^{\pm1}\alpha^i$, $|i|\le k$. Setting the weight of the two $\beta$ terms aside gives the required augmentation using the points $\alpha^i$. Multiplication by $X^H$ turns a false Laurent identity into a polynomial of degree at most $2H$. For $c$ unknown field coefficients, the probability of acquiring any false relation after $s$ independent evaluations is at most

$$
                |K|^c\left(\frac{2H}{|K|-1}\right)^s .
$$

For example, a field with $|K|-1\ge(2H+2)^2$ gives a polynomial evaluation budget in $c$, the field degree and the confidence bits. Increase the field or use the order test or random-order bound in the integer-lift construction for $\alpha$. The verification concerns the complete fitted relation space, including relations chosen after seeing the data.

There is an exact alternative when the ordinary slice population $A$ is affordable. For $1\le j\le A$ impose $\sum_x z_{|d_x|}^j P(z_{|d_x|})\cdot\phi(x)=0$. There are at most $A$ distinct nonzero keys. The positive-power Vandermonde matrix on those keys has full column rank. The fields and powers for this version are charged through $A$.

For a single target there is a useful stopping test. Let $R_k$ be the rank over $K$ of the constraints before binary expansion, and set $R_{-1}=0$. The constant terms of the solutions have field codimension exactly $R_k-R_{k-1}$. In fact, a solution of degree at most $k$ with constant term zero is $TQ$, where $Q$ is a solution of degree at most $k-1$, since all tested nodes are nonzero. Subtract the two nullities. Consequently equality of consecutive ranks gives every coordinate. Binary expansion can determine the word earlier.

## Combining scales without selecting a carry

For each tried lift and center $g$ let $d_{gx}=V_g(x)-pj_g$ and $|d_{gx}|\le H_g$. Keep $\alpha$ of order greater than twice the largest radius. Set

$$
 N_g(T)=\prod_{0\le i\le H_g/p}(T-z_{pi}),\qquad
 P_g(T)=c_g+N_g(T)Q_g(T)
$$

componentwise, with $c_g\in K^r$ and $\deg Q_g<k$. These polynomials equal $c_g$ at every native distance. Fit tuples for which the **combined** Laurent defect has support only at multiples of $p$. To carry out the same random-point linear solve, add the unknown coefficients of the known columns $X^{pi}+X^{-pi}$ for the possible positive native distances. There are $O(B)$ of these at centered native lifts through a polynomial energy bound $B$. Since foreign coefficients cancel, summing the weighted contributions gives

$$
    \left(\sum_g c_g\right)\cdot Z
         =\sum_g\sum_x P_g(z_{|d_{gx}|})\cdot\phi(x),
    \qquad Z=\bigoplus_{s(x)=0}\phi(x).
$$

These are equations on the same native word at a globally isolated score, regardless of the winning carry. A mask with at most $k$ exceptional nonnative keys at one gauge is again acquired: interpolate $Q$ at those distinct nodes so that $1+N_g Q$ vanishes on them. The degree and number of shifted evaluations are polynomial in $B+k$. Polynomially many or quasipolynomially many tried gauges cost the size of the actual joint linear system.

## Frobenius weights

Over $K=\mathbb F_{2^m}$ also try weights $P(T)=c+\sum_{\ell=0}^{h-1} c_\ell T^{2^\ell}$ componentwise, $h\le m$. Each Frobenius power of $z_{|d|}$ is just $\alpha^{2^\ell d}+\alpha^{-2^\ell d}$. A random-point column uses a constant number of shifted transfers, even for an exponentially large power. Exponents have polynomial written length. The root bound in $\beta$ still uses degree $2H$ because these weights are coefficients in $K$.

At $h=m$ these polynomials include all binary affine maps $K\to K$. The linearized part is injectively parametrized: a nonzero polynomial of degree at most $2^{m-1}$ cannot vanish on the entire field. There are $2^{m^2}$ choices, the number of binary linear endomorphisms. In the mixed global version one may enforce the linear condition $P_g(z_{pi})=c_g$ at every native node directly.

This includes masks with more than $k$ exceptional keys. For example, suppose the exceptional field points for a mask $a$ lie in a binary affine hyperplane on which a binary functional $\ell$ takes value one, while $\ell$ vanishes on the native points. The vector weight $(1+\ell(T))a$ acquires that equation whatever the number of exceptions in the hyperplane. The linear solve selects all such weights without guessing $a$ or $\ell$. Neither this separation condition nor a small remaining dimension has been proved on every native minimum slice.

## Which binary directions survive several gauges?

Fix $G$ gauge and carry choices from the preceding joint construction. Let $E$ consist of the distinct nonnative distances $y$ for which at least one gauge has a nonzero feature XOR $v_{gy}\in\mathbb F_2^r$. Use zero for an absent row and concatenate the gauge rows as $b_y=(v_{1y},\ldots,v_{Gy})$. For $T\subseteq E$ write $b(T)$ and $v_g(T)$ for the corresponding row families. All their ranks below are binary. The algorithm learns the surviving directions without listing $E$.

Choose $h$ independent weights $w_{g\ell}=N_gQ_{g\ell}$ for each gauge. Set $d=(h+1)Gr$ and draw each $Q_{g\ell}$ uniformly from the polynomials of degree less than $d$ over $K$. With $h$ such weights in addition to the constant, define

$$
 f_h(T)=|E\setminus T|+\operatorname{rank}b(T)
                 +h\sum_{g=1}^G\operatorname{rank}v_g(T).
$$

The rank functions are submodular, so the minimizers of $f_h$ are closed under union. Let $T_{\max}$ be their largest member. With the field and confidence budget below, the binary directions left by the learned equations are exactly

$$
 \big\{e\in\mathbb F_2^r:(e,\ldots,e)\in
                  \operatorname{span}_{\mathbb F_2} b(T_{\max})\big\}.
$$

To see why the diagonal occurs, let $B_0$ have rows $b_y$, and let $W$ have blocks with rows $w_{g\ell}(z_y)v_{gy}$. After eliminating the native-distance templates, the attainable constant coefficients are $\mathcal C=\{c:B_0c\in\operatorname{im}W\}$ over $K$. Linear duality gives $\mathcal C^\perp=B_0^\mathsf T\ker W^\mathsf T$. Each $c=(c_g)_g$ produces the source coefficient $\sum_g c_g$ on the same native feature vector. Consequently a binary difference $e$ survives exactly when $((e,\ldots,e),0)$ lies in the row space of $[B_0\mid W]$ over $K$.

First treat the weights at different keys and in different blocks as independent indeterminates. A row set of $[B_0\mid W]$ is independent precisely when it can be partitioned among one independent set of $b$-rows and $h$ independent sets of $v_g$-rows per gauge. Indeed, expand a square minor by its column blocks. Each row assignment produces a distinct monomial in the weights, with coefficient the product of the corresponding minors. The rows assigned to the constant block are determined by the others. Conversely, for an independent partition choose a nonzero minor in each block. The resulting joint minor contains that monomial with nonzero coefficient. The matroid union rank is therefore $\rho=\min_{T\subseteq E} f_h(T)$. This rank formula follows from the matroid partition theorem by adding a uniform matroid to receive the uncovered elements. [Edmonds and Fulkerson, Theorem 1c](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn3p147_A1b.pdf)

Append the row $((e,\ldots,e),0)$, which can participate only in the constant block. In the union formula, subsets omitting this extra element have minimum cost $\rho+1$. Subsets containing it have cost

$$
 f_h(T)+\mathbf 1\big[(e,\ldots,e)\notin
                       \operatorname{span}_{\mathbb F_2} b(T)\big].
$$

Thus the augmented rank stays $\rho$ exactly when some minimizing $T$ spans the diagonal vector, equivalently when $T_{\max}$ does. The ranks of the constant binary rows and their augmented rows are unchanged by field extension.

The specialization pays only for the chosen gauges. Any certifying minor uses at most $d$ original keys. At those distinct nodes the values of each $Q_{g\ell}$ are independent uniform elements by Vandermonde interpolation. Each $N_g(z_y)$ is nonzero on foreign keys. A fixed nonzero minor of total degree at most $d$ therefore vanishes with probability at most $d/|K|$. One minor for the original matrix and one for each of the $2^r$ augmented matrices suffice. Choose $|K|>(1+2^r)d/\delta$ as well as the earlier bounds for distinct nodes and Laurent identity testing. The rank error is at most $\delta$. The identity tests have a separate confidence budget. The algorithm actually fits $d$ field coefficients plus the native templates. Each weight has degree at most $d-1+\max_g\deg N_g$, with $\deg N_g=O(B+1)$ for centered native lifts. Field arithmetic, shifted digit transfers, and elimination are polynomial in $G,h,r,B$, the score range, $n$, $\log(2+H)$ and the confidence bit count, where $H=\max_g H_g$. Fitting the whole ordinary family $c_g+N_g Q_g$ with $\deg Q_g<d$ includes every sampled weight and leaves a binary subspace contained in the one displayed above.

For one gauge the largest surviving subspace is the largest binary flat $S$ maximizing $\#\{y:v_y\in S\}-(h+1)\dim S$. For a single zero target one can use $N(T)=T$, giving ordinary degree at most $(h+1)r$. A low-dimensional surviving space yields a short list of encodings to verify at an isolated score. A rank stall certifies a property of the foreign rows. Producing a native minimum still requires a tried family that makes the surviving dimension affordable on a winning slice.

## Replay

The [cofactor replay](../code/experiments/reciprocal_cofactor_rows.py) evaluates the input transfers on two designated slices. On $n=8,p=337,\omega=191$, energy six, score $-7$, carry one, the ordinary slice has 93 words. For degrees $0,1,2,3,4,5$ the binary digit-equation ranks were respectively $6,7,9,10,23,24$ out of 24. At degree four both remaining assignments were checked; only $(0,-1,0,0,0,-2,1,0)$ passed. Degree five gave it uniquely. The four Frobenius powers $1,2,4,8$ also determined all 24 bits. At $n=4,p=73$, one nonconstant power raised the rank from 12 to all 16 bits.

The deterministic calculation charged the population and used a 65,535-entry finite-field arithmetic table. A separate degree-four run used 408 reproducible evaluation points with a budget independent of the population, and matched the exact relation space. Independent integer binning after the reconstruction checked the full field row spaces at all reported degrees. General bit complexity uses polynomial-basis field arithmetic. These slice results do not supply a uniform bound on the degree or on the number of unresolved bits.
