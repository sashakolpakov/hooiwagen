# Recovering a shared syndrome slope across section menus

A paired source emits two words on the same physical lanes. Split the lanes into $b$ consecutive sections. Each section offers a menu of written layered acyclic graphs. Choosing one graph and one complete path per section emits two global words $u,v$. The choices in different sections are independent. An arm can specify all paths maximizing a written additive objective. Forward and backward optimal distances extract its tight edges. Each edge carries actual paired digits, with position included when evaluating its syndrome in $k^2=\mathbb F_p^2$.

Suppose one product of arms has a common finite slope $s$ such that **every** complete choice of paths in the product satisfies $v(\omega)=s u(\omega)$. Require a witnessing path with $u(\omega)\ne0$. No restriction on physical word rank follows from these assumptions.

For each arm take the syndrome pair $e$ of one of its actual paths. Fix a known baseline pair $e_{j,0}$ for each section. This need not itself be an option. Write $D=e-e_{j,0}$ and $t_s(U,V)=V-sU$. On the winning product suppose its selected offsets have representations

$$
 t_s(D)=\sum_{\nu=1}^{h}z_\nu g_\nu,\qquad z_\nu\in\mathbb Z,\quad |z_\nu|\le K
$$

with common unknown $g_\nu\in k$. Only the selected arms need admit these representations. If all suitable offsets per section lie in translated copies of the same such set, a known suitable baseline from each section gives the displayed bound with $2K$. Also, with zero total baseline and at most $w$ nonzero selected offsets, $w-1$ generators and $K=1$ suffice for $w\ge2$ because their sum vanishes. The slope, generators, coefficients and winning arms need not be supplied.

Let $S$ bound the total written source size and put $M=(\lceil\sqrt h\rceil\max(1,K))^h$ for $h\ge1$, $M=1$ for $h=0$. The list of public-slope paired graphs constructed below includes the witnessing path. Total construction time and representation size are bounded by

$$
 (S+1)^{O(h+1)}(2bM+1)^{O(h+1)}
$$

times a polynomial in the bit height. These graphs retain the native prime check. The public-slope two-lane Cramer and shortest-path procedure at precision one finds a native word through $B$ if the covered foreign path has an affordable integral combination $f=\alpha u+\beta v$ with $v_Q(\beta)\ge0$. Here $Q$ is the specified prime of the lower field below the native prime. The decoder tries at most $S'^2(2\lfloor\sqrt B\rfloor+1)^{2d}+S'(2\lfloor\sqrt B\rfloor+1)^d$ coefficient settings on a graph of size $S'$ for lower-field degree $d$. This pays for all failed graphs as well. The total cost is quasipolynomial for polylogarithmic $h,d$, polynomial $B,K$, and quasipolynomial written sources of polynomial bit height. [Public-slope decoder and local arithmetic](PAIRED_FOREIGN_VIEWS.md)

## A shorter row-basis proof and learned state potentials

The pathwise version applies directly to any written layered pair graph and can learn unknown state potentials. Let $a,b$ be its endpoints and $L$ its maximum path length. For each state $v$ the input supplies an affine form $\phi_v(\tau)$ over $k$ in $m$ unknown controls. On just one witnessing path assume that each edge $e:i\to j$, with paired syndrome $(U_e,V_e)$, satisfies

$$
 V_e-sU_e+\phi_i(\tau)-\phi_j(\tau)=z_e\cdot g,
                   \qquad z_e\in[-K,K]^h\cap\mathbb Z^h .
$$

The same $s,\tau,g$ work throughout the path, and its total satisfies $V=sU$ with $U\ne0$. No restrictions are placed on alternative edges. A fixed pair potential $o_v$ is included by using $\phi_v=t_s(o_v)$, whose coefficient of the unknown $s$ is known. One can likewise let the supplied affine forms depend linearly on $s$.

Guess at most $m+h+1$ edges and one bounded $z_e$ for each. Guess a terminal vector $z_*\in[-LK,LK]^h\cap\mathbb Z^h$. Solve the displayed linear equations in $(s,\tau,g)$ together with

$$
                    \phi_b(\tau)-\phi_a(\tau)+z_*\cdot g=0 .
$$

Ignore inconsistent systems. There is a branch guessing a basis of the coefficient rows of **all** correctly labeled edge equations on the witnessing path, and its actual sum $z_*=\sum_e z_e$. Every solution on this branch satisfies all those equations, since their coefficients are in the span and consistency at the true parameters proves the corresponding relations between the right sides. Telescoping then gives $V=s'U$ for its returned $s'$. Foreignness forces $s'=s$. This permits taking **any one** solution over $k$ on each branch. It also applies if the guessed basis is empty.

At that solution, form a dictionary $z\cdot g$ for $z\in[-K,K]^h$, storing one tuple per value. Delete edges whose computed defect is absent. Compile integer counters for the sum of the retained entries. Accept all totals $w$ satisfying $\phi_b-\phi_a+w\cdot g=0$. Do not demand $w=z_*$, since different dictionary representations can have the same value. This keeps the witnessing path on its correct branch. Every returned path is checked by the real modular relation and can be priced by the physical decoder above. The number of systems and combined graph size are at most

$$
 (S+1)^{O(m+h+1)}(2K+1)^{O(h(m+h+1))}(2LK+1)^{O(h)}
$$

up to polynomial bit factors. The sharper bound requires no relation between $p$ and the coefficient ranges. The same proof works at a split unramified prime to any written precision $H$, taking the coefficient ring $A=\mathbb Z/p^H\mathbb Z$ and using the Hensel lift of the specified root. Equivalently one can work in its isomorphic local quotient by the $H$-th power of the split prime. Require $U$ to be a **unit** in $A$ on the witnessing path and $V=sU$ in $A$. Put $q=m+h+1$. The true coefficient-row module $C\subseteq A^q$ is generated by at most $q$ of its **actual edge rows**. Indeed the Smith decomposition of its inclusion in $A^q$ gives at most $q$ cyclic summands, so $\dim_{\mathbb F_p}C/pC\le q$. Choose a basis of $C/pC$ among images of the source rows and let $C'$ be the submodule generated by the chosen rows. From $C=C'+pC$ iterate $H$ times to get $C=C'$. This argument uses reduction in $C/pC$, which can differ from coordinatewise reduction in $A^q/pA^q$. No computation of the hidden module is required. Guess up to $q$ rows as before and append the single endpoint equation. A true solution guarantees that every $A$-linear dependence among the coefficients is respected by the right sides. Telescoping gives $(s'-s)U=0$; invertibility of $U$ proves $s'=s$ throughout the required precision. Use an ordinary Smith congruence solve and a dictionary over $A$, with polynomial overhead in $H\log p$ and the written data. The public-slope decoder then applies its full local test $H+v_Q(\beta)\ge1$, allowing the prescribed denominator loss in the recovered physical combination.

The original balanced disjoint native join already has a written graph when the coefficient cap is polynomial. Each physical position chooses its bounded integer digit, emitting it in the appropriate view and zero in the other. Small counters store the two actual energy totals. The required slope is $-1$ for opposite nonzero residues. The unknown issue in applying this result there is a small set of state-potential features and bounded projected edge defects on some shortest path. The row-basis theorem acquires the numerical feature coefficients and generators once that condition holds. No all-input bound on the necessary number of features or generators is known.

The fixed-potential section theorem follows with $m=0$ by the boundary construction below. The following alternative projective proof can use fewer slopes on a concrete instance.

## Generating the slopes

At each vertex compute the affine hull in $k^2$ of all attained start-to-vertex pair sums, keeping an actual origin and a basis of differences. Translation along an edge followed by the affine hull of the incoming union is exact. At the sink this finds each arm's path-difference space $W$ in linear time in its written size. Changing one chosen arm's path alone proves $W\subseteq\ker t_s$ for that arm. If any selected $W\ne0$, its direction reads $s$. Try every one-dimensional direction occurring in the input.

Suppose instead that every selected $W$ vanishes, even if the physical ranks of those arms are high. Take integer coefficient rows $z_i$ for the selected offsets in a witnessing representation. Pick a basis of $r\le h$ of those rows and $r$ pivot columns. Cramer's rule on those columns supplies one positive integer $D_0\le M$ and, for each selected pair difference $D_j$, integers $|c_i|\le M$ satisfying

$$
 D_0t_s(D_j)=\sum_{i=1}^r c_i t_s(D_i).
$$

The same integer relation holds for the complete coefficient rows since the chosen rows span all $z_j$ over the rationals. Hadamard's inequality supplies the bound for each minor. Guess the pivot arms and $D_0$. For $r=0$ use $D_0=1$. If $p\le M$, explicitly trying $p$ slopes and tracking one quotient in $k$ per slope already fits the cost bound. Otherwise $D_0$ is invertible in $k$.

If a pair $D_0D_j-\sum_i c_iD_i$ in one of these witnessed relations is nonzero in $k^2$, it directly names the slope. Test every additional written origin and every bounded coefficient vector. Vertical directions can be discarded for finite slopes. If **all** witnessed differences vanish in $k^2$, the same representations hold for the pairs themselves. The total syndrome pair of a witnessing path is

$$
 \sum_j e_{j,0}+D_0^{-1}\sum_i k_iD_i,\qquad |k_i|\le bM.
$$

Try the slopes of these pairs whose first coordinate is nonzero. This is the only point in this case that uses the foreign first view. When $r=0$, either a nonzero individual difference named the slope in the preceding branch, or the baseline sum is the total pair. No matched pair is needed to generate these slope candidates.

## Compiling the compatible choices

For each candidate $s$ discard arms with $W\nsubseteq\ker t_s$. For each pivot tuple and $D_0$ up to the preceding bounds, make a dictionary of values $\sum_i c_i t_s(D_i)$ for $|c_i|\le M$. Keep one coefficient tuple for each value. A remaining arm survives if $D_0 t_s(D_j)$ has a dictionary entry. Carry the integer tuple of cumulative coefficients between sections, and add the chosen arm's entry once. Retain final states satisfying

$$
 \sum_i k_i t_s(D_i)=-D_0 t_s\left(\sum_j e_{j,0}\right).
$$

Every resulting path obeys the announced relation. Any dictionary representative for an attained value works because the end test is modular and the cumulative bounds include $b$ arbitrary representatives. The compiled graph preserves the aligned physical lane labels and path choices. Overlaps between different graphs do not affect the least verified energy. Existence of such a product of arms on arbitrary native inputs remains open.

## When every arm has full syndrome rank

There is a pathwise version for any written layered paired graph with start $a$, sink $b$ and path length at most $L$. Give each state a known potential $o_v\in k^2$. The affine correction on an edge $e:i\to j$ with syndrome pair $y_e$ is $d_e=o_i+y_e-o_j$. The actual syndrome pair of a path is exactly

$$
                    o_b-o_a+\sum_{e\ \text{on the path}} d_e .
$$

It suffices that on **one** foreign witnessing path the numbers $t_s(d_e)$ have bounded integer representations in $h$ common unknown generators as above, where $s$ is that path's true syndrome ratio. There are no conditions on paths differing at one section, and the desired differences can be inliers among arbitrarily many unrelated edges.

To generate $s$, use written edge defects in place of arm differences. Guess the same $r$ pivot edges for the unknown coefficient rows on this path. A nonzero paired Cramer difference of $r+1$ edges reads $s$. In the remaining case list the paired totals with offset $o_b-o_a$ and coordinate bounds $LM$, which includes the true foreign pair. For every named slope and pivot tuple use the modular dictionary on every edge, discard edges outside it, and track its integral counters in the original graph. The final modular test uses $t_s(o_b-o_a)$. This retains the witness, and every accepted path has the claimed relation by telescoping. The previous complexity bound applies with $L$ replacing the number of sections.

For the section theorem, choose interior state potentials as actual local prefix pairs plus the sum of the preceding section baselines, and use the cumulative baseline at each shared boundary. Remove vertices and edges outside complete arm paths. On an arm with $W\subseteq\ker t_s$, all prefixes reaching the same internal state have equal $t_s$ because they can take a common suffix. Its internal edge defects therefore have zero quotient. Its final edge contributes the arm's quotient offset relative to the baseline. This recovers the earlier condition from known potentials. The more general version can apply after all arm-level linear tests fail. Neither version supplies a uniform bound on the rank or coefficient heights of the projected defects along a native minimizing path.

## A blind finite check

At $n=16,p=65537,\omega=2$, the replay constructs a menu from the input and passes only the physical edge labels to the selector. Each of sixteen sections has three arms, each with four distinct physical choices spanning two rational directions. This gives $12^{16}=184884258895036416$ presentations. The first three quotients use $h=K=1$. The baseline has total quotient eight, so the winning path requires cancellation between sections. All first words are foreign since the sum of their local first residues strictly lies between zero and $p$ in the displayed representatives used by the producer. In the first three trials all arm offsets at the correct slope belong to $\{0,\pm g\}$. For two independent raw differences, one of the four directions given by those differences, their sum, or their difference must name the slope. For collinear raw differences the code tries the paired totals instead.

| Source | Slopes tested | Slopes with a priced proposal | Peak states at the winner |
|---|---:|---:|---:|
| A moving syndrome in one arm | 1 | 1 | 34 |
| All arm syndromes points, independent differences | 4 | 1 | 34 |
| All arm syndromes points, collinear differences | 34 | 33 | 34 |
| Every arm has full syndrome rank, edge defects with $h=1,K=2$ | 8 | 1 | 50 |

In the fourth trial every arm has two independent directions already modulo $p$, which the replay checks by a determinant on its actual edges. The selector tries bounded projected ratios on two independent edge defects. All four recover $s=2866$ and $2X^2-X^3$ of energy five. The replay prices the particular integral setting $(-\operatorname{center}_p(s),1)$ at each trial slope. Its baseline word has energy 64 and nonzero syndrome. Independent enumeration certifies native shell counts $0,0,0,0,32$ through five. The correlated sources are constructed and the native input already has a short relation from its small root. The check validates slope acquisition, cancellation and physical energy over the full family. [Reproducible selector and controls](../code/experiments/section_syndrome_slopes.py)

A separate width-two replay runs the general row-basis algorithm with $m=1,h=0$. At layer $i$, state $c\in\{0,1\}$ exposes the single potential feature $7\omega^i c$. The physical digit obtained at the correct slope on a transition from $c$ to $d$ is $2d-c+\epsilon$ with an independent choice $\epsilon\in\{-1,0,1\}$. Both boundary states are zero. The solver receives paired physical edge labels and the potential feature. It tries the one- and two-row bases of the 180 edge equations. Among 10,190 distinct candidate pairs only $(s,\tau)=(2866,18725)$ admits a nonzero output in the tested integral setting, giving $2-X$ of energy five. Fixing $\tau=0$ yields no such output. The width-two source and its noise depend on the special input. This tests the role of a learned potential with foreign alternatives in every layer. [Learned-potential replay](../code/experiments/learned_syndrome_potentials.py)
