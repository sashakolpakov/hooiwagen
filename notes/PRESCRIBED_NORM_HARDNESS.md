# Prescribed Hermitian norms and bounded class relations

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(M=K^+\), \(R=\mathbb Z[\zeta_{2n}]\), and \(d=n/2\). Given a totally positive \(h\in O_M\) in the integral power basis of \(K\), consider the decision problem
\[
                         \exists x\in R\qquad x\bar x=h .
\]

**Theorem.** Every NP language has a deterministic polynomial-time many-one reduction to this problem with polynomial classical advice. The ideal is \(R\), with its standard integral unimodular coefficient metric. The real ideal \(hO_M\) is a product of distinct degree-one primes over distinct odd rational primes that split completely in \(K\). The reduction can also supply the prime factorizations and a basis for all integer relations among their chosen prime-ideal classes. For an instance obtained from \(m\) bounded-occurrence clauses, \(n=\Theta(m)\) and \(\log N_{M/\mathbb Q}(h)=O(n^2\log n)\).

A uniform bounded-error quantum algorithm for this decision problem in \(n^{O(\log n)}\operatorname{poly}(\beta)\), with \(\beta\) the written input length, would therefore put every NP language in bounded-error quantum quasipolynomial time with polynomial classical advice. A search algorithm with that running-time guarantee on every representable input gives the same implication by timing it out and checking its output. The construction below uses unconditional number theory. Its nonuniformity is the advice used to select the prime representatives. The consequence for exact SVP is discussed in the last section.

## Encoding the clauses in the actual class group

Positive exact-one-in-three satisfiability is NP-complete. To bound occurrences, replace each original occurrence of a variable by a distinct copy. For consecutive copies \(x_i,x_{i+1}\), add two exact-one clauses \((x_i,a_i,b_i)\) and \((x_{i+1},a_i,b_i)\), using fresh \(a_i,b_i\) for each link. Subtracting their equations forces equality, and either common Boolean value admits an extension. Every clause now has three distinct variables. Each copy participates in its original clause and at most two links, and each auxiliary variable occurs twice. Delete unused variables. For the resulting \(m\) clauses, each variable is described by its nonempty occurrence set \(S\subseteq[m]\), with \(|S|\le3\). At most three variables can have the same \(S\), since they all occur in any one clause indexed by \(S\). [Schaefer, *The complexity of satisfiability problems*](https://doi.org/10.1145/800133.804350)

Write ideal classes additively, let \(j\) be complex conjugation, and put \(\mathcal H=(1-j)\mathrm{Cl}(K)\). The dyadic class numbers of \(K\) and \(M\) are odd. For example, in both the totally real tower starting at \(\mathbb Q\) and the complex tower starting at \(\mathbb Q(i)\), each successive quadratic extension has just one ramified prime and no archimedean ramification. The ambiguous class number formula makes its fixed class number a divisor of the preceding class number. An involution on a nontrivial finite abelian 2-group has an even number of fixed points, so oddness ascends. Extension from \(M\) is injective because its composite with the relative norm squares classes. Its image is the \(j\)-fixed subgroup since \(2c=\operatorname{ext}(N c)\) for a fixed class \(c\), and this group has odd order. Hence \(|\mathcal H|=h_K/h_M\), \(j=-1\) on \(\mathcal H\), and
\[
             \log|\mathcal H|\sim \tfrac12\log(|D_K|/D_M)
                                  \sim\tfrac n4\log n .
\]
Here \(|D_K|=n^n\) and \(D_M=n^{d}/2\). [Chevalley's class number formula](https://www.numdam.org/item/THESE_1934__155__365_0/) · [Louboutin, Corollary 26](https://www.impan.pl/shop/en/publication/transaction/download/product/82761#page=16)

Choose a dyadic \(n=\Theta(m)\) large enough for the following packing. Decompose \(\mathcal H\) into nontrivial cyclic factors of odd orders \(q_i\). On a generator of the \(i\)th factor put the labels \(1,3,\ldots,3^{t_i-1}\) times that generator, where \(t_i=\lfloor\log_3q_i\rfloor\). There are at least \(\tfrac12\log_3|\mathcal H|\) slots, so \(m\) distinct labels \(a_1,\ldots,a_m\) are available. Finitely many small sizes can use a fixed larger degree. If \(|e_\ell|\le2\) are integers and \(\sum_\ell e_\ell a_\ell=0\), every \(e_\ell\) vanishes. In each coordinate the signed ternary sum has magnitude at most \(3^{t_i}-1<q_i\), hence vanishes over the integers. Its least nonzero digit would survive modulo three after division by its power of three.

## Polynomial advice for the primes and positive generators

Set \(g_S=\sum_{\ell\in S}a_\ell\). Reserve three advice slots for each possible \(S\) of size one through three and one dummy slot with \(g_*=\sum_{\ell=1}^m a_\ell\). Each slot of charge \(g\) will have an ideal prime \(P\) of class \(g/2\) in \(\mathcal H\). Distinct slots use distinct rational primes. There are \(O(m^3)\) slots in total.

To control their bit sizes, take an odd rational prime \(\ell=O(m^3+1)\) large enough to assign every slot a different residue in \((\mathbb Z/\ell)^\times\setminus\{2\}\). Let \(H_K\) be the Hilbert class field and \(L=H_K K(\zeta_\ell)\). The extension \(K(\zeta_\ell)/K\) has degree \(\ell-1\) and is totally ramified above \(\ell\), since \(K/\mathbb Q\) is unramified there. Thus its intersection with \(H_K\) is \(K\). The abelian Galois group of \(L/K\) is the product of the class group and \((\mathbb Z/\ell)^\times\). Each character has conductor norm at most \(\ell^n\), by unramifiedness of the first factor and tameness of the second. Apply the unconditional least-prime theorem of Thorner and Zaman with the full abelian subgroup. For each prescribed class and residue it gives a prime \(P\) whose norm \(p\) is a rational prime and
\[
 p\ll |D_K|^{694}(\ell^n)^{521}
       + |D_K|^{232}(\ell^n)^{367} n^{290n}.
\]
The cyclotomic component of Frobenius gives the assigned \(p\bmod\ell\). Consequently the \(p\)'s are distinct and odd. Since \(K/\mathbb Q\) is Galois and unramified at \(p\), the degree-one condition forces complete splitting. In particular \(\log p=O(n\log(nm))\). [Thorner and Zaman, equation (1-3) and Theorem 1.1](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf#page=3)

The contraction \(\mathfrak p=P\cap O_M\) extends to \(P\bar P\), of class \(g/2-g/2=0\). Injectivity of extension from \(M\) makes \(\mathfrak p\) principal. It admits a totally positive generator. Indeed, for \(d\ge2\) the minimal polynomial of \(\theta=\zeta+\zeta^{-1}\) is obtained from \(T_1(Y)=Y\), \(T_{2s}=T_s^2-2\), so \(N_M(1+\theta)=T_d(-1)=-1\). The signature of this unit has odd Hamming weight. Its conjugates under the cyclic Galois group of \(M/\mathbb Q\) span every signature, since an odd-weight polynomial is a unit in \(\mathbb F_2[Y]/((Y+1)^d)\). Dirichlet's unit theorem gives exactly \(2^d\) real unit square classes. In particular every totally positive unit of \(M\) is a square in \(O_M^\times\).

Choose a positive generator of \(\mathfrak p\) and balance its embeddings using squares of real circular units. The logarithms of \(\zeta^{(1-a)/2}(1-\zeta^a)/(1-\zeta)\) for odd \(a\) span the mean-zero real hyperplane by the prime-power circular-unit theorem. Each log entry has magnitude \(O(\log n)\), as follows from the sine formula for the ratio. Take \(d-1\) linearly independent doubled log columns, express the generator's centered logs in their basis and round each coordinate to the nearest integer. Dividing by the corresponding squared units preserves positivity and gives a generator \(h_P\) satisfying
\[
             \big|\log\tau(h_P)-(\log p)/d\big|=O(n\log n)
                         \qquad\text{for all real embeddings }\tau.
\]
The inverse power-basis Fourier transform bounds every integral coefficient by the largest absolute conjugate. Thus all \(O(m^3)\) elements \(h_P\) require polynomially many advice bits. This argument bounds the written elements directly, regardless of the size of the first generator. [Sinnott, *On the Stickelberger ideal and the circular units of a cyclotomic field*](https://annals.math.princeton.edu/1978/108-1/p05)

## The exact allocation and its size

Give each variable \(v\) its own slot of type \(S_v\). Multiply those positive generators and the dummy generator to obtain \(h=h_*\prod_v h_v\) in polynomial time. The formula uses at most \(3m\) variable slots, hence \(\log N_M(h)=\sum\log p=O(mn\log(nm))\). For a standard advice string indexed by input length, store the tables for every possible transformed clause count up to the linear bound for that length. Their total size remains polynomial.

Any solution ideal \((x)\) chooses exactly one of \(P_i,\bar P_i\) at each used slot \(i\), including the dummy. Conversely such an allocation \(J\) satisfies \(J\bar J=(h)\). If \(J=(x_0)\), the unit \(h/(x_0\bar x_0)\) is totally positive and therefore is the square of a real unit. Multiplying \(x_0\) by this unit square root realizes \(h\). Write \(\epsilon_i=+1\) for the choice \(P_i\) and \(-1\) for \(\bar P_i\). Principality is exactly
\[
       \sum_v\epsilon_v g_{S_v}+\epsilon_*g_*=0\quad\text{in }\mathcal H.
\]
The coefficient of each \(a_\ell\) is \(\epsilon_*+\sum_{v\in\ell}\epsilon_v\). It is even and lies between \(-4\) and \(4\). Halve every coefficient, using oddness of the group, and apply the signed ternary packing. Every clause coefficient must vanish. Simultaneously negating all signs sets \(\epsilon_*=+1\), after which exactly one sign in each clause is \(+1\). These choices are precisely the satisfying assignments. This proves both directions.

Even the complete support data can be included in the reduced input. For each used \(P\), advise its residue root \(r\bmod p\), so \(P=(p,\zeta-r)\), together with its coordinates in the stated cyclic decomposition. The bit length of the presentation is polynomial since \(\log|\mathcal H|=O(n\log n)\). From the coordinate matrix \(C\) with columns \([P_i]\), standard integer normal forms give
\[
       \Lambda=\{z\in\mathbb Z^{\#\mathrm{slots}}:
                        Cz\in\operatorname{diag}(q_i)\mathbb Z^{\#\mathrm{factors}}\}.
\]
Here only the used slots are included. The conjugate classes are their negatives, so this also specifies all relations for the doubled prime list. The remaining decision is whether \(\Lambda\) contains a sign vector. Its rank always equals its ambient rank. [Class-based allocation algorithms](ALLOCATION_BRANCH_WIDTH.md)

Every satisfying assignment of the **bounded-occurrence formula** gives two distinct principal allocations via the dummy sign. Each principal allocation has exactly \(2n\) norm-prescribed generators, since the ratio of two is a unit all of whose conjugates have absolute value one, hence a root of unity. The exact number of words is \(4n\) times the number of satisfying assignments. For \(m\) disjoint clauses this is \(4n\,3^m\). Explicitly listing all words therefore takes exponential output even on this family of polynomial-bit inputs. The decision problem itself has polynomial certificates. If \(x=\sum b_j\zeta^j\) is a witness, then \(\sum b_j^2=\operatorname{Tr}_{M/\mathbb Q}(h)/d\), which is the written constant coefficient of \(h\). Checking \(x\bar x=h\) uses integer arithmetic.

## A degree-32 instance

One clause has three positive literals and the dummy slot. In \(\mathbb Q(\zeta_{64})\) take four primes of the same order-17 class. The following PARI/GP calculation checks their class equalities using actual generators, verifies the positive real value and its prime factorization, and tests all sixteen allocations. It recovers six principal ideals and 384 distinct words with squared coefficient length 4809 and \(N_M(h)=12850279873\). The order of the reference class at \(193\) also has an independent certificate. [Exact order-17 certificate](WITTPIC_ALLOCATION.md)

~~~gp
default(parisizemax,512M);
B=bnfinit(y^32+1,1); z=Mod(y,B.pol);
slots=[[193,39],[257,95],[449,95],[577,123]];
v=[4809,-4620,4598,-4547,4306,-4156,3886,-3657,3340,-2903,2697,-2194,1745,-1443,886,-464];
h=v[1]+sum(k=1,15,v[k+1]*(z^k+z^(-k)));
star(a)=subst(lift(a),y,1/z);
P(p,r)=idealadd(B,p,y-r);
gen(A)={my(g=nfbasistoalg(B,bnfisprincipal(B,A,1)[2]));if(idealhnf(B,g)!=A,error("generator"));g;};
run()={
  my(pos=vector(4,i,P(slots[i][1],slots[i][2])),neg=vector(4,i,P(slots[i][1],lift(Mod(slots[i][2],slots[i][1])^-1))));
  my(ref=P(193,94),H=matid(32),words=[],total=0,X0=prod(i=1,4,slots[i][1]));
  gen(idealpow(B,ref,17));
  for(i=1,4,gen(idealdiv(B,pos[i],ref));H=idealmul(B,H,idealmul(B,pos[i],neg[i])));
  if(h!=star(h)||polsturm(minpoly(h),[-oo,0])!=0||idealhnf(B,h)!=H||nfeltnorm(B,h)!=X0^2,error("value"));
  for(mask=0,15,
    my(A=matid(32));for(i=1,4,A=idealmul(B,A,if(bittest(mask,i-1),pos[i],neg[i])));
    my(c=bnfisprincipal(B,A,0));if((c==0*c)!=(hammingweight(mask)==2),error("class"));
    if(c==0*c,my(b=gen(A),roots=nfroots(B,x^2-h/(b*star(b))),w=b*roots[1]);
      if(#roots!=2||w*star(w)!=h||idealhnf(B,w)!=A,error("word"));
      words=setunion(words,Set(vector(64,k,lift(w*z^(k-1)))));total++));
  if(total!=6||#words!=384,error("count"));print([total,#words,polcoef(lift(h),0),X0]);
};
run();
~~~

## What follows at a shortest-vector cap

For the displayed coefficient metric, the shortest squared length of \(R\) is one and the \(2n\) shortest words are its roots of unity. Their unique Hermitian value is \(1\). In the reduction \(N_M(h)>1\), so the represented targets are all above that minimum. The bound on \(\log N_M(h)\) also leaves open prescribed-norm decision under the smaller promise \(O(n\log n)\).

One can enforce strict domination by the word \(1\) simultaneously for **every** positive invariant metric on \(R\). Compute \(U=1+n\max_j|h_j|\) from the written coefficients of \(h\). Every embedding is at most \(U\) and the positive integer norm gives \(\min_\tau\tau(h)\ge U^{-(d-1)}\). Take a polynomial-size exponent \(k\) with \(4^k>U^{d-1}\), and prescribe \(h'=4^kh\). At the unique dyadic prime \(\mathfrak q\), conjugation fixes \(\mathfrak q\) and \(v_{\mathfrak q}(h)=0\), so a solution of \(x\bar x=h'\) has \(v_{\mathfrak q}(x)=k v_{\mathfrak q}(2)\). Thus \(x/2^k\in R\) solves the original equation, and multiplication by \(2^k\) gives the converse. This preserves the squarefree odd part and adds the forced dyadic factor. Since \(\tau(h')>1\) everywhere, every such \(x\) satisfies \(q_\alpha(x)>q_\alpha(1)\) for every positive invariant metric \(q_\alpha(x)=d^{-1}\operatorname{Tr}_{M/\mathbb Q}(\alpha x\bar x)\) with positive embedding weights. A reduction for shortest norms would need a means of forcing the prescribed shell to compete with shorter words. [Small-index algorithms for the shortest shell](SMALL_INDEX_IDEAL_SVP.md)
