# Positive systems, powers and aggregate Markov counts

Private conditional corollaries of the proposed [weighted multinomial sum theorem](Weighted.md). For specified visits or products of powers the [fixed-support exponential theorem](Theorem.md) gives an explicit bound on the number of candidates. The identities reducing derivatives to such sums are classical. No runtime comparison is implied.

## Claim

Fix a finite polynomial system with nonnegative rational weights
\[
 Y_i=F_i(x,Y)=\sum_{j\in J_i} w_j x^{a_j}Y^{b_j}.
\]
The sets of slots, exponents and dimensions are fixed. Interpret each coefficient as the sum over finite derivation trees, with ordered child positions. Allow arbitrary nonnegative binary multi-indices \(\alpha,\beta,\gamma\) and integer precision \(p\ge1\). The target is
\[
         \alpha!\,[x^\alpha]\partial_w^\beta Y^\gamma.
\]
Differentiate finite trees first. For a proper system, every slot satisfying \(|a_j|\ge1\) or \(|b_j|\ge2\), this is an ordinary mixed derivative at zero. For general systems the convention is essential when convergence fails.

Conditional on the stated dependency, one can detect zero and \(+\infty\) exactly, and compute every positive finite answer to relative error \(2^{-p}\) as a mantissa with binary exponent in deterministic time polynomial in the input length and \(p\). This includes every first parameter derivative by incrementing \(\beta\). The polynomial depends on the fixed system. In §1 even the exponents \(a_j,b_j\) can be binary inputs at fixed numbers of types, slots and variables. The reduction in §2 keeps the \(b_j\) fixed.

## 1. Finite counts

First take a proper system. Write \(c_j\) for the full count of slot \(j\), \(k=c-\beta\ge0\), \(m_i=\sum_{j\in J_i}c_j\) and \(K_{ih}=\sum_{j\in J_i} c_j b_{jh}\). The balances are
\[
       \sum_j a_j c_j=\alpha,\qquad m_h=\gamma_h+\sum_i K_{ih}.
\]
Thus \(\sum_j(2|a_j|+|b_j|-1)c_j=2|\alpha|-|\gamma|\) bounds the total count by \(2|\alpha|\). Split by which slots have positive full counts. Keep only active types \(m_i>0\) in the matrix below. The balances exclude any missing root or child type. Treat an empty forest by the constant-one convention.

On each support the contribution before multiplying by \(\alpha!\) is
\[
 \sum_{k}\det(\mathrm{diag}(m)-K)
              \prod_i(m_i-1)!\prod_j w_j^{k_j}/k_j!.        \tag{1}
\]
For a derivation, insert one formal marker per parent type in its equation and apply [Lagrange–Good inversion](https://doi.org/10.1365/s13291-022-00256-6), Theorem 9.8, at marker degrees \(m\). In each selected row of the inversion determinant, \(y_h\partial_{y_h}F_i/F_i\) times \(F_i^{m_i}\) acts as \((y_h\partial_{y_h}/m_i)F_i^{m_i}\). On a fixed slot profile this multiplies by \(K_{ih}/m_i\). Clear the row denominators against the multinomial factorials, then differentiate the slot powers to obtain (1). If a row lacks a constant term, first add a formal nonzero constant and specialize it away in the resulting polynomial identity. [Bernardi and Morales, Proposition 12 and Theorem 16](https://arxiv.org/pdf/1206.0598#page=11) give closely related profile and tree formulas.

Column \(h\) equals \(\gamma_h e_h+\sum_{i\ne h}K_{ih}(e_h-e_i)\). Multilinearity selects a root or an arrow \(h\to i\) at each vertex. A cycle gives dependent columns, while a forest gives determinant one after factoring out its weights and ordering vertices along the arrows. Thus the determinant is a fixed-degree nonnegative-coefficient polynomial on the balance space and is positive or zero throughout each support. This is what permits exact zero detection even for disconnected profiles.

Drop any term with \(w_j=0,k_j>0\), retaining \(k_j=0\) even when \(\beta_j>0\). Each surviving sum has linear integer constraints, a nonnegative polynomial factor and factorial totals \(m_i=\sum_{j\in J_i}k_j+\sum_{j\in J_i}\beta_j\). Expand the forest polynomial by monomials. Apply the weighted multinomial theorem with one constant cell \(\sum_{j\in J_i}\beta_j\) per row, restoring its factorial outside the sum and including a factor \(1/m_i\) on every active row. Positive pieces add without cancellation. The same proof applies whenever a polynomial-bit bound on all feasible full counts is supplied.

## 2. Removing unmarked subtrees and unary chains

This step extends the claim to arbitrary fixed nonnegative polynomial systems, including silent cycles. First replace each weight by \(w_j+h_j\) and include \(h\) in the marked variables, extracting \([x^\alpha h^\beta]\) and multiplying by \(\alpha!\beta!\). Shared weights or fixed nonnegative polynomial parameterizations work by the same expansion. In this section \(x\) denotes all marks and \(n\) their requested multi-index.

Use nonnegative extended reals, with \(0\cdot\infty=0\). Let \(u\) be the least solution of \(u=F(0,u)\). Let \(J\) be the formal linear coefficient matrix in \(F(0,u+Z)\) and \(T\) the least solution of \(T=I+JT\). Iteration from zero gives these least solutions by monotone convergence, so \(u\) sums unmarked finite trees and \(T=\sum_{r\ge0}J^r\). Let \(R(x,Z)\) retain precisely the monomials of \(F(x,u+Z)\) of positive mark degree or of \(Z\)-degree at least two. All operations are subtraction-free.

Every finite tree with at least one mark has a unique decomposition. Replace maximal unmarked subtrees by \(u\), then contract each initial chain of vertices with no local mark and just one marked child. Each chain gives \(T\), including the empty chain. The first remaining vertex contributes \(R\), and its surviving children decompose recursively. Nonnegative summation justifies regrouping even for divergent masses. Hence the positive-degree part is the proper system \(Z=TR(x,Z)\). To form \((u+Z)^\gamma\), add fresh root types \(U_i=u_i+Z_i\) with output \(U^\gamma\). Exactly \(|\gamma|\) wrapper slots and at most \(2|n|\) proper slots occur. Formula (1) therefore applies. To use infinite weights, first test integer feasibility and determinant positivity on each support after removing zero slots. Any contributing support containing an infinite slot gives infinity. All other contributing supports use finite positive weights.

The algebraic preprocessing has polynomial bit cost. With finitely many finite/infinite tags, the assertions “is a solution and is below every solution” for \(u,T\) are fixed real first-order formulas after splitting off zeros. Fixed-formula [real quantifier elimination](https://msl.cs.illinois.edu/planning/node293.html) gives exact tags and tests for every resulting finite weight against rational thresholds. Each isolated positive weight satisfies a nonzero polynomial of fixed degree and coefficient bit length \(O(L)\) for input length \(L\), since a singleton must meet a root of a nontrivial projected test polynomial. Root bounds for that polynomial and its reciprocal put the weight in \([2^{-O(L)},2^{O(L)}]\). Bisection therefore suffices. With \(N=|\gamma|+2|n|\), rounding positive weights to relative error \(2^{-p-5}/(1+N)\) alters any product, and hence the sum, by at most \(2^{-p-3}\) relatively. Guard bits absorb the remaining summation and factorial conversion errors.

## 3. Direct workloads

**Acyclic polynomial circuits.** Allow each fixed gate to sum a fixed number of nonnegative weighted monomials in earlier gates, with arbitrary binary exponents. At any nonnegative rational expansion point introduce input gates \(X_i=x_i^0+h_i\) and, for tied parameters, analogous weight gates. No expansion of high powers is needed. If every dependency path has at most \(D\) edges and \(B=\max_j |b_j|\), the balance equations bound all slots together by \(|\gamma|\sum_{a=0}^D B^a\le|\gamma|(1+B)^D\), of polynomial bit length. Indeed each root contributes at most \(B^a\) slots at depth \(a\), or one may propagate the same bound along the acyclic balances. Section 1 gives arbitrary mixed derivatives at that expansion point, including joint input and parameter orders.

**Aggregate observations of a hidden Markov chain.** For a fixed square matrix \(B(x)\) of nonnegative polynomials, the quantity
\[
        [x^\alpha]e_s^\top B(x)^N e_t
        =[z^N x^\alpha]Y_s,\qquad Y_i=\mathbf 1_{i=t}+z\sum_j B_{ij}(x)Y_j
\]
has exactly \(N\) transition slots and one stop slot. Thus §1 already suffices. With \(B_{ij}=P_{ij}\sum_a E_{ja}x_a\), it is the joint probability of the endpoint and the histogram of emissions on arrival. Hidden visit totals can vary. Expansion in increments handles arbitrary orders of transition and emission partials, even at zero entries. These are independent-entry derivatives before any stochastic normalization. For positive weights their logarithmic sensitivities at order zero give conditional expected counts. No lower bound on mixing or event probability is required. A fixed product of different matrix powers works by summing over intermediate states and marking each block length separately in products of such systems.

**Specified visits.** Set \(Y_i=x_i(\mathbf 1_{i=t}+\sum_j P_{ij}Y_j)\). Now \([x^n]Y_s\) counts weighted walks from \(s\) to \(t\) including both endpoint visits. With \(c=k+\beta\) the transition counts before differentiation, their row and column totals are \(n-e_t,n-e_s\). On visited states (1) reads
\[
 [x^n]\partial_P^\beta Y_s
   = \prod_i(n_i-1)!\sum_k
       \det(\mathrm{diag}(n)-c)\prod_{ij}P_{ij}^{k_{ij}}/k_{ij}!.
\]
Missing endpoints or a derivative requiring an absent state give zero. For \(d\) visited states and positive entries, one set of \(O_d((1+p)^{(d-1)^2})\) candidates suffices for this coefficient and every first derivative, regardless of visit sizes or \(\beta\). Indeed the \(d^2\) transition columns \((e_i,e_j)\) have rank \(2d-1\). The determinant and its products with \(k_{ij}\) have bounded degree and nonnegative coefficients on the balance space. Expand each in products of falling factorials using nonnegative Stirling numbers. A term \(\prod_e(k_e)_{\underline{\nu_e}}\) shifts the plain sum by \(\nu\) and contributes a factor \(P^\nu\). All shifts are bounded by \(d\) in total degree. The shared-grid proof for the fixed-support exponential theorem therefore works with residual bound enlarged by \(2d\) and windows padded by \(d\), using the shifted residues for each term. At zero entries use separate shifted calls with the corresponding residual counts fixed to zero. Deleting columns cannot increase nullity.

**Products of powers.** For \(\prod_i(\sum_{j\in J_i}w_j x^{a_j})^{N_i}\), use columns \((a_j,e_i)\) and target \((\alpha,N)\). After shifting by \(\beta\), the answer is \(\alpha!\prod_i N_i!\) times the plain factorial-denominator sum at the shifted target. Thus the fixed-support exponential theorem alone suffices, with \(O((1+p)^{m-r})\) candidate vectors for \(m\) columns and rank \(r\), even with binary powers. This includes permanents with fixed row and column types repeated \(N_i\) and \(\alpha_h\) times by taking \(a_j=e_h\) for cell \((i,h)\). The factor \(\alpha!\) assigns the distinct column copies.

**Scope of comparison.** [Whittle, formula (8)](https://academic.oup.com/jrsssb/article/17/2/235/7026736) already treats Markov transition totals. [Nuel and Dumas, §4.6](https://arxiv.org/pdf/1006.3246#page=23) analyze algorithms for pattern counts in long Markov sequences. [Haase, Kiefer and Lohrey](https://www.cs.ox.ac.uk/people/christoph.haase/home/publication/hkl-17-b/hkl-17-b.pdf) study exact counts, bits and comparisons for Parikh images. Here the system itself is fixed and the guarantee concerns a single nonnegative derivation mass to relative precision. An ambiguous grammar counts derivations with multiplicity. Relative approximation cannot in general settle exact comparisons. No claim of priority.

**Exact checks of the reductions.** The [test](application_check.py) compared the profile formula with 15,587 directly enumerated walks and the product rule with 3,293 aggregate values and partials, including 453 nonzero partials at zero entries. For the silent recursion \(Y=1+3Y^2/16+xY\) it compared 150 coefficients of powers with the exact quadratic formula. All passed. The [log](application_check.log) covers the algebraic reductions only. It does not test quantifier elimination or the numerical lattice algorithm.
