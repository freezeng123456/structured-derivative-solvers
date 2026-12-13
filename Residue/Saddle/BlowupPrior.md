# Matching partition functions with repeated vertex types

Internal literature check, 13 December 2026. Page numbers refer to the linked PDFs. The two 2026 algorithm papers below are preprints. No independent verification of their full proofs is implied.

I found no explicit theorem combining arbitrary binary class sizes, complex hyperedge activities, a size-independent error after subtracting the saddle, and a corresponding approximation algorithm. There is substantial overlap in the pair case, including an indirect complex result below. Here $N$ counts individual vertices, monomer weights are one, and $Z$ sums all matchings, including the empty one.

## Direct overlap

* [Bissacot, Fernández and Procacci, pp. 8–9](https://arxiv.org/pdf/1002.3261#page=8), equations (2.30)–(2.31), Theorem 2.4, and [Proposition 4.1, pp. 14–15](https://arxiv.org/pdf/1002.3261#page=14). Their subset gas is exactly a hypermatching model. If $\sum_{e\ni v}\rho_e\prod_{u\in e}\xi_u\le\xi_v-1$ with $\xi_v\ge1$, their bounds control complex deletion ratios by $\prod_{v\in X}\xi_v$ and single-site log differences by $\log\xi_v$ in the open activity polydisc. Equality gives the negative-activity saddle equations for **actual** edges. For rank at most $r$, constant $\xi=r/(r-1)$ allows incident mass below $(r-1)^{r-1}/r^r$. Telescoping the log bounds alone costs $\sum_v\log\xi_v$.
* [Yin and Zhang, §4, pp. 14–15](https://arxiv.org/pdf/2611.41741#page=14), equations (4.1)–(4.2) and Proposition 11. On ordinary graphs at common positive activity $\lambda$, their all-neighbor fixed point $x$ differs from directed-edge Bethe messages. They prove $1-\lambda\le x_v/p_v\le(1-\lambda)^{-1}$ for $0<\lambda<1$, where $p_v$ is the true monomer probability. Their algorithm expands around this reference and compresses deletion histories. For $\ell=\lceil\log_2(2N/\eta)\rceil$ and $\lambda\ell\le 1/2048$ the log approximation costs $\exp(O(\ell\log N))$ operations. **Consequence** using the derivative below and $|x_v-p_v|\le\lambda$ gives an error at most $N\lambda/2$, already constant at $\lambda=c/N$.
* [Alberici and Mingione, Theorem 1, pp. 4–5](https://arxiv.org/pdf/1706.07356#page=4), (14)–(22). At zero extra interaction their two positive classes of fixed proportions give the same leading saddle, including within-class factors of two. Equation (21) counts the repeated types exactly. Their Stirling comparison permits $O(\log N)$ error on log scale. [Alberici, Contucci, Fedele and Mingione, Proposition 2.2, p. 8](https://arxiv.org/pdf/1506.04241#page=8) gives the pure one-class real correction $-\tfrac12\log(2-g(u))+o(1)$ at fixed field. [Alberici, Contucci, Luzi and Vernia, Theorem 1, p. 3](https://arxiv.org/pdf/1810.04057#page=3) computes finite-size corrections including derivatives for a model with **positive extra attraction**, a different hypothesis.

## A consequence of Yi for diffuse pairs

[Yi, Theorem 2.3(7), p. 8](https://arxiv.org/pdf/2609.04079#page=8) and [Lemmas 3.16–3.17, p. 23](https://arxiv.org/pdf/2609.04079#page=23) are especially close. His [Corollary 1.5, p. 3](https://arxiv.org/pdf/2609.04079#page=3) states a bounded entropy error for dense positive **perfect** matchings. The following transfer to all matchings is our deduction.

For real symmetric $A$ with $|A_{ij}|\le\beta/N$, let $x=1/(1+Ax)>0$ componentwise, $B=\operatorname{diag}(x)A\operatorname{diag}(x)$ and assume $\|B\|_\infty\le q<1$ in maximum absolute row sum. The diagonal can be retained for a within-class saddle. It never counts a self-pair in $Z$. Set
$$
S=-\sum_i\log x_i-\tfrac12 x^TAx,\qquad K=B(I+B)^{-1}.
$$
Then
$$
Z=e^S\det(I+B)^{-1/2}\,\mathbb E_K\prod_i(1+Y_i)e^{-Y_i+Y_i^2/2}.
$$
Indeed $Z=\mathbb E_A\prod_i(1+Y_i)$ by Wick's rule for Gaussian bilinear moments. Tilt by $-x$ and shift the argument by $Ax$, extracting $e^S$ and leaving factors $(1+Y_i)e^{-Y_i}$ under moments $B$. Absorbing $e^{-\sum_iY_i^2/2}$ into the Gaussian gives the display. This follows by diagonalization with imaginary coordinates for negative eigenvalues, as in Yi.

Since $B\mathbf1=\mathbf1-x$, $x_i\le1+q$. Thus $\max |K_{ij}|\le (1+q)^2\beta/[N(1-q)]$ and $\lambda_{\max}(K)\le q/(1+q)<1/2$. Yi gives expectation $1+O_{\beta,q}(1/N)$. The log determinant is bounded by the trace series since $|\operatorname{tr} B|$ and $\|B\|_F^2$ are bounded. For entrywise nonnegative $A$, one can take $q=\beta/(1+\beta)$.

**Complex consequence.** For $C=|A|$ of maximum row sum $s<1/4$ with fixed slack, apply the real argument to $-C$. The origin branch has $1\le x_i\le u<2$ where $u=1+su^2$ is the smaller root, giving $q\le u-1$. In the variables $C_{ij}$ the deletion recursion
$$
p_v(G)=\Big(1-\sum_{w\ne v}C_{vw}p_w(G-v)\Big)^{-1}
$$
at negative activities has nonnegative coefficients bounded coefficientwise by $x_v(-C)$, by induction on total degree. For radial scaling by $t$,
$$
2t\,\partial_t(\log Z-S)=\sum_v(x_v-p_v)
$$
by counting covered vertices and differentiating $S$ using its saddle equation. Hence the residual at negative activities has nonnegative coefficients and majorizes the complex residual absolutely. Convergence follows from the scalar majorant $u$ with slack. This proves an indirect $O_{\beta,s}(1)$ complex result for diffuse pairs. It loses uniformity when $N\max |A_{ij}|$ grows, as can happen for small classes. The Wick argument also requires pair interactions.

## Truncation and input size

* [Barvinok, Lemma 2.1, p. 5](https://arxiv.org/pdf/1806.07404#page=5) bounds the order-$m$ log Taylor tail on a zero-free disc of radius $R>1$ by $\deg Z/[(m+1)R^m(R-1)]$. This already gives $O(\log(N/\epsilon))$ terms. With a fixed list of edge types, enumerating type counts up to that order and using falling factorials is polynomial in the order for fixed type count. Thus polylogarithmic dependence on $N$ alone is a weak novelty claim. A uniformly bounded analytic residual would remove $\log N$ from the truncation order. It would still require separate precision analysis for the extensive saddle and any cancellation.
* [Barvinok, Theorems 2.3–2.4 and 3.1–3.2, pp. 6–8](https://arxiv.org/pdf/1601.07518#page=6) treats hafnians and multidimensional permanents near all ones. [Barvinok and Samorodnitsky, Theorem 1.6, p. 5](https://arxiv.org/pdf/1009.2397#page=5) obtains polynomial-factor bounds for balanced positive complete uniform or partite perfect hypermatchings, allowing logarithmic log error.
* [Bulmer et al., pp. 2 and 8–9](https://arxiv.org/pdf/2108.01622#page=2) exploit repeated pairs in exact loop hafnians. The term count $\prod_j(1+\eta_j)$ grows with pairing multiplicities. [Chertkov and Chernyak, p. 2, (2)](https://arxiv.org/pdf/cond-mat/0601487#page=2) give an exact generalized-loop expansion around Bethe beliefs. Neither result supplies the uniform analytic residual for binary multiplicities.
