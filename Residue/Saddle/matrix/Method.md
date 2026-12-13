# The two reductions used in the comparison

Use the [test definition](Protocol.md) and let \(T_b\) denote an unlogged entry. In this note \(b\) denotes a marker. Accuracy in bits is separate. Let \(A_{ij}=Q_{ij}/(c_i c_j)\) with signs, \(\alpha=\max_i\sum_j |A_{ij}|N_j\), \(\beta=\max |A_{ij}|\) and \(n=\sum N_i\). Rescaling removes \(c\). Identical rows of \(A\) group exactly because the exponent depends on their variables only through their sum. If the group orders are \(M_g\), the group marker is \(a_g=\sum_{i\in g}b_i\), and \(H_M\) is the raw derivative for the grouped exponential with linear terms one, then
\[
 T_b=c^{N-b}(N)_b H_{M-a}.
\]
The falling factorial here uses the original orders. Write \(D=\operatorname{diag} M\) and restrict \(A\) to group representatives.

## Matrix calculation

The [solver](diffuse.py) takes \(\alpha<1/8\). The map \(y\mapsto1/(1+ADy)\) on \(\|y-1\|_\infty\le1/4\) maps the box to itself since \(5/27<1/4\). Its Lipschitz constant is at most \(128/729\). Hence twice the last residual encloses a solution, regardless of the route taken by Newton. The ball arithmetic checks the residual of the actual returned iterate and rejects a failed guard.

Use \(\Gamma_{ij}=M_i y_i A_{ij}M_j y_j\), \(G=(D+\Gamma)^{-1}\), \(u_i=1-M_iG_{ii}\), and \(v=Gu\). Scale the inverse by rows first. The proposed log value is
\[
 \log H_M=-\sum M_i\log y_i-\tfrac12\sum_{ij}\Gamma_{ij}
 -\tfrac12\log\det(I+D^{-1}\Gamma)+F+\text{error},
\quad
 F=\sum_i\frac{u_i^2(4u_i-3)}{12M_i}
 -\tfrac12 u^\top G u-\tfrac13\sum_{i\ne j} M_i M_j G_{ij}^3.
\]
The last sum is ordered. From the [connected calculation](../DiffuseCrit.md), omitting \(F\) costs at most \(n\beta^2 q^4(9+s)/(12(1-s)^3)\), obtained from its quartic and two cubic graphs. Including it costs at most \(5n\beta^3 q^7/(2(1-s)^6)\), where \(q=1+s=2/(1+\sqrt{1-4\alpha})\). This follows also by putting \(K=G-D^{-1}\) into that note's expression for \(L_2\) to get \(F=-L_2\).

Compute the normalized group ratio \(H_{M-a}/H_M\) directly. Its first-order single and pair approximations are \(y_i(1+v_i)\) and \(y_i y_j(1+\ell_{ij})\), with \(\Delta=\mathbf1_{i=j}/M_i\), \(\ell_{ij}=v_i+v_j-G_{ij}+\Delta\). The matrix \(R\), product \(J=GRG\) and vector \(p\) in [the insertion proof](../ScoreCrit.md) give second-order increments inside the parentheses
\[
       p_i,\qquad p_i+p_j-2J_{ij}+\Delta\ell_{ij}.
\]
Indeed the proof computes the expansion with the falling factor. Dividing the formal series by \(1-\Delta/k\) through second order gives the display for counts scaled by \(k\). The actual falling factorial is multiplied back exactly, at the original individual orders. An infeasible diagonal returns the zero sentinel.

The [sharp estimates](../DiffuseCrit.md) bound absolute errors of the normalized ratios by \(\beta^j h_j\) at the first omitted order \(j=2,3\). Singleton constants are smaller since the scalar majorant for a pair has a second factor with constant at least one. The code adds this radius *inside* the parentheses. If \(y^a<1\), that placement requires a bound on the ratio after division by \(y^a\). For the bare product the bound after dividing by \(y^a\) follows directly from the deletion recursion. Each root difference from its stationary value factors as
\[
 P_i(g)-y_i=y_i P_i(g)
 \sum_j(-A_{ij})\left[M_j(P_j(g+e_i)-y_j)
       -k^{-1}(g_j+\mathbf1_{i=j})P_j(g+e_i)\right].
\]
Equivalently \(P_i(g)/y_i=1+P_i(g)\sum_j(-A_{ij})[\cdots]\). At a root with child sum \(B(u)\), \(u=1/k\), use
\(P_i(g)/y_i=1+(B(u)-B(0))/(1-B(u))\).
The sequence of marked factors consists of the distinguished child product minus one, followed by the freely chosen children. For any fixed product of ordinary tree factors, put the distinguished product first. Its difference from one times the free product is
\[
 (\prod_{l\in S}(1-u c_l)-1)\prod_{l\in F}(1-u c_l)
 =-\sum_{l\in S}u c_l\prod_{h\in S,\ h<l}(1-u c_h)
                        \prod_{h\in F}(1-u c_h).
\]
The selected term retains the **prefix** before \(l\). Each prefix and each independent free tree has the required ancestor property. A product of two normalized roots is treated by expanding both as one plus such differences. The initially selected factors in different roots are independent. After these selections, apply the finite-remainder identity to the remaining products. For a fixed tree and selected losses, each unselected child edge sums to at most \(\alpha\). For a selected edge at depth \(h\) with \(g_0\) initial deletions, summing against the already determined ancestor labels costs at most \((h+|g_0|)\beta\). Apply this bound from the leaves upward. The resulting scalar majorant has the identical distinguished-child construction. It is the scalar deletion product divided by its constant \(q^{|a|}\) because the child sum at zero is \(\alpha q\) at each root. Thus the error bound for ratios divided by the actual \(y^a\) is even smaller than the quoted pair bound by the scalar factor \(q^{-|a|}\) for pairs. All powers converge absolutely at any fixed selection order because of the strict row margin. The formula only needs feasible initial histories.

The code uses fixed precision \(b_{\rm bits}+\operatorname{bitlength}(n)+48+3\operatorname{bitlength}(d)\), with final checks on every radius. It may reject inconclusive arithmetic. After grouping each Newton step takes cubic arithmetic time. Evaluation of the main formulas takes cubic time and quadratic storage including all gradients. These counts exclude bit costs.

## Taylor calculation

The [Taylor solver](taylor.py) requires one large group of order \(m\), all remaining orders of total at most 30, and small \(|A_{00}|\). Put
\(B_j=\partial_x^j\exp(x+t x^2/2)|_0\), \(t=A_{00}\).
Compute \(\log B_l\) and \(B_{l-1}/B_l\) at \(l=m-2-\sum_{i>0}M_i\). The logarithmic series \(g=t\partial_t\log(B_l)/l\) has terms
\[
 g_1=(l-1)t/2,\qquad
 g_j=(2j-1-2l)t g_{j-1}+2lt\sum_{i=1}^{j-2}g_i g_{j-1-i}.
\]
Here the \(g_j\) include powers of \(t\). This follows by substituting \(B_{l-1}/B_l=1-2g\) in the scalar Hermite recurrence or using the falling factorial expansion of \(B_l\). The log is \(l\sum g_j/j\). The [continuant bound](ref/Reference.md) puts every zero at modulus at least \(1/(4l)\). Factoring over roots bounds the two tails after degree \(k\) by \(l r^{k+1}/(1-r)\) for the log and \(r^{k+1}/(1-r)\) for \(g\), \(r=4l|t|\). Propagate forward using \(B_{j+1}=B_j+j t B_{j-1}\).

For the small orders let \(Y=x_0/m\). Start at \(P_0=1\) and use
\[
 P_{h+e_i}(Y)=(1+m A_{i0}Y)P_h(Y)+
       \sum_{j>0}h_j A_{ij} P_{h-e_j}(Y).
\]
These are exact small-variable derivatives obtained by differentiating the exponential once in \(x_i\) and applying the product rule. At remaining small target \(h\) and dominant marker \(a\), sum coefficient \([Y^j]P_h\) times \((m-a)_j B_{m-a-j}/(m^j B_m)\), then restore \(B_m\) and the common factors. The powers and recurrence use interval arithmetic. Both methods recompute their plans on every timed call.
