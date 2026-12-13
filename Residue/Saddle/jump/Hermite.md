# A short Hermite control for balanced long interactions

Private internal benchmark control for [hermite.py](hermite.py). No claim of novelty. The certificate below follows from the Hermite recurrence independently of the multivariate saddle expansion.

## Contract and cost

Let \(M=2^E\), \(72\le E\le120\) even, \(h=M^{-1/2}\), \(2\le d\le6\), \(M\le N_i\le5M/4\). Use real rationals, \(|q_i|\le N_i/32\), and up to three interactions \((w_j,a_j)\) with \(|w_j|\le1/(64M)\), nonnegative integral \(a_j\) and \(|a_j|_1\le2/h\). Set
\[
 u_i=\sum_j w_j a_{ji},\quad c_i=N_i-2q_i-u_i,\qquad
 f=\exp\left(\sum_i (c_i z_i+q_i z_i^2)+\sum_j w_j z^{a_j}\right).
\]
The input is promised to obey these assumptions. The balance constraint specifies an evaluation point. Gradients vary each coefficient independently.

For each marker \(s=0,e_i,2e_i,a_j\) return the natural log of \(N![z^{N-s}]f\). These are the value and ordinary coefficient derivatives of \(D^N f(0)\), all positive on this class. The **same** \(N!\) applies to every marker. Each analytic log error is at most \(128h^3\), with rounding enclosed separately by Arb. The code checks total radius at most \(2^{-b-4}\) for requested \(b=E+20\). Setup and evaluation together need \(O(d(1+r^2))\) arithmetic operations and \(O(d(1+r))\) scalars for \(r\) interactions, at \(E+b+44\) bits. Only \(O(d+r^2)\) elementary functions are needed.

## One coordinate

Write \(N=N_i\), \(q=q_i\), \(c_0=N-2q\), \(c=c_0-u\), \(|u|\le3h/32<h/8\), and \(H_m(c)=[z^m]\exp(cz+qz^2)\). For any linear coefficient \(c'\) between \(c_0\) and \(c\), the ratios satisfy
\[
 R_0=0,\quad R_m=H_{m-1}(c')/H_m(c')=m/(c'+2qR_{m-1}).
\]
The map on the right sends \([0,2]\) into itself and has derivative modulus below 0.1 for \(m\le N\), since the denominator exceeds \(0.8N\). This proves positivity inductively. Let \(t_m\) solve \(c't_m+2qt_m^2=m\) on \([0,1+1/N]\). The endpoint values bracket \([0,N]\) and the slope exceeds \(0.8N\) there. Since \(|t_m-t_{m-1}|\le1.25/N\), contraction and induction give
\[
 |R_m-t_m|\le1/N,\qquad R_m\le1+2/N.                       \tag{1}
\]

### Centered Hermite approximation with a finite error bound

For this section use \(c'=c_0\). Put \(\alpha=2q/c_0^2\), \(x=m\alpha\), \(y=(1+\sqrt{1+4x})/2\), \(\rho=(y-1)/y\) and define
\[
 S=x\log y-(y-1)^2/2,\quad K=-\tfrac12\log(1+\rho),\quad
 U=-\frac{(y-1)(8y+1)}{12y(2y-1)^3},\qquad
 G(m)=m\log c_0+S(x)/\alpha+K(x)+\alpha U(x).
\]
At zero \(q\) take the continuous limit. For every \(0\le m\le N\),
\[
 \left|\log(m! H_m(c_0))-G(m)\right|\le400/N^2.                 \tag{2}
\]

Here are details checking the correction and its remainder directly. With \(j=1,2\), define
\[
 L_j=\exp\left(\frac{S(x-jv)-S(x)}v+K(x-jv)-K(x)+v(U(x-jv)-U(x))\right).
\]
The residual \(L_1+(x-v)L_2-1\) vanishes through degree two in \(v\). To check, use \(S'=\log y\), \(d/dx=(2y-1)^{-1}d/dy\). With \(D=2y-1\) the first three coefficients are
\[
\begin{array}{c|ccc}
 &1&v&v^2\\\hline
L_1&1/y&1/(yD^2)&(y+2)/(yD^5)\\
L_2&1/y^2&(4y-1)/(y^3D^2)&(32y^3-25y^2+9y-1)/(y^4D^5).
\end{array}
\]
Substitution of \(x=y(y-1)\) gives the cancellation.

We have \(|\alpha|<0.08/N\). For complex \(|v|\le1/32\) all segments from \(x\) to \(x-jv\) stay in \(|z|\le0.1425\). Throughout that disk \(\Re\sqrt{1+4z}>0.65\), \(|y-1|<0.18\), \(|\rho|<0.22\), hence \(|S'|<0.2, |K|<0.125, |U|<1\). The difference quotient has a removable singularity. Thus \(|L_1|<2, |L_2|<3\), and the analytic residual has modulus below 4. Cauchy's coefficient estimate bounds it at \(v=\alpha\) by
\[
 4(32|\alpha|)^3/(1-32|\alpha|)<68/N^3.
\]

Write \(P_m=1/L_1(x,\alpha)\), \(E_m=m!H_m(c_0)/(c_0(m-1)!H_{m-1}(c_0))\). Then \(1/2<P_m<2\) and the exact recurrence gives \(E_1=1, E_m=1+(x-\alpha)/E_{m-1}>0.9\) by induction. Multiplying the residual by \(P_m\) bounds the defect of \(P_m\) in this same recurrence by \(136/N^3\). Indeed \(P_m L_2=1/P_{m-1}\) and the second term vanishes at \(m=1\). Propagated errors have factor at most \(0.08/(0.5\cdot0.9)<0.18\), so \(|P_m-E_m|\le166/N^3\). Logarithms cost a factor at most two. Summing the log increments proves (2), since \(G(0)=0\) and \(\log P_m=G(m)-G(m-1)-\log c_0\).

### Shifted coefficients

Use \(V_m=m+2qt_m^2\), \(g_m=2qt_m^2/V_m\), still at \(c_0\). Subscripts omitted on \(V,g\) indicate evaluation at \(N\), where \(t_N=1\). Put \(B=1+2g\), \(C=2g(1-2g)\), \(p=1/V\). The code uses
\[
 G(N)=N\log N-q-\tfrac12\log(1+2q/N)+g^2(10g-9)/(12N).
\]
Uniformly for \(0\le s\le2/h\),
\[
 \log(N! H_{N-s}(c))=G(N)-u+P(s)+\varepsilon,
 \qquad |\varepsilon|\le14.5h^3+405/N^2,                      \tag{3}
\]
where
\[
 P(s)=(u+B/2)ps+\left(-p/2+(B^2-C)p^2/4\right)s^2
      -Bp^2s^3/6+(C-2B^2)p^3s^4/24.
\]

To derive (3), first take \(c=c_0\). Put \(J(m)=(m+1/2)\log m-m+1/(12m)\). On \(N-2/h\le m\le N\) the error of \(J(m)-J(m-1)\) as an approximation to \(\log m\) is at most \(4/N^4\). Indeed expand \(-(m-1/2)\log(1-1/m)-1+1/(12m)-1/(12(m-1))\) in \(1/m\). Terms through degree three vanish and all later coefficients have modulus at most one. This controls \(\log(N!/m!)\) by \(J(N)-J(m)\) within \(4/N^3\).

Since \(c_0 y=m/t_m\) and \(g_m=(y-1)/(2y-1)\), algebra gives \(G(m)-J(m)=F(m)+L(m)+W(m)\) with
\[
 F=m-qt_m^2-m\log t_m,\qquad L=-\tfrac12\log V_m,
 \qquad W=-(1+g_m+10g_m^2)/(12V_m).
\]
Throughout the interval \(V_m>0.9N, |g_m|<0.08\), \(t'_m=t_m/V_m\). At a variable \(m\), write \(B_m=V'_m=1+2g_m, C_m=V_m B'_m=2g_m(1-2g_m), T_m=V_m C'_m=C_m(1-4g_m)\). Their absolute values are below \(1.2,0.2,0.3\), respectively. Using \(F'=-\log t_m, F''=-1/V_m\), the fourth-order expansion of \(F\) and the second-order expansion of \(L\) at \(N\) give the displayed polynomial at \(u=0\). The remainder uses
\[
 |F^{(5)}|=|T_m-7B_m C_m+6 B_m^3|/V_m^4<13/V_m^4,
\quad |L'''|=|4 B_m C_m-T_m-2B_m^3|/(2 V_m^3)<3/V_m^3,
\quad |W'|<1/V_m^2.
\]
Consequently the combined error is at most
\[
 \frac{13s^5}{120(0.9N)^4}+\frac{3s^3}{6(0.9N)^3}
 +\frac{s}{(0.9N)^2}<14h^3.
\]

Finally \(\partial_{c'}\log H_m(c')=R_m\). At \(c_0\), \(t'_N=1/V\), \(|t''_m|=|4q|/(c_0+4qt_m)^3<1/N^2\), and changing \(c_0\) to \(c'\) changes \(t_m\) by at most \(2|u|/N<1/N\). Together with (1), for \(0\le v\le4/h\) this gives
\[
 |R_{N-v}-(1-v/V)|\le 2/N+v^2/(2N^2).                         \tag{4}
\]
For \(v=s\le2/h\) the right side is at most \(4/M\). Integration contributes \(-u+us/V\) with error at most \(h^3/2\), proving (3).

## One weighted interaction for every marker

Return to all coordinates, and first factor out \(\prod_i H_{N_i-s_i}(c_i)\) from the coefficient. The remaining sum over counts \(k\) has weights \(\prod_j w_j^{k_j}/k_j!\) times coefficient ratios for the additional shift \(\sum k_j a_j\). An impossible shift gives zero. By (1) each such product of ratios is bounded by \(\exp(4h|k|_1)\le 2^{|k|_1}\). With \(X=2\sum|w_j|<1/(10M)\), all counts of total degree at least two contribute at most \(e^X-1-X<1/M^2\). The full sum differs from one by at most \(e^X-1<1/(5M)\), proving positivity. Replacing its logarithm by the linear count contribution costs less than \(2/M^2\) in total by the power series for \(\log(1+x)\).

For one weighted shift \(a\), approximate its ratio by
\[
 A(s,a)=\exp\left(-\sum_i(a_i^2/2+s_i a_i)/V_i\right).
\]
Equation (4) gives \(|R_{N-v}-1|\le5h\) and \(|\log R_{N-v}+v/V|\le23h^2\) whenever \(v\le4/h\). Sum these log errors over at most \(2/h\) factors. Replacing the discrete sum of \(v=s_i,\ldots,s_i+a_i-1\) by \(a_i s_i+a_i^2/2\) costs at most \(\sum_i a_i/(2V_i)<2h\). On markers \(e_i,2e_i\) the code uses \(A(0,a)\), incurring at most another \(5h\) in the exponent. Total exponent error is at most \(53h\), and the approximate exponent is nonpositive, so the absolute ratio error is at most \(e^{53h}-1\le54h\). Multiplication by \(\sum|w_j|\) costs less than \(3h^3\).

Combining all errors gives \(6(14.5h^3+405h^4)+3h^3+2h^4<128h^3\). The implementation shares each symmetric overlap between the two long markers and includes the diagonal overlap.

## Internal checks on public development cases

The check against [taylor.py](taylor.py) with 80 extra guard bits used [toy.py](toy.py) at \((E,d,r)=(72,2,1),(72,4,3),(120,6,3)\). Two additional deterministic boundary cases used \((E,d,\sigma)=(72,6,-1),(120,2,1)\), alternating orders \(M,5M/4\), \(q_i=\sigma N_i/32\), weights \((\sigma,-\sigma,\sigma)/(64M)\), and interactions \((2/h-1,1),(1,2/h-1),(1/h,1/h)\) padded with zeros. Each of the 58 Hermite intervals contained its Taylor counterpart. The maximum observed radius was below 3.126 percent of the allowed radius. This was a development check. No held-out cases were used.
