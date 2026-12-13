# Bounded weighted degree for positive pair interactions

Private, independent internal proof check, 13 December 2026. The proposed path argument is valid. Rotating the messages gives a proof on a larger domain with explicit constants. A second estimate replaces the number of colors by matrix rank. These are mathematical estimates, with no external review or priority claim.

## Setting

Let \(A\) be a symmetric entrywise nonnegative matrix on a finite set \(V\), with row sums at most \(L>0\), **including** its diagonal. The matching partition \(Z(t)\) sums products of \(tA_{uv}\) over ordinary matchings with \(u\ne v\). Define
\[
 r_u=(1+t\sum_v A_{uv}r_v)^{-1},\qquad
 S(t)=\sum_u (r_u-1-\log r_u)+\tfrac t2\sum_{u,v}A_{uv}r_ur_v,\qquad
 \Delta=\log Z-S.
\]
Choose the branches at zero with \(r=1,\log Z=0\). A blowup with populations \(N_i\) and pair entries \(a_{ij}\) corresponds to the stationary formula in Theorem.md with \(x_{e_i+e_j}=-tN_i N_j a_{ij}\) for \(i<j\) and \(x_{2e_i}=-tN_i^2a_{ii}/2\). The diagonal is included even for \(N_i=1\).

The functions continue holomorphically throughout
\[
                 \Omega_L=\mathbb C\setminus(-\infty,-1/(4L)].
\]
For \(p=|t|L\) use either applicable row below, and put \(K=(1-q)^{-1}\).
\[
\begin{array}{c|cc}
 &M&q\\ \hline
 p<1/4& 2/(1+\sqrt{1-4p}) & pM^2\\
 t\notin(-\infty,0],\quad c=\cos(\arg(t)/2)& 1/c & p/(c^2+p)
\end{array}
\]
Then
\[
 |\Delta(t)|\le\tfrac12 |t| M^3 K^2 \sum_u\max_v A_{uv}.              \tag{1}
\]
In a color blowup \(N_i a_{ij}\le L\) by the row of a vertex of color \(j\), so the last sum is at most \(Ld\). For a general symmetric matrix one also has
\[
 |\Delta(t)|\le\tfrac12 |t| M^3 K\,\operatorname{tr} A
     +\tfrac14 |t|^2 M^5 K^2\sum_{u\ne v}A_{uv}^2.                     \tag{2}
\]
The trace and off-diagonal square sum are at most \(L\,\operatorname{rank}A\) and \(L^2\,\operatorname{rank}A\) by symmetry and the spectral norm bound. Consequently both the rank and color estimates are uniform on compact subsets of \(\Omega_L\), independently of the populations. The endpoint of the cut is sharp already for the scalar fixed point \(r=(1+tLr)^{-1}\).

## Analyticity and contraction

Write \(P_u(H)=Z_{V\setminus(H\cup\{u\})}/Z_{V\setminus H}\). With \(H'=H\cup\{u\}\), the exact recursion is
\[
               P_u(H)^{-1}=1+t\sum_{v\notin H'} A_{uv}P_v(H').
\]
All uses of this ratio follow by induction from the empty graph. A nonzero denominator in the recursion, together with nonvanishing on smaller graphs, implies nonvanishing at the current graph.

On the small disk the map for \(r\) preserves \(\|r\|_\infty\le M\) since \(1-pM=1/M\), and its Lipschitz constant is at most \(pM^2<1\). Induction gives the same size bound for \(P\). For the other row take \(\beta=\arg(t)/2\), \(g_u(H)=e^{i\beta}P_u(H)\), \(h_u=e^{i\beta}r_u\). Thus
\[
  1/g_u=e^{-i\beta}+|t|\sum_{v\notin H'}A_{uv}g_v(H'),
\]
and similarly for \(h\) with the full sum. Real parts are positive, and magnitudes are at most \(1/c\), by induction for \(g\). The corresponding continuous map for \(h\) preserves the compact convex product of closed right half-disks of radius \(1/c\), with image in the open right half-plane in each coordinate, so has a fixed point by Brouwer.

At any such message the real part identity gives
\[
 \frac{|t|\,|g_u|^2\sum_v A_{uv}\Re g_v(H')}{\Re g_u}
    =1-\frac{c}{c+|t|\sum_v A_{uv}\Re g_v(H')}\le q<1,              \tag{3}
\]
where sums for \(g\) run over available children. For two fixed points \(h,\widetilde h\), the difference satisfies a homogeneous linear recursion with absolute transition \(|t| A_{uv}|h_u\widetilde h_u|\). Cauchy–Schwarz applied to the two versions of (3) gives norm at most \(q\) in the weighted supremum norm with weights \(\sqrt{\Re h_u\Re\widetilde h_u}\). This proves uniqueness. With the same fixed point twice this proves invertibility of the linearized fixed point equation for \(r\). The holomorphic implicit function theorem applies to the original unrotated equation. The nearby analytic branch stays in the rotated open right half-plane and so is the unique branch just constructed. It agrees with the small-disk branch on the positive overlap, hence on the entire connected overlap by analytic continuation. The domain is simply connected, and \(r_u\) and \(Z\) are nowhere zero there, giving the stated logarithms.

For the mixed transition \(T_{uv}(H)=|t| A_{uv}|P_u(H)r_u|\), \(v\notin H'\), we therefore have
\[
 \sum_v T_{uv}(H)w_v(H')\le q w_u(H),\qquad
 w_u(H)\le M,\qquad |P_u(H)r_u|\le M w_u(H).                        \tag{4}
\]
On the disk take \(w=M\) constant. In the rotated case take \(w_u(H)=\sqrt{\Re g_u(H)\Re h_u}\). Use (3) and its full-row counterpart with Cauchy–Schwarz, discarding unavailable entries in the full row. The last inequality uses \(|g_u|^2/\Re g_u\le 1/c\) and the analogous estimate for \(h_u\). Uniform lower bounds on the weights are unnecessary.

## Path calculation

Subtract the reciprocal equations exactly. Writing \(e_u(H)=P_u(H)-r_u\), obtain
\[
 e_u(H)=tP_u(H)r_u\left(\sum_{v\in H'} A_{uv}r_v-
                              \sum_{v\notin H'}A_{uv}e_v(H')\right).
\]
For a list of distinct vertices \(u_0,\ldots,u_\ell\) after a common initial deletion set \(B\), put \(H_i=B\cup\{u_0,\ldots,u_{i-1}\}\) and
\[
 W_B=\prod_{i=0}^{\ell}|P_{u_i}(H_i)r_{u_i}|
      =\left|\frac{Z_{V\setminus(B\cup\{u_0,\ldots,u_\ell\})}}
                         {Z_{V\setminus B}}\right|\prod_{i=0}^{\ell}|r_{u_i}|.
\]
This is invariant under every permutation of the list. For each fixed first vertex, (4) bounds
\[
 \sum_{u_1,\ldots,u_\ell} W_B\prod_{i<\ell}|t| A_{u_i u_{i+1}}
      \le M^2 q^\ell.                                                \tag{5}
\]
Indeed all transitions except the terminal factor are exactly \(T\), and the terminal factor is at most \(M w_{u_\ell}\). Reversal and symmetry give (5) also for each fixed last vertex with all earlier vertices summed. Reversing the bare transitions without the terminal factor would be incorrect.

The finite expansion for \(\sum_u |e_u(\varnothing)|\) is bounded by the sum of the positive path weights in (5), \(B=\varnothing\), times the forcing term \(|t|\sum_{j=0}^{\ell}A_{u_\ell u_j}|r_{u_j}|\). Bound this term by \(|t|M(\ell+1)\max_v A_{u_\ell v}\). Summing by last vertex gives
\[
           \sum_u |e_u(\varnothing)|\le |t|M^3 K^2\sum_u\max_v A_{uv}.
\]
Each matching of size \(k\) has \(|V|-2k\) uncovered vertices. Stationarity of \(S\) gives \(2tS'=\sum_u(1-r_u)\). Hence \(2t\Delta'=\sum_u(r_u-P_u(\varnothing))\). Integrate on the radial segment from zero to \(t\) using the same upper bounds there to get (1).

For (2), the force at \(j=\ell\) costs at most \(|t|M^3K\operatorname{tr}A\) in the error sum. For \(j<\ell\), use
\[
 A_{u_j u_{j+1}}A_{u_j u_\ell}
   \le (A_{u_j u_{j+1}}^2+A_{u_j u_\ell}^2)/2.
\]
The unsquared remaining edges form two disjoint paths. Order the list first from \(u_j\) back to \(u_0\), then along the other path starting at the second endpoint of the squared edge. This preserves \(W_\varnothing\). Given the first path, (5) applies to the second with all vertices of the first deleted. If the second root has been deleted there is no contribution. Then apply (5) to the first. Thus for any two distinct fixed roots the remaining sum is at most \(M^4 q^{\ell-1}\). Both square terms have this same bound even when \(j=\ell-1\). Reinsert \(|t|^2|r_{u_j}|\) and sum over both roots, then over \(j<\ell\) and \(\ell\ge1\). This gives \(|t|^2 M^5 K^2\sum_{u\ne v} A_{uv}^2\) in the error sum. Radial integration gives (2), with the extra factor \(1/2\) for the quadratic power of \(|t|\).

## Rational change of variable

Take \(Lt=z/(1-z)^2\). At \(t=1\) the desired \(z\) is
\[
 z_*=\frac{\sqrt{1+4L}-1}{\sqrt{1+4L}+1}.
\]
For \(|z|\le\rho<1\) put \(\delta=(1-\rho)/(1+\rho)\), \(p_0=|z|/(1+|z|)^2\le(1-\delta^2)/4\). Direct expansion gives \(c^2=(1-p_0/p)/(4p_0)\) for \(z\ne0\), with \(c=0\) on the negative axis. Thus the image stays in \(\Omega_L\). If \(p\le(1-\delta^2/2)/4\), the first row gives \(M\le2,\ K\le\sqrt 2/\delta\). Otherwise \(c^2\ge\delta^2/(2-\delta^2)\). For \(p\le 1/2\) this yields \(K\le 2/\delta^2\), and for \(p>1/2\) one has \(c^2\ge1/2\) and \(p\le(1-\delta^2)/(4\delta^2)\), which gives the same estimate. In both rows
\[
        M\le 2/\delta,\qquad K\le2/\delta^2,\qquad p M^2\le K.
\]
In particular (1) yields \(\sup_{|z|\le\rho}|\Delta(t(z))|\le 8d/\delta^7\) for color blowups. For \(z_*<\rho<1\) the error after degree \(m\) in \(z\) is at most
\[
       8d\,\delta^{-7}(z_*/\rho)^{m+1}/(1-z_*/\rho).
\]
Only the first \(m\) ordinary Taylor coefficients of \(\Delta\) at zero are needed, since \(t(0)=0\). This continuation bound alone makes no assertion about computational cost or roundoff.


## Two complex extensions

For these variants replace all matrix entries on the right of (1), (2) by their moduli. The estimates apply when the entire radial segment has the stated bounds. No full slit-plane conclusion is claimed for these variants.

First let \(A_{uv}=a_{uv} b_u b_v\), with \(a\) as in the setting, \(|b_u|=1\), \(|\arg b_u|\le\theta<\pi/2\). Use \(g_u=e^{i\beta}b_uP_u\), \(h_u=e^{i\beta}b_ur_u\). The reciprocal equation is
\[
       1/g_u=e^{-i\beta}\overline b_u+|t|\sum_v a_{uv}g_v.
\]
Every rotated estimate holds with \(c=\min_u\cos(\beta+\arg b_u)>0\) on the sector \(|\beta|<\pi/2-\theta\). The small disk also holds. This covers real nonnegative pair interactions with complex linear coefficients in a common right sector around the positive real axis, after dividing each interaction by the corresponding linear coefficients.

Second, arbitrary sufficiently small complex row perturbations work. Put \(a=1/(1+L)\), \(\epsilon=a/8\). On a convex open tube containing \([0,1]\) suppose that for each \(t\) a symmetric entrywise nonnegative reference \(B\) has row sums at most \(L\) and
\[
                   \max_u\sum_v |t A_{uv}-B_{uv}|\le\epsilon/8.
\]
Use the real reference messages \(P^0,r^0\) at \(B\), all in \([a,1]\). Write \(p^0\) for a given reference parent. When each child differs relatively by at most \(\epsilon\) from its reference value, the relative perturbation of the parent denominator is at most
\[
 \epsilon(1-p^0)+(1+\epsilon)p^0\epsilon/8
 \le\epsilon(1-3p^0/4)<\epsilon/(1+\epsilon).
\]
Thus the relative message perturbation stays strictly below \(\epsilon\), by induction for the deletion ratios. The full fixed point map preserves this closed product of relative disks, so a fixed point exists by Brouwer. For either type of message \(p\) with children \(p_v\), one has
\[
  \sum_v |tA_{uv}p p_v|
   \le(1+\epsilon)^2(1-p^0+p^0\epsilon/8)\le 1-a/2.
\]
Here \((1+\epsilon)^2\le 1+3a/8\). Two full fixed points satisfying this row estimate coincide by Cauchy–Schwarz in weights \(\sqrt{|r_u\widetilde r_u|}\), even if different references produced them. The linearization is invertible by the same bound. The analytic branch near each \(t\) retains row sums below one and hence is the branch selected at neighboring points by uniqueness among solutions with row sums below one. The path proof now applies with \(w_u(H)=\sqrt{|P_u(H)r_u|}\), \(M=1+\epsilon\) and \(K=2/a\).

For instance assume \(\max_u\sum_v|A_{uv}-A^0_{uv}|\le\epsilon/16\) for some real nonnegative reference \(A^0\) with row sums at most \(L\). Then \(B=s A^0\) with \(s\) the nearest point of \([0,1]\) to \(t\) works on the tube of radius \(\epsilon/(16(L+1))\). For a fixed narrow tube one explicit rational polynomial map is
\[
         t(z)=H_m^{-1}\sum_{k=1}^{m} z^k/k,\qquad H_m=\sum_{k=1}^m1/k.
\]
It fixes zero and one and maps \(|z|\le 1+1/m\) within distance \(9/H_m\) of \([0,1]\). Indeed with \(y=e^{-2/m}z\), the numerator differs from \(-\log(1-y)\) by at most \(2e+1\). For the first \(m\) terms use \(|z|^k\le e\), \(1-e^{-2k/m}\le2k/m\). For the tail use \(|y|\le e^{-1/m}\) and compare \(\sum_{k>m}e^{-k/m}/k\) to its integral from \(m\). The logarithm has imaginary part of magnitude at most \(\pi/2\) and real part between \(-\log 2\) and \(\log(m+1)\le H_m\). The map proves existence of an expansion with constants depending only on the fixed tube width. Its degree can be impractically large.

## Boundary checks

For one vertex with diagonal \(a>0\), \(Z=1\), \(r=(1+ta r)^{-1}\), \(\Delta=-ta/2+O(t^2)\). This verifies that the diagonal contributes to the stationary term even when there is no legal pair. For two vertices with zero diagonal and edge weight \(a\), \(Z=1+ta\), both coordinates have the same scalar \(r\), and \(\Delta=(ta)^2/2+O(t^3)\). In particular each leading constant in (2) is attained in the small-\(t\) limit. For a same-color pair the \(1/2\) in \(x_{2e_i}\) cancels the \(2!\) in the labeled edge weight and gives first-order matching coefficient \(N_i(N_i-1)a_{ii}/2\), as required.
