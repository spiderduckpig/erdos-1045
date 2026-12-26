# Every local maximum uses a full cycle of diameter contacts

**Theorem 1.** For every \(n\ge3\), at every local maximum with nonzero distance product under the planar diameter bound, there are exactly \(n\) diameter pairs. They form a connected graph consisting of one odd cycle with any remaining vertices attached directly to that cycle as leaves. The multipliers of **all** diameter pairs are strictly positive.

The conclusion concerning the full count and strict positivity was proved for global maxima at orders \(n\ge1600\) by [Cinna Davis](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/). We use the [graph argument](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/graph/) and [two-motion test](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/trace/) there. The intervening argument below gives an all-order, local proof. Its main object is a second polygon whose sides are the contact forces. A strict monotonicity principle for electrical potentials lets us apply a convex polygon stress theorem to this second polygon. No lower bound on the value of a local maximum is needed.

**Theorem 2 (stress inequality).** Let \(p_1,\ldots,p_n\) be distinct planar sites of diameter one, with \(n\ge3\), every site incident to a unit pair. Suppose \(\lambda_{ij}=\lambda_{ji}\ge0\) vanish off the unit pairs and
\[
  \sum_{j\ne i}\frac{p_i-p_j}{|p_i-p_j|^2}
  =\sum_{j\ne i}\lambda_{ij}(p_i-p_j) \qquad\text{for each } i.
  \tag{1}
\]
Then for every real list \(y\),
\[
 \sum_{i<j}\lambda_{ij}(y_i-y_j)^2
 \ \le\
 \sum_{i<j}\frac{(y_i-y_j)^2}{|p_i-p_j|^2}.
 \tag{2}
\]
Equality holds exactly for \(y_i=a+b\cdot p_i\) with \(a\in\mathbb R,\ b\in\mathbb R^2\).

The term stress refers here to a real symmetric matrix that kills constants and the two lists of Cartesian coordinates. Theorem 2 says that the difference of the two graph Laplacians in (2) is a positive semidefinite stress of rank \(n-3\). Only the equality case for squared radii will be needed for Theorem 1.

## 1. Geometric and variational preliminaries

Scale the diameter bound to one. Work with the logarithm \(F=\sum_{i<j}\log|p_i-p_j|\) of the unordered product, which has the same positive local maxima. A local maximum has diameter one by dilation. Its graph of unit pairs is connected. Otherwise one component could translate freely in a neighborhood of zero. The varying part of the product would be the modulus of a nonconstant complex polynomial in the translation, contradicting the maximum modulus principle.

At any configuration where each site has a unit partner, the disk of radius one about that partner strictly exposes the site. Thus all sites are vertices of their convex hull \(P\), listed henceforth counterclockwise, and no three are collinear. There are at most \(n\) unit pairs. Indeed \(P-P\) has at most \(2n\) sides, since the exposed face of a Minkowski sum is the sum of exposed faces and each of its edge normals occurs in a summand. Every oriented unit difference is an exposed vertex of \(P-P\) by the unit disk bound. Its representing ordered pair is unique by exposure at both sites.

Two disjoint unit pairs cross in their interiors. Otherwise they would be opposite sides of a convex quadrilateral. Adding strict triangle inequalities at the diagonal intersection makes the sum of the diagonals larger than two. In a simple cycle, remove one edge \(uv\) and consider the remaining path from \(u\) to \(v\). The internal vertices alternate sides of the line \(uv\) because each edge between them crosses \(uv\). The first and last internal vertices are on the same side, as they either coincide or the end edges of the path must cross. Hence the cycle is odd. A connected graph with at most \(n\) edges has at most one cycle. If a cycle exists, an edge disjoint from its vertices would have to cross every cycle edge, inducing an impossible two-coloring by the sides of its line. This proves the stated description in the cyclic case.

The differentials of the active functions \(\log|p_i-p_j|\) are linearly independent. In a dependence, a leaf forces its edge coefficient to vanish. Peeling leaves reduces to the empty graph or a cycle, where the two incident directions at a vertex are independent. Completing these functions to local smooth coordinates gives the first-order conditions (1), with unique nonnegative multipliers. Dilation gives \(\sum_{i<j}\lambda_{ij}=\binom n2\). Also, under the contact hypothesis of Theorem 2, (1) alone forces some positive multiplier at each site, since the left side has positive component along any strictly exposing normal there.

Every bridge at a local maximum has positive multiplier. Translate one component of its deletion as above. If the multiplier were zero the log modulus of the cross polynomial would have zero differential. In a local holomorphic logarithm the leading nonconstant term would have degree \(h\ge2\). Its real part takes some positive value in every open half-plane of directions through zero, in particular the one strictly shortening the bridge. Small motions along such a ray are feasible and improve the product, a contradiction.

## 2. A four-point inequality

For sites all having unit partners and distinct \(a,b,c,d\) in boundary order, write \(d_{ij}=|p_i-p_j|\). We claim
\[
 d_{ac}d_{bd}>\max(d_{ab}d_{cd},d_{ad}d_{bc}).\tag{3}
\]
We include the geometric details, since mere convex position would be insufficient.

Enlarge the sites to a maximal compact convex set \(C\) of diameter one. This exists by the chain upper bound given by closure of the union, with every set in the chain containing the original sites. Every boundary point \(x\) has a unit partner, for otherwise one could adjoin an outside point close to \(x\), contradicting maximality. More precisely **any one** point at distance at most one from all of \(C\) is in \(C\), by taking the convex hull after adjoining it. Thus \(C\) is the intersection of unit disks centered on \(C\) and is strictly convex. For example, the midpoint of any chord of positive length lies uniformly inside every disk by the parallelogram identity. All original sites lie on its boundary.

For any unit outer normal \(v\) at \(x\in\partial C\), we have \(x-v\in C\). Indeed \(v\) lies in the cone of contact normals \(x-z\) with \(z\in C,\ |x-z|=1\). This cone is closed since the compact generating set has projection bounded below by a positive constant onto \(x-o\) for an interior point \(o\). If \(v\) were outside, separation followed by a small perturbation towards \(o-x\) would give a direction \(h\) with \(h\cdot v>0\) and \(h\cdot(x-z)<0\) for all contacts. Compactness gives a uniform strict decrease for near contacts, and slack elsewhere, so \(x+\epsilon h\) would belong to \(C\) for small positive \(\epsilon\), a contradiction. In a positive combination giving the unit vector \(v\) the coefficients sum to at least one. Each contact normal \(v_0\) satisfies
\((x-y)\cdot v_0\ge |x-y|^2/2\) for all \(y\in C\), by \(|x-v_0-y|\le1\). The same inequality follows for \(v\), proving the claim.

For two distinct boundary points rotate so \(x-y=d>0\) in complex coordinates. Write their unit outer normals as \(v=e^{i\alpha},\ w=-e^{i\beta}\), with angles in \([-\pi,\pi]\). Put
\[
 \gamma=\arcsin(d/2),\qquad s=|\alpha+\beta|/2,\quad t=|\alpha-\beta|/2.
\]
The unit partner inequalities give \(s+t=\max(|\alpha|,|\beta|)\le\pi/2-\gamma\). Consequently
\[
 1\ge |(x-v)-(y-w)|^2
   =(2\cos t-d\cos s)^2+d^2\sin^2s
   \ge 4\sin^2s,
\]
where \(2\cos t-d\cos s\ge 2\sin(\gamma+s)-d\cos s=2\cos\gamma\sin s\).
Thus \(|\alpha+\beta|\le\pi/3\). With counterclockwise arclength parameters \(r,u\), the derivatives of the boundary positions are \(iv,iw\) almost everywhere. Therefore
\[
 \partial_r\partial_u\log|x(r)-y(u)|
 =-\Re\frac{v w}{(x-y)^2}\ge \frac1{2|x-y|^2}.
\]
Integrate on the disjoint closed arcs \([a,b]\) and \([c,d]\), whose images have positive separation. Iterated integration is valid by absolute continuity of the positions and smoothness of the kernel away from coincidence. This gives \(\log(d_{ac}d_{bd}/(d_{ad}d_{bc}))>0\). Cycling the labels once gives (3).

## 3. Strict monotonicity of a boundary voltage

Set \(K_{ij}=d_{ij}^{-2}\) off the diagonal, \(L\) its weighted Laplacian, and \(D f_i=f_{i+1}-f_i\) with cyclic indices. Let \(L^+\) denote the inverse on the orthogonal complement of constants, extended by zero on constants.

**Lemma.** The matrix \(G=D^\top L^+D\) has zero row sums and strictly negative off-diagonal entries. This holds for any symmetric positive off-diagonal weights satisfying
\[
 K_{ac}K_{bd}<\min(K_{ab}K_{cd},K_{ad}K_{bc})
 \quad\text{for every cyclic quadruple }a,b,c,d. \tag{4}
\]
Condition (4) follows here from (3).

**Proof.** A column of \(D\), say column \(i\), injects one unit at \(i-1\) and takes one out at \(i\). The potential \(L^+D e_i\) is harmonic at the other sites, and its drop from \(i-1\) to \(i\) is positive by the positivity of \(L^+\) on nonconstant mean-zero vectors. Normalize by adding a constant and multiplying by a positive factor to set these endpoints at 1 and 0. Read the boundary **backwards** from \(i-1\) to \(i\), and temporarily label it \(0,\ldots,n-1\). We show the potential is strictly decreasing in this order.

For consecutive interior indices \(j,j+1\), choose positive rates \(c_j\) successively, starting with \(c_1=1\), such that
\[
 \max_{b>j+1}\frac{K_{jb}}{K_{j+1,b}}
 <\frac{c_{j+1}}{c_j}<
 \min_{a<j}\frac{K_{ja}}{K_{j+1,a}}.
 \tag{5}
\]
The strict gap follows from (4) on \(a,j,j+1,b\), valid also in reverse order. For \(n=3\) there is just one interior site. Keep the endpoints fixed and iterate the simultaneous update
\[
 f_j\longmapsto f_j+\epsilon c_j\sum_{\ell\ne j} K_{j\ell}(f_\ell-f_j)
\]
on all interior rows with \(\epsilon>0\) small enough for every diagonal entry of this stochastic matrix to be at least \(3/4\).

For two consecutive interior rows, (5) gives greater mass in row \(j\) than row \(j+1\) at each \(a<j\), and less at each \(b>j+1\). At the cut between \(j\) and \(j+1\), the respective masses on the left are at least \(3/4\) and at most \(1/4\). It follows that *every* proper nonempty initial segment has strictly greater mass in the earlier row. Summing by parts, any nonincreasing list with the fixed endpoints is sent to a strictly decreasing list. Endpoint comparisons are strict by the positive interior weights to both endpoints. Iterating from a nonincreasing list converges to the harmonic extension, since the interior submatrix has maximum row sum strictly less than one. The limit is nonincreasing, hence strictly decreasing by applying the update again.

In the original order, the entries of \(D^\top f\) are \(f_{j-1}-f_j\), all strictly negative except at \(i\). The normalization preserves their signs. This proves the off-diagonal claim, and \(D\mathbf1=0\) proves the row sums. \(\square\)

## 4. A polygon stress fact

We recall the convex polygon stress argument, cf. [R. Connelly, *Tensegrities*, Chapter 16, Theorem 16.11](https://pi.math.cornell.edu/~connelly/rigidity.chapter.16.pdf#page=18). We give the needed version to specify all signs and the strictness condition.

Let \(q_0,\ldots,q_{h-1}\) be the vertices of a strictly convex polygon in cyclic order. Let \(B\) be real symmetric with \(B\mathbf1=Bq^x=Bq^y=0\), and \(B_{rs}\ge0\) for distinct nonneighbors. Then \(B\succeq0\). If every diagonal is crossed in its relative interior by some chord \(rs\) with \(B_{rs}>0\) and endpoints strictly on opposite sides of its line, the kernel consists exactly of affine heights on the polygon.

To prove this, prescribe arbitrary heights \(H_r\). The lower hull of the lifted vertices gives a continuous convex piecewise affine interpolation, using every vertex by strict convexity of the base polygon. Triangulate its planar faces, using no extra vertices. Modulo an affine function, the interpolant is a nonnegative linear combination of the functions \(h_e\) given by positive parts of signed distances to the interior diagonals \(e\) of the triangulation. Indeed the gradient jump from negative side to positive side across each diagonal is a nonnegative multiple of its corresponding unit normal. The line of that diagonal cuts the polygon exactly in that diagonal, so the other hinge functions have no jumps across its open segment. Subtract the corresponding multiples and all triangular gradients agree.

Within a bilinear pairing \(h_e^\top B h_f\) one may independently reverse the sign convention for each hinge, since this changes it by an affine function. For distinct \(e,f\) take the two open sides pointing away from the other diagonal, possible since the diagonals do not cross. The supports at the vertices are disjoint and contain no neighboring pair between them. Indeed the endpoints of \(e\) are omitted on its selected arc and the endpoints of \(f\) on its selected arc, even if a vertex is shared. For \(e=f\), choose the opposite open arcs. Thus every such pairing is nonnegative, and each self-pairing is positive under the crossing hypothesis. This proves the assertion.

## 5. The contact force polygon

Assume (1) and the hypotheses of Theorem 2. Write \(m\) for the number of **positive** multipliers. We have \(2\le m\le n\). Take both orientations of each positive pair \(ij\), using the vector \(p_i-p_j\) for source \(i\) and target \(j\). List these vectors \(u_r\) in increasing angular order around the circle, starting at any gap. The vectors are distinct by the uniqueness in Section 1. Opposite vectors occur exactly \(m\) places apart. Write \(\lambda_r>0\) for the corresponding multipliers, repeated with period \(m\). Let \(U\) be the \(m\times n\) matrix of the first half of the list, with a \(+1\) at each source and a \(-1\) at each target. Set \(\Lambda=\operatorname{diag}(\lambda_0,\ldots,\lambda_{m-1})\). Thus
\[
 Lp=U^\top\Lambda U p. \tag{6}
\]

Define \(q_r\), with indices modulo \(2m\), by
\[
 q_{r+1}-q_r=\lambda_r u_r,\qquad q_{r+m}=-q_r. \tag{7}
\]
The opposite sides ensure closure and central symmetry after an appropriate translation. They make a strictly convex polygon. For example, project the chain after any side onto the left normal of that side. The increments after the given side are positive, then zero at the opposite side, then negative until closure, so every other vertex is strictly to the left.

Since each vector \(p_i-p_j\) strictly exposes \(p_i\), all directed sides with source \(i\) occur in a single cyclic run, and these runs are in the boundary order of the sites. This follows by rotating the exposing normal on the convex hull. Every source occurs by (1) and Section 1. Let \(t_i\) index the first side in run \(i\), so its sides start at vertices \(t_i,\ldots,t_{i+1}-1\) cyclically. Put
\[
 S=\{t_i\},\qquad S'=S+m\pmod{2m}.
\]
The first set records source changes, the second target changes. Every transition changes at least one of the two labels. Hence \(S\cup S'\) is the full vertex set and \(|S\cap S'|=2(n-m)\).

For a real height list \(H\) on the polygon, write \(H_S=(H_{t_i})_i\) and \(H_{S'}=(H_{t_i+m})_i\), with these exact site labels. A height list satisfying \(H_{r+m}=-H_r\) is called antiperiodic. Such lists are in linear bijection with arbitrary vectors \(g\in\mathbb R^m\) by setting \(g_r=H_{r+1}-H_r\) on the first half. The initial height is \(-\tfrac12\sum_r g_r\). For antiperiodic lists, summing differences over each source run gives
\[
 U^\top g=D H_S. \tag{8}
\]
Indeed the second half uses the opposite differences and reverses the orientations.

Define the following symmetric form on **all** height lists:
\[
 H^\top B H=
 \frac12\sum_{r=0}^{2m-1}\frac{(H_{r+1}-H_r)^2}{\lambda_r}
 -\frac12\left(H_S^\top G H_S+H_{S'}^\top G H_{S'}\right).
 \tag{9}
\]
It kills constants, and its matrix is invariant under the half turn. For distinct nonneighbors the entries are nonnegative, and strictly positive whenever both vertices are in \(S\) or both in \(S'\), by Section 3. On antiperiodic lists (8) turns (9) into
\[
 g^\top T g,\qquad T=\Lambda^{-1}-U L^+ U^\top. \tag{10}
\]
The coordinate heights of \(q\) are antiperiodic and correspond to the two columns of \(\Lambda U p\). These columns are killed by \(T\) since (6) gives \(UL^+U^\top\Lambda Up=UL^+Lp=Up\). Thus both coordinate heights pair to zero against every antiperiodic list. They also pair to zero against every periodic list by half-turn symmetry. Hence \(B\) kills both coordinates on the full space.

We now check the strict crossing hypothesis of Section 4. Suppose there were a diagonal with no such crossing. Every vertex strictly on either side of it belongs to \(S\) or \(S'\). A vertex on one open arc cannot share either membership with any vertex on the other open arc. Both open arcs are nonempty. Thus one consists only of vertices in \(S\setminus S'\), the other only of vertices in \(S'\setminus S\), and every shared vertex is an endpoint of the diagonal.

* If \(m\le n-2\), there are at least four shared vertices, impossible.
* If \(m=n-1\), the only shared vertices are the endpoints. They are antipodal by invariance of \(S\cap S'\). On one open semicircle there are no source changes, so all \(m\) consecutive sides from one shared vertex to its antipode have one source. These \(m\) sides represent every positive undirected pair once. This would be a full star. At its center, the unit vectors to the leaves have pairwise angular separations at most \(\pi/3\), and so lie on a single arc of length at most \(\pi/3\) (unwrap about any one of them). At an extreme leaf, the other leaves contribute strictly same-sign nonzero tangential components to the left of (1), while the center contributes zero and the right side is radial. This is impossible.
* If \(m=n\), membership is a partition. The two monochromatic open arcs have opposite colors. Whichever colors are assigned to their endpoints, each color then occupies a single cyclic block. There would be \(n\) consecutive vertices without a source change, giving \(n+1\) consecutive sides with one source, whereas a site has at most \(n-1\) partners.

Consequently \(B\succeq0\) with kernel exactly the affine heights, whose antiperiodic subspace has dimension two. Equations (9)–(10) imply \(T\succeq0\) with nullity two. For \(W=\Lambda^{1/2}U(L^+)^{1/2}\), this says \(I-WW^\top\succeq0\) with nullity two. By singular values, \(I-W^\top W\succeq0\) with the same nullity, lying in \(\mathbf1^\perp\). Congruence with \(L^{1/2}\) on this subspace shows that
\[
 P_*=L-U^\top\Lambda U\succeq0,\qquad \ker P_*=\operatorname{span}\{\mathbf1,p^x,p^y\}. \tag{11}
\]
The last identification uses (6) and noncollinearity. This proves Theorem 2.

## 6. Two tree motions and the contradiction

Return to the local maximum. Suppose the contact graph is a tree, or some multiplier vanishes. In the latter case the zero edge belongs to the unique cycle by bridge positivity. Delete **one** zero edge if necessary, leaving a spanning tree containing all positive pairs.

Write \(b_{ij}=1-\lambda_{ij}\) for every pair, including noncontacts. By unit lengths on the multiplier support, (1) in conjugate complex coordinates gives
\[
 \sum_{j\ne i}\frac{b_{ij}}{p_i-p_j}=0. \tag{12}
\]
For every complex velocity \(v\) preserving the tree lengths to first order we have
\[
 H(v)=-\Re\sum_{i<j} b_{ij}
       \left(\frac{v_i-v_j}{p_i-p_j}\right)^2\le0. \tag{13}
\]
Indeed choose \(v\) or \(-v\) so the deleted edge, if present, has nonpositive first derivative. In the smooth coordinates from Section 1 keep the tree lengths fixed, and if needed vary the deleted log length linearly with that derivative, keeping it fixed when the derivative is zero. Vary the remaining coordinates with the prescribed derivatives. This produces a feasible path for small nonnegative time with all positive-multiplier constraints fixed. The Lagrangian \(\sum_{i<j} b_{ij}\log|p_i-p_j|\) agrees with \(F\) along it and has zero gradient. Its ordinary second derivative on this velocity therefore gives (13), unchanged by the sign choice.

We apply [Davis's two motions](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/trace/), prescribing edge differences along the tree by
\[
 v_i^1-v_j^1=\mathrm i(p_i-p_j)\Re(p_i+p_j),\qquad
 v_i^2-v_j^2=\mathrm i(p_i-p_j)\Im(p_i+p_j).
\]
They exist by integration along the tree and have zero first length derivatives. Choose additive constants so
\[
 (v^1+\mathrm i v^2)/\mathrm i=p^2,\qquad
 Q=(v^1-\mathrm i v^2)/\mathrm i,\qquad \Re Q_i=y_i=|p_i|^2.
\]
Indeed the first list has differences \(p_i^2-p_j^2\) on tree edges, and the real parts of \((p_i-p_j)\overline{(p_i+p_j)}\) are \(y_i-y_j\). The two complex constants can be chosen independently in these transformed lists.

Let \(s_i=\sum_{j\ne i}\lambda_{ij}\). Factoring the sum of two squares and using (12) gives
\[
 \begin{aligned}
 0&\ge H(v^1)+H(v^2)\\
 &=\Re\sum_{i<j} b_{ij}(p_i+p_j)\frac{Q_i-Q_j}{p_i-p_j}\\
 &=\sum_i(s_i-(n-1))y_i=y^\top P_*y.
 \end{aligned} \tag{14}
\]
For the penultimate equality the coefficient at \(Q_i\) is \(\sum_{j\ne i} b_{ij}(2p_i/(p_i-p_j)-1)=s_i-(n-1)\). For the last equality use \(P_* y\) at \(i\), replacing \(y_i-y_j\) by \(2p_i\cdot(p_i-p_j)-|p_i-p_j|^2\) and applying (1).

By (11), equality must hold. Thus \(y_i=a+b\cdot p_i\), putting all sites on a circle, and \(s_i=n-1\) for every \(i\). Each site has at most two unit partners by circle intersection. A connected tree must then be a path. Its first edge has multiplier \(n-1\), forcing the second edge to have zero multiplier, contrary to bridge positivity. In the cyclic case the graph is a single odd cycle, so the successive equations for \(s_i\) force every multiplier to be \((n-1)/2\), likewise impossible under the assumption. This proves Theorem 1. \(\square\)

## Scope

In particular the number of leaves has parity opposite to the order, and an even regular polygon of order at least four cannot even be a local maximum. Theorem 1 by itself neither selects the optimal odd cycle length nor distinguishes competing positive-cycle stationary points. The exact per-order value rule in [MATRICES.md](MATRICES.md) is independent of these theorems.

## Independent checks and reproducibility

**A second proof of the sign in Section 3.** Keep the backward order and normalized endpoints fixed. Replace \(K_{ab}\) off the diagonal by \(K_{ab}^{\,t}\) for \(0\le t\le1\), and call the interior potential \(f(t)\). This is analytic in \(t\) by the positive definite Dirichlet matrix. At zero all interior entries are \(1/2\). Differentiating the equations and taking the difference between two consecutive interior rows \(j,j+1\) gives
\[
 n(f'_j(0)-f'_{j+1}(0))
 =\frac12\log\frac{K_{j0}K_{j+1,n-1}}{K_{j+1,0}K_{j,n-1}}>0 .
\]
Thus the order is strict at small positive \(t\). A first loss of strictness at some positive \(t\) would give two equal consecutive interior entries. They remain strictly between the endpoints by the maximum principle. At their common value \(v\), harmonicity says that each row's positive weighted sum of \(f_a-v\) over earlier sites equals the negative of its sum over later ones. In passing from the later row to the earlier, every ratio of weights on the left is strictly larger than every ratio on the right by (4) raised to power \(t\). Both sums have nonzero magnitude since the endpoints are fixed. Equality of the sums cannot hold for both rows, a contradiction.

**The sharp case in (14).** In boundary order take \((3/4,-\sqrt7/4),(1,0),(0,0),(1/4,-\sqrt7/4)\). This is a stationary unit tree with multipliers 3 on both diagonals and 0 on the middle edge joining the second and third sites. It is cocircular. Equation (14) vanishes, and the individual motions give \(-7/8,7/8\). Thus it would be incorrect to assume that the trace is strictly positive on every stationary tree. The local bridge argument handles this issue. The file [saturation_exact.py](saturation_exact.py) reconstructs the two polygon matrices for this example and for the unit equilateral triangle with a midpoint leaf. It checks the matrix identities, signs, nullity via exact leading minors, and both separate tree variations over quadratic fields. See [the exact output](saturation_exact.log).

**Floating-point cross-check.** [saturation_audit.py](saturation_audit.py) independently extracts the contacts and oriented labels from plane positions, calculates \(G\) by solving linear systems, constructs (9) directly and compares (10), the spectra on both polygons, the crossing condition for every diagonal and, on positive trees, the two motions. All strict voltage checks passed on 141 nonstationary configurations, orders 4 to 16. The minimum tested voltage drop was about \(1.75\cdot10^{-11}\). There were 48 accepted stationary samples, counting repeats, including 31 with \(m=n\), 9 with \(m=n-1\), and 8 with \(m=n-2\). See [the output](saturation_audit.log). These checks are diagnostic only.

Run with single-threaded numerical libraries in this directory.

~~~powershell
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:MKL_NUM_THREADS="1"
uv run --offline --no-project --managed-python --python 3.14 saturation_exact.py
uv run --offline --no-project --managed-python --python 3.14 saturation_audit.py
~~~
