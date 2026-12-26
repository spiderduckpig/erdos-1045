# A global certificate for a diameter graph at orders six through fourteen

## Theorem

The maximum at \(n=10\) and diameter two is achieved by a unique configuration up to isometry and labels. Its diameter graph is a seven-cycle with three pendant edges. The three paths along the cycle between successive attachment sites have lengths \(3,3,1\). The configuration has a reflection. Its ordered product satisfies
\[
 \begin{split}
 |\log(M_{10}/10^{10})-0.22474582660431496137862648323404|&<3\cdot10^{-32},\\
 |M_{10}-12520044495.237696740862134541194|&<10^{-20}.
 \end{split}
\]
An exact specification by the enclosed root and the product at that root is in Section 7.

This is a computer-assisted proof. It uses the all-order local theorem [SATURATION.md](SATURATION.md). The new comparison is global on an entire graph at once. It uses a finite number of scalar log-sine inequalities and **one** positive definite matrix test per graph. There is no sampling of the configuration domain in the proof. The independent verifier is [verify_sine.py](verify_sine.py) with data [sine10.json](sine10.json) and output [verify_sine.log](verify_sine.log). These two inputs and python-flint suffice to reproduce the numerical part of the proof.

The comparison applies at any n when data satisfying its tests can be found. Sections 8 through 10 cover the other four orders, including twelve. [Liu's proof through nine](https://doi.org/10.5281/zenodo.23433568) uses spanning-tree charts. [Hu's eventual theorem](https://github.com/Rogerhu12/Erdos1045/tree/278303faeaad3d74b9e6eac8a82e2fe51e390a28) establishes the general proposed graph and uniqueness at sufficiently large even orders. The material here needs neither theorem. For one rule giving the even values at every order see [ROOT.md](ROOT.md).

## 1. Coordinates and the domains covered

Normalize the diameter to one, writing \(p_i\) for the sites. The product is then restored to diameter two by
\[
       \mu=\log(\Delta/n^n)=2F+n(n-1)\log2-n\log n,\qquad
       F=\sum_{i<j}\log|p_i-p_j| .                                            \tag{1}
\]
At a maximum the sites are distinct and exactly n unordered pairs are contacts of length one. The contact graph is an odd cycle with pendant edges. We recall why an abstract graph fixes all the ordering data needed here.

Write the directed unit differences around the unit circle, in increasing argument. They are the vertices of the difference polygon. Indeed, there are \(2n\) exposed unit vectors, each with unique endpoints, and at most \(2n\) sides in that polygon. As the supporting direction turns, the source and target each go around the strictly convex vertex list once in boundary order. At every transition exactly one endpoint advances one site, since there are only \(2n\) advances altogether. A half-turn interchanges source and target. Between successive changes of which endpoint advances, one vertex stays fixed. Each maximal block of advances with a fixed center sweeps all the contacts of that center, from its first to its last partner. Nonleaf vertices are precisely the centers of such blocks, once as source and once as target in a full turn. Indeed the support directions of one vertex form an interval, so its appearances are consecutive. A contact at a change of blocks joins two nonleaf vertices, hence is a cycle edge. Conversely at a cycle edge the preceding and following changes must be different. If the same endpoint advanced both times, its intermediate site would have only one partner.

Choose a half-turn beginning at a change of blocks. There are h blocks, where h is the cycle length. Their lengths \(c_0,\ldots,c_{h-1}\) are positive, have sum n, and a block of length \(c_j\) contains \(c_j-1\) leaves. The consecutive centers follow the cycle. Choosing the start and possibly reflecting lets us use just one list c per dihedral orbit. If necessary start on the opposite half-turn to choose the initial sign. This argument includes \(h=3\). No assumption about a perfect matching is being made.

Set \(J_j=\sum_{r<j}c_r\), \(I_j=\{J_j,\ldots,J_{j+1}-1\}\), and
\[
 t_0=0<t_1<\cdots<t_{n-1}<t_n=\pi,\quad
 q_l=t_{l+1}-t_l,\quad u_l=e^{it_l},\quad
 A_{J_j}=(-1)^j,\quad A_l=0\text{ otherwise}.
\]
Extend \(u_{l+n}=-u_l\) and extend q periodically. Label the cycle vertices by \(P_j\), with \(P_0=0\) and
\[
 P_{j+1}=P_j+(-1)^j u_{J_j},\qquad
 \sum_{l=0}^{n-1} A_l u_l=0.                                                  \tag{2}
\]
The sites of block j in order are \(P_{j+1}-(-1)^j u_l\), \(l\in I_j\). The first is \(P_j\). Continuing to \(J_{j+1}\) would give \(P_{j+2}\). Thus the boundary list is the blocks of sites taken with j advancing by two modulo h, beginning at 0. Each boundary edge corresponds to one gap \(q_l\), and its vector is an increment \(u_{l+1}-u_l\) up to sign. The sum of the q in any block is at most \(\pi/3\), by the chord between the first and last partner of its center. When \(h=3\), each block sum is exactly \(\pi/3\).

Call a set of consecutive boundary edges usable if their gap indices in order, starting at the first index, increase strictly modulo n within one length-n list. Use these consecutive lifts of the indices. The edge vectors on such an arc are a **common sign** times the selected \(u_{l+1}-u_l\). This follows from the half-turn order. For the finite check the verifier also tests the individual integer linear identities up to that common sign modulo (2). For a usable set of slots K put
\[
                     S_K=\frac12\sum_{i\in K}q_i .
\]
An individual contiguous interval inside one block gives \(S_K\le\pi/6\). For any usable arc one has \(S_K\le\pi/3\). To see this let T be the total angular span from the beginning of its first gap through the end of its last gap, so \(T\le\pi\). The vector sum over all these slots has length \(2\sin(T/2)\). The omitted slots have sum of length at most \(2\sin((T-2S_K)/2)\). Indeed they are integrals of \(ie^{it}\) on a set of that measure, and projection on the resultant direction is maximized on a centered interval. Consequently the chord length is at least
\[
        2\sin(T/2)-2\sin((T-2S_K)/2)\ \ge\ 2-2\cos S_K .
\]
It is also at most one, as required. These upper bounds are used only on true feasible configurations.

## 2. Ways to bound a chord

A main point of the certificate is the choice between two **exact** formulas for a chord length d. Write
\[
              d^2=D^2(1-T),\qquad T=\sum_l t_l' .
\]
Here \(t_l'\) denotes a loss term, unrelated to the direction coordinates \(t_l\). Each loss term in a nonempty sum is positive and \(T<1\). We may also use the bound \(\log d\le0\) directly.

### A. Inserting skipped gaps

Let K be the selected slots of a usable arc for the chord. Start by placing the selected gaps consecutively, taking \(D=2\sin S_K\). Then insert the skipped angular gaps in any order. A gap here means a maximal missing interval between consecutive selected slots, with half-length G. To insert it, rotate everything to its right by \(2G\). Just before insertion, consider the consecutive blocks of selected slots, cut at every earlier insertion and now also at the new insertion. Each is a circular arc of unit radius before taking its chord.

Take every pair of such blocks with one to the left of the insertion and one to the right. Let X,Y be their respective half-lengths, and let H be the angle between the directions of their chords before the rotation, plus G. Equivalently H is X plus Y plus G plus the full lengths of all intervening selected slots and all earlier inserted gaps between the two blocks. Thus \(0<H<\pi\). In the squared length of the vector sum this pair loses
\[
        2(2\sin X)(2\sin Y)\big(\cos(H-G)-\cos(H+G)\big)
         =16\sin X\sin Y\sin G\sin H .
\]
These are all changes at this insertion. Telescoping gives the formula above with one term per such pair at each insertion,
\[
          t_l'=\frac{4\sin X\sin Y\sin G\sin H}{\sin^2 S_K}.                    \tag{3}
\]
There is no loss term if no gaps are skipped. The verifier checks that every X,Y,G and every half-length used in H is a usable \(S_L\). In particular the decomposition of H is a linear form with coefficients \(0,1/2,1\) in q.

### B. Three unit segments

Suppose, using lifts as above, that the chord vector is
\(\pm(u_a-u_b+u_c)\) for \(a<b<c<a+n\). Both intervening slot ranges must each be contained in a single block modulo n. With X,Y their half-lengths, direct expansion gives
\[
       D=1,\qquad T=t_1'=8\sin X\sin Y\cos(X+Y).                               \tag{4}
\]
Here \(X,Y\le\pi/6\). This is especially useful for a chord close to being a diameter. It replaces the accumulated cost of many skipped intervals by that of a single small loss. All three-vector identities used are checked with integer coefficients modulo the closure vector A.

### Q. Smooth bound from an arbitrary path

One additional option saves the sine terms on chords close to a diameter. It is used in the fourteen-point extension. Let \(d\) be the distance from boundary vertex i to boundary vertex \(i+k\), taking labels modulo n. Use their difference in that order, end minus start, formed by (2) and the site formula of Section 1 as \(\sum D_j u_j\). To the vector D add any rational multiple of A. This does not affect the chord for a closed configuration. Denote the new vector by E and put \(d_*^2=|\sum E_j u_j^*|^2>0\). Apply
\[
 \log d\le \log d_*+\frac{d^2-d_*^2}{2d_*^2},\qquad
 d^2=\sum_j E_j^2+2\sum_{j<l} E_jE_l\cos(t_l-t_j).
\]
For \(j<l\) put \(a=t_l^*-t_j^*\), \(z=t_l-t_j\), \(p=E_jE_l/d_*^2\). Ignore a zero p. Bound \(p(\cos z-\cos a)\) above by
\[
 -p\sin a\,(z-a)+p\,\frac{\cos b-\cos a+(b-a)\sin a}{(b-a)^2}(z-a)^2.
\]
Use \(b=\pi/3\) times the lesser of three and the number of blocks meeting \([j,l)\) if \(p>0\). If \(p<0\) use \(b=\pi/3\) times the greater of zero and three minus the number of blocks meeting the complementary interval. These are an upper and a lower bound on z respectively. Indeed the second derivative \(-\cos z\) is increasing on \([0,\pi]\), so the second divided difference increases with its endpoint. Near coincident arguments one can use half the second derivative at the larger argument for \(p>0\), the smaller for \(p<0\). This gives the constant, gradient and quadratic terms of a global upper bound directly. In (7) below, the quadratic term in this display is subtracted from M and no \(W_K\) is used. Both steps have exact first-order agreement at the reference.

## 3. Turning the formulas into global bounds

Fix a positive reference vector \(q^*\) summing to \(\pi\). It need not close for a graph whose maximum is being excluded. Use a star to denote reference values and put \(x=q-q^*\). For any occurrence of (3) or (4) choose a rational \(r\ge0\). At \(r=0\) simply use \(\log d\le\log D\). For \(r>0\), check \(T^*<1\), let
\[
     R=1+(r-1)T^*,\qquad b_l=\frac{r(t_l')^*}{2(1-T^*)}.
\]
The following bound is used globally:
\[
 \log d\ \le\
 \log D+\frac12\log\frac{1-T^*}{R}
       +\sum_l b_l\log\frac rR
       -\sum_l b_l\log\frac{t_l'}{(t_l')^*}.                                 \tag{5}
\]
Indeed the function \(\log(1-\sum_l e^{y_l})/2\) is concave on its convex domain, by composition or differentiation. Use its tangent at \(e^{y_l}=r(t_l')^*/R\). At \(r=1\) both value and first derivative agree with the original chord expression at the reference. At an empty sum use the exact \(\log D\).

Here and throughout a bound on an expression is required only where the original chord and the formulas in use are defined. These conditions hold for any feasible configuration in the graph. For a contact we may add **any nonnegative multiple** of its log length, equal to zero, and apply (5). For each noncontact the method uses a convex combination of the bounds, including the optional bound zero. This provides flexibility to control all first and second order terms at once.

## 4. The scalar inequalities

For \(a,z>0\) and, where needed, both less than \(\pi\), write
\[
 \Phi(y)=y-1-\log y,\quad
 B(a,z)=\log\frac{\sin a}{\sin z}+(z-a)\cot a,\quad
 C(a,z)=\log\frac{\cos a}{\cos z}-(z-a)\tan a .
\]
Use C only at angles below \(\pi/2\). Define
\[
 \begin{split}
 L(a,b)&=\frac{B(a,b)}{(b-a)^2},\\
 U(a,b)&=\frac{B(a,b)-\Phi(b/a)}{(b-a)^2},\\
 V(a,b)&=\frac{C(a,b)}{(b-a)^2}.
 \end{split}
\]
Use continuous values at coincident arguments. The following bounds hold:
\[
 \begin{array}{ll}
 B(a,z)\ge L(a,b)(z-a)^2 & (0<z\le b,\ \max(a,b)<\pi/2),\\
 \Phi(z/a)+(z-a)^2/6\le B(a,z)
       \le \Phi(z/a)+U(a,b)(z-a)^2 & (0<z\le b,\ \max(a,b)<\pi),\\
 C(a,z)\le V(a,b)(z-a)^2 & (0<z\le b,\ \max(a,b)<\pi/2),\\
 B(a,z)\le \Phi(z/a)+\Phi((\pi-z)/(\pi-a))
                         +0.117(z-a)^2 & (0<a,z<\pi).
 \end{array}                                                                 \tag{6}
\]
For the first three, the divided differences are integrals of the corresponding second derivative at \(a+t(z-a)\) with weight \(1-t\) on \([0,1]\). The derivatives are \(\csc^2 u,\ \csc^2 u-1/u^2,\ \sec^2 u\), respectively decreasing, increasing, increasing on the indicated domains. The second has minimum limiting value \(1/3\), by the partial fraction expansion of \(\csc^2 u\), pairing denominators \(k\pi\pm u\). In the last line remove both endpoint poles. The remaining series has positive second derivative as a sum of reciprocal squares, is symmetric about \(\pi/2\), and attains its maximum on the closed interval at either endpoint. This maximum is \(1/3-1/\pi^2<0.234\). This proves (6). When the arguments of L, U, V nearly coincide the verifier uses the weaker endpoint value of half the corresponding second derivative, evaluated at the larger argument. The monotonicities justify this replacement.

Write \(B_K=B(S_K^*,S_K)\) and \(s_K=\nabla S_K\) in gap coordinates. The final form of the summed upper bound before the matrix test is
\[
                      F\le c+g\cdot x - x^\top Mx -\sum_K W_K B_K.            \tag{7}
\]
Here c in (7) is a scalar, distinct from the list of block lengths. The following accounting describes precisely how the bound is formed. The weights assigned to a whole chord term multiply every entry it contributes.

* Record the reference value of (5) in c, and its gradient in g. A term \(w\log\sin S_K\) contributes \(w\cot(S_K^*)s_K\) to g and w to \(W_K\), by exact expansion. This applies to either sign of w. It handles \(\log D\), and the X,Y,G and denominator terms in (3), as well as X and Y in (4).
* In (4), for H equal to \(X+Y\), the remaining expression has a term \(-w\log\cos H\), \(w\ge0\). Its gradient contribution is \(w\tan H^*\,\nabla H\). Subtract \(w V(H^*,\pi/3)\nabla H\nabla H^\top\) from M by (6).
* In (3), the remaining term \(-w\log\sin H\), \(w\ge0\), contributes gradient \(-w\cot H^*\,\nabla H\). To pay for the positive remainder \(w B(H^*,H)\), write \(H=\sum a_K S_K\) with the coefficients 1 and 2 described in Section 2. By convexity,
  \[
        \Phi(H/H^*)\le\sum_K \frac{a_K S_K^*}{H^*}
                   \left(B_K-\frac{(s_K\cdot x)^2}{6}\right).                \tag{8}
  \]
  Deduct the corresponding coefficients times w from \(W_K\) and add the corresponding quadratic rebates to M. For \(H=\sum_i v_i q_i/2\), \(v_i\in\{0,1,2\}\), its upper bound b is \(\pi/6\) times the sum of the three largest block maxima of v, since every block sum is at most \(\pi/3\) and the total is \(\pi\). If \(b<\pi\), subtract \(w U(H^*,b)\nabla H\nabla H^\top\) from M. If \(b=\pi\), instead subtract \(0.117w\nabla H\nabla H^\top\) and also use (8) on \(\pi-H=\sum(2-v_i)q_i/2\) with singleton slots.
* We can transfer the cost of one \(B_K\) to smaller sets. If K is the disjoint union of usable sets X and Y, apply the upper bound in (6) with \(a=S_K^*\), b the upper bound of Section 1 and \(z=S_K\), then (8) with \(H=S_K\) and \(S_K=S_X+S_Y\). This pays for any nonnegative multiple of \(B_K\). In (7) it increases \(W_K\), subtracts the indicated proportions from \(W_X,W_Y\), and changes M by both the upper error and the two rebates. The operation is valid irrespective of the current signs of the weights.
* For a losing graph only, one may use a different origin of the quadratic lower bound on part of the positive sine cost. Choose \(w>0\) and \(0<z<\pi/2\). Write \(a=S_K^*, b\) for its upper bound on configurations, \(L=L(z,b)\). Withdraw w from \(W_K\). Add \(w(B(z,a)-L(a-z)^2)\) to c, \(w(\cot z-\cot a-2L(a-z))s_K\) to g and \(wL s_K s_K^\top\) to M. Indeed, apply \(\log\sin S_K\le\log\sin z+\cot z(S_K-z)-L(S_K-z)^2\) in place of the original sine term. Subtract the old constant and gradient contributions that had been included in (7).
* At the end every \(W_K\) must be nonnegative, except that on a fixed block in a triangle case \(B_K\) is identically zero. The three block sums at the reference in that case are also fixed at \(\pi/3\). Apply the first bound in (6) to put the remaining costs into M, adding \(W_K L(S_K^*,b)s_Ks_K^\top\).

## 5. Using closure

The following additional terms vanish exactly on every feasible vector. Choose any pivot, either a cycle corner or the average of the h corner directions in angle coordinates. Put \(d_i=t_{J_i}-t^*_{J_i}\) and let \(d_p\) be the chosen pivot of these differences. Write \(y_i=d_i-d_p=r_i\cdot x\). For any angle \(\theta\), put \(v_i=(-1)^i e^{i(t^*_{J_i}+\theta)}\). Closure gives
\[
                         \sum_i \Re(v_i e^{iy_i})=0.                          \tag{9}
\]
Each summand is bounded above by \(\Re v_i-(\Im v_i)y_i+E_i y_i^2\), where for \(|y_i|\le b_i\)
\[
   E_i=\min\left\{\frac12,-\frac{\Re v_i}{2}
         +\frac{|\Im v_i|b_i}{6}+\frac{(\Re v_i)_+ b_i^2}{24}\right\}.
\]
This follows from Taylor's theorem and \(0\le \cos y-1+y^2/2\le y^4/24\). To bound \(|d_i-d_j|\) set \(l=|i-j|\). The angle of the l intervening blocks lies between
\(\pi\max(0,1-(h-l)/3)\) and \(\pi\min(1,l/3)\). Use the larger endpoint deviation from the reference angle, then average the bounds for a mean pivot. Add any nonnegative multiple of the right hand upper bound in (9) to (7), accounting for its constant, linear and quadratic terms. The data use \(\theta=a\pi/6\) for integers a.

For a losing graph at order ten, let \(\mu_0=22469/100000\) and \(F_0=(\mu_0+n\log n-n(n-1)\log2)/2\). It suffices to check
\[
         \begin{pmatrix}B^\top M B&-B^\top g/2\\
                     -g^\top B/2 & F_0-c\end{pmatrix}\succ0,                 \tag{10}
\]
where B has columns spanning gap changes with total zero. At \(h=3\) also fix the three block sums. Indeed (7), after the final costs have been put into M, gives \(F<F_0\) on that whole graph.

For the winning graph take a rigorously enclosed closed stationary reference and use \(r=1\) everywhere with no displacement of the quadratic lower bound and no direct zero bound on noncontacts. Thus (7) attains equality there. The differential g restricted to the closure manifold vanishes there, since (5) has first-order agreement for every representation used. The transfer errors and the quadratic estimates vanish to second order. In the variables \(t_1,\ldots,t_{n-1}\) the closure derivative has rank two because any two distinct nonzero corner indices give independent unit vectors. Thus, on the space of changes with total gap zero, the linear part can be written as
\[
        g\cdot x=\Re\left[\beta\sum_j(-i) A_j u_j^*(t_j-t_j^*)\right]
\]
where the real part applies to the **whole product**. Solve the two real equations in \(\beta\) given by \(j=J_1,J_2\), with left sides \(g_{j-1}-g_j\), using the enclosure of the stationary point. By (2) at both configurations and the exponential Taylor remainder, this linear expression is at most
\[
                        \frac{|\beta|}{2}\sum_{j:A_j\ne0}(t_j-t_j^*)^2 .
\]
Deduct the corresponding matrix from M and check
\[
                              B^\top M B\succ0.                              \tag{11}
\]
It proves the **strict global bound on the whole winning graph** away from \(q^*\).


## 6. Certificate specification and evidence

The data are integer JSON. Each graph row contains the list of block sizes, a positive denominator \({\tt den}\), numerators of \(t_1^*,\ldots,t_{n-1}^*\), and a list of weights. At \(h=3\) use the exact corner angles \(j\pi/3\) instead of their tabulated approximations. In the winning graph the row gives a seed for the enclosure in Section 7. In each record the first integer is the numerator of a positive weight with the same denominator. The remaining entries are as follows.

* A has a boundary start i, a number k of edges, \(100r\) and the zero-based index of the permutation of missing intervals, in lexicographic order from the arc start, to use in (3).
* B has i, k, \(100r\) and the two slot ranges in (4).
* Q has i and k followed by the numerator and positive denominator of the multiple of A.
* F has i and k and uses only \(\log d\le0\).
* T has the three slot sets \(K,X,Y\) for a transfer in Section 4.
* Z has the slot set K and the integer j for a displaced quadratic bound with \(z=jS_K^*/100\).
* C has the pivot index (h means average) and a for (9).

Each label or slot index starts at zero. The verifier enumerates the graph lists independently, by all masks of \(n-1\) breaks of n into positive parts and dihedral reduction. It checks the pairs, unit relations and required angular orders by integer operations. The total coefficients of the bounds on each noncontact must be exactly one. For the winning case every noncontact uses only a first-order tight bound, and all added contact estimates are also tight to first order. The verifier works with Arb real and complex balls at 200-bit precision. Its positive definiteness test is elimination with positive pivots after subtracting \(10^{-6}\) times the identity in the displayed basis. The gap basis uses differences of coordinate unit vectors from the last unit vector, or from the last unit vector in each block if \(h=3\). The code verifies the winning correction \(|\beta|<10^{-6}\) and uses its actual upper bound, about \(8.28\cdot10^{-11}\), in (11).

For the ten-point file the graph count is 33. The totals are 984 uses of A, 284 of B, 40 of C, 489 of T and 18 of F. The SHA-256 of the input data is
~~~text
3bbec60dfc2fa83f45a29d45b735a70c316f4933a3077f8473c50d70b9a9baca
~~~
The proof check is

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 verify_sine.py
~~~

The generating computation is separate and does not need to be trusted. [make_ten.py](make_ten.py) uses the numerical angle estimates of [cycle.py](cycle.py) and a linear program with successive quadratic-form constraints from [sincert3.py](sincert3.py). It rounds the weights and repairs the integral sum at each noncontact. To try generating new data without modifying the supplied certificate, from this directory use

~~~powershell
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:MKL_NUM_THREADS="1"
uv run --offline --no-project --managed-python --python 3.14 make_ten.py new10.json
uv run --offline --no-project --managed-python --python 3.14 verify_sine.py new10.json
~~~

The verifier never calls that computation or imports its code.

## 7. Exact stationary root and conclusion

The winning graph has
\[
                   c=(1,1,2,1,1,2,2).
\]
Use (2) and the site formulas in Section 1, continuing those formulas off closure by the indicated successive sums. Write every noncontact difference in a fixed orientation as \(D_e=\sum b_{ej}u_j\). Use its derivative ratios \(r_{ej}=b_{ej}u_j/D_e\). In the pinned coordinates solve (2) and
\[
              -\Im\left(\sum_e r_{ej}-\lambda A_j u_j\right)=0
                 \quad(1\le j<n),\qquad
                \lambda=\lambda_1-i\lambda_2 .                                \tag{12}
\]
These are precisely the two closure equations and the stationarity equations for the unordered log objective on closure. The reference is obtained as follows. Start at the decimal input angles and estimate the two real multiplier variables using the equations at \(J_1,J_2\). Refine by three ordinary Newton iterations, taking dyadic ball midpoints each time. Denote the last point by y. Use the closed cube of sup radius \(10^{-36}\) about y. The verifier supplies an exact dyadic specification of the center at its stated arithmetic precision and proves existence and uniqueness in this cube.

Indeed let f be this system, J its Jacobian and \(D=J(y)^{-1}\). The code checks
\[
     \|D f(y)\|_\infty<10^{-37},\qquad
     \sup_{\text{cube}}\|I-DJ\|_{\infty\to\infty}<1/10 .
\]
The Jacobian of the nine angle equations in the angle variables is the real part of
\(\sum_e r_e r_e^\top-\operatorname{diag}(\sum_e r_e-\lambda A u)\)
on those coordinates. The other two columns are \(\Im(Au),-\Re(Au)\), and the last two rows differentiate closure. Thus the Newton map with D fixed maps the cube into itself and is a contraction. The enclosed solution has all turns positive and all noncontact distances strictly between zero and one. Its \(\mu\) in (1) is strictly above \(\mu_0\). The numerical starting point and the Newton iterations construct the cube only. All claims about it are verified afresh by interval arithmetic.

The exact value is \(2^{90}\prod_{e\ {\rm noncontact}}|D_e|^2\) evaluated at this root. For identification, its angles starting after zero are approximately
\[
\begin{split}
 &0.296730079060564,\quad 0.631749726001694,\quad 0.925079855549305,\\
 &1.218409985096917,\quad 1.553429632038047,\quad 1.850159711098611,\\
 &2.173183393848258,\quad 2.495876182344202,\quad 2.818568970840147 .
\end{split}
\]
By (10) every other graph is strictly worse. By (11) every different angle list on this graph in the canonical orientation is strictly worse as well. These angle data reconstruct all positions up to isometry. The cycle with these attached leaves has a reversal preserving the attachment pattern. Reflecting and relabeling by that reversal gives another optimizer with the same oriented pattern, hence the same normalized configuration. The resulting nonidentity orientation-reversing isometry of the finite set is a reflection. This proves the theorem.


## 8. The fourteen-point maximum

**Theorem.** At \(n=14\) the unique maximizer up to isometry and labeling has an eleven-cycle of diameters with three leaves. Between successive attachment sites the path lengths along the cycle are \(5,3,3\). There is a reflection, and the ordered product at diameter two satisfies
\[
\begin{split}
 |\log(M_{14}/14^{14})-0.23589097319761237642144226186948|&<3\cdot10^{-32},\\
 |M_{14}-14068203682041483.1114060247209934|&<2\cdot10^{-16}.
\end{split}
\]

Use the proof of Sections 1–7 at n equal to 14 with thirteen variable angles in (12), \(\mu_0=23588/100000\), and the winning list
\[
                    (1,1,1,1,2,1,1,2,1,1,2).
\]
The exact maximum is \(2^{182}\prod_{e\ {\rm noncontact}} |D_e|^2\) at the unique root of (12) in the certified cube determined by the winning row. For identification, its first three nonzero angles are approximately \(0.225719546375809,\ 0.449973812151338,\ 0.674228077926868\). The dihedral reversal of the pattern gives a reflection by the same uniqueness argument as for ten. The unique path of length five precludes an additional rotation.

The independent numerical proof uses [verify_sine.py](verify_sine.py) with [sine14.json](sine14.json). The SHA-256 of the latter is
~~~text
ea92d731cb4e2b9218357d67a34bd48ff29efd3c624dbae3907a2248e5b8f309
~~~
The [verification log](verify_sine14.log) records all 324 dihedral graph classes, 20510 A terms, 4475 B, 396 C, 10617 T, 691 F, 5562 Z and 1051 Q. In particular the script checks that every noncontact coefficient sum is exactly one, and on the winning row there is no F or Z and every A or B term has \(r=1\). A Q term is automatically tangent on the closed reference. The closure correction is below \(1.04\cdot10^{-10}\).

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 verify_sine.py sine14.json
~~~

The exploratory data generation used [make_reduced.py](make_reduced.py) with argument 14, followed by [finish14.py](finish14.py) to find the remaining six rows by imposing zero linear residual. Those scripts are not needed for verification. The result is a direct application of the quadratic comparison on each graph, with the new smooth cosine bound Q handling some chords whose insertion estimates were too costly.

## 9. Independent base cases and the triangular chamber

The same proof and verifier now also cover the previously known maxima at six and eight. This tests the triangular winning chamber, including a constraint that simplifies there. The four and eleven graph classes use respectively
\[
   (n,c,\mu_0)=(6,(2,2,2),27066/100000),
             \quad (8,(1,1,2,2,2),22351/100000).
\]
Use (12) on the \(n-1\) free angles and the corresponding winning row in [sine6.json](sine6.json) or [sine8.json](sine8.json). For a triangular winner \(t_{J_1}=\pi/3,\ t_{J_2}=2\pi/3\) by closure and monotonicity. Every allowed displacement of the q gaps has sum zero on each of the three blocks. Thus **the exact linear term already vanishes on the whole affine chamber** by the first-order stationarity argument. The extra closure-curvature payment is identically zero, regardless of the magnitude of the two coefficients representing that linear term. The verifier checks the cumulative sums on the block basis, then uses zero correction in this case alone. In the other winning chambers it checks the original correction bound.

At six symmetry and uniqueness force the leaves to be the three arc midpoints. There are six unit distances, six with square \(2-\sqrt3\) and three with square \(2(2-\sqrt3)\). Hence \(M_6=2^{33}(2-\sqrt3)^9\). At eight the exact answer is \(2^{56}\) times the product of the nonedge squared distances at the enclosed stationary point. Its normalized log is \(0.223520960260768526178067509028407\ldots\).

The single command below checks every even order from 6 to 14. All 473 graphs passed in [verify_even.log](verify_even.log). The graph counting, exact winner tangencies, stationary enclosures and uniqueness tests share the same code for all five orders. For the two base cases the discovery code was [make_sine.py](make_sine.py) with search(6,name='sine6.json') and search(8,name='sine8.json'). These cases require no appeal to earlier computer-assisted proofs.

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 verify_even.py
~~~

## 10. The five winning lists in the common labeling

For completeness the order-twelve input in [verify_even.py](verify_even.py) is
\[
             (n,c,\mu_0)=(12,(1,1,2,1,1,2,1,1,2),25473/100000).
\]
It uses the same verification as Section 7 with eleven free angles and the data [sine12.json](sine12.json). The root procedure there and inequalities (10) and (11) prove existence and strict uniqueness in the normalized chamber. The separate scalar equation for this case is optional.

Here is the explicit correspondence of all five winning lists with [ROOT.md](ROOT.md) and [CORE.md](CORE.md). In the walk of CORE Section 1, starting at an oriented opposite pair, a plus slot advances source then target, a minus slot target then source. Thus there are two consecutive advances of the same label exactly at sign changes. There is never a block longer than two. Between changes separated by r slots, the two blocks of length two have \(2r-2\) singleton blocks between them. For the three balanced lengths \(b,m-2b,b\) of ROOT these are precisely the five winning lists c above, up to the choice of start and direction. Conversely the ordered sequence of blocks reconstructs the full list of advances once the starting label to advance is specified. The other choice is obtained by going to the antipodal half-turn because there are an odd number of blocks. This fixes the contact pattern in cyclic labeling, including all the opposite pairs. In comparing two optimizers with the same labeled pattern one may start at the very same labeled contact in both, using the same reindexing and any required reversal for both. Their normalized ordered gap lists coincide by (11). Undoing this common choice proves uniqueness at fixed cyclic labels up to translation and rotation.
