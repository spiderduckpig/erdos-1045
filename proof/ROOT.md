# A single exact rule for the even values

The classification proved in the companion notes has two parts. In boundary order there is one winning contact pattern up to the dihedral action, and **at fixed ordered pattern there is one winning geometry** up to translation and rotation. This permits an algebraic rule using just the directions of the contacts in a sector. It has \(\frac n2-2\) free real coordinates at \(n\equiv2,4\bmod6\), and \(\frac n6-1\) at \(6\mid n\). The rule below compares only a finite set of real algebraic numbers. It gives the maximum at every even order without a list of root enclosures or an order-dependent choice of local chart.

### Orders two and four

At two \(M_2=4\). For four first scale the diameter to one. SATURATION gives an equilateral triangle with one further vertex on a circular arc about one of its vertices. At angle \(t\in(0,\pi/3)\) along this arc the remaining two distances are \(2\sin(t/2)\) and \(2\sin((\pi/3-t)/2)\). The product is uniquely largest at \(t=\pi/6\) by the cosine difference formula. Scaling back,
\[
                         M_4=2^{12}(7-4\sqrt3).
\]

## 1. The inputs for \(n=2m\ge6\)

Set \(b=\lfloor(m+1)/3\rfloor\). Form a list \(\sigma_0,\ldots,\sigma_{m-1}\) of b plus ones, \(m-2b\) minus ones, b plus ones. Extend by \(\sigma_{j+m}=-\sigma_j\). Define the coefficients
\[
                c_{2j}=-(\sigma_{j-1}+\sigma_j),\qquad
                c_{2j+1}=2\sigma_j .
\]

We specify n complex numbers \(U_0,\ldots,U_{n-1}\), extended by \(U_{n+k}=-U_k\). Always \(U_0=1\). Each free pair of real variables will satisfy \(x_j^2+y_j^2=1,\ y_j>0\) and give \(U_j=y_j+\mathrm i x_j\).

* If \(6\nmid n\), take \(d=m-1\) free pairs. Require
\[
 0<x_1<\cdots<x_d<1,\qquad \sum_{j=1}^d c_j x_j=-c_m/2.
\]
Set \(U_m=\mathrm i,\ U_{n-j}=-\overline{U_j}\) for \(1\le j\le d\).
* If \(n=6r\), take \(d=r-1\) free pairs. Require
\[
                        0<x_1<\cdots<x_d<1/2.
\]
Write \(\zeta=(1+\mathrm i\sqrt3)/2\). Set \(U_r=(\sqrt3+\mathrm i)/2,\ U_{2r-j}=\zeta\,\overline{U_j}\) for \(1\le j\le d\), then \(U_{k+2r}=\zeta U_k\) throughout. The list of variables is empty at six.

In either case put \(C_0=0\) and calculate
\[
 \begin{split}
 C_{j+1}&=C_j+\sigma_j(2U_{2j+1}-U_{2j}-U_{2j+2}),\\
 Z_j&=C_j+U_{2j},\qquad Z_{j+m}=C_j-U_{2j}\qquad(0\le j<m).
 \end{split}                                                                  \tag{1}
\]
Build the **real polynomial**
\[
                F(X,Y)=\prod_{0\le i<j<n}|Z_i-Z_j|^2,
 \qquad P_j=y_j\frac{\partial F}{\partial x_j}
                           -x_j\frac{\partial F}{\partial y_j}.                \tag{2}
\]
Use (1) formally before imposing the circle equations, so these are ordinary partial derivatives. All coefficients belong to \(\mathbb Q(\sqrt3)\).

## 2. Which number to take

Form the set of real T satisfying the conditions in Section 1 and the following equations for some real values of the indicated variables:
\[
     T=F(X,Y),\qquad
     \begin{cases}
       P_j=\lambda c_j y_j\ (1\le j\le d)\text{ for some real }\lambda,
                                                     & 6\nmid n,\\
       P_j=0\ (1\le j\le d),                         & 6\mid n.
     \end{cases}                                                              \tag{3}
\]
**The largest number in this nonempty finite set is \(M_n\)**, and the corresponding sites in (1) are a maximizing configuration. All inequalities on \(x_j,y_j\) are strict. There is no search over graphs, no size cutoff, and no remaining pairwise diameter test. At six this gives \(2^{33}(2-\sqrt3)^9\). At twelve it is a one-variable calculation.

For an explicit univariate implementation, take the equations including the circles, append \(p\prod_j y_j=1\) with an extra variable p, and eliminate all variables except T. Isolate the real zeros of any nonzero polynomial so obtained. For each candidate use real quantifier elimination on the equations and strict inequalities in (3) and Section 1. Select the largest passing candidate. This prescription is finite, although its cost can be high. The point of the sign test is to remove complex, reversed and unordered solutions introduced by elimination. The proofs in [SINE.md](SINE.md), [SECANT.md](SECANT.md) and [FROZEN.md](FROZEN.md) also identify the maximizing root in explicit neighborhoods, which are useful for direct numerical evaluation.

Here is an algebraic proof of finiteness. If the ideal in the preceding paragraph contained no nonzero polynomial in T alone, it would remain proper over the rational function field \(\mathbb Q(\sqrt3)(T)\), by clearing denominators. Quotient by a maximal ideal to get a field in which all the equations hold and T is transcendental. Extend the derivation \(\partial/\partial T\) to this field. This is possible by giving any extra transcendence basis elements derivative zero, then extending through the algebraic elements by differentiating their minimal polynomials in characteristic zero. Write dots for this derivation. Each \(y_j\ne0\), hence \(\dot y_j=-x_j\dot x_j/y_j\). Then
\[
                   1=\dot T=\sum_j(P_j/y_j)\dot x_j=0.
\]
In the first case of (3) the last equality uses the derivative of the linear equation in Section 1. In the second it is immediate. Thus a nonzero polynomial exists, and can also be found by enumerating degrees of polynomial multiples of the equations and imposing linear coefficient cancellation of every monomial containing variables other than T.

## 3. Why the rule works

For the winning pattern the n contacts consist of \((j,j+m)\) and one additional pair in each slot \(0\le j<m\), namely \((j+1,j+m)\) if \(\sigma_j=1\) and \((j,j+m+1)\) otherwise. Indices are cyclic. Start with a maximizing configuration in this labeling and normalize the first opposite pair to \(1,-1\). Put
\[
 d_j=(Z_j-Z_{j+m})/2,\quad C_j=(Z_j+Z_{j+m})/2,\quad
 E_j=(d_j+d_{j+1}+\sigma_j(C_{j+1}-C_j))/2 .
\]
The unit directions of the oriented diameters in increasing order are
\[
                   U_{2j}=d_j,\qquad U_{2j+1}=E_j,
\]
followed by their antipodes. This is the walk of CORE Section 1. Rearranging gives (1). The condition \(C_m=C_0\) is exactly \(\sum_{k=0}^{n-1}c_k U_k=0\), using \(U_n=-U_0\).

The reflection sending site j to \(-j\) and conjugating its position preserves the normalized pattern, because \(\sigma_{-1-j}=-\sigma_j\). Fixed-pattern uniqueness gives \(U_{-k}=\overline{U_k}\). Thus \(U_m=\mathrm i\), and \(U_{n-j}=-\overline{U_j}\). Since \(c_0=0,\ c_{n-j}=c_j\) for \(1\le j<n\), closure reduces to exactly the linear equation of Section 1. If \(n=6r\), shifting the sites by \(2r\) preserves the signs. The corresponding shift by \(4r\) of the directions is a rotation of order three by uniqueness. It has angle \(2\pi/3\) since \(0<\arg U_{4r}<\pi\). Taking antipodes gives \(U_{k+2r}=\zeta U_k\), and reflection now forces \(U_r=e^{\mathrm i\pi/6}\). Here closure is automatic, because \(c_{k+2r}=-c_k\) and \(1-\zeta+\zeta^2=0\).

Conversely every list assembled in Section 1 has strictly increasing arguments from \(U_0\) up to \(U_n\), and satisfies closure. To see that (1) is feasible, form the strictly convex centrally symmetric polygon with vertices \(2U_k\), in order for \(0\le k<2n\). Its consecutive edge vectors are exactly the vectors \(Z_{j+1}-Z_j\) and their negatives. Indeed in one slot the two successive steps from \(2d_j\) through \(2E_j\) to \(2d_{j+1}\) are \(Z_{j+1}-Z_j\) and \(-(Z_{j+m+1}-Z_{j+m})\) in the order prescribed by the sign. In the opposite half both negate. In particular the n edge vectors of the Z list appear in their own cyclic order within this strictly turning sequence. They sum to zero, so they form the boundary of a strictly convex polygon P. For example projection onto the left normal of any edge shows the partial sums first rise and then fall back to zero, with all intermediate vertices strictly to that side. No two edge vectors including their negatives have the same direction. The boundary of \(P-P\) therefore merges these two edge lists in angular order. By central symmetry, \(P-P\) equals the original polygon of \(2U_k\). This proves \(|Z_i-Z_j|\le2\) for all pairs.

Finally the open inequalities leave the x variables free in a relatively open piece of an affine space, with the \(y_j\) smooth positive square roots. The derivative of (2) along the jth x coordinate is \(P_j/y_j\). At the maximizing configuration we therefore have (3), with \(c_1=2\) ensuring a nondegenerate linear constraint when needed. This proves nonemptiness and inclusion of the global value. Every other retained candidate is feasible by the preceding paragraph. This proves the selection rule.
