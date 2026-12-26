# A unique polynomial root and certified numerical evaluation

This note supplements [ROOT.md](ROOT.md) at every even \(n\ge128\). It gives a unique root without comparing critical values. There is also a direct iteration with a uniform convergence bound, and a way to get upper and lower bounds from a single approximate solution. All three statements use the same quantitative curvature estimate from [FROZEN.md](FROZEN.md), Section 8.

## 1. A polynomial window

Use all of ROOT Sections 1 and 2. Write \(w_j=e^{2\pi\mathrm i j/n},\ \nu_j=e^{(2j+1)\pi\mathrm i/n},\ d_j=U_{2j},\ C_j=(Z_j+Z_{j+m})/2\). From CORE Sections 2 and 3 use
\[
 r_j=\Im(d_j/w_j),\qquad
 p_j-\mathrm i q_j=n\frac{C_{j+1}-C_j}{w_{j+1}-w_j},\qquad
 W=\sqrt{V(p)}=\sqrt{V(p-\mathsf Jq)} .
\]
The last equality uses vanishing of the multiplier at the first harmonics. In addition to the conditions of ROOT impose
\[
 \begin{gathered}
 \Re(d_j/w_j)>.99,\qquad
 \Re(U_{2j+1}/\nu_j)>0,\qquad |q_j|<1.8 \quad(0\le j<m),\\
             \|r\|_A<7.5/n,\qquad W<5/n .                                  \tag{1}
 \end{gathered}
\]
These are polynomial tests with real algebraic constants, by squaring both norms and using the formulas of CORE. There is exactly **one** real solution of the augmented system. Its value is \(M_n\).

Indeed, set \(\theta_j=\arg(d_j/w_j)\) on the principal branch, then \(\theta_j=\arcsin r_j\). Since \(\cos\theta_j>.99\), the Lipschitz bound on these angles gives
\[
               S=\|\theta\|_A\le\|r\|_A/.99<8/n .
\]
Reflection gives \(\theta_{-j}=-\theta_j\), fixing the zero-mean gauge. Subtract the mean of the sites and decompose the resulting center list as \(C^0(q)+v\). By (1) the tuple \((\theta,v)\) is in the convex set \(\mathcal B\) of FROZEN and q is the unique solution of the contact equation there. The positive real part selects exactly the square-root branch.

Conversely the maximizer in FROZEN has \(S<7/n\) and the bounds on W and q after rotation to mean-zero angles. In this gauge reflection about the direction of \(d_0\) gives \(\theta_{-j}=2\theta_0-\theta_j\). There is no ambiguity modulo \(2\pi\) by the uniform small-angle bound of FROZEN. Taking means gives \(\theta_0=0\), so this is precisely the rotation of ROOT. The same small-angle and branch bounds give (1), using \(\|r\|_A\le S\). ROOT proves all the remaining equations at the maximum.

Suppose there are two solutions. Join their chart coordinates by a straight segment in \(\mathcal B\). Reflection and the optional third-turn are linear symmetries in these coordinates, so they hold on the segment. In detail, reflection sends \(\theta_j\) to \(-\theta_{-j}\), \(v_j\) to \(\overline v_{-j}\), and \(q_j,p_j\) to \(-q_{-1-j},p_{-1-j}\). When \(n=6r_0\), the rotation sends \(\theta_j\) to \(\theta_{j+2r_0}\) and \(v_j\) to \(e^{-2\pi\mathrm i/3}v_{j+2r_0}\), shifting q and p by \(2r_0\). Each action preserves the contact equations and branch, and commutes with the decomposition of CORE Section 3. Hence the complete configurations have the symmetries by uniqueness of q.

Near each endpoint, translate to \(C_0=0\). The directions of the fixed pairs and the crossings are unit vectors by construction and remain strictly ordered by continuity. The symmetries and closure therefore give a differentiable path in the sector of ROOT Section 1. In particular reflection pins \(d_0=1\). By (3) of ROOT the derivative of the product along this path vanishes at the endpoint. Thus the two endpoint derivatives of the log product are zero, impossible by strict concavity on a nonconstant segment. This proves uniqueness, including the scalar multiplier when present since \(c_1 y_1\ne0\).

## 2. Uniformly convergent evaluation

Let \(\mathcal H\) be the finite-dimensional real parameter space of FROZEN Section 8, with squared norm
\[
            \|(\theta,v)\|_{\mathcal H}^2=S^2+W^2,\qquad
            W^2=V(p_v).
\]
This is positive definite because the angle mean is zero and \(p_v\) has no first harmonics. On the closed product of balls \(K=\{S\le8/n,\ W\le5/n\}\), let \(L\) denote \(\log(\Delta/n^n)\) using the unique q in the cube. The formulas and estimates of FROZEN apply on the closure as all numerical inequalities there have slack. They imply
\[
          -3.8 I\ \le\ \nabla^2 L\ \le\ -.2 I                               \tag{2}
\]
in this metric. To see the lower bound, the estimates in that proof are absolute estimates on the changes from \(-2\) along a unit line. In particular \(|V(q)''|\le .251 q_1^2+.63\cdot1.8\|q''\|_1\), by the same multiplier norms used in FROZEN (15). The angle term differs from \(-2\|\theta'\|_A^2\) by at most .04 and the log remainder is bounded in absolute value. The sum of all three error bounds is strictly below 1.8 as verified in frozen_curve.py.

Start at \(Y_0=0\). Iterate
\[
             Y_{k+1}=\operatorname{proj}_K\big(Y_k+\tfrac12\nabla L(Y_k)\big).
\]
The projection just rescales the two components independently when their bounds are exceeded. Compute the gradient in the indicated inner product by differentiating the contact equation, whose q derivative on the right has norm strictly below one. The derivative of the map before projection has norm at most .9 by (2). Orthogonal projection on a closed convex set is nonexpanding, and the maximizing point \(Y_*\) is fixed since it is stationary. Therefore
\[
        \|Y_k-Y_*\|_{\mathcal H}\le\frac{\sqrt{89}}n(.9)^k,\qquad
         0\le\log(M_n/n^n)-L(Y_k)\le\frac{170}{n^2}(.81)^k .                 \tag{3}
\]
The last estimate follows by Taylor's formula at \(Y_*\). The iterations are defined on all of K, whether or not the intermediate configurations satisfy every distance inequality.

## 3. An a posteriori certificate

There is a convenient check which works with **any** proposed x values satisfying just ROOT Section 1 and (1). There is no need to check stationarity or uniqueness numerically. For arbitrary real symmetric numbers \(\lambda_{ij}\) supported on the prescribed contacts \(\mathcal E\), set
\[
 R_i=2\sum_{j\ne i}\frac{Z_i-Z_j}{|Z_i-Z_j|^2}
                 -\tfrac12\sum_{j:\,ij\in\mathcal E}\lambda_{ij}(Z_i-Z_j).
\]
Then
\[
        0\le\log\frac{M_n}{\prod_{i<j}|Z_i-Z_j|^2}
                 \le\frac{11}{n-1}\sum_i |R_i|^2 .                           \tag{4}
\]
Indeed (2) gives \(\max_K L-L(Y)\le2.5\|\nabla L(Y)\|_{\mathcal H}^2\) by maximizing the quadratic upper bound on the displacement. For a unit parameter derivative, FROZEN Section 8 gives
\[
           \|Z'\|_A^2\le(\sqrt{1.52}+.35/\sqrt2)^2<2.2 .
\]
Since all contact lengths remain constant, \(L'=\sum R_i\cdot Z_i'\), using the real Euclidean dot product. As the residuals sum to zero, take \(Z'\) of mean zero. By CORE (B),
\[
              \sum |Z_i'|^2\le \frac{2}{n-1}\|Z'\|_A^2.
\]
Cauchy–Schwarz proves (4). In particular an error in the contact multipliers can only worsen this upper bound. No definiteness test for an approximate root is required.

## 4. Computation

The supplementary evaluator [value_even.py](value_even.py) uses the sector of ROOT. It first proposes dyadic values for every x except \(x_1\) when the linear equation is needed. In that case solve the equation exactly for \(x_1\). These inputs determine a trial without any rounding of the diameter conditions. The proposal uses floating-point Newton steps in the free x coordinates, followed by four steps using a fixed approximate inverse and rounded high-precision gradients. There is no convergence assumption on this heuristic. For a guaranteed procedure one can use (3), or enumerate dyadic trials in the strict window (1) and keep checking (4). Indeed the winning coordinates are interior and have zero force residual for the true multipliers. Rational symmetric multipliers are dense, and the explicit multiplier prescription below also converges to the true ones. Increasing the arithmetic precision suffices for arbitrarily small requested error.

In check() all coordinates are reconstructed with 224-bit real and complex balls. It checks order, positivity, the open inequalities (1), and evaluates the original product. The Fourier tests in window() use only the magnitudes of coefficients so either Fourier sign and either edge phase convention give the same squared norms. In residual() each degree-one site determines a proposed multiplier by projecting its force on its outgoing unit contact direction. Subtract these contributions at the other endpoints. At each cycle vertex project the remaining force onto the basis given by the two cycle directions, using two by two determinants. For each cycle edge retain the coefficient from its lower-index endpoint and use it at both ends. These directions are independent by strict convexity. Use the resulting dyadic numbers in the original expression for \(R_i\), and enlarge the log value by the upper bound in (4) on both sides.

At orders below 128 this code returns only the numerical value at the trial. The rigorous references there are SINE and SECANT. For diagnostic checks [value_probe.py](value_probe.py) compares with the independently enclosed optima in [proof-2106.log](proof-2106.log). Run the scripts from the main folder.

~~~powershell
uv run value_even.py 128 130 132
uv run value_probe.py
uv run value_probe.py 144 258 432
~~~

[The first comparison](value_probe.log) gives overlap with all 61 independent enclosures from 6 through 126. Even without the four refinements, the error bounds at 128, 130 and 132 are below \(2\cdot10^{-19}\) on the recorded run. With refinement these three normalized logs are respectively
\[
\begin{split}
 .25810534306913352967894604652206801994,\\
 .25819921072610539102348070748670715210,\\
 .25853298004666638083947411008665637142,
\end{split}
\]
each to within \(10^{-38}\). [The additional blocks](value_blocks.log) give, for example, \(L_n=\log(M_n/n^n)\) with
\[
 (n^2(L_{n+2}-L_n))_{n=432,434,436}
        =(-2.090204,\ 2.079288,\ 6.267054)
\]
to within \(10^{-6}\) in each entry. These numerical results are illustrations. No estimate in the classification depends on the approximate Newton solver.

### Check using unreduced coordinates

[value_cross.py](value_cross.py) runs an independent calculation on \(128,130,132,180,222\). Its starting point is the first-harmonic center lift. It calls the full \(3n+3\) equation KKT solver of SECANT, with only the roots of unity and lift as inputs. It checks that all noncontacts are strictly below two and all distances exceed .021. In the Jacobian variation estimate of SECANT Section 7 the log contribution per row is bounded by \(4\cdot255\cdot12/.02^3\) and the other terms by \(10\cdot256\), still below \(10^{10}\) in total. Thus the same contraction proof certifies these five stationary enclosures.

For identifying each root, its opposite angles have absolute value below .01, with sine mean zero by the phase gauge. Its angle mean has absolute value below \(2\cdot10^{-7}\) by the cubic sine remainder. The script checks \(n S,n W<1,\ |q_j|<1.7,\ |p_j|<1\) and crossing real parts in midpoint frames greater than .99. Rotating away the angle mean preserves S, increases the suprema of p and q by at most \(4\cdot10^{-7}\), and increases W by at most \(4\cdot10^{-7}\) by the multiplier bound on V. The contacts thus give the branch in FROZEN. The three gauge multipliers vanish at stationarity by differentiating along translations and rotation, since the contact lengths are unchanged and the first vertex harmonic is positive. Hence the chart derivative vanishes, identifying the global optimizer by FROZEN.

The [full-coordinate enclosures](value_cross.log) contain the much narrower estimates from (4) in all five cases. The script also adds \(2^{-25}\) to one of three free x entries in each trial, retaining the order and enforcing the same closure equation. All fifteen modified trials have strictly lower products by the full-coordinate comparison, and adding their respective force error allowances puts them strictly above the full-coordinate upper endpoints. This test distinguishes a bound on the extremal value from an enclosure only of the trial value.

## 5. A bit-complexity guarantee

For any integer \(b\ge1\), one can obtain an interval of width at most \(2^{-b}\) containing \(L_*=\log(M_n/n^n)\) in a deterministic number of bit operations polynomial in n and b. This statement concerns approximation of the real value. The exact algebraic prescription in ROOT is separate. Here are details to account for rounding and boundary effects in (3).

**Coordinate choice.** Use real sine and cosine coordinates orthonormal for \(\mathcal H\), with the usual single middle frequency if present. For \(\theta\) take even nonzero frequencies and for \(p_v\) odd frequencies other than \(\pm1\). In a real Fourier basis initially orthonormal in normalized mean square, the squared norm weights are \(n l(n-l)/2\) and \(g_l/2\), respectively, by CORE Sections 2 and 3. They and their reciprocals are polynomially bounded, since \(1\le u_j\le n/2\) for \(1\le j<n\) in the notation there. The total dimension is \(n-3\). From \(p_v\) recover v by summing its increments and centering. In these coordinates the two balls are ordinary Euclidean balls.

**Value oracle on K.** Given rational parameter coordinates in K and \(0<\omega\le1\), a rational approximation to \(L(Y)\) within \(\omega\) costs polynomial time in n, the input bit lengths and \(\log(1/\omega)\). To see this, solve the q equation of FROZEN Section 8 by iteration from zero. Its contraction constant is below .005. Approximate each step in sup norm to \(\omega/(64n)\) and clip each component to \([-1.8,1.8]\). This clipping cannot increase the error relative to the exact step. After \(O(\log(n/\omega))\) steps the error from the solution is at most \(\omega/(16n)\). A change of q by t in sup norm changes every normalized chord by at most \((1+\sqrt2)t/n\) by CORE Section 3. For this final tolerance both endpoints and the intervening chords have modulus above .8, by the bound .104 in FROZEN. Consequently the change in the log product is below \(4nt\), leaving ample room to evaluate the sum of the log chord ratios within \(\omega/2\).

For clarity, these evaluations use sums of polynomially many terms with polynomially bounded factors, not exact symbolic Fourier transforms. One q step uses the two first-harmonic sums, the contact square root with radicand above three, and division by \(\epsilon>6.28/n^2\). All other denominators, including the regular chords, are at least inverse polynomial in n. Trigonometric arguments may be reduced by known integer periods or evaluated on intervals of polynomial length. Sine, cosine and the logarithms of the squared chord ratios on the stated compact range can be evaluated by Taylor series, with dyadic approximation to \(\pi\) from Machin's formula. Positive square roots use bisection. Polynomially many guard bits suffice by ordinary absolute error propagation. In particular successive q steps use rounded values, so the input bit lengths to these evaluations remain polynomial.

**Inexact projection and gradient.** Put
\[
 \eta=2^{-b-10}/n^2,\qquad \delta=n\eta/100,\qquad
 h=\eta/(100n),\qquad \omega=\eta h/(100n).
\]
From a rational \(Y\in K\), take forward differences of step h in each basis direction at \((1-\delta)Y\), evaluating both L values within \(\omega\). All probes stay in K since \(h<5\delta/n\). By (2) the resulting gradient approximation G satisfies
\[
 \|G-\nabla L(Y)\|\le 3.8\delta\sqrt{89}/n+
                1.9\sqrt n\,h+2\sqrt n\,\omega/h<.4\eta .
\]
Compute \(Z=\operatorname{proj}_K(Y+G/2)\), shrink by the factor \(1-n\eta/40\), and round to a rational vector within \(\eta/16\) in Euclidean norm of the shrunken point. For a ball of radius R use \(v\mapsto Rv/\max(R,\|v\|)\), so projection to this tolerance does not require deciding an exact equality of norms. The shrinkage leaves a radial margin at least \(\eta/8\) in each ball, guaranteeing membership in K. By nonexpansion the total error in this one projected step is at most
\[
                       .2\eta+\sqrt{89}\,\eta/40+\eta/16<\eta .
\]
Dyadic coordinate rounding to precision \(O(b+\log n)\) suffices.

Starting from zero, after \(k=8(b+8)\) steps the distance to the optimum is at most \(\sqrt{89}(.9)^k/n+10\eta<2^{-b-7}\). By (2) the log loss is below \(1.9\cdot 2^{-2b-14}\). Evaluate L there to \(2^{-b-2}\) and give the result radius \(2^{-b-1}\). This proves the stated bound. To obtain an absolute approximation to \(M_n\) itself, allow \(O(n\log n)\) extra bits before exponentiating and multiplying by \(n^n\), since \(0<L_*<1\) by BRIDGE and the explicit trial.

This procedure gives a worst-case guarantee even when the fast proposal in value_even.py is unsuccessful. It is independent of the floating-point solver. For the finitely many smaller orders, the fixed algebraic numbers specified in ROOT have polynomial-time refinement in b by isolation and bisection. The odd formula has the same elementary evaluation property.

## 6. One numerical command for both parities

[maximum.py](maximum.py) returns enclosures of both \(M_n\) and \(\log(M_n/n^n)\). It uses the theorem proved by the main checks. Run it from the directory containing the scripts and certificates, for example

~~~powershell
uv run maximum.py 4 7 10 126 128 132 --digits 30
~~~

The displayed \(\pm\) values are enclosing radii. The accuracy request is for relative error on the product and absolute error on the normalized log. At 0, 1, 2, 4 and 6 and every odd order the code directly evaluates the formulas. At even orders from 128 it uses (4). Elsewhere it obtains a verified enclosure of the actual free x coordinates in ROOT and then refines by an interval Hessian bound. Here is the latter argument.

At 8, 10, 12 and 14, obtain the enclosed directions and positions from the SINE winning row, applying its same tests. Find the cyclic shift of the known graph to the prescribed signs of ROOT. At orders 16 through 126, apply the winning KKT contraction and the homogeneous secant comparison of SECANT with its angle and feasibility checks. In both cases divide all oriented contact vectors by the first opposite one. Their imaginary parts are the x coordinates of ROOT. The increasing order between consecutive directions is checked explicitly. This step produces an enclosure of the maximizing free vector \(t_*\), using neither the new proposal nor its computed gradient.

In the free variables t put \(f(t)=\log F\). If closure imposes an equation, eliminate \(x_1\) with it. In either case \(dx=B\,dt\) with B constant. Write
\[
 Z=a+L y+M x,\quad J=M-L\,\operatorname{diag}(x_j/y_j),\quad
 g_i=2\sum_{j\ne i}1/(Z_i-Z_j).
\]
The matrices \(L,M\) are built by propagating each coordinate unit vector in (1) of ROOT separately for the real and imaginary direction components. For \(i\ne j\) set \(K_{ij}=2/(Z_i-Z_j)^2\), and set the diagonal by zero row sums. Then
\[
 \nabla f=B^\top\Re(J^\top g),\qquad
 \nabla^2 f=B^\top\Re\left(J^\top KJ-
                  \operatorname{diag}\left((L^\top g)_j/y_j^3\right)\right)B .
\]
The transposes are ordinary, since we are taking real parts of complex logarithmic derivatives. The diagonal uses \(d^2y_j/dx_j^2=-1/y_j^3\).

Given a dyadic proposal t the script checks \(\|t-t_*\|_\infty<10^{-19}\) from the original enclosures. On this entire cube about t interval arithmetic verifies, for a fixed inverse approximation E,
\[
                    \|I-E\nabla^2 f\|_\infty<1/2 .
\]
The cube is within the ordered open sector by the order checks on the interval coordinates. Since \(\nabla f(t_*)=0\), the mean value bound on the map \(v\mapsto v-E\nabla f(v)\) now gives
\[
                \|t-t_*\|_\infty\le 2\|E\nabla f(t)\|_\infty .
\]
Evaluating the product on the resulting smaller box gives the enclosure printed by the command. All inequalities are checked afresh. The script checks its requested precision and stops on an unsuccessful proposal. The worst-case proof of Section 5 uses a different, guaranteed iteration.

### Test runs

The [32-digit output](maximum.log) and [100-digit output](hundred.log) can be reproduced from PowerShell, then independently read back as intervals for comparison.

~~~powershell
uv run maximum.py --digits 32 (0..132) | Set-Content -LiteralPath maximum.log -Encoding utf8
uv run maximum.py --digits 100 7 8 10 12 14 16 42 122 126 128 130 132 256 300 | Set-Content -LiteralPath hundred.log -Encoding utf8
uv run maximum_validate.py
~~~

The [validation log](maximum_validate.log) includes 133 consecutive orders at 32 digits, 14 at 100 digits and comparisons to all 61 reference enclosures from the original small-order proofs. The high-precision checks include all three classes modulo six and both sides of the analytical threshold.
