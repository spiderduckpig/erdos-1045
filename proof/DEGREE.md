# Algebraic degree of the maximizing geometry

For even \(n\ge6\) normalize as in [ROOT](ROOT.md), so the first opposite sites are \(1,-1\). The following bound controls **one common real number field** containing all real and imaginary coordinates of this ordered maximizer, all its squared distances and \(M_n\). Put
\[
 h=\begin{cases}3&6\mid n,\\1&6\nmid n,\end{cases}\qquad
 e={\bf1}_{h=1},\quad d=n/(2h)-1,\quad p=d-e,\quad N=n(n-3)/(2h).
\]
There is such a field of degree over the rationals at most
\[
                    \boxed{(2-e)2^d\binom{N+d-1}{p}}.                         \tag{1}
\]
In particular the degree is at most \((2\exp(1)n+O(1))^p\) up to an absolute factor, by \(\binom{m}{p}\le(\exp(1)m/p)^p\). The leading exponent in base n is at most \((1/2+o(1))n\) when \(6\nmid n\), and \((1/6+o(1))n\) on multiples of six. At six the bound is 2. At twelve it is 72, consistent with the separate [degree-52 calculation](TWELVE.md).

The argument uses the specific graph, its symmetries, and nonsingularity at the winning root. Polynomial extrema on compact semialgebraic sets admit general degree bounds such as [Jeronimo, Perrucci and Tsigaridas, Theorem 1](https://arxiv.org/pdf/1112.0544#page=2). Counting stationary points via logarithmic derivatives also has extensive precedents, including [Huh's work on maximum likelihood degree](https://arxiv.org/abs/1207.0553). The weights here are fixed and there is no assumption of generic data.

## 1. Nondegeneracy on the sector

Use \(x_j,y_j,\ 1\le j\le d\) as in ROOT. Locally the y variables are smooth positive square roots, and the x variables run over an open subset of an affine space of dimension p. We claim the Hessian of the restricted log product in any affine coordinates on that space is negative definite at the maximum. If \(p=0\) there is nothing to check.

* For \(6\le n\le14\), [SINE](SINE.md) (11) bounds the loss below by a positive definite quadratic on the allowed gap displacements. In the correspondence of SINE Section 10 the gap list has injective differential on the sector. Indeed if every gap derivative is zero then every direction angle has the same derivative, and \(U_0=1\) makes it zero. Thus every free x derivative is zero. Apply the quadratic bound along any nonconstant affine line in the x variables through the maximum and divide by the squared displacement.
* For \(16\le n\le126\), [SECANT](SECANT.md) Section 7 verifies invertibility of the Jacobian of the full stationary system. That Jacobian has blocks \(H,A^\top,A,0\), with H the Lagrangian Hessian and A the derivative of the constraints, including the gauges. Invertibility implies A has full row rank, and H as a bilinear form on \(\ker A\) is nonsingular. Indeed if \(u\in\ker A\) annihilates \(\ker A\) under H, then \(Hu\in\operatorname{im} A^\top\), giving a Jacobian null vector unless \(u=0\). The constraint set is a smooth manifold there and the noncontacts are strictly slack, so H is negative semidefinite on its tangent space by maximality. It is therefore negative definite there. The sector, translated to mean zero, satisfies these constraints. The phase gauge follows by reflection. In fact \(U_{2j}\) and \(w_j\) are in the same closed quadrant because \(U_m=\mathrm i\), and \(\langle Z_j/w_j\rangle\) is real positive. If the centered differential vanishes, the original derivative is a translation. It vanishes at \(Z_0=1\), hence at every site. The contact directions and every x then have zero derivative. The sector immersion therefore pulls the negative definite form back to a negative definite form.
* For \(n\ge128\) a neighborhood of the sector optimum lies in the open window of [EVALUATION](EVALUATION.md) (1), without imposing stationarity. The coordinates of [FROZEN](FROZEN.md) Section 8 give a smooth map into its convex parameter region. If its derivative vanishes along a direction, then \(\theta'=0,\ v'=0\). By the implicit contact equation \(q'=0\), so all centered coordinates have zero derivative. As before this forces every x derivative to vanish. Strictly negative curvature in FROZEN and stationarity give the result.

This proves nondegeneracy without any assumption about other stationary points. In particular it is unnecessary to exclude singular components of the complex critical locus away from the optimum.

## 2. The short list of factors

Let \(K^+=\mathbb Q\) for \(h=1\) and \(\mathbb Q(\sqrt3)\) for \(h=3\). Put \(K=K^+(\mathrm i)\). There are \(n(n-3)/2\) unordered pairs outside the prescribed contacts. The linear forms below are affine forms over K.

Reflection gives \(\overline Z_i=Z_{-i}\) in the normalized coordinates of ROOT, so conjugation merely permutes the complex differences of noncontacts up to signs. Indeed the directions give the same contact equations after reflecting and reversing indices, with the same initial pair. For \(h=3\) simultaneous shift of both indices by \(n/3\) multiplies a difference by \(e^{2\pi\mathrm i/3}\). To see this, the sign list has period \(n/3\) and both the \(U_{2j}\) and the center increments have this covariance. Every orbit of unordered pairs under the shift has size three, since a group of order three cannot nontrivially permute two elements and the shift fixes no site. For \(h=1\) use singleton orbits.

Choose one oriented difference \(L_k=Z_{i_k}-Z_{j_k}\) in each of the N orbits. Since contacts contribute a constant,
\[
        F=\mathrm{const}\cdot (L_1L_2\cdots L_N)^{2h}
\]
on the sector, with nonzero constant in K. Each \(L_k\) depends affinely on x and y. These factors are all nonzero at the maximum.

## 3. Counting nonsingular solutions

Introduce \(v_1=1\) and \(N-1\) new unknowns for the ratios \(v_k=L_1/L_k\). Keep the d circles and the e linear closure equations of ROOT. Add
\[
 \begin{split}
 v_k L_k-L_1&=0                                  &&(2\le k\le N),\\
 \sum_{k=1}^N v_k\left(y_j\partial_{x_j} L_k-x_j\partial_{y_j}L_k\right)
                  -\lambda c_j y_j&=0            &&(1\le j\le d).
 \end{split}                                                                  \tag{2}
\]
When \(e=0\) omit \(\lambda\) and its term. In the other case it is a scalar Lagrange multiplier, rescaled by \(L_1/(2h)\).

The maximum gives a simple complex solution of this square system. Locally solve the circle and reciprocal equations for y and v by their nonzero diagonal derivatives. Divide the last d equations by \(y_jL_1\), and when needed use the local variable \(\lambda/L_1\). The resulting system is stationarity of \((\log F)/(2h)\) in x with at most one linear constraint. Its Jacobian is nonsingular by Section 1, since the Hessian on the kernel is nonsingular and \(c_1=2\) in the constrained case. This argument is valid after complexification by local analytic continuation, or just by the identical Jacobian calculation at the real sector coordinates.

Use the two groups of variables \((x,y)\) and \((v_2,\ldots,v_N,\lambda)\), with the last entry omitted if appropriate. They have sizes \(2d,N-1+e\). The bidegrees are bounded respectively by \((2,0)\) for the d circles, \((1,0)\) for the e closure conditions, and \((1,1)\) for all \(N-1+d\) equations in (2). The [multihomogeneous Bézout bound](https://arxiv.org/pdf/cs/0405021#page=4) on isolated roots is the coefficient
\[
 [s^{2d}t^{N-1+e}]\,(2s)^d s^e (s+t)^{N-1+d}
                    =2^d\binom{N+d-1}{p}.
\]
To recall why the coefficient bounds simple roots, homogenize separately in the two projective groups. A system of products of generic linear forms of the indicated types has exactly this many simple intersections, by assigning one vanishing factor per equation and counting the assignments that pick exactly the dimension of each group. The locus of systems having a singular intersection is a proper algebraic set by projective elimination, and away from it the number is constant by compactness, the implicit function theorem and connectedness over the complex numbers. Simple roots persist under perturbation, so the count bounds even a special system.

The coordinates of a simple solution are algebraic over K. For example a nontrivial transcendence basis among them would permit a derivation over K differentiating one of those elements to one, contradicting the invertible Jacobian. Every embedding of the solution field over K gives another simple root, and distinct embeddings differ on the coordinates. Thus the field generated by x and y over K has degree bounded by this coefficient. The extension by \(\mathrm i\) doubles both the real base degree and the degree of the real coordinate field. It follows that \(K^+(x,y)\) has degree over the rationals at most (1). It contains all site coordinates and the value by construction.
