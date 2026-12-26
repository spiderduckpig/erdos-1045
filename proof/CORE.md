# Elementary identities used across the proof

This note collects the elementary identities used in the arguments for even orders. Older equation references in the headings serve only to locate parallel derivations. The Fourier model, coordinates and sign kernel are due to [Hu](https://github.com/Rogerhu12/Erdos1045/tree/278303faeaad3d74b9e6eac8a82e2fe51e390a28).

## 1. Contacts, labels and cuts — MATCHING (1)–(2)

Use \(n=2m\), diameter two. For the sites \(z_i\) in boundary order at a positive maximum, SATURATION gives exactly n diameters. Both orientations of each are exposed vertices of the difference polygon. Increasing the argument of \(z_i-z_j\) cycles through the source labels i in forward order, since the vector strictly exposes the source. The target labels j do the same, with the opposite exposing normal. Every label occurs. Therefore among the \(2n\) steps there is exactly one unit advance in one label at each step. In particular the forward difference from source to target changes by one at every step, and the antipodal orientations replace that difference by its complement to n.

Take an orientation \(i,j\) with the smallest forward difference k. Color the k-step arc from i through j, including the endpoints, by \(+1\), and its complement by \(-1\). Write \(\eta\) for the resulting list. Every other diameter crosses this cut. This follows for disjoint pairs from the crossing property in SATURATION. A pair sharing an endpoint could not stay on the same closed arc without having a smaller forward difference in one orientation. Set
\[
 F_i=2\sum_{j\ne i}\frac{z_i-z_j}{|z_i-z_j|^2}
     =\tfrac12\sum_j\lambda_{ij}(z_i-z_j),\quad
 s_i=\sum_j\lambda_{ij},\qquad \delta_i=s_i-(n-1).
\]
These are the equations of SATURATION after rescaling, with positive multipliers on all contacts and zero elsewhere. Thus
\[
                2\lambda_{ij}=(n-1)(2(k+1)-n)+\sum_h\eta_h\delta_h.            \tag{A}
\]
If \(k\le m-2\), this requires \(|\sum_h\eta_h\delta_h|/n\) at least \(2(n-1)/n\) for \(k=m-2\) and at least \(4(n-1)/n\) otherwise. In this case the walk also visits the difference \(m+2\). If \(k\ge m-1\), the walk must hit m every other step. This accounts for all n oriented opposite pairs, and between \(j,j+m\) and \(j+1,j+m+1\) one sees exactly one of \(j+1,j+m\) or \(j,j+m+1\). These choices give the signs \(+1,-1\), respectively, with antiperiodic extension. Conversely if every opposite pair occurs, the walk exhausts its n occurrences of m in alternating positions.

Under an index shift by h the signs shift by h. Reflecting and reversing the cyclic labeling maps \(\sigma_j\) to \(-\sigma_{-1-j}\). The degree of j is \(1+{\bf1}_{\sigma_{j-1}=1}+{\bf1}_{\sigma_j=-1}\). Each pair of antipodal transitions gives a leaf matched to the vertex of degree three. A run of length r gives r crossing edges and \(r-1\) matching edges along the cycle between consecutive attachments. This yields lengths \(2r-1\) along the cycle. When a fixed labeled word has a unique maximizer after centering and fixing orientation, every symmetry of that word is consequently realized on the geometry. See also ROOT Section 3.

## 2. Chord energy — MATCHING (4), (8), (9) and CHART (1)

Set \(a=\pi/n,\ w_j=e^{2\mathrm i ja},\ u_l=\sin(la)/\sin a,\ \nu_j=e^{\mathrm i(2j+1)a}\). Both site and edge norms use normalized means over n indices. Chord sums always count unordered pairs without normalization. For any complex list h put
\[
 [h]_{ij}=(h_i-h_j)/(w_i-w_j),\qquad
 \|h\|_A^2=\sum_{i<j}|[h]_{ij}|^2,\qquad
 P(h)=-\Re\sum_{i<j}[h]_{ij}^2 .
\]
Take vertex coefficients in the basis \(w_j^l\), edge coefficients in the basis \(\nu_j^l\). For real edge fields \(x\) one has \(\widehat x_{n-l}=-\overline{\widehat x_l}\) at nonzero frequencies. Write
\[
 z_j=\rho w_j+\sum_{k=2}^{n-1}b_k w_j^k,\qquad
 [z]_{j,j+1}=\rho+x_j+\mathrm i y_j
\]
after centering and rotating so \(\rho\) is nonnegative real. Then \(x,y\) are real with mean zero, and
\[
 \alpha_l=\widehat x_l+\mathrm i\widehat y_l
     =u_{l+1}b_{l+1}\quad(1\le l\le n-2),\qquad \alpha_{n-1}=0.
\]
This is the edge increment of each monomial. Let \(N=n(n-1)/2,\ t=n^2/2\) and
\[
 b'_k=\frac{k(n-k)}{n u_k^2},\quad
 g_l=\frac{(l-1)(n-l-1)}{n u_{l-1}u_{l+1}}\quad(2\le l\le n-2),\quad
 g_0=g_1=g_{n-1}=0,\quad V_x=t\sum_l g_l|\widehat x_l|^2
\]
with \(V_y\) defined similarly. Let X,I be the sums of squared real and imaginary parts of \([z]-1\). Then
\[
\begin{split}
 \|h\|_A^2&=\tfrac n2\sum_l l(n-l)|\widehat h_l|^2,\\
 X+I&=N(\rho-1)^2+t\sum_{k=2}^{n-1} b'_k|\alpha_{k-1}|^2,\\
 I-X&=P(z-w)=-N(\rho-1)^2+V_y-V_x .                                         \tag{B}
\end{split}
\]
For the proof, on a chord starting at i with offset j the monomial \(w_i^k\) contributes \(w_i^{k-1}D_k(w_j)\), \(D_k(q)=1+q+\cdots+q^{k-1}\). Sum first over i, then over \(1\le j<n\), dividing by two. For the absolute square compute \(\sum_j|D_k(w_j)|^2=k(n-k)\) by adding and removing the term at 1. In the square without conjugation the two frequencies must satisfy \(k+k'=n+2\), apart from constants. Then \(\sum_jD_k(w_j)D_{k'}(w_j)=2n-kk'=-(k-2)(n-k)\), by the coefficients at powers zero and n. Taking negative real parts and using the midpoint minus sign gives (B). In particular one can take a single conjugate pair of frequencies in these formulas.

For \(0\le x\le1\),
\[
             \pi x(1-x)\le\sin(\pi x)\le4x(1-x).
\]
The lower inequality follows by integrating a chord bound for cosine on \([0,\pi/2]\) and reflecting. For the upper one use \(\sin(\pi t/2)\ge\sqrt2\,t\) on \(0\le t\le1/2\) and write \(t=|x-1/2|\). Thus \(u_k\ge k(n-k)/n\). It follows that
\[
 g_l\le n/((l+1)(n-l+1)),\quad
 \frac{b'_{l+1}}{g_l}=\frac{(l+1)u_{l-1}}{(l-1)u_{l+1}}\ge1,\quad
 \frac{b'_{l+1}b'_{n-l+1}}{g_l^2}=1+\frac{2n}{(l-1)(n-l-1)} .
\]
The middle inequality uses decreasing \(\sin x/x\). Consequently \(X+I\ge V_x+V_y\), using the conjugate pairing. Also \(2b'_2=(n-2)/(n\cos^2 a)\le1\) for \(n\ge4\), by \(n\sin^2 a\le2\). We use \(b'_k\le1\) for \(2\le k<n,\ n\ge6\), immediate from the lower bound for \(u_k\) except at \(n-1\), where it is direct.

## 3. Center coordinates — CHART (2)–(5), TENK (1), (2), (17)

Any mean-zero half-periodic list \(C\) has real antiperiodic edge fields \(q,p\) given by
\[
 \Delta C_j=\epsilon\nu_j(q_j+\mathrm i p_j),\qquad
 [C]_{j,j+1}=(p_j-\mathrm i q_j)/n,\qquad
 \epsilon=2\sin a/n .
\]
Here \(\Delta\) is the next minus the current entry. Closure requires exactly \(\widehat p_1=-\mathrm i\widehat q_1\). For an arbitrary q take \(p=\mathsf J q\), with
\[
            (\mathsf J q)_j=2\Im(\widehat q_1\nu_j),
\]
and integrate to get the unique mean-zero list \(C^0(q)\). Half-periodicity follows by closure of the identical two halves of its increments. In general \(C=C^0(q)+v,\ p=\mathsf J q+p_v,\ q(v)=0\), where v is mean zero and half-periodic. This gives \(\|\mathsf J q\|_2\le\|q\|_2\), \(\|\mathsf J q\|_\infty\le\sqrt2\|q\|_2\) by Parseval. The first harmonic is absent in \(p_v\). With \(T_n\) and \(V(q)=\langle q,T_n q\rangle/2\) of BOX, using \(g_l\) on the odd indices only, (B) gives
\[
 P(C)=V(q)-V(p_v),\qquad \Re\sum[v][C^0(q)]=0 .
\]
The mixed term is the coefficient linear in v. Define \(c_n=1+n/(2(n-4))\). The two ratios in Section 2 are at least one with product at most \(1+n/(n-4)\) at odd \(3\le l\le n-3\). Thus their average is at most \(c_n\). Applying (B) to each real field yields
\[
 \|v\|_A^2\le c_n V(p_v),\qquad
 \|C^0(q)\|_A^2\le\min\{c_n V(q)+\|\mathsf Jq\|_2^2/2,\ \|q\|_2^2/2\}.
\]
Indeed the two first frequencies contribute \(2b'_2|\widehat q_1|^2\) by closure, and for the second upper bound use \(b'_k\le1\) elsewhere.

Also \(n|[C]|_\infty\le\|p\|_\infty+\|q\|_\infty\). On chords of offset \(k\le m\), sum the k consecutive increments. A sum of k consecutive nth roots with real coefficients of absolute value at most one has modulus at most \(u_k\). Maximize at signs by convexity. Flipping individual roots to their antipodes leaves them distinct. Project on the resultant direction and bound by the k largest projections of all nth roots, attained by consecutive ones. Their sum has modulus \(u_k\). Apply this argument separately to p and q.

After matching, write \(d_j=(z_j-z_{j+m})/2=w_j e^{\mathrm i\theta_j}\), \(C_j=(z_j+z_{j+m})/2\). The contact \(j+1,j+m\) or \(j,j+m+1\) has oriented vector \(d_j+d_{j+1}+\sigma_j\Delta C_j\). Put \(a_j=a+\Delta\theta_j/2,\ h_j=(\theta_j+\theta_{j+1})/2\). Its length condition is
\[
             |2\cos a_j\,e^{\mathrm i h_j}+\sigma_j\epsilon(q_j+\mathrm i p_j)|=2 .
\]
The positive real branch gives the fixed-point equation written explicitly in FROZEN Section 8.

Finally let \(S=\|\theta\|_A,\ \Omega=n\Delta\theta/2\) for any real angle list. For an edge potential g and the normalized standard deviation \(D_g\) of \(|g|\), Cauchy–Schwarz using (B) gives
\[
 |\langle |g|,\Omega\rangle|
 \le S\sqrt{2n\sum_{l=1}^{n-1}\frac{\sin^2(la)}{l(n-l)}
                       |\widehat{|g|}_l|^2}
 \le \frac{2S}{\sqrt n}\sqrt{D_g\|\Delta g\|_2}.                               \tag{C}
\]
For the second use \(\sin(la)/(l(n-l))\le4/n^2\) and
\(\sum_{l\ne0}\sin(la)|\widehat{|g|}_l|^2\le D_g\|\Delta |g|\|_2/2\). The first half of (C) also applies with the t list in CONE (9).

## 4. The entropy multiplier bound — PROJECTION (4)

Write \(r_j=|[z]_{j,j+1}|\), \(U=\sum_j\Phi(r_j)\), \(H=n^2(\langle r\rangle-\rho)\). Then \(t\langle y^2/r\rangle\le H\), since \(\sin^2\beta\le2(1-\cos\beta)\) for the edge angle. If J is an edge multiplier with nonnegative real eigenvalues \(J_l\), then
\[
 t\langle y,J y\rangle\le H\left(\max_l J_l+\frac U n\sum_l J_l+
                          \sqrt{\frac{2U}n\sum_l J_l^2}\right).
\]
By duality and weighted Cauchy–Schwarz it suffices to bound \(\langle r|h|^2\rangle\) for \(h=J^{1/2}w,\ \|w\|_2=1\). We have \(\|h\|_2^2\le\max J_l,\ \|h\|_\infty^2\le\sum J_l,\ \|h\|_4^4\le\sum J_l^2\). For the last bound, the squared modulus of each Fourier coefficient of \(h^2\) is bounded by
\[
           \left(\sum_l J_lJ_{k-l}\right)
           \left(\sum_l|\widehat w_l|^2|\widehat w_{k-l}|^2\right).
\]
The first factor is at most \(\sum J_l^2\) and the sum of the second factors is one. For \(b>\sum J_l\), apply
\[
 (r-1)|h|^2\le b\Phi(r)+\frac{|h|^4}{2(b-\sum J_l)} .
\]
Maximize the left side minus \(b\Phi(r)\) over r, then bound the log series. Average and minimize over b, taking a limit if necessary.

## 5. The cut expansion — MATCHING (23)–(24)

Let \(c_{ij}=[z]_{ij}=r_{ij}e^{\mathrm i\beta_{ij}}\) and \(d_i=s_i-\Re(\overline w_i F_i)\ge0\), the latter by the positive multipliers and diameter two. Then \(\delta_i=d_i+B_i+E_i\) using
\[
 B_i=-2\Re\sum_{j\ne i}\frac{w_i}{w_i-w_j}(c_{ij}-1),\qquad
 E_i= 2\Re\sum_{j\ne i}\frac{w_i}{w_i-w_j}\frac{(c_{ij}-1)^2}{c_{ij}} .
\]
This expands \(1/c=1-(c-1)+(c-1)^2/c\), pairing inverse roots for the constant. Since \(\sum_i\delta_i=0\) and opposite directed coefficients add to one,
\[
 \sum B_i=n(n-1)(1-\rho),\qquad
 0\le\sum d_i\le-\sum E_i\le 2\sum_{i<j}|c_{ij}-1|^2/r_{ij}.
\]
The mean of B is at most \(D/n\) for \(D=n^2(1-\rho)\). Its first harmonics vanish. For \(2\le l\le n-2\) put
\[
 P_l=\frac{(l-1)(n-l-1)}{n u_{l+1}},\qquad
 D_l=(P_l-P_{n-l})/2=-g_l\cos(la),\qquad C_l=(P_l+P_{n-l})/2 .
\]
Then in vertex coefficients
\[
                      \widehat B_l=n(D_l\widehat x_l+\mathrm i C_l\widehat y_l).
\]
In fact the monomial of degree k before taking the real part has multiplier
\[
 -2\sum_{h=1}^{n-1}\frac{D_k(w_h)}{1-w_h}=(k-2)(n-k) .
\]
At \(k=1\) this is \(-(n-1)\) by pairing inverse roots. The increment from k to \(k+1\) is \(n+1-2k\) by subtracting the finite geometric sum. At \(k=2\) the multiplier vanishes. Combining opposite frequencies by the midpoint relation gives the result. The bounds \(P_l\le(l-1)/(l+1),\ P_{n-l}\le1\) follow from \(u_{l+1}\ge(l+1)(n-l-1)/n\).

For the nonlinear cut term the pair coefficient in \(\sum\eta_i E_i\) before twice the real part is
\[
 \frac{\eta_i+\eta_j}2+
   \frac{\eta_i-\eta_j}2\,\frac{w_i+w_j}{w_i-w_j}.
\]
The first part has modulus at most one. The second part is purely imaginary of modulus at most \(|\cot((i-j)a)|\), so use
\[
 \left|\Im\frac{(c-1)^2}{c}\right|
   =|\sin\beta|\frac{|r-1|}{\sqrt r}\left(\sqrt r+\frac1{\sqrt r}\right).
\]
These are precisely the identities used for CONE (17).

## 6. Kernel and support identities — SELECTION Sections 2, 3 and 5

Use BOX notation \(b=2\pi/n\). The continuous convolution kernel is
\[
 K(x)=\sum_{k=2}^\infty\frac{\cos((2k-1)x)}{2k}
     =-\tfrac12\cos x(1+\log(2\sin x))+\tfrac12(\pi/2-x)\sin x
       \quad(0<x<\pi).
\]
The identity follows by taking the real part of \(-e^{-\mathrm i x}\log(1-e^{2\mathrm i x})/2\) and removing the k equal to one term. Use radial limits. In particular the eigenvalues of convolution by \(2K\) are exactly those used in BOX.

The first recurrence of BOX (15) follows by multiplying each multiplier by \(2(\cos(lb)-\cos b)\). This cancels the sine denominators and gives \(-4\sin^2 a(l(n-l)-(n-1))/n\) on odd indices. At the grid points in question the constant has zero sum. For the other term use the twice differentiated geometric sum
\[
 \sum_{l=0}^{n-1}l(n-l)e^{\mathrm i lbj}=-n/(2\sin^2(\pi j/n))
 \quad(1\le j<n)
\]
and take half the difference with the sum at \(j+m\) to retain the odd frequencies. The second recurrence follows by multiplying the first by \(\cos(bj)\) and telescoping. The upper boundary term at \(R=\lfloor(m-1)/2\rfloor\) vanishes by antisymmetry of K and cosine about the quarter turn.

The two integral estimates required by BOX are evaluated in sign_constants.py by reflection and antiperiodicity:
\[
 J_u=\tfrac12\int_0^{\pi/2}(|H_+(x)|+|H_-(x)|)\,dx,\qquad
 H_\pm(x)=\cos(3x)\pm u\sin(3x)-2K(x),\quad u=1/2,1 .
\]
The integrand after division by two is the maximum of \(|\cos(3x)-2K(x)|\) and \(|u\sin(3x)|\). With \(p=3.141592653589793<\pi<p+10^{-15}\), use \(x_j=(p/2)(j/512)^2\). On the first interval \(|H_\pm(x)|\le6-\log x\), giving an integral below \(20x_1\) since \(\log x_1>-13\). The omitted end costs below \(10^{-12}\). On each remaining interval \([l,r]\),
\[
 |H_\pm''|\le36+(\pi/(2l))^2
\]
by \(K''+K=\cos x/(2\sin^2 x)\) and \(|\log(2\sin x)|<14\). Interpolate the two H functions linearly first, then apply the triangle inequality for the absolute value. Add \((r-l)^3\sup |H_\pm''|/12\) for integrated interpolation error.

The script uses rational arithmetic, Machin's formula with alternating series, the first 22 sine and cosine terms with remainders, and dyadic scaling into \([1,2]\) followed by the first 25 terms of \(2\operatorname{artanh}((x-1)/(x+1))\) for logarithms. Truncations on the \(10^{-22}\) grid are included. Trigonometric errors are below \(2\cdot10^{-22}\), logarithm inputs exceed \(10^{-6}\), and the pointwise allowance \(10^{-12}\) covers the effect of these errors and replacing \(\pi\) by p. Each truncation of a running sum is charged \(10^{-21}\). The resulting upper bounds rounded upward are .87176841 and 1.20743777, strictly below .9 and 1.2075 as required.
