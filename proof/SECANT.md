# A global quadratic comparison after matching

**Theorem.** For every even \(16\le n\le126\), the maximum at diameter two is attained uniquely up to isometries and labeling. In boundary order every opposite pair is a diameter. Write \(n=2m\) and \(b=\lfloor(m+1)/3\rfloor\). The intermediate diameters have the word of three runs of lengths \(b,m-2b,b\), repeated with opposite signs. In particular the diameter graph consists of an \((n-3)\)-cycle with three pendant edges. Its three attachment vertices cut the cycle into paths of lengths \(2b-1,2(m-2b)-1,2b-1\).

Section 7 gives the exact answer as a distinguished zero of an explicit square system. At \(n=16\), for example, \(\log(M_{16}/16^{16})\) lies within \(10^{-20}\) of \(0.23609616937853451238\). The proof uses CONE for matching and localization, the model estimates of BOX, and a finite calculation with rigorous error bounds.

The main point of the comparison is that contacts give **exact quadratic equalities** in the vertex coordinates. Even a coefficient of arbitrary sign times such an equality can be used in an upper bound. We use this freedom to cancel the large linear variation in the directions constrained by the contacts. The angular bounds then allow one quadratic form per graph, valid simultaneously on the whole region where a global optimizer can lie. A second use of the same comparison, at a certified stationary point, handles the equality case.

## 1. Data at a putative optimizer

All normalizations are those of CONE and FROZEN. Set \(a=\pi/n,\ w_j=e^{2\mathrm i ja},\ u_j=e^{\mathrm i(2j+1)a},\ S_1=\sin a,\ C_1=\cos a,\ \epsilon=2S_1/n,\ A=n\tan(a/2)\). Write
\[
 [z]_{ij}=(z_i-z_j)/(w_i-w_j),\qquad
 \mu(z)=2\sum_{i<j}\log|[z]_{ij}|=\log(\Delta(z)/n^n).
\]
The chord norm uses this unordered, unnormalized sum, and \(\|z\|_A=|[z]|_2\). Vertex and edge norms and brackets use normalized averages. Keep the mean-zero translation and the orientation of CONE so that \(\langle z/w\rangle\) is real and positive. Write
\[
 d_j=(z_j-z_{j+m})/2=w_j e^{\mathrm i\theta_j},\qquad
 C_j=(z_j+z_{j+m})/2,\quad \Delta C_j=\epsilon u_j(q_j+\mathrm i p_j).
\]
Here \(\Delta\) with a subscripted list denotes the next minus current entry. The intermediate unit direction is
\[
 E_j=(d_j+d_{j+1}+\sigma_j\Delta C_j)/2
             =u_j e^{\mathrm i\chi_j},\qquad \sigma_{j+m}=-\sigma_j .
\]
Indeed a \(+1\) is the contact \(j+1,j+m\), and a \(-1\) the contact \(j,j+1+m\). These are the only options by CONE and the exact contact count. The unit E lies strictly between the two neighboring unit d directions.

Use the individual final upper bounds \(D_0,U_0\) from CONE Section 12. They bound \(n^2\langle1-\cos\theta\rangle\) and the edge entropy. Let \(r_-<1<r_+\) be outer bounds on every edge ratio, obtained from \(\Phi(r_\pm)\ge U_0\), with \(\Phi(r)=r-1-\log r\). Put
\[
 \tau=\arccos(1-D_0/(2n)),\qquad
 \delta=\max_{r=r_-,r_+}|2\arcsin(S_1r/2)-a|.
\]
The principal angle satisfies \(|\theta_j|\le\tau\) by its two copies. Each turn from d to E or from E to the next d equals \(2\arcsin(S_1r/2)\) for one of the two edge ratios. Consequently
\[
 |\chi_j-\theta_j|,\ |\chi_j-\theta_{j+1}|\le\delta,\qquad
 |\chi_j|\le\tau+\delta.                                                      \tag{1}
\]
For clarity about lifts, the positive turns are below \(\pi\), since a longer turn is excluded by the antipodal order. The sum of the two turns in the slot equals \(2a+\theta_{j+1}-\theta_j\) modulo \(2\pi\), and the bounds above put both sides within an interval of length less than \(2\pi\). Thus the indicated differences are ordinary real differences after choosing the lift of \(\chi_j\).

For each separation \(k\le m\) use
\[
 |[z]_{ij}|\le R_k,\qquad |\arg[z]_{ij}|\le B_k .
\]
Here \(R_k\) is the smaller of \(1/\sin(ka)\) and \(k S_1 r_k^+/\sin(ka)\) with \(r_k^+\ge1,\ \Phi(r_k^+)\ge U_0/k\). Use the triangle inequality followed by Jensen on the k edges. The angles are certified by CONE (7) at the given \(D_0,U_0\). At m we can also use \(\tau\), and at one, \(\tau+\arcsin(S_1r_+/2)\). Indeed each edge is a signed difference of two consecutive directed diameters, so its direction relative to the regular edge is the average of their deviations plus or minus \(a/2\). More explicitly the two angles are \(h_j+(b_j-\sigma_j a_j)/2,\ h_j+(b_j+\sigma_j a_j)/2\), where \(h_j=(\theta_j+\theta_{j+1})/2,\ a_j=a+\Delta\theta_j/2,\ b_j=\chi_j-h_j\). The bound uses that both turns are at most \(2\arcsin(S_1r_+/2)\).

Use CORE Section 3 for the decomposition \(C=C^0(q)+v,\ p=\mathsf J q+p_v\) with \(q(v)=0\) and \((\mathsf J q)_j=2\Im(\widehat q_1 u_j)\). Use the operator \(T_n\), the energy \(V\) and the maximum B of BOX, writing \(f=A\sigma\). A feasible reference independent of the actual word is the balanced trial \(w+C^0((A-\epsilon/12)\sigma_{\rm bal})\) of CONE Section 8. Direct enclosure of its product gives
\[
                       \mu_{\rm trial}> B-.56/n^2.                           \tag{2}
\]
The file secant_inputs.py verifies (2), (1)'s angle ranges and the chord bounds, using secant_angles.json only for proposed angles.

## 2. A secant inequality

Let \(z^0\) be a reference and \(c^0=[z^0]_{ij}\) on a pair at separation k. Put \(y=(z_i-z_j)/(z_i^0-z_j^0)-1\). With
\[
 R=R_k/|c^0|,\quad b=B_k+|\arg c^0|<\pi/2,\qquad h=1-\cos b,
\]
choose \(0<L<1,\ L(1+2R)\le3,\ K\ge1+2h(1+L)/((2-h)(1-L))\). Then
\[
   2\log |1+y|\le 2\Re y-L(\Re y)^2+K(\Im y)^2.                             \tag{3}
\]
This is precisely the scalar proof of CONE (13) with zero entropy tax and zero angle charge. To recall it, let \(r=|1+y|,\ t=1-\cos(\arg(1+y))\). The difference of the right side and the left is
\[
 2\Phi(r)-L(r-1)^2+rt\{(K+L)(2-t)r-2(1+L)\}.
\]
It is concave in t. The first two terms sum to a nonnegative number by the Jensen bound of CONE, and for \(r\le1\) they sum to at least \((1-L)(1-r)^2\). At \(t=h\) the condition on K gives the required sign by the quadratic discriminant.

We first apply (3) on whole classes of words for a preliminary restriction. After that restriction we apply (3) with the actual reference coordinates on each word. Orders through 32 go directly to the latter step.

## 3. Spectral restriction to high-energy words

We give the detail behind secant_filter.py. Put
\[
 t_j=\sin\theta_j,\quad r_j=1-\cos\theta_j,\quad Z=[d-w],\quad
 \psi=\|t\|_A,\quad W=\sqrt{V(p_v)},\quad
 \xi=\|q-f\|_2,\quad P_f=\|\mathsf J f\|_2.
\]
Thus \(\langle t\rangle=0,\ \|r\|_A\le\tan\tau\,\psi\). Write
\[
 \gamma=\max\gamma_l,\quad g_2^2=\sum_l\gamma_l^2,\quad
 b_v=2/(n\min_{\gamma_l>0}\gamma_l),\quad c_v=1+n/(2(n-4)).
\]
By the same proof as FROZEN (4), with the actual constants, we have
\[
 \begin{gathered}
 \|p_v\|_2\le\sqrt{nb_v}\,W,\quad |[v]|_2^2\le c_v W^2,\quad
 \|T_n f\|_\infty\le g_2\sqrt{A^2-P_f^2},\\
 V(f)\le\gamma(A^2-P_f^2)/2,\quad X=[C^0(f)],\quad
 n|X|_\infty\le A+\sqrt2 P_f,\qquad
 |X|_2^2\le\min(c_v V(f)+P_f^2/2,A^2/2).
 \end{gathered}
\]
For the \(A^2/2\) bound see CONE Section 8. Divide \(0\le P_f\le A\) into 40 equal bins \([p_-,p]\). Write \(V_*=\min(B,\gamma(A^2-p_-^2)/2)\),
\(x=(A+\sqrt2 p)/n,\ F=nx\sqrt{\min(c_v V_*+p^2/2,A^2/2)}\).

Use the reference \(z^0=w+C^0(f)\) and \(Y=[z-z^0]=Z+[v]+[C^0(q-f)]\). In (3) use \(R=R_k/(1-x),\ b=B_k+\arcsin x\). Choose L slightly below or equal to \(\min(.79,3/(1+2R))\) and K just above its lower bound. With \(\lambda=.95/x\), set
\[
 l_k=\frac{L\lambda/(\lambda+L)-\lambda x^2}{(1-x^2)^2},\qquad
 k_k=\frac{K\lambda/(\lambda-K)+\lambda x^2}{(1-x^2)^2}.
\]
As in FROZEN (8), the quadratic part of (3) is bounded by \(-l_k(\Re Y)^2+k_k(\Im Y)^2\). Denote the sum by \(\mathcal Q\).

### Fourier check

For positive frequencies h up to m use the midpoint phase on each chord layer as in CONE (4). Given lists \(a_k,b_k\) depending on h, form
\[
 L_h=\sum_k t_k(k_k b_k^2-l_k a_k^2),\quad
 J_h=\sum_k t_k(l_k-k_k)a_k b_k,\quad
 K_h=\sum_k t_k(k_k a_k^2-l_k b_k^2)
\]
with layer weights \(t_k=2/n\) except \(t_m=1/n\). These weights are independent of the site list t. We prove
\[
 \mathcal Q-(n-1)D/n\le -A_s\psi^2-B_s W^2+C_s\xi^2,\quad
                       D=n^2\langle r\rangle .                               \tag{4}
\]
At even h take \(a_k=\cos(hka),\ b_k=\sin(hka)\cot(ka)\). The real and imaginary parts of Z on an offset are the average of \(-r\) plus half the t difference times the cotangent, and the average of t plus half the r difference times the cotangent, respectively. In coefficient variables \((\widehat r_h,\mathrm i\widehat t_h)\) the real and i times imaginary coefficients are thus \((-a_k,b_k)\) and \((-b_k,a_k)\) applied to these variables. Use the exact identity \(D=(n^2/2)\langle r^2+t^2\rangle\). Writing \(s=(n-1)/n,\ d_h=h(n-h)/n\), it suffices that
\[
 \begin{pmatrix}
   (L_h-s)/d_h-\eta &J_h/d_h\\
   J_h/d_h &(K_h-s)/d_h+\eta\tan^2\tau+A_s
 \end{pmatrix}\preceq0,\qquad \eta=2.5 .
\]
Indeed the extra term summed with weight \(n^2 d_h/2\) per frequency is \(\eta(\tan^2\tau\,\psi^2-\|r\|_A^2)\ge0\). The mean contributes a nonpositive term.

At odd h take \(a_k=A_{hk}, b_k=B_{hk}\) from CONE (4). For the variables \((\widehat{p-\mathsf J f}_h,\mathrm i\widehat{q-f}_h)\), the real and i times imaginary chord coefficients now use \((a_k,-b_k)/n,(b_k,-a_k)/n\). It suffices that
\[
 \begin{pmatrix}
    L_h+B_s\gamma_h &J_h\\ J_h &K_h-2C_s
 \end{pmatrix}\preceq0\quad(h\ge3),\qquad
                 L_1+K_1-2J_1\le2C_s .
\]
At one the variables are negatives of each other by closure. At a self-conjugate frequency testing the entire matrix is sufficient. The function spectral() chooses \(C_s\) at least .3, increasing it to satisfy the first harmonic and to exceed \(K_h/2\) on the remaining odd list. It uses the Schur complements to choose \(A_s,B_s\) rounded downward. These tests prove (4).

### Costs of the linear term

Put \(y=n\psi,\ z=n W\). We have \(|Z|_2\le(1+1.3\tan\tau)\psi\). In fact \(\|wt\|_A\le\psi\) by zero mean, while
\(\|wr\|_A^2\le\|r\|_A^2+n^2\|r\|_2^2/2\).
Use \(r\le|t|\tan(\tau/2)\) and \(n\|t\|_2\le\sqrt{n/(n-2)}\,\psi\). The parity calculation preceding FROZEN (9), now for \(Y=Z+[v]+[C^0(q-f)]\), gives
\[
\begin{aligned}
 n^2(B-V(f))\ \le\ &
 .56+\frac{F^2}{2(1-x^2)}-A_s y^2-B_s z^2+C_s(n\xi)^2\\
 &+\frac{2F}{1-x^2}
 \left((1+1.3\tan\tau)y+x(\sqrt{c_v}z+n\xi/\sqrt2)\right)
       +n^2\langle T_n f,q-f\rangle .                                        \tag{5}
\end{aligned}
\]
Indeed the reference contributes at most \(V(f)+|X^2|_2^2/(2(1-x^2))\). The denominator expansion of \(2\Re\sum Y/(1+X)\) gives \(-sD\) and \(-2\Re\sum YX=\langle T_n f,q-f\rangle\) before its tail. Use (2) and (4).

The following bound on \(\xi\) keeps its Cauchy–Schwarz cost small. Put \(t_e=\tan((\tau+\delta)/2)\), \(a_j^*=\tan(\theta_j/2),\ e_j^*=\tan(\chi_j/2)\). Project the difference from the regular d and unit intermediate reference onto the two midpoint axes. Since \(\cos\chi-1=-\tan(\chi/2)\sin\chi\), this gives
\[
 q_j-f_j-\sigma_j n\Delta t_j/2
  =\frac{\sigma_j C_1}{\epsilon}
      \sum_{i=j,j+1}(a_i^*-e_j^*)t_i
       +\sigma_j e_j^* n\Delta r_j/2-e_j^*p_j.                               \tag{6}
\]
Each \(|a_i^*-e_j^*|\le (1+t_e^2)\delta/2\) by (1).
Write \(d_t=\sqrt{n/(n-2)},\ d_\theta=d_t/\cos\tau,\ o=\sqrt{8/n}\), so that \(n\|\theta\|_2\le d_\theta\psi\) and \(n\|\Delta t\|_2/2\le o\psi\). We use
\[
 \begin{gathered}
 p_\infty=n(r_+-1)/\sqrt2+(D_0+n^2(\sec(a/2)-1))/2,\quad
 q_\infty=n S_1 r_+^2/(2\cos\tau)+\tan\tau\,p_\infty,\qquad
 \kappa=(a+\delta)/\sin(a+\delta).
 \end{gathered}
\]
These are valid sup bounds for p and q. Use the argument of FROZEN (6), now with total squared edge radial error bounded by \((r_+-1)^2\) by the increasing ratio \((r-1)^2/\Phi(r)\). Also \(\chi=h+b\) and
\(\sin b_j=\sigma_j\epsilon(p_j\cos h_j-q_j\sin h_j)/2\)
by FROZEN (5), with \(|b_j|\le a+\delta\). Hence
\[
 \|e^*\mathsf J f\|_2\le c_0\left[d_\theta\psi/n+
  \frac{\kappa\epsilon}{2}(\|p\|_2+q_\infty d_\theta\psi/n)\right],
 \qquad c_0=\sqrt2p(1+t_e^2)/2 .
\]
In the last term of (6) use this bound plus \(t_e(\xi+\sqrt{nb_v} W)\) for the remaining harmonics and change in q. With \(p_1=c_0\kappa\epsilon/2,\ e=t_e+p_1\) the result is
\[
 \begin{aligned}
 n\xi\le L_\xi&=\frac{(o+S_0)y+e\sqrt{nb_v}\,z+np_1 p}{1-e},\\
 S_0&=\frac{C_1\delta(1+t_e^2)d_t}{\epsilon n}
       +t_e o\tan\tau+\frac{c_0d_\theta}n(1+\kappa\epsilon q_\infty/2).
 \end{aligned}                                                                \tag{7}
\]
Here p without a norm in the scalar formulas is the upper bin endpoint.

Finally use \(q-f=\sigma n\Delta\theta/2+\mathrm{error}\) as in FROZEN (12). In the angular term \(\sigma T_n f\) has standard deviation at most \(\gamma A/2\), since its mean is \(2V(f)/A\) and the second moment is at most \(2\gamma V(f)\). With \(p_2=p+\sqrt{b_v/n}\,z+L_\xi/n,\ H_*=2(1-\cos(a+\delta))/\epsilon\), we obtain
\[
\begin{aligned}
 n^2\langle T_n f,q-f\rangle\le&
 \frac{\gamma A\sqrt{8n}}{2\cos\tau}\,y+
 g_2\sqrt{A^2-p_-^2}\left[
 \left(\frac8{n^3\epsilon\cos^2\tau}+\frac{.53 H_*d_\theta^2}{n^2}\right)y^2
     +\frac{d_\theta}{\cos\tau}y p_2\right.\\
 &\left.\hspace{12mm}+
 \frac{\epsilon n^2}{2(1+\cos(a+\delta))\cos\tau}
               (p_2+q_\infty d_\theta y/n^2)^2\right].
\end{aligned}
\]
The four terms in square brackets correspond to the Taylor remainder of \(2(1-\cos a_j)/\epsilon\), the factor \(\sec h_j-1\le.53h_j^2\), the product \(p_j\tan h_j\) and the term from \(1-\cos b_j\), respectively. Use \(\|\theta\|_A\le\psi/\cos\tau\).

Insert (7) and this last inequality into (5). The maximum of the quadratic polynomial over all real \(y,z\) is evaluated by completing the square, checking negative definiteness. Discard bins whose upper bound is strictly below \(n^2(B-V_*)\). This proves the following thresholds \(n^2(B-V(f))<L_n\) in secant_filter.log.

| n | 34 | 36 | 38, 40 | 42, 44, 46 | 48 to 126 |
|---|---|---|---|---|---|
| \(L_n\) | 70 | 55 | 48 | 43 | 52 |

## 4. Covering the words by improvement

For \(n\le40\) enumerate every length-m half-word modulo the dihedral action on its antiperiodic extension. Global sign reversal is included by shifting m. The orbit test uses all length-m windows starting at the first n positions of the three half-words \(s,-s,s\), and the same windows for the reflected half-word. From 34 use the thresholds in Section 3.

For \(42\le n\le126\) we give an improvement argument so that only a short list needs to be searched. By near_improve.py, every word above the threshold either satisfies the six-arc localization (3) of BOX, or **has a single flip improving the model**. Here a flip includes the antipodal slot. The proof is the integer calculation in BOX Sections 1 and 5, using \(B-L_n/n^2\) as lower threshold but \(4A K_n(0)/n\) as cutoff in the potential test. A wrong sign outside the arcs with potential above the negative of this cutoff can be flipped with strictly positive gain. In the two sectors through phase \(3\pi/8\), use the triples \((p,q,t)\) of BOX (4) given by
\[
 (.50,.23,.50),\quad (.45,.37,.5139) \quad (n<80),
 \qquad (.60,.25,.60),\quad (.60,.50,.6915) \quad (n\ge80).
\]
The lower t values follow by the endpoint comparisons there. The remainder of that proof is unchanged. For a localized word the interval move of BOX Section 4 improves it if an arc is not sorted, and otherwise a single slot transfer improves any nonbalanced triple. The interval move changes two signs in a common open arc of width \(\pi/12\), so their step separation is strictly below \(n/24\). None of the gains need exceed the threshold. Repeating strictly improving moves stays within the threshold and ends at a balanced word.

Reverse these moves. Start the search at the balanced orbit. For each visited class test all single flips and all two-flips with cyclic step separation strictly below \(n/24\), modulo m with the antipodal convention. Retain every neighbor passing the threshold test and continue until the set stabilizes. This includes all words that could win. In the threshold test the value is computed using the integer kernel with scale \(10^{52}\) from finite_box.py. If \(N_k\) is the number of sign disagreements over a half-period at shift k, then
\[
 V(f)=\frac{4A^2}{n^2}\sum_{k=0}^{m-1} K_n(k)(m-2N_k).
\]
This follows by grouping the convolution into shifts. The fixed point error in each resulting value is below \(10^{-14}\) by BOX Section 5. The script retains values within an extra \(10^{-7}\) in the scaled threshold \(n^2(B-V)\). Thus no boundary convention is needed for uncertain values. The output of secant_words.py contains 2,706 orbits including the 56 balanced ones.

## 5. The quadratic form for an individual graph

Fix the word \(\sigma\). In the first comparison (exclusion) take \(z^0=w+C^0(f)\). In the second (uniqueness) take the stationary \(z^0\) of Section 7. Write \(x=z-z^0\) for the trial displacement, now a complex list or a real vector of length \(2n\). The actual z is a global optimizer obeying (1). Both lists satisfy the two translation gauges and the rotation gauge. For the exclusion, use regular matching directions and regular intermediate directions \(u_j\) as auxiliary references. The latter need not be the intermediate vectors of \(z^0\) itself.

On the linear displacement define, with m-periodic extension of R and T,
\[
 -R_j+\mathrm i T_j=\frac{x_j-x_{j+m}}{2w_j},\quad
 Q_j+\mathrm i P_j=
 \frac{\Delta(x_j+x_{j+m})}{2\epsilon u_j},\qquad
                  \Omega_Y=n\Delta Y/2 .
\]
For uniqueness the reference angle deviations \(\theta^0,\chi^0\) satisfy
\[
 |\theta_j^0|<.02,\quad |\theta_i^0-\chi_j^0|<.02\quad(i=j,j+1),\qquad
 \|\sin\theta^0\|_A<.10 .                                                      \tag{8}
\]
For exclusion use \(\theta^0=\chi^0=0\) in the auxiliary reference. Let \(a_0=.02\) for uniqueness and zero otherwise. Set
\[
 \rho=\tan((\tau+a_0)/2),\qquad \chi=\tan((\tau+\delta+2a_0)/2),
 \quad \alpha=C_1(\delta+a_0)(1+\chi^2)/(n\epsilon).
\]
We need three inequalities on the actual displacement. First
\[
 \|R\|_2^2\le\rho^2\|T\|_2^2,\qquad
 \|R\|_A^2\le K_*^2\|T\|_A^2,\qquad
 K_*=\tan\tau+\mathbf1_{\rm uniqueness}
      \frac{.10\sqrt{2\mathcal H_{m-1}}}{n\cos^3\tau}.                          \tag{9}
\]
Indeed \(R_j/T_j=\tan((\theta_j+\theta_j^0)/2)\) when defined. For the second bound write \(R_j=F(t_j^0+T_j)-F(t_j^0)\), \(t_j^0=\sin\theta_j^0,\ F(t)=1-\sqrt{1-t^2}\). On the relevant interval \(|F'|\le\tan\tau,\ |F''|\le\sec^3\tau\) since \(a_0\le\tau\). On the line segment joining \((t_i^0,T_i)\) to \((t_j^0,T_j)\) both sine arguments stay in the interval. Integrating the derivative along this segment gives
\[
 |R_i-R_j|\le\tan\tau\,|T_i-T_j|+
               \sec^3\tau\|T\|_\infty |t_i^0-t_j^0|.
\]
Now T has mean zero by the orientation gauges, so use the harmonic sum in FROZEN (2) with no mean term.

The third bound is
\[
 \|Q-\sigma\Omega_T\|_2^2\le
 \frac{\alpha^2 n^2}{.4}\|T\|_2^2+
 \frac{\chi^2}{.03}\|\Omega_R\|_2^2+
 \frac{\chi^2}{.57}\|\widetilde P\|_2^2 .                                    \tag{10}
\]
Here \(\widetilde P=P\) for uniqueness, \(P+\mathsf J f\) for exclusion. To prove it repeat (6) on the difference of two angle lists. The matching cosine loss divided by the change of sine uses \(a_i^*=\tan((\theta_i+\theta_i^0)/2)\), the crossing uses \(e_j^*=\tan((\chi_j+\chi_j^0)/2)\). Thus
\[
 Q_j-\sigma_j(\Omega_T)_j
   =\frac{\sigma_j C_1}{\epsilon}
       \sum_{i=j,j+1}(a_i^*-e_j^*)T_i+
        \sigma_j e_j^*(\Omega_R)_j-e_j^*\widetilde P_j.
\]
In exclusion the change from the auxiliary reference \(E^0=u\) has q increment \(q-f\) and p increment equal to the entire p, explaining the extra term. The first norm is bounded by \(\alpha n\|T\|_2\) by (1),(8) and the derivative of tangent. Use \(|e_j^*|\le\chi\) and weighted Cauchy–Schwarz with the three positive weights summing to one.

For a contact \(e=(i,j)\), write \(C_e(z)=|z_i-z_j|^2/4-1\) and let \(\mathcal E\) be the n contacts from the fixed word. For every pair put \(y_{ij}=(x_i-x_j)/(z_i^0-z_j^0)\). Choose
\[
 L_{ij}=\min(.70,3/(1+2R))-10^{-12},\qquad
 K_{ij}=1+\frac{2h(1+L_{ij})}{(2-h)(1-L_{ij})}+10^{-12}
\]
with \(R,h\) from (3). The interval implementation uses \(\min(a,b)=(a+b-|a-b|)/2\). Define the upper polynomial
\[
 \mathcal P(x)=\mu(z^0)-\mu_{\rm target}
       +2\Re\sum y_{ij}+
        \sum\{K_{ij}(\Im y_{ij})^2-L_{ij}(\Re y_{ij})^2\}
             -\sum_{e\in\mathcal E}\lambda_e C_e(z^0+x).
\]
The target is \(\mu_{\rm trial}\) for exclusion and \(\mu(z^0)\) for uniqueness. In either case by (3) and the actual contact equalities,
\(\mu(z)-\mu_{\rm target}\le\mathcal P(x)\).
For exclusion the \(\lambda_e\) are arbitrary real numbers. For uniqueness they are the stationary multipliers. In that case the constant vanishes and the linear term is a linear combination of gauges, hence also vanishes on the displacement.

Add to \(\mathcal P\) the right minus left sides of (9), with positive multipliers \(.6 n^2,2\), respectively, and of (10) with multiplier .4. Subtract \(|\sum_i x_i|^2+(\sum_i T_i)^2\), identically zero on actual displacements. The resulting polynomial remains an upper bound. For exclusion homogenize the constant coordinate as the final row and column of the matrix. A strictly negative definite matrix excludes this word since the final coordinate is one. For uniqueness omit the zero constant and the gauge-linear term, and use the homogeneous matrix on \(2n\) variables. Strict negative definiteness forces every maximizer in that word to equal \(z^0\), since \(z^0\) is feasible.

## 6. Matrix construction and strict exclusion

The lower triangle is computed by secant_matrix.py. The variables are the real and imaginary parts of the displacement, interleaved by vertex. For a pair write \(a+\mathrm i b=1/(z_i^0-z_j^0)\) temporarily. The quadratic block on the real and imaginary parts of \(x_i-x_j\) has entries
\[
 -La^2+Kb^2,\quad (L+K)ab,\quad Ka^2-Lb^2
\]
in order \(11,12,22\). A contact adds \(-\lambda_e/4\) to both diagonals of this block. The helper pair() adds the block and its two cross blocks in the vertex variables. For (9), (10) the helper add() adds a scalar multiple of an outer product. For instance summing the four copies of a pair at half-word indices \(i<j<m\) in \(\|R\|_A^2\) gives coefficient \((1/\sin^2((j-i)a)+1/\sin^2((m-j+i)a))/2\) on \((R_i-R_j)^2\). The factor two in the multiplier of this inequality removes that denominator.

To specify a reproducible choice of multipliers in exclusion, let \(g_i=2\sum_{j\ne i}1/(z_i^0-z_j^0)\) and
\[
 a_j-\mathrm i b_j=\epsilon u_j\sum_{i>j}g_i,\qquad
 e_j=\frac{\sigma_j}{\epsilon}\big((a_j-a_{j+m})/2-(\mathsf J b)_j\big).
\]
Use \(2e_j\) for the jth crossing and
\[
 \lambda_j=\tfrac12\Re(g_j w_j+g_{j+m}w_{j+m})-C_1(e_j+e_{j-1})
\]
for the jth matching contact, each for \(0\le j<m\). This choice comes from the gradients in q and radial directions. Its only requirement is that the resulting matrix pass the strict sign test, since each contact equality is exact.

The sign test itself is the following. For a proposed negative definite matrix M, a floating point Cholesky factor of \(-M-10^{-6}I\) is multiplied by \(10^{12}\) and rounded toward zero to give an integer matrix Z. Compute \(ZZ^\top\) by integer multiplication. For every row check
\[
 N_{ii}>\sum_{j\ne i}|N_{ij}|,\qquad N=-10^{24}M-ZZ^\top
\]
with Arb enclosures. Then N is positive definite by the elementary inequality \(2|x_i x_j|\le x_i^2+x_j^2\). This proves the required sign of M regardless of accuracy of the proposed Cholesky factor. For the 2,650 nonbalanced orbits retained through Section 4 all tests passed, see secant_matrix.log. The balanced graph alone remains.

## 7. The winning stationary root and exact value

Use the canonical balanced half-word of plus, minus, plus runs of lengths \(b,m-2b,b\) and append its negative. For this word solve the real square system of size \(3n+3\) consisting of the first derivatives in z and in all multipliers of
\[
 \mu(z)-\sum_{e\in\mathcal E}\lambda_e C_e(z)
  -\alpha\sum\Re z_i-\beta\sum\Im z_i-\gamma\sum\Im(z_i/w_i).
                                                                            \tag{11}
\]
Let \(f(y)=0\) denote this system, with y the concatenation of interleaved real vertex coordinates, matching multipliers, crossing multipliers and the final three real multipliers. The root specified below is unique. At its z coordinates the answer is
\[
                           M_n=\prod_{i<j}|z_i-z_j|^2.
\]
All equations in (11) after differentiation are rational in the variables, with algebraic constants. Distinctness, also checked, permits clearing the denominators.

One exact isolating prescription is the following set of conditions on a root. The prescribed contact pairs are the only diameters, all pair lengths are at most two and strictly positive, the angle bounds and norm in (8) hold, and the homogeneous matrix of Section 5 is strictly negative definite for that root using its own multipliers. In defining the angle deviations take principal differences from the unit directions \(w_j,u_j\). Use the exact minimum for L before subtracting \(10^{-12}\) in Section 5. Any such root is the same z by the global comparison, since an actual optimizer has this word. Multipliers are unique as well, by invertibility of the Jacobian at the verified root and linearity in the multipliers. Alternatively the explicit small cube in secant_root.py gives an isolating neighborhood directly.

Here is the interval proof of existence, independent of which approximate roots a numerical iteration proposes. The code uses the actual residual and Jacobian, writing \(J=f'\). For a pair difference with coordinates \(a,b\), the contribution of the log product to the gradient on the difference is \(u(a,b)\), \(u=2/(a^2+b^2)\). The Hessian on the difference is \(uI-u^2(a,b)^\top(a,b)\), with the row convention for \((a,b)\). Add the constant contact Hessian and the rows and columns for the constraints in (11).

A few Newton steps followed by residual corrections propose a center \(y_0\) and real preconditioner E. The verifier checks at this center with \(h=10^{-23}\)
\[
 \|E f(y_0)\|_\infty<h/4,\qquad
 \|E\|_\infty<10^{10},\qquad \|I-EJ(y_0)\|_\infty<.1 .
\]
All matrix norms are maximum absolute row sums. In the full closed sup cube of radius h the code also verifies that every pair distance exceeds .021. On this cube \(\|J(y)-J(y_0)\|_\infty\le10^{10}h\). Indeed the entries of the log block are signed real and imaginary parts of \(2/(z_i-z_j)^2\), changing by at most \(12h/.02^3\) since a difference moves by less than \(3h\). There are at most \(4(n-1)\) contributions per row. Contact and gauge terms add less than \(10nh\), directly from their quadratic formulas. Thus \(y\mapsto y-Ef(y)\) contracts the closed cube into itself with Lipschitz constant below \(1/4\). Also E is invertible since its product with \(J(y_0)\) is. There is a unique root there with invertible Jacobian.

On this enclosure the verifier checks feasibility, (8), the objective against the trial, and the homogeneous matrix sign test. The prescribed distances equal two by the equations. The check of (8) uses real parts compared to \(\cos(.02)\) on the unit directions and on their relative rotations. All 56 root checks passed, see secant_root.log. As explained in Section 5, the stationary point is the only maximizer with that labeling in the stated gauges. Cyclic shifts, sign reversal and reflection are realized by cyclic relabeling and possibly reflecting the configuration. This proves uniqueness up to isometry and labeling. The symmetry and path count follow from the same argument as CORE Section 1.

## 8. Reproduction

Use the CONE calculations first, in particular the verification of plain_chain.jsonl. From the same directory, with assertions enabled, run the following. Use one numerical thread for the proposal routines as in the checks here.

~~~powershell
$env:OPENBLAS_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
$env:MKL_NUM_THREADS="1"
uv run secant_inputs.py
uv run secant_filter.py 34 128 2
uv run secant_words.py
uv run secant_matrix.py 16 128 2
uv run secant_root.py 16 128 2
~~~

In addition to the scripts listed, keep plain_verify.py, plain_chain.jsonl, secant_angles.json, finite_box.py and near_improve.py in the directory. Scripts include the dependencies in their headers. The first three checks require only python-flint in addition to the standard library. The last two also use NumPy and SciPy for proposals. The matrix and root proofs use interval tests or integer inequalities for every required sign or norm bound.
