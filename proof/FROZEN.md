# The forced centers, three runs and the winning geometry

**Sign theorem.** For every even \(n\ge128\) every maximum has the balanced triple of crossings. Write \(n=2m,\ b=\lfloor(m+1)/3\rfloor\). Up to the dihedral symmetries the successive runs in a half-word have lengths \(b,m-2b,b\). The entry via BRIDGE and CONE and the comparison below need no upper bound on n.

We use the matching and the quantitative bounds proved in CONE. The argument below keeps the log of the displacement forced by the crossing diameters separate from the log of the remaining variables. For the latter the dominant real part gives a uniform quadratic loss. We first estimate the change of the forced term without choosing any word, and then relative to the actual word. The difference between the first two sign values is of order \(n^{-2}\).

## 1. Coordinates and consequences of matching

Use CORE Sections 2 and 3, writing \(a=\pi/n,\ A=A_n=n\tan(a/2)\le1.571,\ \epsilon=2\sin a/n\). Norms on vertex and edge lists are normalized, and the chord norm is the unnormalized Euclidean norm over unordered pairs. Thus \([u]_{ij}=(u_i-u_j)/(w_i-w_j),\ \|u\|_A=|[u]|_2\), where \(w_j=e^{2\mathrm i j a}\). The same letter A in the subscript stands for the norm of CORE Section 2. Keep the orientation of CONE, so the mean of \(z_j/w_j\) is real and positive. By matching and centering, write
\[
 z=d+C,\quad d_j=w_j e^{\mathrm i\theta_j},\quad
 C=C^0(q)+v,\qquad
 \Delta C_j=\epsilon e^{\mathrm i(2j+1)a}(q_j+\mathrm i p_j),\quad
 p=\mathsf Jq+p_v.
\]
Here \(\theta\) is half-periodic with \(\langle\sin\theta\rangle=0\), C and v are half-periodic and mean zero, and q and p are real antiperiodic. The first harmonic \(\mathsf Jq\) completes closure, and \(q(v)=0\). Write \(T_n,V,B\) for the operator, quadratic energy and best sign value of BOX. In this proof use
\[
 S=\|\theta\|_A,\quad W=\sqrt{V(p_v)},\quad Q=\|q\|_2,\quad P=\|\mathsf Jq\|_2,\quad
 D_\theta=n^2\langle\theta^2\rangle/2,\quad \tau=\|\theta\|_\infty .
\]
In particular W here uses the multiplier norm. We will use \(N=128,\ \kappa=\sqrt{n/N},\ M=\sqrt{nN}=N\kappa,\ d_*=.509,\ c=4.32,\ \gamma=.251,\ b_*=.85\).

With \(D=n^2\langle1-\cos\theta\rangle\), CONE gives
\[
 .506D+.59T+1.38U<.375,\quad T\ge U,\quad
 H\le1.985,\quad .47<|[z]|<1.8,\quad |\arg[z]|<.27.                            \tag{1}
\]
Here T is the full chord entropy and U the edge entropy. On edges the angle bound follows from \(r(1-\cos\beta)\le H/n\), \(r>.47\). Using the two entries at a maximum angle, and bounding the mean by
\(|\langle\theta\rangle|\le\tau^2\|\theta\|_2/6\), we have
\[
 \tau\le.078,\qquad
 (1-\tau^2/12)D_\theta\le D\le D_\theta,\qquad
 D_\theta\le d_* S^2,\qquad n\tau\le c\kappa S.                                     \tag{2}
\]
Indeed \(D<.75\) and \(2n(1-\cos\tau)\le D\). At nonzero frequencies of \(\theta\), \(l(n-l)\ge2(n-2)\) in CORE (B), proving the third bound. For the last use Cauchy–Schwarz on the nonconstant coefficients, with
\(\sum_{0<l<n,\ l\ {\rm even}}1/(l(n-l))=\mathcal H_{m-1}/n\) for the harmonic number \(\mathcal H\), and \(\sqrt{2\mathcal H_{m-1}}\le\sqrt{2(1+\log(n/2))}<4.3\kappa\), since the square divided by n decreases from 128. Add the small mean above. The factor \(\kappa\) will be absorbed first by a bound on \(MS\) and then by a bound on \(nS\).

Put
\[
 X=[C^0(q)],\quad Z=[d-w],\quad Y=Z+[v],\qquad
 \Omega=n\Delta\theta/2,\quad h_j=(\theta_j+\theta_{j+1})/2 .
\]
The following inequalities will be used with all orders in the stated range.
\[
 \begin{gathered}
 \|\Omega\|_2\le\sqrt{8/n}S,\quad \|\Omega\|_\infty\le2S,\quad
 |Z|_\infty\le .64 S+\tau,\quad |Z|_2\le (1+1.4\tau)S,\\
 |\Re Z|_2\ge\sqrt{\cos^2\tau\, S^2-D_\theta/2}
                         -\tau\sqrt{D_\theta}/2,\qquad
 |\Im Z|_2\le\sqrt{D_\theta/2}+\tau S .                                        \tag{3}
 \end{gathered}
\]
For \(\Omega\) use \(\sin^2(la)\le4l(n-l)/n^2\) in the Fourier norm, and then half-periodicity. At separation \(k\le m\), summing k differences gives \(|\theta_{j+k}-\theta_j|\le4\sqrt{k}S/n\). Since \(\sin(ka)\ge\sqrt{k}\sin a\) (directly for k equal to two and by \(2k/n\) from three), the sine ratio in \([d]\) differs from one by at most \(.64 S\). The phase gives at most another \(\tau\). The linearization \([\mathrm i w\theta]\) has norm squared
\(S^2-n\langle\theta^2\rangle/2+n^2\langle\theta\rangle^2/2\le S^2\).
For the last inequality use \(n\tau^4/36\le(1.001D)^2/(36n)<.000123\), by \(2n(1-\cos\tau)\le D\), together with the bound on \(|\langle\theta\rangle|\) in (2).
The nonlinear remainder is at most \(\tau S+\tau\sqrt{D_\theta}/2\) by differencing \(e^{\mathrm i\theta}-1-\mathrm i\theta\) and the factor w separately. For the last two bounds set \(t=\sin\theta,\ r=1-\cos\theta\). Up to signs the real part combines \(\cot(ka)(t_i-t_j)/2\) and \((r_i+r_j)/2\). The cotangent term has squared norm \(\|t\|_A^2-n^2\|t\|_2^2/4\) since \(\langle t\rangle=0\), and \(\|t\|_A\ge\cos\tau\,S\). The other term has norm at most \(n\|r\|_2/\sqrt2\le \tau\sqrt{D_\theta}/2\). The imaginary part uses \((t_i+t_j)/2\) and the cotangent term of r, for which \(\|r\|_A\le\tau S\).

## 2. Center bounds

With the multiplier convention of BOX and CORE Section 2,
\[
 \begin{gathered}
 V(q)\le\tfrac{\gamma}{2}(Q^2-P^2),\qquad
 |X|_2^2\le 1.52 V(q)+P^2/2
    \le Q^2/2-(1/\gamma-1.52)V(q),\quad n|X|_\infty\le\|q\|_\infty+\sqrt2 P,\\
 |[v]|_2^2\le1.52 W^2,\quad |\Im[v]|_2^2\le .26 W^2,\quad
 |\Re[v]|_2^2=W^2+|\Im[v]|_2^2,\quad \Re\sum [v]X=0,\\
 \|p_v\|_2\le\sqrt{b_*n}\,W,\quad \|p_v\|_\infty\le .653 nW,\quad
                         |[v]|_\infty\le.653 W,\\
 \|T_n q\|_\infty\le.63 Q,\qquad \|\Delta T_n q\|_2\le 2\pi Q/n .                \tag{4}
 \end{gathered}
\]
Here are details of the constants. Write \(g_l=\gamma_l\) on the odd frequencies from 3 to \(n-3\). They are at most \(\gamma\), by monotonicity in BOX and the formula \(g_3=(n-4)/(4n\cos^2 a\cos(2a))\). The average of the two ratios \(b'_{l+1}/g_l,b'_{n-l+1}/g_l\) is at most \(1+n/((l-1)(n-l-1))<1.52\) as in CORE Section 3. The first frequency is handled by \(2b'_2\le1\). The real mixed term vanishes by the identity for \(P(C)\) in CORE Section 3. Both chord sup bounds follow by the root projection of CORE Section 3.

Next \(ng_l\ge 2/b_*\). For \(3\le l<32\) use \(ng_l\ge.9997(n-l-1)/(l+1)\), thereafter through m use the lower bound in CONE Section 10, and reflect. This gives the \(p_v\) bound, and antiperiodicity costs at most \(\sqrt{n/2}\) for the sup. Also
\[
 \sum_l \gamma_l^2\le
 \frac{\pi^2/6-1}{2}+\frac{2}{n}(\log(n/2)+.586-1)<.63^2
\]
by squaring the bound \(1/(l+1)+1/(n-l+1)\) on the odd list. Finally
\(\sin^2(la)g_l\le l(n-l)\sin^2 a/n\) by \((n-1)\sin^2(la)\ge l(n-l)\sin^2 a\), itself a consequence of \(u_l\ge l(n-l)/n\). Use \(\sin(la)\ge\pi l(n-l)/n^2\) to get the last derivative bound. The same estimate gives \(c_2\le 2\pi<6.29\) in CONE (9).

The cut estimates in CONE (16) give
\[
 |[z]-1|_2^2\le 4.51 T+.485H-1.38U <3.5 .
\]
For the last inequality use \(H\le1.235+D\) jointly with (1). Since Z and \([C]\) are orthogonal by the half turn, (2) to (4) give \(S<2.3\) and \(W<3.5\) once \(Q\le2.05\).

## 3. The length product in one slot

Let \(\sigma_j\) be the sign of the chosen crossing, as in the contact equation of CORE Section 3. Its oriented unit direction lies between \(d_j\) and \(d_{j+1}\) at angle \((2j+1)a+h_j+b_j\), with
\[
 |b_j|<a_j=a+\Delta\theta_j/2 .
\]
This uses the turn order in CORE Section 1. In particular \(a_j\le a+2S/n\). From the contact equation
\[
 \sigma_j\epsilon(q_j+\mathrm i p_j)e^{-\mathrm i h_j}
                =2(e^{\mathrm i b_j}-\cos a_j),
\]
we obtain, writing \(r_+,r_-\) for the two edge ratios at j and \(j+m\),
\[
 q_j=\sigma_j\frac{2(\cos b_j-\cos a_j)}{\epsilon\cos h_j}-p_j\tan h_j
     =\sigma_j\frac{n\sin a}{2\cos h_j}r_+ r_--p_j\tan h_j .                   \tag{5}
\]
Indeed the two actual edge lengths are \(4\sin((a_j\pm b_j)/2)\) in some order. They are differences of consecutive directed diameters. The numerator in the first expression is nonnegative.

We check the starting bounds
\[
                  Q\le2.05,\qquad |X|_\infty\le 8.3/M.                      \tag{6}
\]
Write \(u=(r_++r_-)/2-1,\ v_0=(r_+-r_-)/2\). Then
\[
 u^2+v_0^2\le1.55 U,\qquad
 \|p\|_2\le\sqrt n(\sqrt{3.1 U}+H/n),\qquad
 |p_j|\le n |v_0|+H/2 .
\]
Use \(\sum_{\rm edges}(r-1)^2\le3.1U\), the odd projection of the real edge ratio, and \(\sum_{\rm edges}r(1-\cos\beta)=H/n\). Since \(r^4\le1+4(r-1)+9.9(r-1)^2\) for \(r\le1.8\), we have
\[
 \langle(r_+r_-)^2\rangle\le1+4(\sec(a/2)-1)+9.9\cdot3.1 U/n .
\]
Use \(\tau\le\sqrt{1.001 D/n}\) from (2) and half-periodicity, and \(DU\le .375^2/(4\cdot.506\cdot1.97)\). Combining these estimates in (5) gives \(Q\le2.05\). To see the sup bound, with \(L=n\sin a/2\le1.571\) use
\[
 |q_j|\cos\tau\ \le L(1+1.55U)
       +\sqrt{(4L^2+1.001nD)\,1.55 U}+\tau H/2 .
\]
This follows by Cauchy–Schwarz on \(2L u+n\tau |v_0|\). Use the product bound on DU and \(U<.20\). Divide by \(\kappa\) and use \(n/\kappa^2=N\), \(1/\kappa\le1\). After adding \(\sqrt2 Q/\kappa\) the result is less than 8.3. Since \(M=n/\kappa\), this proves (6).

## 4. The log at fixed forced centers

Let a row of the calculation have bounds \(S\le s,\ W\le w,\ P\le p,\ \tau\le t\), \(t=\min(.078,cs/N)\). After the initial row require also \(\kappa S\le s\), so that \(n\tau\le cs\) by (2). Use \(r_*=\sqrt{2d_*}\), and put \(D_*=1.571+2s+.64s^2\), \(H_*=\sec t\). Taylor's formula gives
\[
 0\le 2(1-\cos a_j)/\epsilon\le A+\Omega_j+.16\Omega_j^2 .
\]
Indeed \(1/(n^2\epsilon)<.16\). Use (5) with \(\cos b_j\le1\), square the last polynomial and use \(\langle\Omega\rangle=0\) and (3). After taking the norm, add the p term in (5). The following are valid upper bounds q and \(X_*\) on \(Q\) and \(n|X|_\infty\), respectively, with the one exception in (6) noted below.
\[
 \begin{aligned}
 q&=H_*\left(\sqrt{1.571^2+
        (1+.32\cdot1.571+.64s+.1024s^2)8s^2/N}
                     +cs(p/N+\sqrt{b_*/N}\,w)\right),\\
 X_*&=H_*D_*+H_* cs(\sqrt2 p/N+.653 w)+\sqrt2 p .
 \end{aligned}                                                                \tag{7}
\]
After the first line one may replace p by \(\min(p,q)\). Take \(x=X_*/N\). If \(V(q_{\rm list})\ge m_0\), where \(q_{\rm list}\) denotes the actual q field, use
\[
 H_X=\min\left(q^2/2,\ q^2/2-(1/\gamma-1.52)m_0,\
                      1.52\gamma q^2/2+p^2/2\right).
\]
By (4), \(|X|_2^2\le H_X\). Without the lower bound just use \(H_X=q^2/2\). Put \(F=X_*\sqrt{H_X}\), so \(|X^2|_2\le F/n\). In the initial row we instead take \(q=2.05,\ X_*=8.3\) from (6), using \(|X|_\infty\le X_*/M\le x,\ |X^2|_2\le F/M\).

Let \(R=Y/(1+X)\), pointwise. Choose \(L,K\) so that
\[
           2\log|1+R|-2\Re R\le -L(\Re R)^2+K(\Im R)^2.                     \tag{8}
\]
There are two sufficient tests in frozen_verify.py. The first uses CONE (13) with no transfer or entropy term, namely \(W_k=\tau_{\rm tax}=0\). Use \(|1+R|\le1.8/(1-x)\) and \(|\arg(1+R)|\le.27+\arcsin x\) by (1). Thus it suffices that
\[
 L(1+3.6/(1-x))\le3,\quad
 (1-L)((K+L)(2-h)-2(1+L))>h(1+L)^2,\quad h=1-\cos(.27+\arcsin x).
\]
The other test bounds \(|R|\le r=(.64s+t+.653w)/(1-x)\). For \(r<1\) the log series gives (8) if \(2r/(3(1-r))\le\min(1-L,K-1)\).

For any \(\lambda>K\) define
\[
 l=\frac{L\lambda/(\lambda+L)-\lambda x^2}{(1-x^2)^2},\qquad
 k=\frac{K\lambda/(\lambda-K)+\lambda x^2}{(1-x^2)^2}.
\]
The right side of (8) is at most \(-l(\Re Y)^2+k(\Im Y)^2\). Indeed \((1-x^2)/(1+X)\) lies in the disk of radius x about one. Add a complex increment of length at most \(x|Y|\) to Y, penalize its squared length with coefficient \(\lambda\), and complete the two squares separately.

Let \(s_n=(n-1)/n\). Summing and using parity in \(Y=Z+[v]\), (2) to (4) give
\[
 -s_n D-l|\Re Y|_2^2+k|\Im Y|_2^2\le-A_0 S^2-B_0 W^2 ,
\]
where
\[
 \begin{aligned}
 A_0&=l\cos^2t-kt^2-lt\sqrt{d_*}-2kt\sqrt{d_*/2}\\
 &\qquad +d_*\min(0,(1-1/N)(1-t^2/12)-(l+k)/2),\\
 B_0&=l-.26(k-l).
 \end{aligned}
\]
In the real part in (3), bound the cross term in the squared lower bound by \(t\sqrt{d_*}S^2\). For the linear term in (8),
\[
 2\Re\sum Y/(1+X)
 \le -s_nD+\frac{2F}{n(1-x^2)}
             \left((1+1.4t)S+x\sqrt{1.52} W\right).
\]
The constant denominator term uses the mean, the term linear in X vanishes by parity and (4), and among later terms Z pairs only with even powers of X, \([v]\) only with odd powers. Similarly \(2\sum\log|1+X|\le V(q_{\rm list})+F^2/(2n^2(1-x^2))\). In the initial row these two remainders have denominators \(M(1-x^2)\) and \(2M^2(1-x^2)\), respectively, since only \(|X^2|_2\le F/M\) is being used.

The trial of CONE Section 8 gives \(\mu\ge B-.9/n^2\). Indeed \(B\le.251\cdot1.571^2/2<.31\), the balanced word has \(P_f=\|\mathsf J f\|_2\le7.3/n\) by the formula there, and the unshrunk trial has \(|X|_2^2\le1.52 B+P_f^2/2\). Use \(n|X|_\infty\le1.571+\sqrt2 P_f\) and the same shrinkage and log tail. We obtain
\[
 n^2(B-V(q_{\rm list}))\le
          -A_0 y^2-B_0 z^2+P_0 y+Q_0 z+R_0,\quad y=nS,\quad z=nW,             \tag{9}
\]
with
\[
 P_0=2F(1+1.4t)/(1-x^2),\quad Q_0=2Fx\sqrt{1.52}/(1-x^2),
 \qquad R_0=.9+F^2/(2(1-x^2)).
\]
In the initial row replace n by M in (9), including the definitions \(y=MS,\ z=MW\), keeping the actual quantities \(B,V,S,W\). The trial loss is still bounded by \(.9/M^2\) since \(M\le n\).

## 5. Two comparisons for the forced term

Resume q as a field when writing \(V(q),T_n q\) and as its upper norm bound otherwise. Put \(f=A\sigma,\ d_f=B-V(f)\). We use the template
\[
 n^2\{B-V(q)\}\ge \alpha n^2 d_f-\mathcal P(y,z).                               \tag{10}
\]
In particular (9) and (10) give a quadratic constraint with no unknowns except \(y,z,d_f\).

First take \(\alpha=0\). In the support argument of CONE (9) use the more precise amplitude from (5). Namely
\[
 |q_j|\le A+\Omega_j+\mathcal E_j,\qquad
 \mathcal E_j=.16\Omega_j^2+.51D_* h_j^2+H_*|h_j p_j|.
\]
This follows from \(\sec h-1\le.51h^2\). The mean, multiplied by \(n^2\), is bounded by
\[
 E(y,z)=\left(\frac{1.28}N+\frac{.51 D_* r_*^2}{N^2}\right)y^2
               +H_*r_*y(p+\sqrt{b_*/N}\,z) .
\]
For \(g=T_n q\) we have
\(\langle |g|,\Omega\rangle\le 6.29\sqrt{V(q)}S/n\)
by the modulus argument in CONE (9). Since \(A\operatorname{sgn}g\) with antiperiodic ties is a word, convexity gives (10) with
\[
               \mathcal P=6.29\sqrt{\gamma/2}\,q\,y+.63q E(y,z).               \tag{11}
\]
This also works with M in place of n in (10) in the initial row. For example \(M^2\langle|hp|\rangle\le r_* y((M/n)p+\sqrt{b_*/n}\,z)\) with \(y=MS,\ z=MW\). The terms quadratic in S use exactly the same coefficients, and \(M/n\le1\) in the angular term.

In the second comparison \(s<.5,\ w<.3,\ t<.02\). Take \(\alpha=1-4s/\pi\). Set \(g=T_n f\) and \(e=q-f-\sigma\Omega\). The supporting plane at f gives \(A\langle |g|-\sigma g\rangle\le d_f\). Therefore
\[
 V(q)\le B-(1-4s/\pi)d_f+\langle |g|,\Omega\rangle+
                 .63\cdot1.571\|e\|_1+\tfrac\gamma2\|q-f\|_2^2.                \tag{12}
\]
To bound the second term on the right after the loss use CORE (C). If \(D_g\) is the normalized standard deviation of \(|g|\), then
\[
 n|\langle |g|,\Omega\rangle|\le 2 S\sqrt{D_g\,2\pi\cdot1.571},\qquad
 D_g^2\le 2\gamma V(f)-(2V(f)/1.571)^2 .
\]
This uses (4) for the derivative of g. Use \(D_g\le \gamma\cdot1.571/2\) or substitute a lower bound on \(V(f)\) above the vertex of the quadratic.

In (5) the difference from replacing \(\cos b_j\) by one is at most
\[
 \frac{\epsilon}{2(1+\cos b_j)\cos h_j}
    (|p_j|+t|q_j|)^2\le\frac{1.58}{n^2}(|p_j|+t|q_j|)^2
\]
by the imaginary part of the contact equation and \(|b_j|\le(\pi+2s)/n\). The remaining error is bounded by \(\mathcal E_j\), by the same expansion as in (11). Put \(p_2=p+tq,\ p_*=(\sqrt2 p+t X_*)/N+.653w\). The rms of \(|p_j|+t|q_j|\) is at most \(p_2+\sqrt{b_*/n}\,z\), and its maximum at most \(np_*\). Consequently
\[
 \begin{aligned}
 n^2\|e\|_1&\le E(y,z)+1.58(p_2+\sqrt{b_*/N}\,z)^2,\\
 n\|q-f\|_2&\le a_1 y+a_2 z+a_3,\qquad
 a_1=(1+.32s)\sqrt{8/N}+.51 D_*r_* t/N+cH_*p/N,\\
 a_2&=(cH_*s+1.58p_*)\sqrt{b_*/N},\qquad a_3=1.58p_*p_2 .
 \end{aligned}
\]
For \(a_1\) use \(\|\Omega^2\|_2\le2s\|\Omega\|_2,\ \|h^2\|_2\le t\|h\|_2,\ \|\theta\|_\infty\le c\kappa S/n\) with \(\kappa/n\le1/N\). For \(a_2\) use \(n\tau\le cs\) in the mixed term. These formulas give \(\mathcal P\) directly from (12).

## 6. The model comparisons needed here

The following strengthening of BOX in this range suffices.
\[
 \begin{gathered}
 B>.256,\qquad n^2 d_f>12\quad\text{for a nonbalanced word},\\
 n^2 d_f<27\ \Longrightarrow\ P_f\le25/n,\qquad
 n^2 d_f<13\ \Longrightarrow\ P_f\le15/n .                                   \tag{13}
 \end{gathered}
\]
For the first two and the localization (3) of BOX with threshold 27 in place of 13, use near_check.py up to 4094. This repeats exactly the integer proof of finite_box.py with 27 in the cutoff and comparison value, keeping the checks of the kernel signs and runner-up gap. The smallest verified lower bounds for B and the gap are above .258 and 12.10 respectively. From 4096 the same continuous proof in BOX works. In (10) there after subtracting \(27/n^2\) the lower bound still exceeds .2652 by the last check in near_check.py, and \(4A\cdot.008/n>27/n^2\). For the gap use BOX (14) with \(|2\pi b/n-\pi/3|\le2\pi/(3n)\). On this interval \(K(\pi/3)<-.1605,\ |K'|<2\) by the explicit formula there. The approximation error is less than .001, so \(K_n(b)<-.158\), giving the stated bound.

A noninterval move in BOX Section 4 gains more than \(13/n^2\), hence there can be at most two such moves (shifting the last component one step toward the beginning of the arc). Each changes the first coefficient by at most \(8A\sin(\pi/24)/n<1.65/n\), as the two switched sites in a half-period lie in the same open arc of length \(\pi/12\). When all components are intervals, the word has three runs, with range at most three. Indeed, a spread at least four would permit a transfer gaining at least \(3\cdot32 A^2\cdot.083/n^2\), still leaving a spread at least two, hence a nonbalanced word. This exceeds the permitted total loss using the gap above. A spread of three or less implies \(\sum(r_i-n/6)^2\le6\). The Fourier bound in CONE Section 8 is
\[
 |\widehat f_1|\le \sec^2(a/2)(2\pi/n)\sqrt{\sum(r_i-n/6)^2}.
\]
One interval move and this bound give \(P_f=\sqrt2|\widehat f_1|\le25/n\). After two moves the loss is below \(1/n^2\), so the final triple is balanced and the bound follows as well. Under threshold 13 the BOX classification gives spread at most two and a sum of squares at most \(8/3\), giving \(P_f\le15/n\).

## 7. Closing the estimates

Run the standalone checks by uv run near_check.py and uv run frozen_verify.py. The latter uses Arb at 144 bits. The function row() computes (9) and (10). First, maximizing the right side of (9) gives a lower bound on \(V(q)\) using \(B>.256\), and therefore \(P\le\sqrt{q^2-2V(q)/\gamma}\) using the bound on the norm for q. For (10) the combined inequality has the form
\[
  \alpha n^2 d_f+A' y^2+B' z^2\le C' yz+P' y+Q' z+R' .
\]
The function square() checks positive definiteness of the quadratic form and completes both squares. It outputs upper bounds for y and z and for \(\alpha n^2 d_f\). Explicitly put \(H=A'B'-C'^2/4\), \(u=(B'P'+C'Q'/2)/(2H)\), \(v=(A'Q'+C'P'/2)/(2H)\), \(M=R'+(P'u+Q'v)/2\). The three bounds are
\(u+\sqrt{M B'/H},\ v+\sqrt{M A'/H},\ M\).

The data table in check() uses columns \(s,w,p,L,K,\lambda\), a choice of mode (0 initial, 1 support, 2 signed), and optional previous bounds on \(V(q)\) from below and \(n^2 d_f\) from above. The code checks that each row implies the inputs to the next. In particular it uses \(|P-P_f|\le\|q-f\|_2\) and (13) as soon as a loss below 27 or 13 is available. The initial row gives \(MS<104,\ MW<73\). In particular \(\kappa S<104/N<.88\). Each later row bounds \(nS\), so its comparison with the next s times N bounds \(\kappa S\) as well. At the end of the support stage \(nS<22.71,\ nW<14.02,\ V(q)>.253,\ P<.721\). The first signed row uses the unrestricted variance bound since no upper bound on the word loss is yet available. The signed rows give successive upper bounds 39.58, 26.81, 23.57, 12.52 and 11.15 for \(n^2 d_f\). Thus by (13) the winning word is balanced and
\[
                           S<7/n,\qquad W<4/n .                               \tag{14}
\]

## 8. Strict concavity, symmetry and exact value

Use the mean-zero angle gauge from now on. Set
\[
                  \mathcal B=\{S<8/n,\quad W<5/n\}.
\]
By (14), an optimizer can be put in this set. Indeed the rotation through \(-\langle\theta\rangle\) does not change S and has size at most \(\tau^2\|\theta\|_2/6\). Rotating C changes each of q and p in rms by at most \(|\langle\theta\rangle|\sqrt n\|C\|_A\) using just the edge part of the norm, and in sup by at most \(|\langle\theta\rangle|n\|C\|_A\). In W the change is at most the rms change of p times \(\sqrt{\gamma/2}\), since only its higher modes enter. Use (14), (2), \(\|C\|_A<2\) and (5) to see that also \(\|q\|_\infty<1.8\) in the new gauge. The crossing has positive real part in the midpoint frame by the same bounds.

For any fixed word and \((\theta,v)\in\mathcal B\), solve the contact equation of CORE Section 3 in \(\|q\|_\infty\le1.8\):
\[
 q_j=\sigma_j G(D_j,h_j,r_j)/\epsilon,\qquad
 D_j=2\cos a_j,\quad r_j=\sigma_j\epsilon (p_v+\mathsf J q)_j,\quad
 G(D,h,r)=\sqrt{4-(D\sin h+r)^2}-D\cos h.
\]
The following estimates include the derivative calculation for uniqueness. All decimal inequalities are checked with rational arithmetic in frozen_curve.py. Write \(c_0=4.3\kappa,\ H_0=8c_0,\ E=D\sin h+r\). In this section the two constants \(H_0,c_0\) depend on n. The scalar checks evaluate at \(n=N\), since every occurrence of \(\kappa\) after substitution is accompanied by at least \(n^{-1/2}\) and \(\kappa/\sqrt n=1/\sqrt N\). Using mean zero and the harmonic sum from (2), we have
\[
 |h|\le H_0/n^2,\quad \|p\|_\infty\le5.82,\quad |E|\le106\kappa/n^2,\quad
     |a_j|\le3.27/n,\quad 2-D\le11/n^2,\quad 6.28<n^2\epsilon<6.29 .
\]
On these ranges direct differentiation gives
\[
 \begin{gathered}
 |G_D|\le1.00002,\quad |G_h|\le38/n^2,\quad |G_r|\le54\kappa/n^2,\\
 |G_{DD}|,|G_{Dh}|,|G_{Dr}|\le .01,\quad
 |G_{hh}|\le20/n^2,\quad |G_{hr}|\le1.01,\quad |G_{rr}|\le.501.
 \end{gathered}
\]
For \(G_h\) first use \(|G_h(D,h,0)|\le2|h|(2-D)\) by rationalizing, then the mixed derivative. For \(G_{hh}\) use \(F(E)=\sqrt{4-E^2},\ |F''(E)+1/2|\le E^2\), retaining \(D-D^2/2\) together. In detail the error beyond \(D-D^2/2\) is at most \(4|E|^2+3h^2+2(54\kappa/n^2)|h|\), while \(D-D^2/2\le11/n^2\). In \(G_h\) the factor \(|h|\) comes with \(2-D\), and the remaining term is bounded by \(1.01\cdot6.29\cdot5.82/n^2\). Thus \(G_{hh},G_h\) retain constant numerators. The map into the q cube has sup at most
\[
 1.571+16/n+.16(16/n)^2+38H_0/(6.28 n^2)+54\kappa\cdot5.82/n^2<1.8.
\]
Its derivative in q has sup norm at most \(\sqrt2\cdot54\kappa/n^2\). Thus it defines a unique smooth solution by contraction.

Take a line of parameters with derivative \((\eta,v_*)\), normalized by \(u^2+b^2=1,\ u=\|\eta\|_A,\ b=\sqrt{V(p_{v_*})}\). For a single slot
\[
 D'=-\sin a_j\,\Delta\eta_j,\quad D''=-\cos a_j(\Delta\eta_j)^2/2,\quad
 h'=(\eta_j+\eta_{j+1})/2 .
\]
Consequently
\[
 \|D'\|_\infty\le13.1/n^2,\quad \|D'\|_2\le18.51/n^{5/2},\quad
 \|h'\|_2\le1.01/n,\quad\|h'\|_\infty\le c_0/n.
\]
The first derivative equation yields
\[
 q_1:=\|q'\|_2\le
 \frac{1.00002\cdot18.51/(6.28\sqrt n)+38\cdot1.01/(6.28 n)
            +54\kappa\cdot .923/n^{3/2}}{1-54\kappa/n^2}<.35.
\]
Thus \(\|p'\|_2\le p_2\sqrt n,\ \|p'\|_\infty\le p_m n\), where \(p_2=.923+q_1/\sqrt n<.955,\ p_m=.653+\sqrt2 q_1/n<.658\).

For the second derivative insert \(D'', r''=\sigma\epsilon\mathsf J q''\) and the six Hessian terms. The following pairs bound respectively the rms and absolute mean, after division by \(\epsilon\), before the term in \(r''\).
\[
 \begin{array}{c|cc}
 &\text{rms}&\text{absolute mean}\\ \hline
 G_D D''&1.00002\cdot4\sqrt{32}/(12.56\sqrt n)&1.00002\cdot32/(12.56 n)\\
 2G_{hr}h'r' &2.02 c_0p_2/\sqrt n&2.02\cdot1.01p_2/\sqrt n\\
 G_{rr}(r')^2 &.501\cdot6.29p_2p_m/\sqrt n&.501\cdot6.29p_2^2/n
 \end{array}
\]
For the remaining terms use the rms bound
\[
 .01\,\frac{13.1}{6.28}
 \left(\frac{18.51}{n^{5/2}}+\frac{2\cdot1.01}{n}
          +\frac{2\cdot6.29 p_2}{n^{3/2}}\right)
          +\frac{20c_0\cdot1.01}{6.28 n^2}.
\]
The term in \(r''\) adds at most \(54\kappa\|q''\|_2/n^2\) to either column. Thus \(\|q''\|_2<1.10,\ \|q''\|_1<.225\), and
\[
 V(q)''\le .251 q_1^2+.63\cdot 1.8\|q''\|_1<.29 .                              \tag{15}
\]

To finish let \(\delta=[z]-1\). In the log product the sum of the linear and quadratic terms is
\[
 2\Re\sum\delta-\Re\sum\delta^2
             =-s_n D-\Re\sum Z^2+V(q)-W^2 .
\]
Here D again means the global \(n^2\langle1-\cos\theta\rangle\) in the current gauge. For the first two terms on the right the second derivative at \(\theta=0\) is exactly \(-2u^2\), using (3) in its linear form. Elsewhere it is bounded by \(-2u^2+.04\). Indeed
\[
 |Z'-[\mathrm i w\eta]|_2\le 2H_0/n^2,\quad
 |Z''|_2\le 2c_0/n+(c_0/n)(1.01/\sqrt2+c_0\cdot 8/n^2)<.1.
\]
Difference the products \(w\eta(e^{\mathrm i\theta}-1)\) and \(w\eta^2e^{\mathrm i\theta}\) using \(\|\eta\|_\infty\le c_0/n\). For the change in \(D''\) use \(d_* H_0^2/n^4\), and for the other term use (3). The term \(-W^2\) gives \(-2b^2\).

By (3), (4) in this gauge,
\[
 e:=|\delta|_\infty\le .64(8/n)+H_0/n^2+(1+\sqrt2)1.8/n+.653(5/n)<.104,\quad
 |\delta|_2\le (1+1.4H_0/n^2)8/n+1.8/\sqrt2+\sqrt{1.52}\cdot5/n<1.40 .
\]
In particular all the logs exist across the convex parameter domain. Also \(|\delta'|_2\le\sqrt{1.52}+q_1/\sqrt2\) by orthogonality of the angle and free center parts, and \(|\delta''|_2\le.1+\|q''\|_2/\sqrt2\). The second derivative of the remaining log terms has modulus at most
\[
 2((1-e)^{-2}-1)|\delta'|_2^2+
       2|\delta''|_2\,e|\delta|_2/(1-e).
\]
This follows by taking the first two derivatives of \(2\log(1+\delta)-2\delta+\delta^2\). Adding the bounds, frozen_curve.py gives \(\mu''<-.2\) in every such direction. This proves strict concavity.

At a global optimum all other distances are strictly below two by SATURATION. A small parameter neighborhood therefore preserves feasibility, so the derivative in the full parameter space vanishes. Fix the canonical balanced word and its sign-reversed second half. At least one optimizer has this word after a dihedral relabeling with reflection if needed. It follows that there is exactly one zero of the gradient on \(\mathcal B\) with the q branch above. At this zero the exact answer is
\[
                        M_n=\prod_{i<j}|d_i+C_i-d_j-C_j|^2.
\]
As in CORE Section 1 the configuration is unique modulo direct and reversing isometries and permutations. It has reflection symmetry and, if \(6\mid n\), threefold rotational symmetry. The diameter graph is an \((n-3)\)-cycle with three leaves, cutting the cycle into paths of lengths \(2r_j-1\) for the three balanced run lengths \(r_j\).
