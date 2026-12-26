# Localization by chord layers and the cost of a missing contact

**Theorem.** At every even order \(n=2m\) from 16 onward, every global maximum has all m opposite diameters in boundary order. All other diameters have offset \(m\pm1\), one intermediate diameter between each consecutive pair of oriented opposite diameters. With SINE and the elementary quadrilateral case this gives the matching at every even order from four. The argument uses SATURATION, the basic harmonic identities of CORE and the paired projections of Puniru. Only the smaller range 16 through 126 uses the sign-box upper bound in BOX. No sign pattern is assumed.

Sections 7 through 11 prove the theorem from 128. Both ranges use the projection in BRIDGE (8). Section 12 covers the smaller orders, with independent verification of all optimization witnesses. Selection of the signs after the matching is a separate question.

## 1. The geometric obstruction

Use diameter two. Write \(w_i=e^{2\pi i\,\mathrm i/n},\ a=\pi/n,\ n=2m,\ S_j=\sin(ja),\ C_j=\cos(ja)\). List the n sites in positive boundary order. Center and rotate so \(\langle z_i/w_i\rangle=\rho\ge0\). By opposite chords \(\rho\le1\). Put \(D=n^2(1-\rho)\) and \(d=D/2\). Let
\[
 c^k_i=(z_{i+k}-z_i)/(w_{i+k}-w_i)=r^k_i e^{\mathrm i\beta^k_i},
 \quad \Phi(r)=r-1-\log r,\quad U=\sum_i\Phi(r_i^1).
\]
All angle errors here are principal. Suppose opposite matching fails in SATURATION. The walk in CORE Section 1 then visits offset \(m+2\). In boundary order write that contact as \(C,D'\), and the two sites immediately inside its long arc as \(A,B\). Thus \(A,B\) are an opposite pair. Write \(x=|A-C|,\ y=|B-D'|\).

**Lemma.** When \(x,y\le1\),
\[
 4-|A-B|^2\ \ge\
 2xy\cos(\arcsin(x/4)+\arcsin(y/4)).
\]
Indeed place \(C=(-1,0),D'=(1,0)\) with A,B above the line. Write
\[
 A-C=x(\sin u,\cos u),\qquad B-D'=y(-\sin v,\cos v).
\]
By the two other distances \(u\in[\arcsin(x/4),\pi/2]\) and similarly for v. The left side is
\[
 4x\sin u-x^2+4y\sin v-y^2+2xy\cos(u+v).
\]
For each fixed v the u derivative divided by \(2x\cos u\) equals \(2-y\sin v-y\cos v\tan u\), nonincreasing. The function therefore attains its minimum over u at an endpoint. Apply the same argument to v. At both lower endpoints we get the claimed expression. At \(u=\pi/2,\ v=\arcsin(y/4)\) it is \(4x-x^2-xy^2/2\ge2xy\), and likewise by exchange. At both upper endpoints it is \(4(x+y)-(x+y)^2\ge2xy\).

The two copies of that opposite pair in the mean defining \(\rho\) imply \(D\ge n(4-|A-B|^2)/4\). In particular, if \(L\le1\) satisfies \(\Phi(L)=U/2\) and \(R\ge1\) satisfies \(\Phi(R)=U\), then failure of matching forces
\[
 D \ \ge\ 2n S_1^2 L^2(1-S_1^2R^2/2),\qquad 2S_1R\le1.                 \tag{1}
\]
The condition on R is a hypothesis for this bound. Use convexity of \(\Phi(e^t)\) on the two log lengths to get \(xy\ge4S_1^2 L^2\).

## 2. The linear inequalities

Use normalized cyclic means. For each layer \(1\le k\le m\) define \(X_k,I_k,E_k,T_k\) as \(n^2/2\) times the means respectively of
\[
 (r\cos\beta-1)^2,\quad r^2\sin^2\beta,\quad r(1-\cos\beta),\quad\Phi(r).
\]
Here \(r,\beta\) are on that layer. Put \(Y_k=E_k-d,\ P_k=X_k+I_k-2E_k\). These are the same scaled means of \(r-1,(r-1)^2\), respectively. Write \(t_k=2/n\) up to \(k=m-1\) and \(t_m=1/n\). Then
\[
 Y_1\le \tfrac12n^2(\sec(a/2)-1),\quad
 \sum t_k(Y_k-T_k)=\mu/2,\quad Y_m+P_m\le0,\quad U=2T_1/n.             \tag{2}
\]
Use the difference polygon bound for the first and \(r^m_i\le1\) for the third. Here \(\mu=\log(\Delta/n^n)\) in diameter-two normalization.

Use the paired projection of [Puniru, Section 2](https://github.com/Puniru01/erdos-1045-note/tree/52b7221ac5943e292fd88cf5100aac5f829e3bb0), in the elementary version where we omit sibling compensation. For \(k=h+l\le m,\ h,l>0\),
\[
 Y_k\le\frac{S_h}{S_k}(C_l Y_h+M_l T_h)+\frac{S_l}{S_k}(C_h Y_l+M_h T_l).       \tag{3}
\]
Here \(M_j\) can be any positive number satisfying
\[
 M_j\ge S_j^2/C_j,\qquad M_j\log(1+C_j/M_j)\ge S_j(\pi/2-ja).
\]
To recall the argument, put \(B_i=\arg(z_{i+k}-z_i)\) in increasing lifts. Project the two ways of decomposing each k-chord onto its direction and average. The h-chord from i appears with the average of unit vectors at \(B_i,B_{i-l}\), of length \(\cos v\) for \(v=(B_i-B_{i-l})/2\in[0,\pi/2]\). These turns and their mean \(la\) follow from crossing chords and one total turn, as in Puniru's angular lift lemma. For each \(v\in[0,\pi/2]\),
\[
 x(\cos v-C_l)+S_l(v-la)\le M_l\Phi(x).
\]
Minimizing in x reduces this to \(Q(v)=M_l\log(1+(C_l-\cos v)/M_l)-S_l(v-la)\ge0\). At \(v=la\) both Q and its derivative vanish. The second derivative has the sign of \((M_l+C_l)\cos v-1\), nonnegative up to \(la\) and changing at most once. Use the endpoint price at \(\pi/2\). The l-chord terms are the same with exchanged roles.

## 3. Spectral identities

Expand the real and imaginary parts \(x_i,y_i\) of \(c_i^1-\rho\) on frequencies \(e^{\mathrm i h(2i+1)a}\). For \(1\le h\le m\) take the positive semidefinite 2 by 2 real covariance
\[
 \Omega_h=b_h
 \begin{pmatrix}|\widehat x_h|^2 & \Re(\widehat x_h\overline{\mathrm i\widehat y_h})\\
 \Re(\widehat x_h\overline{\mathrm i\widehat y_h})&|\widehat y_h|^2\end{pmatrix}.
\]
Here \(b_h=n^2\) for \(h<m\) and \(b_m=n^2/2\). Use the cross term at the positive h only with this factor. Closure forces the covariance at one onto the line \((1,1)\) since \(\widehat x_1=\mathrm i\widehat y_1\). At m the cross term vanishes.

Write \(R_j(k)=S_{jk} S_1/(S_j S_k)\) with \(R_0(k)=k S_1/S_k\). Set \(A_{hk}=(R_{h+1}(k)+R_{h-1}(k))/2,\ B_{hk}=(R_{h+1}(k)-R_{h-1}(k))/2\). Put \(Z=D^2/(2n^2)\). Then
\[
 X_k=Z+\sum_h (A,B)\Omega_h(A,B)^\top,\qquad
 I_k=\sum_h (B,A)\Omega_h(B,A)^\top.                                  \tag{4}
\]
For each term use \(A=A_{hk},B=B_{hk}\). Indeed summing the k consecutive edge increments multiplies the positive h Fourier coefficient of the complex error by \(R_{h+1}(k)\), in the phase centered on the chord. At the conjugate frequency it uses \(R_{h-1}(k)\). Extract real and imaginary parts and apply Parseval. Use \(Z\le d\) unconditionally or \(Z\le D_0d/n^2\) after proving \(D\le D_0\).

## 4. Two bounds for use with the layer identities

Projection (8) of [BRIDGE.md](BRIDGE.md) holds throughout our even range. In the edge coordinates this says
\[
             (1,-1)\Omega_2(1,-1)^\top/2+.81 Z-1.62d\le0 .                  \tag{5}
\]
In fact the coefficient at frequency \(-2\) of the first-layer complex error has modulus \(|\widehat z_{n-1}|\) by summing the increments of that mode, whose sine ratio has modulus one. It is the conjugate of \(\widehat x_2-\mathrm i\widehat y_2\) in the midpoint convention. Hence the quadratic expression in \(\Omega_2\) is exactly the \(w'_{n-1}\) of BRIDGE.

We also use
\[
                      \Phi(r)\ge\frac{3(r-1)^2}{2(1+2r)} .                  \tag{6}
\]
This is Jensen's inequality applied to \(1/(1+t(r-1))\) with density \(2t\) on \([0,1]\), as in BRIDGE Section 1.

## 5. An elementary angular bound from edge data

Suppose \(D\le D_0,\ U\le U_0\). Write \(\ell_0=\sec(a/2),\ H_0=n^2(\ell_0-1)+D_0,\ e=H_0/n\). Consider any layer k. For \(u=S_k/S_1,\ t_j=(2j+1-k)a,\ j=0,\ldots,n-1\) and \(0<b<\pi/2\) set
\[
 f_j=e^{-\mathrm i b}\left[(1_{j<k}-k/n)e^{\mathrm i t_j}-u/n\right],\quad
 \alpha=\sqrt{\frac{\ell_0\sum|f_j|^2}{2e}},\quad
 p_j=\Im f_j+\frac{|f_j|^2}{2\alpha},\quad v_j=p_j-\langle p\rangle .
\]
Every angle on that layer has modulus less than b if
\[
 2\alpha e+\sqrt{2U_0\sum v_j^2}+U_0\max v_j
            < (1-D_0/n^2)u\sin b.                                            \tag{7}
\]
In fact for any arc starting at i,
\[
 \sum_j f_j c^1_{i+j}=u e^{-\mathrm i b}(c_i^k-\rho)
\]
by closure. On each edge with \(r=|c^1|\),
\(\Im(f c^1)\le\alpha(r-\Re c^1)+r p\) by the tangent line for a square root. Use \(\sum(r-\Re c^1)\le e\) and the edge sum bound to pay \(2\alpha e\) for these terms and the mean of p. The remaining \(\sum v_j (r-1)\) is bounded by \(\sqrt{2U_0\sum v_j^2}+U_0\max v_j\), by applying
\(v(r-1)\le L\Phi(r)+v^2/[2(L-\max v)]\) and optimizing L. The scalar inequality follows by maximizing in r. Thus \(\Im(e^{-\mathrm i b} c_i^k)<0\). Applying the same proof after reflection with reversed order bounds the negative angle, proving (7). Similarly the triangle inequality and the entropy of the k edges give
\[
 r_i^k\le\min\{1/S_k,(k+\sqrt{2kU_0}+U_0)/u\}.
\]

## 6. Extra inequalities from the neighboring diameter boxes

Write \(d_j=(z_j-z_{j+m})/2=w_j(1-r_j+\mathrm i t_j)\) and \(C_j=(z_j+z_{j+m})/2\). Here r is the radial deficit, not a chord ratio, and t denotes a real site list, not the weights. They are half-periodic, \(r\ge0,\ \langle r\rangle=D/n^2,\ \langle t\rangle=0\). For each nonzero even h,
\[
 (A_{hm},B_{hm})\Omega_h(A_{hm},B_{hm})^\top\le D^2/n^2
\]
by the absolute Fourier coefficient bound for r. Put \(S^2=\|t\|_A^2=\sum_{i<j}|(t_i-t_j)/(w_i-w_j)|^2\). By (4) applied on the last layer
\[
 S^2=\sum_{h\ {\rm even}}\frac{h(n-h)}n
                  (B_{hm},A_{hm})\Omega_h(B_{hm},A_{hm})^\top .
\]
Use the center edge coordinates of CORE Section 3, without requiring a matching. Thus
\(\Delta C_j=(2S_1/n)e^{\mathrm i(2j+1)a}(q_j+\mathrm i p_j)\) and q is \(-n\) times the odd-frequency part of the imaginary edge field. Project \(|d_j+d_{j+1}\pm\Delta C_j|\le2\) onto the midpoint direction to get
\[
 |q_j|\le A_n+\tfrac n2\Delta t_j+\alpha_j,\qquad
 A_n=n\tan(a/2),\quad \alpha_j=\tfrac n2\cot a(r_j+r_{j+1}),\quad
 0\le\langle\alpha\rangle\le D/\pi.                                             \tag{8}
\]
Define \(V=V(q)=\frac12\langle q,T_n q\rangle\) as in BOX with multiplier \(\gamma_h=g_h\) on odd frequencies and zero otherwise. Then \(V=\sum_{h=1}^m \gamma_h(\Omega_h)_{22}\).

The following argument is useful without a bound on the number of sign changes. Write \(B=\max_{|f|\le A_n}V(f)\) on antiperiodic real lists and \(g=T_n q\). By convexity, testing against \(f=A_n\operatorname{sgn}g\) with antiperiodic tie choices,
\[
 V\le B+\langle |g|,\tfrac n2\Delta t+\alpha\rangle
 \le B+\sqrt V (c_1 D+c_2 S/n),
\quad c_1=\sqrt{2\sum\gamma_h}/\pi,\quad
 c_2^2=4\max_{h\ne0}\frac{n^3\sin^2(ha)\gamma_h}{h(n-h)} .                        \tag{9}
\]
In \(c_1\) use the full frequency list. For the term with \(\alpha\), use the sup bound by Cauchy–Schwarz. For the angular term, apply the A norm to t as in CORE (C). One can remove the absolute value from g in the resulting quadratic upper bound. In fact \(F(x)=\sin^2(\pi x)/(x(1-x))\), extended continuously at the ends and periodically, has negative nonconstant Fourier coefficients. Put \(J(k)=\int_0^k(1-\cos(2\pi t))\,dt/t\). Pair the two fractions in F. The coefficient at positive k is \((J(k-1)+J(k+1))/2-J(k)\), strictly negative by comparing the two consecutive increments of J. The series is absolutely summable by piecewise smoothness or the telescoping differences. Thus its samples also have nonpositive off-diagonal coefficients, so the multiplier quadratic form decreases on replacing a vector by its coordinatewise modulus. This proves (9) with the stated constant. In particular for \(0<\eta,\lambda<1,\ D\le D_0\),
\[
 (1-\eta)V\le B+\frac{c_1^2 D_0 D}{4\eta\lambda}
                     +\frac{c_2^2 S^2}{4\eta(1-\lambda)n^2}.                   \tag{10}
\]

## 7. A common initial bound at larger orders

Use [BRIDGE.md](BRIDGE.md), equation (2), in this section. This gives \(D<11,\ U<.87\) at every even \(n\ge128\) once Section 8 below has provided the trial value. The proof of BRIDGE uses only convexity and the diameter constraint.

## 8. A feasible trial for every even order from 16

Set \(\epsilon=2S_1/n,\ A=A_n\), let \(\sigma\) have the three successive runs \(b,m-2b,b\) repeated antiperiodically, where \(b=\lfloor(m+1)/3\rfloor\), and put \(f=A\sigma\). The completion map \(C^0\) of CORE Section 3 sets \(p=\mathsf Jq\) to the first harmonic prescribed by closure, with no other p modes. We use
\[
 q=(1-\epsilon/(12A))f,\qquad z=w+C^0(q).
\]
In the midpoint convention \(\|\mathsf J f\|_\infty\le2|\widehat f_1|\le.5\). For \(n<128\) the last bound is checked in trial() of verify_bootstrap.py by BOX (9),
\[
 |\widehat f_p|^2=\left(\frac{2A}{n\sin(pa)}\right)^2
               \left(3-2\sum_{j=1}^3\cos(2pa r_j)\right)
               \quad(p\ {\rm odd}),
\]
where \(r_j\) are the three runs. For \(n\ge128\), expand the cosines at the common length \(n/6\), use \(\sum(r_j-n/6)=0,\ \sum(r_j-n/6)^2\le2/3\), and take the quadratic remainder in absolute value. This gives
\[
 |\widehat f_1|^2\le\left(\frac{2A}{n S_1}\right)^2 (2\pi/n)^2(2/3),\qquad
 |\widehat f_3|^2\ge1-8\pi^2/(3n^2).
\]

Opposite distances are two. The neighboring squared distances are bounded by
\((2\cos a+\epsilon |q_j|)^2+\epsilon^2(.5)^2\le(2-\epsilon^2/12)^2+\epsilon^2/4<4\).
At offset \(m-k,\ 2\le k<m\), bound the distance by \(2\cos(ka)+k\epsilon\sqrt{A^2+.25}<2\), using monotonicity of \((1-\cos x)/x\) up to \(\pi/2\) and \(n S_1>\sqrt{A^2+.25}\).

By CORE Section 3, \(\|[C^0(q)]\|_\infty\le r_0=(A+.5)/n\) where brackets denote chord differences divided by reference chords. Also \(\|C^0(q)\|_A^2\le A^2/2\) by CORE (B) with \(b'_k\le1\) for \(2\le k<n,\ 2b'_2\le1\). For the first bound use \(u_k\ge k(n-k)/n\) away from \(n-1\), and check \(n-1\) directly. The first harmonic uses the second bound because of the closure completion. Odd powers cancel in the log by the half turn. The quadratic term is \(V(q)\) by CORE (B), so
\[
 \mu\ge V(f)(1-\epsilon/(12A))^2-\frac{r_0^2 A^2}{4(1-r_0^2)}>.224.            \tag{11}
\]
The last inequality is checked by trial() for \(16\le n<128\). For \(n\ge128\) use \(V(f)\ge g_3|\widehat f_3|^2>.241\) by \(g_3\ge(1-4/n)\operatorname{sinc}^2(a)/4\), where \(\operatorname{sinc}(x)=\sin x/x\).

## 9. The angular and scalar estimates from 128

Write \(H=2E_1,\ T=\sum t_k T_k,\ \ell=\langle r^1\rangle,\ s_n=(n-1)/n\).
We use two stages, rough with \(H\le12.25,\ U\le.87\), then fine with \(H\le3.8,\ U\le.40\). For \(k\ge2\), \(r^k_i\le2.26\) in the rough stage and \(r^k_i\le1.8\) in the fine stage. At \(k=2\) apply Jensen giving \(\Phi(r^2_i\cos a)\le U/2\) if \(r^2_i\cos a\ge1\). At \(3\le k\le4\) and \(5\le k\le n/4\) use Section 5 with \(u\ge k\operatorname{sinc}(4\pi/128)\) and \(u\ge k\operatorname{sinc}(\pi/4)\) respectively. Beyond that use diameter.

Use the following uncentered variant of Section 5 to get individual bounds b on \(|\beta|\). For a k-step chord write
\[
 s=k/n,\quad w=\operatorname{sinc}(\pi s)/\operatorname{sinc}(a),
 \quad w_2=\operatorname{sinc}(2\pi s)/\operatorname{sinc}(2a),
 \quad f_j=(1_{j<k}-s)e^{\mathrm i((2j+1-k)a-b)} .
\]
Then \(\sum f_j c^1_{i+j}=kw e^{-\mathrm i b}c^k_i,\ \sum |f_j|^2=k(1-s)\). Set \(\alpha=\sqrt{k}/p\) with \(p=.44,.245\) in the two stages, \(v=\Im f+|f|^2/(2\alpha)\) centered by subtracting its mean. As in (7) it suffices that
\[
 \alpha H/128+1.0004\, k(1-s)/(2\alpha)
           +\sqrt{2U\sum v_j^2}+U\max v_j < k w\sin b.                        \tag{12}
\]
Here \(1.0004>\ell\) and the left side bounds the imaginary part of the sum. With \(e=(1-2s)/(2\alpha)\),
\[
 \begin{aligned}
 v_j&=(1_{j<k}-s)(\sin((2j+1-k)a-b)+e)+sw\sin b,\\
 k^{-1}\sum v_j^2&=(1-s)(1/2+e^2)-\cos(2b)(1-2s)w_2/2\\
   &\quad -2e\sin b(1-2s)w-sw^2\sin^2 b,\\
 \max v_j&\le\max((1-s)(\sin(\pi s-b)+e),s)+sw\sin b .
 \end{aligned}
\]
For the maximum, on the arc the larger endpoint sine is the one shown and there is no interior maximum. On the complement use the bound one.

Here is the table of \(k,b,W_k\) used below. In each stage \(W_1=1\).

| rough k | b | \(W_k\) | fine k | b | \(W_k\) |
|---|---|---|---|---|---|
| 2 | unrestricted | 1.455 | 2 | .41 | .21 |
| 3 | .80 | .47 | 3 | .30 | .07 |
| 4 | .55 | .24 | 4 | .26 | .03 |
| 5 | .46 | .16 | ≥5 | .23 | 0 |
| 6 | .40 | .10 | | | |
| 7 | .375 | .08 | | | |
| 8 | .35 | .05 | | | |
| 9 to 12 | .33 | .03 | | | |
| ≥13 | .28 | 0 | | | |

The function cap() in verify_bootstrap.py checks (12) after division by k on 1000 subintervals of \([0,1/2]\) for s. For a range \(k_0\le k\le k_1\) restrict \(s\le k_1/128\), and \(1/\sqrt k\) between \(1/\sqrt{k_1}\) (or zero) and \(1/\sqrt{\max(k_0,128s)}\). The variance is convex in this last variable, so evaluation at the endpoints suffices. Use monotonicity of sinc on \([0,\pi]\) and \(1/\operatorname{sinc}(a)<1.0002,\ 1/\operatorname{sinc}(2a)<1.0005\).

Let \(K=1.145,\ L=.455\), with \(\tau=.25,.60\) in the two stages. On every layer \(k\ge2\),
\[
 2E_k-2T_k\le K I_k-L X_k+2W_k E_k-\tau T_k.                                  \tag{13}
\]
Indeed with \(z=1-\cos\beta\) this reduces pointwise to
\[
 (2-\tau)\Phi(r)-L(r-1)^2+
 rz\{(K+L)(2-z)r-2(1+L-W_k)\}\ge0.
\]
The first two terms sum to a nonnegative number by the r upper bounds and the Jensen bound of Section 4. For \(r\le1\) they give at least \(\delta(r-1)^2\) with \(\delta=1-\tau/2-L\). The left side is concave in z. At \(z=0\) this suffices, as it does for unrestricted angles with \(W_k=1+L\). At \(h=1-\cos b\), put \(A=(K+L)(2-h),\ B=2(1+L-W_k)\). In each row wtest() verifies \(4\delta(A-B)>h B^2\), which suffices at \(r\ge1\) and gives a negative quadratic discriminant for \(0<r<1\).

## 10. The multiplier and the entropy trade

We claim
\[
 \sum_{k\ge2} t_k(K I_k-L X_k)
 \le \tfrac12 n^2\langle y,J y\rangle+D^2/(2n^2),                              \tag{14}
\]
where J is the symmetric edge multiplier with
\[
 J_0=0,\quad J_1=.345,\quad J_2=.35,\quad J_3=.37,\qquad
 J_h=\frac{1.34n}{(h+1)(n-h+1)}\quad (4\le h\le m).
\]
The mean term is nonpositive. At \(h=1\), the two energies are equal at each layer by closure, and the coefficient on y energy is at most \((K-L)b'_2\le.345\) by CORE (B). For \(2\le h\le m\), use \(p=b'_{h+1},q=b'_{n-h+1}, g=g_h\) there. With \(A=A_{hk},B=B_{hk}\) from (4), CORE (B) gives
\[
 Y=\sum_{k\ge2} t_k B^2=(p+q-2g)/4,\quad
 W=\sum_{k\ge2}t_k A^2=Y+g-2/n,\quad
 Z'=\sum_{k\ge2} t_k AB=(p-q)/4 .
\]
In fact the removed edge has \(A=1,B=0\). Equivalently apply the monomial sum in CORE Section 2 to \(R_{h+1}^2,R_{h-1}^2\) and the product \(R_{h+1}R_{h-1}\). The matrix paired with \(\Omega_h\) is
\[
 \begin{pmatrix}KY-LW&(K-L)Z'\\(K-L)Z'&KW-LY\end{pmatrix}.
\]
At h equal to two subtract
\((A_{2m},B_{2m})^{\otimes2}/2+\operatorname{diag}(0,.35)\).
The resulting matrix is negative definite by spectral() on 128 intervals in \(0\le1/n\le1/128\). Here \(u=1+2\cos(2a),\ A_{2m}=(1-1/u)/2,\ B_{2m}=-(1+1/u)/2\). Use the first bound of Section 6 for the added rank-one term.

At \(h\ge3\), \(p/g,q/g\) are at least one and their product is \(1+2n/((h-1)(n-h-1))\), by CORE Section 2. Thus \(Y/g,|Z'|/g\le\theta=n/(2(h-1)(n-h-1))\). Set \(z=2/(ng)\). From \(u_j\le j/\operatorname{sinc}(a)\) one gets
\(z\le2(h+1)/(.9997(n-h-1))\). Also
\[
 ng\ge .9997\pi^2(1-n/(h(n-h)))/4
\]
by \(S_{h+1}S_{h-1}\le S_h^2\le4h(n-h)/n^2\), using \(\sin(\pi x/2)\ge x\) on the unit interval after reflection. Complete the square with
\(u'=L(1-z)-(K-L)\theta>0\). The required coefficient on y energy is at most
\[
 g\left(K+(K-L)\theta+\frac{((K-L)\theta)^2}{u'}\right).
\]
In the ranges \(3,\ 4\ldots 7,\ 8\ldots16,\ h\ge17\), spectral() checks positivity and bounds the parenthesis by 1.455 in the first range and 1.34 thereafter. It uses the first bound on z up to 16 and the second beyond. Now apply \(g\le n/((h+1)(n-h+1))\) to obtain (14).

We have \(\max J_h\le.37,\ \sum J_h/n\le11.4/128,\ \sum J_h^2\le1.76\). For the sums over the full list bound the tail by \(1.34(1/(h+1)+1/(n-h+1))\). In squaring, use \(1/((h+1)(n-h+1))=(1/(h+1)+1/(n-h+1))/(n+2)\). Bound harmonic numbers by \(\log n+.586\) using the 64th value, and use monotonicity of the resulting upper bounds from 128. The entropy bound of CORE Section 4, yields
\[
 \tfrac12 n^2\langle y,Jy\rangle\le
   (.37+11.4U/128+\sqrt{3.52 U/128})H .
\]

Finally transfer \(2\sum t_k W_k E_k\) down to the edges using (3), valid on the E terms since the two linear coefficients sum to one. At each k split into \(\lfloor k/2\rfloor,\lceil k/2\rceil\). This yields
\[
 2\sum t_k W_k E_k\le (2\sum W_k/n)H+2\sum t_j Q_j T_j .
\]
The coefficients \(Q_j\) can be bounded from above by starting with the W list and transferring down in descending order. At parent k with current weight w add \(w S_h/S_k\) to child h and \(w M_{k-h}S_h/S_k\) to \(Q_h\), once for each child. This drops a cosine in an upper bound. The exact conserved total W was used for the H term. All parents are strictly below m. For a uniform upper bound use \(n=128\) for the ratios by monotonicity of \(x\cot x\), and for the prices as in Section 7. The function transfer() verifies \(Q_1<.06,\ Q_{j\ge2}<.12\) in the rough case and \(.01,.005\) in the fine case. The actual upper values on the latter list are below .00270 and .00095 respectively.

Since \(\mu+s_nD=2\sum t_k(E_k-T_k)\), keeping the edge term exact and using (13) elsewhere now gives
\[
 \mu+s_nD+c U+c'(T-U)\le \lambda H,
\quad
 \lambda=.37+11.4 U_0/128+\sqrt{3.52 U_0/128}
          +\sum W_k/64+D_0/(2\cdot128^2).                                      \tag{15}
\]
Here \(D\le D_0,\ U\le U_0\), with \(c=1.88,\ c'=.01\) in the rough stage and \(c=1.98,\ c'=.59\) in the fine stage. To absorb the last term of (14) it suffices to use \(D\le H\). This also follows without any perimeter lower bound by taking that term to the left in (15) before absorbing it, since \(\mu\ge.224\) and the other terms give \( (s_n-D_0/(2n^2))D\le(\lambda-D_0/(2\cdot128^2)) H\).

Use \(H\le1.235+D,\ s_n>.992\) and (11). The arithmetic in numbers() gives the following successive bounds, using \(1.98-.59\ge1.38\).

| input \(D_0,U_0\) | stage | upper \(\lambda\) | output |
|---|---|---|---|
| 11, .87 | rough | .662 | \(D<2.5,\ U<.4\) |
| 2.5, .4 | fine | .533 | \(D<1,\ U<.24\) |
| 1, .24 | fine | .495 | \(D<.8,\ U<.20\) |
| .8, .20 | fine | .485 | \(.506 D+.59T+1.38U<.375\) |

## 11. The cut, including the nonlinear error

For this section use \(Z=2\sum_{i<j}r(1-\cos\beta)\), \(M=\sum(r-1)^2,\ R=\sum(r-1)^2/r\), and the remaining pair notation of CORE Section 2. Thus
\[
 H\le1.985,\quad U<.20,\quad
 Z=\mu+s_n D+2T\le .485H+1.41T-1.38U.                                        \tag{16}
\]
We first justify \( .47< r <1.8\) everywhere, \(M\le3.1 T,\ R\le2.8 T\). The edge interval \((.492,1.8)\) follows from U since both endpoint entropies exceed .20. In particular
\[
 \sum_i|c_i^1-1|^2\le3.1U+2H/n<.652 .
\]
For \(k\ge3\) the bound \(|c_i^k-1|\le\sqrt{.652k}/u_k\) follows by summing the k increments. Use \(u_k\ge k\operatorname{sinc}(5\pi/128)\) up to five and \(u_k\ge2k/\pi\) thereafter. At two, the real part is at least
\(.492-H/(2n)-\tan a\sqrt{.652/2}>.4702\), checked in verify_bootstrap.py. The upper bound was proved in Section 9. Apply the Jensen estimate of Section 4 throughout the resulting interval for M and R. For all \(k\ge2\) we have \(|\beta|<.27\) by (12) with \(p=.177,\ H\le2,\ U\le.20\) in cuts(). Therefore \(\max r(1-\cos\beta)\le.072\), using \(H/n\) at the first layer. By CORE Section 2, \(X+I\ge V_x+V_y\), hence
\[
 V_x\le X\le(\sqrt M+.19\sqrt Z)^2
\]
by the triangle inequality for \(\Re c-1=(r-1)-r(1-\cos\beta)\).

Let \(\eta\) be a cut in CORE Section 1, special if its positive interval has \(m-1\) sites. In the notation of CORE Section 5, put
\[
 L_x=2\sum_{l=2}^{n-2}|\widehat\eta_l|^2g_l\cos^2(la),\qquad
 L_y=\sum_{l=2}^{n-2}|\widehat\eta_l|^2 C_l^2,\qquad
 B^2=\sum_{i<j}\sin^2\beta_{ij}/k_{ij}^2
\]
with k the smaller cyclic separation. Repeating the expansion of CORE Section 5 gives
\[
 \frac1n\left|\sum_i\eta_i\delta_i\right|
 \le\sqrt{L_x V_x}+\sqrt{2H L_y\max r_i^1}
   +\frac{4(R+Z/.47)+H}{128}+\frac2\pi\sqrt{4.65 R B^2}.                      \tag{17}
\]
Indeed use Cauchy–Schwarz for the linear part of CORE Section 5, the edge bound \(n^2\langle y^2\rangle\le2H\max r_i^1\) and \(D\le H\) for the mean. The two unweighted errors from CORE Section 5 each cost at most \(2\sum|c-1|^2/r\) before dividing by n. The crossing error uses \(r+1/r+2\le4.65\) and \(|\cot(ka)|\le n/(\pi k)\). Keeping even the noncrossing terms in \(B^2\), transfer as in Section 10 with weights \(1/k^2\) through 24, all other weights zero. The largest entropy charge is below .0065 by numbers(). Thus
\[
 B^2\le [2(1.645 H/128+.0065T)+Z/625]/.47 ,
\]
since \(\sin^2\beta\le 2(1-\cos\beta)\).

For clarity, the coefficient bounds in cuts() follow from
\[
 |\widehat\eta_l|\le2/(n S_l),\qquad
 0\le C_l\le l/(l+1)\quad(2\le l\le m).
\]
For the latter use \(P_l\le(l-1)/(l+1),\ P_{n-l}\le1\) from CORE Section 5. For special cuts the Fourier moduli equal \(2/n\) at nonzero even l and \(2|\cot(la)|/n\) at odd l. Thus
\[
 L_x\le\frac{16}{\pi^2}\sum_{l\ge2}
 \frac{1/(l+1)+2/128}{l^2}
\]
in general, using \(\cot(la)\le n/(\pi l)\) up to m after combining with the cosine. In the special case restrict the sum to odd indices and add \(16(1+\log128)/128^2\) for the even indices. In either case truncate at 100 using integrals for the tail. For \(L_y\) use \(\csc^2 x\le1/x^2+.60\) up to \(\pi/2\) (the difference is increasing by pairing terms of the partial fraction expansion). This gives
\[
 L_y\le \frac8{\pi^2}(\pi^2/6-1.25)+2.4/128 .
\]
In the special case the bound is \(2(\pi^2/6-1)/\pi^2+2/128\) by summing over odd l and adding the nonzero even contribution.

The final interval calculation cuts() uses hundredths for D and U, the lower endpoints in \(T\le(.375-.506D-1.38U)/.59\), the upper endpoints for H and \(\max r_i^1\le1+U+\sqrt{2U}\), and (16). For special cuts \(L_x<.081,\ L_y<.15\) and the right side of (17) is less than 1.9. For general cuts \(L_x<.27,\ L_y<.36\) and it is less than 2.7. These bounds are strictly below \(2s_n,4s_n\) respectively. Positivity in CORE (A) excludes the corresponding cuts. With BRIDGE in Section 7 this proves opposite matching for every even \(n\ge128\).

Use the three scripts indicated at the end of BRIDGE and uv run verify_bootstrap.py. Only the last needs python-flint.

## 12. The finite moment certificates below 128

For every even \(16\le n\le126\), the inequalities in Sections 2 to 6 and the trial in Section 8 give
\[
                   D<.16,\qquad U<.09,\qquad D<9.5/n .
\]
For the missing-contact test (1) take \(L=.72,\ R=1.5\), since \(\Phi(.72)>.09/2,\ \Phi(1.5)>.09\). The checker compares the individual bounds directly to the right side of (1). For instance at 126 the successive estimates give \(D<.0692,\ U<.0224\) against a missing-contact cost above .0811. This proves the theorem by the walk argument of CORE Section 1.

Here are details of the computational proof. Run

~~~powershell
uv run plain_verify.py
~~~

The input is plain_chain.jsonl, with one record per order. The calculation uses python-flint at 150 bits. The output plain_verify.log includes the final D and U bounds and the cost at each order. The support search which generated these records is optional. For its provenance, plain_save.py generated the projection records in plain_data.jsonl, and plain_merge.py chose common intermediate upper bounds to reuse subsequent rows from cone_data.jsonl. Its floating point steps have no role in the proof. The checker accepts only the inequalities specified below.

The verifier starts with a trial log bound \(\mu_0\) stored in millionths, verified by (11) with the improved bound \(\|C^0(q)\|_A^2\le E\) in place of \(A^2/2\), where
\[
 E=2b'_2|\widehat f_1|^2+\tfrac12\sum_{h=3,5,\ldots,n-3} b'_{h+1}|\widehat f_h|^2 .
\]
This is the exact norm squared before shrinkage, by CORE (B). Use the same Fourier formula for the box upper bound B, by BOX.

There are three to six successive steps per order. At the first step use \(0<r\le1/S_k\) and unrestricted angles. Each later step uses the previous bounds \(D_0,U_0\) in Section 5. The angle certificate lists b in hundredths of a radian with zero denoting unrestricted. The check of (7) and the length bound precede the next step. Each step proves **two** upper bounds, one for \(2d\), one for \(2T_1/n\), in units of \(10^{-4}\).

To describe the check of a single bound, regard \(d,Z=D^2/(2n^2),(X_k,I_k,E_k,T_k),\Omega_h\) as formal variables. The certificate gives nonnegative coefficients for the following inequalities, all with the stated direction and constants on the right.

* Use \(Y_1\le n^2(\sec(a/2)-1)/2,\ \sum t_k(T_k-Y_k)\le-\mu_0/2,\ Z\le d\) (or \(Z\le D_0 d/n^2\)), and \(Y_m+P_m\le0\).
* Use (3). The verifier checks the two sufficient inequalities on each split price directly. Also use (5).
* After the first step use the first inequality of Section 6, with \(D^2/n^2\) replaced by \(2dD_0/n^2\), and (10) with \(S^2,V\) expressed in the covariances.

Add arbitrary signed multiples of both identities (4), with the right side subtracted from the left. The coefficients for these combinations are integers divided by \(10^{13}\). The combined right side must be strictly less than the output bound. For the left side subtract the target \(2d\) or \(2T_1/n\). The coefficients on d and Z must be nonnegative. On each covariance the remaining functional must be nonnegative on the positive semidefinite cone. At \(h=1\) check just the direction \((1,1)\), and at m check just the diagonal entries, as in Section 3. All other blocks use two diagonal signs and a determinant.

Finally, on each layer let \(x,i,e,t\) be the four coefficients, R the current length bound, \(H=1-\cos b\) or 2, and \(z=1-\cos\beta\). It remains to check
\[
 t\Phi(r)+x(r-1)^2+(e+2x)rz+(i-x)r^2z(2-z)\ge0,\qquad
                       0<r\le R,\quad 0\le z\le H.
\]
The check is over the entire rectangle. Require \(t>0\). At \(z=0\) use decreasing \(\Phi(r)/(r-1)^2\) with continuous value \(1/2\) at one. At \(z=H\) the expression is \(t\Phi(r)+A r^2+B r+C\). Check R and all interior stationary points by
\(2t/r=B+t\pm\sqrt{(B+t)^2+8At}\). The zero end diverges to positive infinity. A minimum in the interior in z is needed only if \(x>i\) and the derivative is not already of fixed sign. Put \(b'=(e+2x)/(2(x-i))\). The only candidate has \(rz=r-b'\), giving
\(A=i,\ B=e,\ C=x-(x-i)b'^2\) in the same test, restricted to \(r(1-H)\le b'\le r\). Endpoints of this restriction other than R lie on the two z boundaries already checked. This proves the nonnegativity required for a dual certificate, with no assumption that a finite test grid finds a worst length, angle or covariance.
