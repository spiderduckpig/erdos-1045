# A common chord inequality for both parities

Let \(z_0,\ldots,z_{n-1}\), \(n\ge4\), be the vertices of a strictly convex polygon in positive cyclic order. Suppose its diameter is at most \(2\sin(m\pi/n)\), where \(m=\lfloor n/2\rfloor\). Put \(a=\pi/n,\ S_j=\sin(ja),\ C_j=\cos(ja)\), \(w_i=\exp(2\mathrm i ia)\), and
\[
 \ell=\frac{\operatorname{perimeter}(z)}{2n S_1},\qquad
 \mu=\log\frac{\prod_{i\ne j}|z_i-z_j|}{n^n}.
\]
The comparison polygon w has circumradius one. Define
\[
 r=\lfloor n/4\rfloor,\quad
 \omega_j=1+c_j S_j^2 \ (1\le j\le r),\qquad
 \omega_j=0\ (j>r),\quad \bar\omega=\frac2n\sum_{j=1}^r\omega_j .
\]
Normally \(c_j=3/2\). Use the following exceptions, each on its indicated range.

* At \(n\equiv3\bmod4,\ n<128\) use \(3/2+13/(2n)\), and at \(n\equiv3\bmod4,\ n\ge128\) use 1.51.
* At \(4\mid n,\ 44\le n<128\) use 1.43, and at \(4\mid n,\ 24\le n\le40\) use 1.31.
* At \(4\mid n,\ n\ge128\) take \(c_r=0\) in the last prefix layer only.
* For \(n=4,8,12,16,20\) respectively use the lists \((.5),(1.58,.21),(1.41,1.67,.17),(1.28,1.89,1.82,0),(1.12,1.83,2,1.75,0)\).

**Theorem.** In both parities one has
\[
                         \mu\le n^2\bar\omega(\ell-1),                       \tag{1}
\]
with equality precisely at the reference regular polygon up to isometry. In particular every improvement on a regular polygon must have larger perimeter.

At even orders \(n\ge128\), rotate to make \(\rho=\langle z_i/w_i\rangle\) real nonnegative and write \(D=n^2(1-\rho),\ U=\sum_i\Phi(|z_{i+1}-z_i|/(2S_1))\), where \(\Phi(t)=t-1-\log t\). Then
\[
 \bar\omega<.64,\qquad
 \mu\le n^2\bar\omega(\ell-1)-.66U-.052(D-D^2/(2n^2)).                        \tag{2}
\]
The two deficit terms in (2) give the starting estimates for CONE at every even order from 128. The additional input for (2) is an orthogonal projection using the two first harmonics.

### Consequences

A global maximum at positive product exists by compactness after fixing one site. It is a strictly convex polygon by SATURATION Section 1, or simply by translating one unattached vertex and applying the maximum modulus principle. At odd n the regular polygon has perimeter as large as possible. In fact the difference polygon has at most \(2n\) sides, lies in the disk of radius \(2 S_m\) about the origin, and has twice the original perimeter. Its perimeter is at most \(8 n S_m\sin(a/2)\), by moving vertices onto the boundary of the disk and applying Jensen to the inscribed polygon. One justification for the move is that the perimeter of a hull is convex in each site separately by the integral-of-widths formula. Replacing a site by a boundary point thus need never decrease the perimeter. The side count of the difference polygon follows by taking the union of the sets of outer normals of the two summands, and perimeter is additive by the same widths formula. Hence \(\ell\le S_m/\cos(a/2)\), which equals one at odd n. It follows that at diameter two the odd answer is
\[
                  M_n=n^n\sec^{\,n(n-1)}(\pi/(2n)),
\]
with the stated equality case. This includes \(n=3\) directly by the three diameter bounds. The product at w is \(n^n\) by differentiating \(x^n-1\).

For even n the perimeter argument gives \(\ell\le\sec(a/2)\). At \(n\ge128\), \(n^2(\ell-1)<1.235\). At a global maximum CONE Section 8 gives \(\mu>.224\) from an explicit feasible construction. Thus (2) gives \(U<.87\) and first \(D<22\), then \(D<11\). This is exactly the input needed from CONE Section 7.

The odd conclusion is already known, including [Zhou](https://aixiv.online/abs/2612.04400) and [Puniru](https://github.com/Puniru01/erdos-1045-note/tree/52b7221ac5943e292fd88cf5100aac5f829e3bb0). We use Puniru's paired projection idea. The difference in (1) is that we allow a term at the longest chord layer to control the vertex Fourier coefficients and transfer only the short chord layers. This gives a common proof independent of external computer-assisted estimates.

## 1. Layer variables and transfer

Use normalized means over i, cyclic indices, and \(1\le j\le m\). Rotate as in the theorem in either parity. Put
\[
 u_i^j=\frac{z_{i+j}-z_i}{w_{i+j}-w_i},\qquad
 Y_j=\frac{n^2}2\langle |u_i^j|-1\rangle,\quad
 T_j=\frac{n^2}2\langle\Phi(|u_i^j|)\rangle,\quad
 P_j=\frac{n^2}2\langle(|u_i^j|-1)^2\rangle.
\]
The layer weights \(t_j\) are \(2/n\), except \(t_m=1/n\) for even n. Then
\(\mu=2\sum_j t_j(Y_j-T_j)\), \(Y_1=n^2(\ell-1)/2\), and \(\langle u_i^j\rangle=\rho\) for every j. In particular \(0\le\rho\le1\).

For \(h+l=k\le r\) use
\[
 Y_k\le \frac{S_h}{S_k}(C_l Y_h+M_l T_h)
             +\frac{S_l}{S_k}(C_h Y_l+M_h T_l),                             \tag{3}
\]
where \(M_l=S_l b( l/n)\). Here \(b(x)>0\) is the smallest number satisfying
\[
 b\ge\tan(\pi x),\qquad b\log(1+\cot(\pi x)/b)\ge\pi/2-\pi x .
\]
Such a number exists for \(0<x\le1/4\), since the left side increases in b to \(\cot(\pi x)>\pi/2-\pi x\). An upper bound at x works at every smaller positive argument. Indeed the derivative in v of \(b\log(1+\cot v/b)+v\) is nonpositive when \(b\ge\tan v\).

Here are details of (3). In the two decompositions of a k-chord project onto that chord's unit direction. On summing and averaging, an h-chord is projected onto the average of the two unit k-chord directions beginning there and l steps earlier. The norm of this average is \(\cos v\), where v is half their positive turn and \(0<v<\pi/2,\ \langle v\rangle=la\). To see this, lift the edge angles to increasing real values turning once and lift the k-chord angle from each initial edge by a turn in \((0,\pi)\). Successive k-chords cross and give a positive turn less than \(\pi\) modulo \(2\pi\). Their lifted difference lies between \(-\pi\) and \(2\pi\), so the same holds without reduction. The lifts thus increase with total turn \(2\pi\). For any shift l strictly below k the two chords also cross, giving the same conclusion. Now apply
\[
 s(\cos v-C_l)+S_l(v-la)\le M_l\Phi(s) \quad(s>0).
\]
Minimizing the difference in s reduces it to \(M_l\log(1+(C_l-\cos v)/M_l)-S_l(v-la)\ge0\). This expression and its derivative vanish at \(la\). The second derivative has the sign of \((M_l+C_l)\cos v-1\), nonnegative up to \(la\) by the first price condition, and changing at most once thereafter. At \(\pi/2\) use the second condition. The other decomposition term follows by exchanging h and l. The constant terms cancel by the addition formula for \(S_k\).

Give each ordered split of k weight \(S_hS_l/Z_k\), where
\[
 Z_k=\sum_{h=1}^{k-1}S_h S_{k-h}=(S_k\cot a-k C_k)/2.
\]
In decreasing order from r calculate
\[
 U_j=\sum_{k>j}b_k S_{k-j} C_{k-j},\quad R_j=\omega_j+S_j^2U_j,\quad
 b_j=\frac{2R_j}{S_j Z_j}\ (j\ge2),\quad
 P'_j=S_j^2\sum_{k>j} b_k S_{k-j}^2 b((k-j)/n) .
\]
The subscripted \(b_k\) is distinct from the price function b. Sums stop at r. Substituting (3) gives
\[
 \sum_{j\le r}\omega_jY_j\le \left(\sum_{j\le r}\omega_j\right)Y_1+
                       \sum_{j\le r}P'_j T_j.                               \tag{4}
\]
In fact the two split contributions to the new coefficient at j give exactly \(S_j^2 b_k S_{k-j} C_{k-j}\). The sum of the coefficients on the Y variables is conserved.

By integrating \(\Phi(s)/(s-1)^2=\int_0^1 v/(1+v(s-1))\,dv\) and using Jensen, \(\Phi(s)\ge3(s-1)^2/(2(1+2s))\). Since \(|u_i^j|\le1/S_j\), the loss term \((\omega_j-1)P_j\) on the prefix is bounded by \(2c_j S_j(2+S_j) T_j/3\). Write
\[
 \eta_j=P'_j+c_j S_j(2+S_j)/3\quad(j\le r),\qquad \eta_j=0\quad(j>r).
\]
We will show \(\eta_j<1\) throughout and \(\eta_1<.67\) at even \(n\ge128\).

## 2. Using the diameter constraint in frequency space

Use vertex coefficients \(\widehat z_l=\langle z_i w_i^{-l}\rangle\), and put
\[
 w'_1=D^2/(2n^2),\qquad w'_l=(n^2/2)|\widehat z_l|^2\quad(2\le l<n),
 \qquad Q_{jl}=S_{jl}^2/S_j^2 .
\]
The translation coefficient drops out. Parseval on the list \(u_i^j-1\) gives
\[
 2Y_j=-P_j-D+\sum_{l=1}^{n-1}Q_{jl}w'_l,\qquad
 \sum_l Q_{ml}w'_l\le D .                                                     \tag{5}
\]
For the second use \(|u_i^m|\le1\), bounding the mean square of \(u_i^m-1\) by \(2(1-\rho)\). For the first, expand the mean square and use \(\langle\Re u_i^j\rangle=\rho\).

Define
\[
 H_l=\sum_j t_j(1-\omega_j)Q_{jl}.
\]
Substituting (4) for the part \(2\omega_jY_j\) and using (5) on the rest gives
\[
 \mu\le2\bar\omega Y_1-H_1 D+\sum_l H_l w'_l
                    -2\sum_j t_j(1-\eta_j)T_j.                              \tag{6}
\]
Indeed \(H_1=1-1/n-\bar\omega\), and the terms \(-P_j\) beyond r can be dropped. The required spectral conditions are
\[
 H_1>0,\qquad H_l<H_1 Q_{ml}\quad(2\le l\le m).                              \tag{7}
\]
By reflection of the frequency l to \(n-l\) and (5), (6) proves (1). At equality every entropy \(T_j\) vanishes, so all distances equal those of w, giving congruence.

For (2) we also use the following stronger conditions at even \(n\ge128\):
\[
 \bar\omega<.64,\quad H_1>.28,\quad H_l<H_1-.28\quad(3\le l\le m,\ l\ \text{odd}).
\]
The remaining exceptional frequency \(n-1\) has \(H_{n-1}=H_1\). It cannot consume the full allowance from the diameter constraint. Specifically,
\[
                 w'_{n-1}\le .81(D-w'_1).                                   \tag{8}
\]
Here is a direct proof. Write \(z_i=x_i+\mathrm i y_i,\ w_i=u_i+\mathrm i v_i\). Project \(d_i=(z_i-z_{i+m})/2\) onto frequencies \(1,-1\), obtaining \(g_i=A w_i+B\overline w_i\) with \(A=\rho,\ B=\widehat z_{n-1}\). Put \(\alpha=|A|,\ \beta=|B|,\ s^2=1-\alpha^2\). We have \(\alpha\ge\beta\). Indeed
\[
 \det\left(\frac1n\sum_i(x_i,y_i,1)^\top(u_i,v_i,1)\right)
                      =(\alpha^2-\beta^2)/4>0 .
\]
The identity follows by expanding the upper two by two block since the last row is \((0,0,1)\). For the sign use Cauchy–Binet. Each term is the product of the signed doubled areas on the same ordered triple of vertices on two counterclockwise convex polygons, divided by \(n^3\).

Put \(e=d-g\) and \(v=s^2-\beta^2\), so that \(\|e\|_2^2\le v\) by \(|d_i|\le1\). With normalized means choose a unit complex q giving \(\langle t|g|^2\rangle=\alpha\beta\), \(t_i=\Re(qw_i^2)\). One may take \(q=A\overline B/(\alpha\beta)\) if the product is positive. In \(\langle(1+t)|d|^2\rangle\le1\), drop the nonnegative term in \(|e|^2\) and use orthogonality of g and e. Only the frequencies \(3,-3\) of \(tg\) can pair with e. Their combined squared norm is \((\alpha^2+\beta^2)/4\le1/4\). Cauchy–Schwarz therefore gives
\[
                          \alpha\beta\le v+\sqrt v .
\]
If \(\beta>.9s\), then \(\alpha\ge\beta\) implies \(\alpha>2/3,\ s<.75\). This gives \(\alpha\beta>.60s\), whereas \(v+\sqrt v<(.19\cdot.75+.436)s<.58s\), a contradiction. Since \(w'_{n-1}=n^2\beta^2/2,\ D-w'_1=n^2s^2/2\), this proves (8).

Now \(Q_{ml}\) is one for odd l and zero for even l. By (5) and the strengthened gaps,
\[
 -H_1D+\sum_l H_lw'_l\le-.28(D-w'_1-w'_{n-1})
                      \le-.0532(D-w'_1).
\]
Keep the entropy at the first layer in (6) to obtain (2).

## 3. Exact checks below 128 and uniform Fourier bounds

The finite calculation for \(4\le n<128\) is finite() of [bridge_integer.py](bridge_integer.py). Compute \(Z_j,U_j,P'_j,H_l\) by their defining sums, with \(\sin^2(jla)\) obtained by reducing \(jl\bmod n\) and reflecting. For \(H_l\) the summand before the weight \(t_j\) is \(-c_j S_{jl}^2\) throughout the prefix and \(Q_{jl}\) thereafter. The minimum lower bound on \(H_1\) is .125, the minimum gap in (7) exceeds .0063, and every \(\eta_j<.992\). All price evaluations, here and in Section 5, use the rational upper bounds described at the end.

For \(n\ge128\), put \(t=1/n,\ u=(2r+1)t=1/2+et\), where \(e=1,1/2,0,-1/2\) for residues \(0,1,2,3\bmod4\), respectively. Put \(c=1.51\) at residue 3, \(1.5\) otherwise. Extend the even grid function \(f(j/n)=(1-\omega_j)/S_j^2\) to zero by \(-c\), so that \(H_l=(\widehat f_0-\Re\widehat f_l)/2\). By convexity of the cosecant square, the tail sum with weights \(1/n\) is bounded by its integral over the cells centered at its grid points, from \(u/2\) to \(1-u/2\). Therefore
\[
 \widehat f_0\le -c(u-2t{\bf1}_{e=1})+\frac2\pi\cot(\pi u/2)<-.099 .
\]
For the last comparison use the minimum of each linear argument over \(0\le t\le1/128\), separately at each e. The cyclic total variation is at most \(2(c+2)+2\le9.02\), since the tail ranges from one to at most two, and replacing a last prefix value by zero is intermediate in the jump. By differencing,
\[
 |\widehat f_l|\le 9.02/(2nS_l)\le 9.02/(4l)\qquad(1\le l\le m).
\]
This proves \(H_l<0\) for \(l\ge24\) through m.

For \(1\le l\le23\), put \(D_h=t\sin(\pi h u)/\sin(\pi h t)\). Then
\[
 H_l=l(1-u)-2\sum_{h=1}^{l-1}(l-h)D_h-\frac c2(u-D_l)
                   +2ct{\bf1}_{e=1}\sin^2(\pi l/4).
\]
Indeed \(Q_{jl}\) is the squared modulus of a sum of l consecutive powers of \(w_j\), with full-grid mean l. Subtract its contribution on the prefix including zero, then add back the prefix term \(-c S_{jl}^2\) and the endpoint correction.

Write \(D_h=\sin(\pi h/2)/(\pi h)+et\cos(\pi h/2)+\delta_h\). We claim
\[
 |\delta_k|,\quad \left|\sum_{h=1}^k\delta_h\right|\le1.12 k t^2,\qquad k\le23.
\]
For \(z=\pi ht<.565\) one has the increasing, nonnegative differences
\[
 1/z-\cot z\le\frac z{3(1-z^2/6)},\qquad
 \csc z-1/z\le\frac z{6(1-z^2/6)} .
\]
For the first use \(\sin z-z\cos z=\int_0^z v\sin v\,dv\) and \(\sin z\le z\) for monotonicity. For the second use \(\sin z\ge z(1-z^2/6)\) and \(\sin^2 z\ge z^2\cos z\) by the same lower bound and \(\cos z\le1-z^2/2+z^4/24\). At \(e=1\) the error is the first difference times \(-t\sin(\pi h/2)\), and at \(e=0\) the second times \(t\sin(\pi h/2)\). At \(e=\pm1/2\) use the second difference at \(z/2\) times \((t/2)\sin(\pi h/2)\), plus \(et(\sec(z/2)-1)\cos(\pi h/2)\). This last amplitude is increasing and at most \(tz^2/(16(1-z^2/8))<.12 ht^2\). On each parity the signs alternate and the sum is bounded by the last amplitude. This proves the claim, with room at \(e=\pm1/2\) since the first amplitude there is at most \(.14 ht^2\).

Consequently, with \(A=-e(2+c)+2c{\bf1}_{e=1}\),
\[
 \begin{split}
 J_l&=l/2-c/4-\frac2\pi\sum_{h=1}^{l-1}(l-h)\frac{\sin(\pi h/2)}h
                     +\frac{c}{2\pi l}\sin(\pi l/2),\\
 |H_l-J_l-At\sin^2(\pi l/4)|&\le 1.12\,l^2 t^2 .
 \end{split}
\]
Use \(l+2\sum_{h<l}(l-h)\cos(\pi h/2)=2\sin^2(\pi l/4)\) by a geometric sum, and sum the error bounds on partial sums through \(l-1\), counting the last \(\delta_l\) with factor \(c/2\). In support() of bridge_integer.py take the extrema of the affine term at \(t=0,1/128\) and add the worst quadratic error. This gives \(H_1>.35,\ 1-t-H_1<.64,\ H_l<0\) at even l and \(H_l<.06\) at odd \(l\ge3\) in this range. For the latter, \(Q_{ml}\ge\cos^2(23\pi/256)>.91\) in either parity. This proves (7) and all required margins.

## 4. A polynomial comparison for the transfer

It remains to prove the price bound for all \(n\ge128\) simultaneously. Write \(t=1/n,\ x=j/n,\ p=1/j^2,\ y=4x\), and \(s(z)=\sin z/z\) with its continuous extension at zero. For \(j\ge2\) the sine kernel gives the recurrence
\[
 U_{j-1}-2\cos(2a)U_j+U_{j+1}=S_1 C_1 b_j,\qquad U_r=U_{r+1}=0.              \tag{9}
\]
Use the polynomial
\[
 H(y)=10^{-6}(56910-50711y+16451y^2-43367y^3+24822y^4-63410y^5+59331y^6).
\]
This univariate H is separate from the Fourier values \(H_l\). We prove \(U_j\le H(4x)/x^3\) and
\[
 b_j\le\frac{t\,B(x)}{x^5(1-p)},\qquad
 B(x)=.0046+\max\{.2132-.365x+.425x^2,\ .166,\ .76x+.012\}.                        \tag{10}
\]

Let \(M(x)=1+\pi^2 x^2/15\), \(J(x)=1/(\pi s(\pi x))^2+1.51x^2\). The basic denominator estimate is
\[
 \pi t\cot(\pi t)-\pi x\cot(\pi x)
          \ge(\pi x)^2(1-p) M(x)/3.
\]
To see this, \(f(z)=1-z\cot z\) is increasing from zero by \(\sin z\cos z\le z\). Since \((zf)'=z^2+f^2\),
\[
 f(z)=z^2/3+\int_0^1 f(uz)^2\,du .
\]
For \(z\ge v\ge0\) up to \(\pi/4\) this gives \(f(z)-f(v)\ge(z^2-v^2)/3\). Apply it again to the difference of squares in the integral using also \(f(z)\ge z^2/3\). This adds \((z^4-v^4)/45\), which gives the asserted estimate. Consequently putting \(\widetilde U_j=H(4x)/x^3\) in the formula for \(b_j\) gives
\[
             \widetilde b_j\le\frac{t}{x^5(1-p)}
                  \frac{12(H(y)+xJ(x))}{\pi M(x)}.
\]
The fraction on the right is at most \(B(x)\), as checked below.

For the supersolution to (9), define \(A_p H\) on the monomial \(y^d\) by multiplying it by
\[
 \frac{(1-\sqrt p)^{d-3}+(1+\sqrt p)^{d-3}-2}{p},
\]
equal at zero to \((d-3)(d-4)\). The left side of (9) at \(\widetilde U\), multiplied by \(x^5/t^2\), is
\[
                        A_p H+4\pi^2 x^2 s(\pi t)^2 H .
\]
It suffices, since \(S_1 C_1\le\pi t\), to have
\[
 (1-p)M(x)\left(A_p H+4\pi^2 x^2 s(\pi t)^2 H\right)\ge12(H+xJ).
\]
The check at \(p=0\) uses \(s(\pi/128)\) in place of \(s(\pi t)\). Divide through by x after cancellation of the constant. With \(h_i\) the monomial coefficients of H, the increment for positive p is controlled by
\[
 \frac{(1-p)A_p H-A_0 H}{p}
 =\frac{18-10p}{(1-p)^2}h_0+\frac{4h_1 y}{1-p}
                 -2h_5 y^5-6h_6 y^6>.30 .
\]
Use \(p\le1/4,\ 0\le y\le1\). The other term costs at most \(4\pi^2 x^2 H<.144\).

For the terminal values let \(a_0=n\bmod4,\ y=1-a_0t,\ z=1+(4-a_0)t\). Then \(H(y)>0\) and \(H(y)z^3-H(z)y^3\ge0\), checked after cancelling t. Thus \(\widetilde U_r>0\) and \(\widetilde U_r\ge\widetilde U_{r+1}\). Write \(d_j=\widetilde U_j-U_j\). The terminal data contribute
\[
 d_r\,\frac{\sin(2a(r+1-j))}{\sin(2a)}
 -d_{r+1}\,\frac{\sin(2a(r-j))}{\sin(2a)}\ge0
\]
at \(1\le j\le r\), since the sines are increasing up to \(\pi/2\). Each source difference at \(k>j\) is multiplied by \(\sin(2a(k-j))/\sin(2a)\ge0\), as follows by solving (9) or by direct substitution. Induct backwards, using the increase of \(b_k\) as a function of \(U_k\). This proves (10).

Here are the exact polynomial tests in [bridge_polynomial.py](bridge_polynomial.py). Use \(L(z)=1-z^2/6+z^4/120-z^6/5040\le s(z)\) on \([0,\pi/4]\), and \(\pi_-,\pi_+\) the 24-place truncation of \(\pi\) and the next increment. Set \(S=\pi_-^2 L(\pi_+ x)^2\), \(M_-=1+\pi_-^2x^2/15\), and \(R=12[H S+x(1+1.51x^2 S)]\). Verify the following on \(0\le y\le1\), using \(x=y/4\).

* \(L(\pi_+x)>0,\ 0<H<.058\), and the four terminal inequalities above on \(0\le t\le1/128\) after cancelling t.
* \(\big[M_- S(A_0H+4\pi_-^2x^2 L(\pi_+/128)^2H)-R\big]/y>0\) on 32 equal parts.
* \(\pi_- B M_- S-R>0\) using just the successive single branches of B on intervals with endpoints \(0,5/8,13/16,1\) in y, each split in two.

In each case rescale the interval to \([0,1]\). For \(P(v)=\sum_{i=0}^d a_i v^i\), check positivity of the Bernstein coefficients \(\sum_{i\le k} a_i\binom{k}{i}/\binom{d}{i}\) for \(0\le k\le d\). This suffices by expanding in the nonnegative basis \(\binom dk v^k(1-v)^{d-k}\). The comparison with the original inequalities follows from \(J\le 1/S+1.51x^2\), \(M\ge M_-\) and the decrease of sinc on this interval.

## 5. A uniform price estimate

Set \(g(v)=(v-1)^2/v^5\) for \(v\ge1\). Substitution of (10) in the price formula gives
\[
 P'_j\le\pi^4 s(\pi x)^2
   \frac1j\sum_{k=j+1}^r g(k/j)
   \frac{B(k/n)}{1-k^{-2}} s(\pi(k-j)/n)^2 b((k-j)/n).                         \tag{11}
\]
To obtain \(\eta_j\), add at most \(1.51 S_j(2+S_j)/3\).

For \(1\le j\le15\) enclose \(t=1/n\) in \([T,Z]\subset[0,1/128]\). In each term up to \(K=128\) use
\[
 k/n\in[kT,\min(kZ,1/4)],\qquad
 (k-j)/n\in[(k-j)T,\min((k-j)Z,1/4-jT)] .
\]
Skip empty intervals. Use the lower endpoint for the decreasing branch of B and the sinc, and the upper for the increasing branch and the price. Keep the constant branch. In the outer factors use \(s(\pi jT)^2\) and \(S_j\le\sin(\pi jZ)\). Beyond K use \(B\le.2178,\ b(1/4)\) and sinc at most one, with
\[
 \frac1j\sum_{K<k\le1/(4T)}\frac{g(k/j)}{1-k^{-2}}
 \le \frac{j^2}{1-K^{-2}}\int_K^{1/(4T)} v^{-3}\,dv
 = \frac{j^2(1-(4KT)^2)}{2(K^2-1)}.
\]
Include this tail only if \(4(K+1)T\le1\), taking the upper limit to be infinite when \(T=0\).

For the stronger first-layer bound at even orders, use \(R_1=\sum_{j\le r}\omega_j=n\bar\omega/2\) by conservation in (4). Subtract \(.98t(R_1-\omega_1)\) from \(P'_1\) and restore at most \(.98(.32-T)\). The subtraction changes the price in the defining sum to \(b((k-1)t)-.98t\cot(\pi(k-1)t)\). Use its positive part before applying (10). Bound the subtracted quantity from below up through K by
\[
             \frac{.98(1-z^2/2)}{\pi(k-1)},\qquad
 z=\min(\pi(k-1) Z,\pi/4),
\]
using \(\sin v\le v\) and \(\cos v\ge1-v^2/2\).

For \(j\ge16\), replace each term \(g(k/j)/j\) by an integral over the interval of radius \(w=1/(2j)\) about \(v=k/j\). With \(p=(w/v)^2=1/(4k^2)\) the average value of g is
\[
 G=\frac{v^{-3}}{(1-p)^2}-2v^{-4}\frac{1+p/3}{(1-p)^3}
                   +v^{-5}\frac{1+p}{(1-p)^4}.
\]
This is at least \((1-4p)g(v)\). In fact the difference times \(v^5(1-p)^4/p\) is
\[
 (1-p)^2(6-9p+4p^2)(v-1)^2-\tfrac83(1-p)(v-1)+(1+5p)/3 .
\]
As \(k\ge17\), the leading coefficient exceeds 5.9 and the discriminant is negative. Thus \(g(v)/(j(1-k^{-2}))\) is at most the integral times \(\beta=(289/288)^2\).

These intervals have disjoint interiors. At an integration point \(v'\) put \(u=1/v'\), so that \(g(v')\,dv'\) becomes \(u(1-u)^2\,du\) with endpoints reversed. The ratio \(v=k/j\) is within \(1/32\) of \(1/u\). Enclose \(x=j/n\) in \([X,Z]\subset[0,1/4]\), allow all \(0\le u\le1\), and bound (11) as follows.

* For each of 192 equal subintervals \(u\in[A,C]\), set \(l=\max(1,1/C-1/32),\ h=1/A+1/32\), allowing \(+\infty\). If \(Xl>1/4\), this cell contributes zero. Else \(k/n\) lies between \(Xl\) and \(\min(1/4,Zh)\). Bound B by the endpoints as before.
* The difference \((k-j)/n\) lies between \(X(l-1)\) and \(\min(1/4-X,Z(h-1))\). Use the first for its sinc and the second for the price. Multiply the resulting bounds by \(\int_A^C u(1-u)^2\,du\), using the primitive \(u^2/2-2u^3/3+u^4/4\).
* Multiply the sum by \(\pi^4 s(\pi X)^2\beta\). In the additional cost use \(S_j\le\sin(\pi Z)\).

The script [bridge_slots.py](bridge_slots.py) starts with the full t or x interval in each calculation and bisects until the upper bound is below the target. It verifies the 15 small indices and the stronger first-layer bound in 238 intervals altogether, with \(\eta_1<.66655\) at even orders. The large indices use 95 intervals in x, with maximum certified cost below .99994.

### Exact arithmetic and reproduction

All three scripts require only the Python standard library. Integer bounds are rounded outwards at scale \(10^{24}\). For the sinc square use the decreasing upper polynomial \(1-z^2/6+z^4/120\) at a lower bound for the argument, then square. For other trigonometric factors bridge_integer.py uses Machin's formula \(\pi=16\arctan(1/5)-4\arctan(1/239)\) and 48 alternating terms with the next term bounding the error. At scale \(W=10^{54}\), truncate \(z=k\pi/n\) for \(0\le k/n\le1/2\) using the lower bound for \(\pi\) at that scale. The angle error is \(<2/W\). Sum the Taylor series for sine and cosine through degrees 35 and 34, flooring the term recurrence at scale W. Each signed term incurs at most one new unit of error, and previous errors are multiplied by at most \(1.571^2/(j(j-1))\) in even step \(j=2,4,\dots,34\). This bounds total rounding and angle errors by \(100/W\), while the first omitted terms are \(<10^{-30}\). An allowance of two units on either side at scale \(10^{24}\) suffices.

For the price at x round x up to \(q=\lceil2048x\rceil/2048\). Use bisection for a positive rational b of denominator \(10^7\), verifying both \(b\cos(\pi q)>\sin(\pi q)\) and
\[
             (e^X-1)b\sin(\pi q)<\cos(\pi q),\qquad X=(\pi/2-\pi q)/b .
\]
For the exponential use \((1-X/2^{48})^{-2^{48}}\) as an upper bound with \(0<X<16\), rounding up the reciprocal and its 48 successive squares at scale W. These checks prove the price inequalities in Section 1. Floating point serves only to display results.

~~~powershell
uv run bridge_integer.py
uv run bridge_polynomial.py
uv run bridge_slots.py
~~~
