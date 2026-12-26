# The best and second-best finite words at every even order

## Result

Consider Hu's quadratic sign problem. Write \(n=2m\), \(a=\pi/n\), \(b=2a\), \(A_n=n\tan(a/2)\), \(A=\pi/2\). Let the real signs satisfy \(\sigma_{j+m}=-\sigma_j\) and put \(f=A_n\sigma\). The self-adjoint operator \(T_n\) on the cyclic grid has multipliers
\[
 \gamma_l=\frac{(l-1)(n-l-1)\sin^2 a}{n\sin((l-1)a)\sin((l+1)a)}
 \quad(l=3,5,\ldots,n-3),
\]
zero elsewhere. Define the energy and kernel by
\[
 V(f)=\tfrac12\langle f,T_n f\rangle,\qquad
 K_n(j)=\tfrac12\sum_{l=0}^{n-1}\gamma_l\cos(blj),\qquad
 (T_n f)_j=\frac2n\sum_k K_n(j-k) f_k .
\]
Brackets are normalized means. Let \(B_n\) be the maximum over signs. It is also the maximum on the full antiperiodic box \(|f|\le A_n\) by convexity. At \(n\ge6\) every maximum on the box is a sign word, since each independent coordinate has strictly positive second derivative.

**Theorem.** For every even \(n\ge6\), \(B_n\) is attained exactly by the balanced words. In one half-period starting at a transition their sign runs have three positive lengths summing to m and differing by at most one. Up to cyclic shift and reflection they form one class. The same conventions are used for the runner-up.

* At every even \(n\ge16\), the second-best sign word has three run lengths with largest minus smallest exactly two. This determines the three lengths up to permutation. Put \(h=\lfloor (m+1)/3\rfloor\). The gap is exactly
\[
 \frac{D_n}{n^2},\qquad D_n=-32 A_n^2 K_n(h),\qquad 8<D_n<13.
 \tag{1}
\]
* At every even \(n\ge18\), **these are the only two classes within \(13/n^2\) of the maximum**.
* For \(n=6,8,10,12,14\), respectively, the second-best lists are \((3),(4),(1,1,1,1,1),(1,1,1,1,2),(1,1,1,2,2)\), including reversals and cyclic shifts. The gap exceeds \(8/n^2\) except at 10, where it lies between \(1.20037/n^2\) and \(1.20039/n^2\). At \(n=4\) the energy is identically zero.

This theorem concerns the finite model. The comparison with the actual planar product requires additional geometric control, as in [FROZEN.md](FROZEN.md) and [SECANT.md](SECANT.md). It extends the large-n finite selection of [Hu](https://github.com/Rogerhu12/Erdos1045/blob/278303faeaad3d74b9e6eac8a82e2fe51e390a28/paper/Erdos1045.tex) and uses his six-arc argument and moves. The proof adds a grid-specific support test, a uniform alias estimate and a sharp enough separation to determine the runner-up. Numerical constants in the proof are rational bounds. The only finite checks are integer computations in [finite_box.py](finite_box.py), [box_tail.py](box_tail.py) and [sign_constants.py](sign_constants.py).

## 1. A localization criterion on the grid

Assume for now \(n\ge30\) and
\[
 B_n-V(A_n\sigma)\le13/n^2. \tag{2}
\]
Use edge positions \(\mu_j=(j+1/2)b\), and hats for Fourier coefficients at these positions. Choose the phase \(\phi\) of the third harmonic so that the projection on \(\cos(3t-\phi)\) is \(R=|\widehat f_3|\), with zero projection on the sine. In particular, the real and imaginary parts in the following comparisons are taken after that phase choice.

We will prove that
\[
 \sigma_j=\operatorname{sgn}\cos(3\mu_j-\phi)
 \quad\text{at all sites of distance at least }\pi/24
 \text{ from the six zeros of the cosine}. \tag{3}
\]
Here distance is in t, not in \(3t\). Put
\[
 J_n(p,q)=A_n\,n^{-1}\sum_j
 |p\cos(3bj)+q\sin(3bj)-2K_n(j)|,\quad
 \zeta=\frac{4A_n K_n(0)}n-\frac{13}{4n A_n}.
\]
For a site at phase angle \(\theta=3\mu_j-\phi\) the potential obeys
\[
 (T_nf)_j\ge R(p\cos\theta+q\sin\theta)-J_n(p,q).
\]
This follows by expanding the convolution and the two Fourier pairings. The value of \(J_n\) is unchanged when q changes sign. Reversing the whole sign word handles the negative cosine.

If \(\sigma_j=-1\), flipping the slot and its antipode gains exactly \(4 A_n(T_nf)_j/n+16 A_n^2 K_n(0)/n^2\). Thus (2) implies \((T_nf)_j\le-\zeta\) at this site. For (3) it suffices to have
\[
 R>\max_{i=1,2}\frac{J_n(p_i,q_i)-\zeta}{t_i} . \tag{4}
\]
Here \(p_i\cos\theta+q_i\sin\theta\ge t_i\) on \([0,\pi/4]\) for \(i=1\) and on \([\pi/4,3\pi/8]\) for \(i=2\). The endpoints suffice by concavity. The following choices work in the finite check.
\[
\begin{array}{c|cc}
 & (p_1,q_1,t_1)&(p_2,q_2,t_2)\\\hline
30\le n<80&(0.5,0.23,0.5)&(0.45,0.37,0.5139)\\
80\le n<4096&(1,0.5,1)&(1,1,1.3065)
\end{array}
\]
At larger orders we use the continuous version of the support test with an explicit error.

### Concentration bounds for the third harmonic

Write \(F(t)=A\sigma_j\) on the cell \([jb,(j+1)b)\) and \(C_l=2l A_n/(n\sin(la))\) for \(1\le l\le m\). By integration \(|\widehat f_l|=C_l|\widehat F(l)|\). Put
\[
 r=R/C_3,\qquad d=1-r,\qquad c=|\widehat F(1)|.
\]
All continuous coefficients have modulus at most one by projection on a phase-shifted cosine. We use two inequalities from Hu's third-harmonic argument.
\[
 d\ge c^2-c^3/3,\qquad
 |\widehat F(5)|,\ |\widehat F(7)|\le c+2d. \tag{5}
\]
Indeed after translation take \(\widehat F(3)=r\). The real part of \(\sum_{p>0}\widehat F(p)z^p\) is in \((-\pi/4,\pi/4)\) on the disk by Poisson extension. Its tangent is an odd disk map, hence \(z\varphi(z^2)\) for a disk map \(\varphi\) by Schwarz's lemma. Schwarz–Pick bounds the cubic coefficient by \(1-c^2\), proving the first inequality. Multiply \((A\operatorname{sgn}\cos3t-F)\cos3t\ge0\), of mean d, by \(e^{-4it}\) and \(e^{-2it}\) to get the other two. If \(d\le4/25\) then \(c^2\le3d/2\le0.24\), hence \(c<1/2\) and \(c^2\le6d/5\).

The \(\gamma_l\) decrease on positive odd \(3\le l\le m\). In fact \(\gamma_l\) is proportional to the product of \(x/\sin(ax)\) at \(x=l-1,n-l-1\), and the logarithm of this function is convex. Parseval, with half weight on the possible middle mode, yields
\[
 V(f)\le U(r):=\gamma_5 A_n^2/2+(\gamma_3-\gamma_5)C_3^2r^2. \tag{6}
\]
Costing frequencies from 9 onward at \(\gamma_9\), and using (5), also gives
\[
 \begin{aligned}
 V(f)&\le\gamma_9 A_n^2/2+(\gamma_3-\gamma_9)C_3^2(1-d)^2
                  +(H-I)c^2+4Hcd+4Hd^2,\\
 H&=(\gamma_5-\gamma_9)C_5^2+(\gamma_7-\gamma_9)C_7^2,\qquad I=\gamma_9 C_1^2 .
 \end{aligned} \tag{7}
\]
In this section H and I are scalar prices.

### Using the criterion through 4094

Let \(V_0\) be the balanced trial value and let \(r_*\) be an upper bound on the right side of (4) divided by \(C_3\). The script verifies that \(r\le r_*\) would give \(V(f)<V_0-13/n^2\). First try (6) at \(r_*\). If that test is inconclusive, (6) at \(21/25\) deals with \(r\le21/25\). For \(1-r_*\le d\le4/25\), the right side of (7) is increasing in c up to \(\sqrt{6d/5}\) when
\[
 I\le H\quad\text{or}\quad 4H^2(1-r_*)\ge(6/5)(I-H)^2.
\]
Use this test with the upper coefficient H and lower coefficient I. After substitution the resulting bound is convex in d, as is seen by expanding the linear, quadratic and \(d^{3/2}\) terms. The two endpoints suffice. Section 5 gives the full verification details.

## 2. Localization for \(n\ge4096\)

### A useful multiplier bound

For \(\operatorname{sinc} x=\sin x/x\) put
\[
 S(p)=\frac{\operatorname{sinc}^2 a}{\operatorname{sinc}((p-1)a)\operatorname{sinc}((p+1)a)} ,
 \qquad \gamma_p=\left(\frac1{p+1}-\frac1n\right) S(p)
\]
on the positive odd frequencies at least three up to m. For \(0\le x=p/n\le1/2\) we have
\[
 3.28 x^2\le S(p)-1\le6x^2,\qquad
 (S(p)-1)/p^2\ \text{nondecreasing for }p>0. \tag{8}
\]
Indeed the series of \(-\log\operatorname{sinc} t\) at zero has positive even coefficients, starting at \(t^2/6\). To see it write \(1/t-\cot t=\sum_{k\ge1}a_k t^{2k-1}\); then \((2k+1)a_k=\mathbf1_{k=1}+\sum_{i+j=k}a_i a_j\) by differentiation. The series converges for \(|t|<\pi\). In \(\log S\) the constant cancels and the other coefficients in \(p^2\) are nonnegative. The first one is at least \(a^2/3\). Exponentiate and use \(S(m)<2.5\) from the exact sine formula. In particular the four multipliers at 3, 5, 7 and 9 are bounded above by \(1/(p+1)\).

### Energy of a balanced trial

If a word has three runs of lengths \(r_i\) in a half-period, transform the six jumps to obtain
\[
 |\widehat f_p|^2=\frac{4 A_n^2}{n^2\sin^2(pa)}
           \left(3-2\sum_{i=1}^3\cos(bpr_i)\right)
 \qquad (p\text{ odd}). \tag{9}
\]
In detail, the transform of the forward difference has modulus \(4A_n/n\) times \(|1-e^{-ibpr_1}+e^{-ibp(r_1+r_2)}|\); divide by \(2|\sin(pa)|\) and use \(r_1+r_2=m-r_3\).

For the balanced list, \(\sum_i(r_i-n/6)^2\le2/3\), so at \(p=3j\), j odd from 1 to 17, the parentheses are at least \(9-27p^2/n^2\). Consequently
\[
 V_0\ge\sum_{j=1,3,\ldots,17}\frac1{j^2(3j+1)}
                -\frac{1.234}{n}-\frac{27}{n^2},
 \qquad V_0-13/n^2>0.2652 . \tag{10}
\]
Here \(\gamma_p\ge1/(p+1)-1/n\), \(\sum_{j=1,3,\ldots,17}1/(3j+1)<1\) and \(\sum_{j\ {\rm odd}>0}1/j^2=\pi^2/8\).

In (6) and (7) we may first replace the multipliers by the upper bounds \(1/(p+1)\) at \(p=3,5,7,9\), charging all higher ones at \(1/10\) in (7). This increases the prices on the nonnegative squared Fourier coefficients before applying Parseval. We have \(1\le C_l^2<1.00002\) for \(1\le l\le7\), \(A_n^2/2<\pi^2/8+0.000001\). Thus (6) gives \(V(f)<0.2645\) at \(r\le21/25\). On \(1/20\le d\le4/25\), (7) gives
\[
 V(f)\le0.00002+\frac{\pi^2}{80}
 +\frac3{20}(1-d)^2-\frac{c^2}{120}+\frac{11}{30}(cd+d^2).
\]
This increases in c up to \(\sqrt{6d/5}\). Substitution gives a convex upper bound below \(0.264\) at the two endpoints. It follows from (2), (10) that \(r>0.95\).

### Comparing the potentials at grid midpoints

Let T be the continuous operator with multipliers \(1/(|p|+1)\) at odd \(|p|\ge3\), and zero elsewhere. We claim
\[
 \max_j |(T_nf)_j-(TF)(\mu_j)|<0.025 . \tag{11}
\]
The expression for the latter at grid midpoints is a multiplier on the discrete coefficients, with eigenvalue
\[
 \widetilde\gamma_p=
 \frac{A}{A_n}\sum_{\substack{k\in\mathbb Z\\|p+kn|\ge3}}
                   \frac{\operatorname{sinc}((p+kn)a)}{|p+kn|+1}
\]
at each odd frequency p, \(1\le p\le m\), and by even reflection at the remaining odd frequencies. In fact the midpoint factor \((-1)^k\) from the basis cancels the same factor in the Fourier coefficient, leaving the sign of the sinc itself. Absolute convergence allows regrouping, including the possible self-paired mode.

Write \(x=p/n,\ \delta=1/n,\ \alpha=A/A_n\). In \(n\widetilde\gamma_p\), the terms \(k\ne0\) together are nonnegative and contribute at most
\[
 \frac{\sin(\pi x)}{\pi}\left(\frac1{(1-x)^2}-\frac1{(1+x)^2}\right)
 =\frac{4x^2\operatorname{sinc}(\pi x)}{(1-x^2)^2}\le5x^2. \tag{12}
\]
Indeed pair \(k=\pm j\) for \(j\ge1\). Apart from a common positive factor the terms alternate, starting positive, with magnitudes given by the differences of \(1/(t(t+\delta))\) at \(t=j-x,j+x\). These decrease by convexity and are bounded above by the differences for \(\delta=0\) by integration of the derivatives. The last bound in (12) uses \(\operatorname{sinc}(\pi x)\le1-1.4x^2\) from the sine series. This treats \(p=1\) already.

For \(p\ge3\), subtract the \(k=0\) term from \(n\gamma_p\), calling the result M. Then
\[
 M+1=\frac{(1-x-\delta)(S(p)-1)+1-\alpha\operatorname{sinc}(\pi x)}{x+\delta}.
\]
By (8), \(0\le1-\alpha\le a^2\) and the sine series,
\[
 6x^2\le M+1\le (6(1-x)+1.645)x+\pi^2/n <2.4 .
\]
For the lower estimate use \((3.28(1/2-\delta)+1.4)/(1/2+\delta)>6\). These estimates and (12) imply \(|\gamma_p-\widetilde\gamma_p|\le1.4/n\). Cauchy–Schwarz over the \(n/2\) odd indices gives (11), since \(1.4 A_n/\sqrt{2n}<0.025\).

### Conclusion of localization

The continuous support estimates from [CORE.md, Section 6](CORE.md) are
\[
 A\langle|\cos(3t)+u\sin(3t)-2K(t)|\rangle
 <\begin{cases}0.9&u=1/2,\\1.2075&u=1,\end{cases}\quad
 K(t)=-\tfrac12\cos t(1+\log(2\sin t))+
                        \tfrac12(\pi/2-t)\sin t\quad (0<t<\pi).
\]
Here K extends evenly and antiperiodically, with convolution \(TF=2K*F\) for normalized circle measure. The second bound uses the actual verified upper value \(1.20743777\) in [sign_constants.py](sign_constants.py). As in Section 1, project on \(\cos(3t-\phi)\) and use these two support functions. The phase is the same since \(C_3>0\). At the prescribed positive sites the continuous potential is at least
\(\min(0.95-0.9,\,0.95\cdot1.3065-1.2075)\).
Thus the discrete potential is greater than \(0.008\) there by (11). Flipping a wrong sign would gain more than \(4A_n\cdot0.008/n>13/n^2\). Negating the word deals with the other sites. This establishes (3).

## 3. Kernel inequalities

The precise ranges needed for \(n\ge30\) are
\[
 \begin{array}{ll}
 0\le j<n/24 &:K_n(j)>0,\ \text{strictly decreasing},\\
 n/8<j<5n/24 &:K_n(j)<-0.083,\ \text{strictly increasing},\\
 h=\lfloor(m+1)/3\rfloor &:8<-32 A_n^2 K_n(h)<13 .
 \end{array} \tag{13}
\]
For \(30\le n<4096\) these are verified directly in Section 5. We treat \(n\ge4096\).

At grid points \(t=bj\) strictly between 0 and \(\pi\) one has
\[
 |K_n(j)-K(t)|\le\frac{3.5}{n\sin t}. \tag{14}
\]
Use the odd cosine series of K, which has coefficients \(1/(p+1)\) for odd \(p\ge3\). The coefficient difference up to but excluding m is
\[
 -1/n+(S(p)-1)\left(\frac1{p+1}-\frac1n\right).
\]
It increases and lies between \(-1/n\) and \(0.5/n\). Indeed in the second term the factor \((S(p)-1)/p^2\) is nondecreasing by (8), and \(F(p)=p^2(1/(p+1)-1/n)\) increases on the integers from 3 through m. In fact \(F'(p)=1-1/(p+1)^2-2p/n\) is concave and positive at 3 and \(m-1\), while \(F(m)-F(m-1)=1/n-1/(m(m+1))>0\). The upper bound uses \(6x^2(1/(x+\delta)-1)\le1.5\) with \(x=p/n\), \(\delta=1/n\). The tail from just beyond m has coefficients \(-1/(p+1)\), increasing to zero. For odd m the coefficient at m is halfway between the two expressions at m. The total variation, including the initial jump from zero, is at most \((1+1.5+2.5+2)/n\). Multiplying the exponential series by \(1-e^{2it}\) proves (14).

Use Hu's kernel identities, derived in [CORE.md, Section 6](CORE.md).
\[
 \begin{aligned}
 K_n(j+1)-2\cos b\,K_n(j)+K_n(j-1)
    &=2\sin^2 a\,\frac{\cos(bj)}{\sin^2(bj)},\\
 \cos(bj)K_n(j+1)-\cos(b(j+1))K_n(j)
    &=-2\sin^2 a \sum_{s=j+1}^{\lfloor (m-1)/2\rfloor}\cot^2(bs).
 \end{aligned}
 \tag{15}
\]
The first holds for \(1\le j<m\); the second holds up to the indicated upper index, starting at zero. The ratio \(K_n(j)/\cos(bj)\) decreases before the quarter turn. At the last near index in (13), \(t\in[\pi/12-b,\pi/12]\) and \(K(t)>0.0044\), so (14) gives positivity. The ratio inequality propagates it and strict decrease back through zero.

At the first far index, \(t\in[\pi/4,\pi/4+b]\), so (14) gives \(K_n(j)<-0.19\). It stays negative to the quarter turn by the ratio inequality. At this first index
\[
 2\sin^2 a\sum_{s=j+1}^{\lfloor(m-1)/2\rfloor}\cot^2(bs)
 \le \tfrac b2\int_{\pi/4}^{\pi/2}\cot^2 t\,dt
 =\tfrac b2(1-\pi/4).
\]
Since \(\cos t-\cos(t+b)\ge b\sin t\), (15) gives \(K_n(j+1)>K_n(j)\). The first recurrence in (15) implies positive ordinary second differences throughout the negative range before the quarter turn. The last far index has \(t\in[5\pi/12-b,5\pi/12]\) and \(K(t)<-0.087\). Thus (14) proves the desired upper bound. For h use \(|bh-\pi/3|\le b/3\) in (14). The few continuous kernel comparisons here are enclosed by [box_tail.py](box_tail.py).

## 4. Exactly two classes near the top

Use the six open arcs of radius \(\pi/24\) about the zeros in (3). On the complementary intervals all signs are fixed. The following argument keeps track of the exact grid endpoints in Hu's interval move.

Fix a descending arc I, where the desired signs change from positive to negative. Replace its amplitudes by \(-A_n\) and those on the opposite arc by \(+A_n\), calling the new field g. Let E be the set of indices in I which originally had positive signs. Then
\[
 V(f)=V(g)+\frac{4 A_n}n\sum_{j\in E}(T_ng)_j+
              \frac{16 A_n^2}{n^2}\sum_{i,j\in E}K_n(i-j).
\]
For consecutive \(j,j+1\in I\),
\[
 (T_ng)_{j+1}-(T_ng)_j=
 \frac4n\sum_{s\text{ in a half-period}} K_n(j-s)(g_{s+1}-g_s).
\]
A half-period can be chosen to contain the three neighboring transitions, cutting in the constant regions. The background descent occurs immediately before I. Its kernel argument in absolute value is at most the number of slots in I minus one, hence strictly less than \(n/24\). Its contribution is nonpositive. The two neighboring ascending transitions have all differences supported on the index just before their arc through the last index of that arc. For \(n\ge30\) every such arc has at least one slot since \(n/24>1\). The distances between the relevant indices j and s lie strictly between \(n/8\) and \(5n/24\). For instance on the right, \(s+1\) at the first possible difference and \(j+1\) both lie in their open arcs, as do s at the last difference and j. On the left the same bounds follow interchanging the two arcs.

On each ascending transition the kernel weights are monotone and at most \(-0.083\). By summation by parts the weighted sum of differences is at most \(-2 A_n\cdot0.083\). Indeed it is bounded by \(A_n\) times the sum of the two endpoint weights plus their total variation. Thus the potential of g drops by at least \(16 A_n\cdot0.083/n\) per step in I.

If E is not an initial interval, shift its last nonempty consecutive component one slot to the left. Its internal distances remain unchanged and distances to earlier components decrease. By (13) the quadratic sum does not decrease. The gain from the potential alone is at least
\[
 64 A_n^2\cdot0.083/n^2>13/n^2,
\]
contradicting (2). Reversing signs applies the same argument on ascending arcs. Therefore precisely one transition occurs at each arc, including possible transitions at the exterior edges of its slot interval.

Write \(r_i\) for the three successive lengths, summing to m. The possible exterior step gives \(n/8-1<r_i<5n/24+1\). What matters is that if \(r\) and t are respectively shortest and longest, all strict intermediate integers \(r<j<t\) satisfy \(n/8<j<5n/24\). This follows by taking the grid edges of two consecutive transitions. Each edge has an endpoint in its arc, so their index separation is strictly between \(n/8-1\) and \(5n/24+1\).

From (9) the energy is
\[
 3S_n(0)-2\sum_i S_n(r_i),\qquad
 S_n(j)=\tfrac12\sum_{l:\gamma_l>0}
       \gamma_l\left(\frac{2A_n}{n}\right)^2\frac{\cos(blj)}{\sin^2(la)} .
\]
The second difference of \(S_n\) at j is \(-16 A_n^2 K_n(j)/n^2\). Transferring one unit from the longest length t to the shortest r when \(t-r\ge2\) gains twice the sum of these second differences for \(r<j<t\). This is strictly positive, exceeding \(13/n^2\) if \(t-r\ge3\) by (13). Hence the best word is balanced and the only other possible class under (2) has \(t-r=2\). Such a class exists as a sign word, and transferring a unit then gives the balanced list. The unique intermediate index is h, so its deficit is (1) and is less than \(13/n^2\). The three lengths determine a class because cyclic permutation, reversal and global sign reversal are allowed, the last being a shift by m. This proves the theorem for \(n\ge30\), subject to the stated finite checks.

## 5. Reproducible integer certificates

Run from this directory, with assertions enabled.

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 finite_box.py
uv run --offline --no-project --managed-python --python 3.14 box_tail.py
uv run --offline --no-project --managed-python --python 3.14 sign_constants.py
~~~

### Checks

* For 6 through 28, the script enumerates all half-words after fixing one sign, using global sign symmetry. It groups cyclic runs in a half-period up to rotation and reflection and verifies separation of first and second from all subsequent classes. For signs \(s_0,\ldots,s_{m-1}\) in that half the energy is \(4 A_n^2\sum_{i,j<m}K_n(i-j)s_i s_j/n^2\). The printed scaled gap uses a lower enclosure rounded down to units \(10^{-5}\); the upper bound can exceed this rounded value by at most \(10^{-5}+10^{-9}\). This proves the small-order assertions. The calculation of the exact gap in Section 4 by second differences also applies whenever the runner-up has three lengths differing by two.
* For all 2033 even orders from 30 through 4094, [finite_box.py](finite_box.py) verifies (13), evaluates the balanced trial by (9), and applies (4), (6), (7) via the tests in Section 1. After computing lower and upper rational enclosures for the inputs, all inequalities use exact fractions. The one irrational operation remaining, the positive square root in the upper bound in (7), is rounded upward by integer square root. For this range the minimum certified margin in the energy comparison exceeded \(0.00104\), the near kernel lower bound exceeded \(0.00485\), and the far kernel upper bound was below \(-0.08565\). The minimum and maximum certified bounds on \(D_n\) in this range lie strictly between 10.59 and 12.69. See [finite_box.log](finite_box.log).
* For \(n\ge4096\), [box_tail.py](box_tail.py) checks the scalar bounds using [sign_constants.py](sign_constants.py) for rational enclosures of the elementary functions. For the K bounds in (13)–(15) it takes 128 midpoints in each specified short interval and adds \(4\) times the distance to the nearest midpoint to the error, using \(|K'|<4\) on \([0.26,1.32]\) by direct differentiation. The scaled gap is enclosed in \((12.592410,12.768772)\); see [box_tail.log](box_tail.log). The continuous support computation is justified separately in [CORE.md, Section 6](CORE.md).

### Fixed-point error in the finite range

Here are details justifying the enclosure used by the integer part of the script. Let \(Q=10^{52}\); an integer x represents \(x/Q\). In the following error estimates a unit means \(1/Q\). All divisions marked by double slashes round down. The functions lo and hi enclose the represented approximations with an outward allowance of at least \(10^{-14}\). We verify that every quantity passed to them has absolute error below \(10^{-14}\).

1. The integer P satisfies \(P<Q\pi<P+1\) by the alternating sums in pi_check and Machin's identity. The angle \(a=\pi/n\) is represented to within two units. The sine and cosine of a are computed through degree 47 by products with the rounded angle divided by the new degree. With \(a<0.53\) each term has at most ten units of error by induction, since the input to the multiplication is bounded by one in modulus. Taylor's error is below one unit. The initial complex rotation is within 1000 units. Its powers up to n, rounded at each step by less than two units in complex modulus, have error below \(10^7\) units by the geometric sum, since \(n<4096\). A sign change gives the rest of the period.
2. All nonzero positive sine denominators on the grid are at least \(2/n>10^{-4}\). Consequently each individual sine has relative error at most \(10^{11}\) units where it occurs as a factor in a quotient. The half-angle expression \(A_n=n\sin a/(1+\cos a)\) has error below \(10^{14}\) units. Multiplying or dividing up to six such accurate factors incurs relative error below \(10^{16}\) units before the final rounding (multiply the bounds \(1\pm10^{14}/Q\) and their reciprocals). In particular every \(\gamma_l\) used has error below \(10^{17}\) units, since \(\gamma_l\le1\) by the sine lower bound of CORE Section 2. In (9) the cosine bracket has absolute error below \(10^8\) units and modulus at most 9. The factor \(4 A_n^2/(n^2\sin^2(pa))\) is at most 4. Thus the finite sum for \(V_0\) and the starting values \(K_n(0),K_n(1)\) obtained by direct Fourier summation have error below \(10^{23}\) units, including all rounding.
3. The other kernel values use the first line of (15). The forcing term has absolute error below \(10^{20}\) units by the same sine bounds, separating the final cosine factor and using \(\sin a\le\sin(bj)\) at these indices. With the exact coefficient \(2\cos b\) on the error sequence the additional local error is below \(10^{20}\) units whenever the previous approximate kernel is bounded by \(10^4\); the exact kernel has modulus at most \(n/2\). The impulse response after r steps is \(\sin((r+1)b)/\sin b\), of modulus at most \(r+1\). Thus an induction gives kernel errors below \(10^{29}\) units, since \(2n\cdot10^{23}+2n^2\cdot10^{20}<10^{29}\). This also validates the assumed bound on the approximate kernel.
4. The remaining fixed-point sums are \(J_n\) and the small-order energies. The absolute value operation has Lipschitz constant one, so \(J_n\) has error below \(10^{32}\) units by its normalized average formula. In the small-order energies the sum of the absolute coefficients on the kernel entries is \(A_n^2\le4\), giving the same error bound. Thus even \(10^{32}/Q=10^{-20}\) suffices before taking lo and hi. No floating-point input, optimizer, or unproved monotonicity between tested integer orders is needed. \(\square\)

[box_audit.py](box_audit.py) compares the recurrence with direct floating-point Fourier transforms and checks the runner-up shift and support coefficients directly. See [box_audit.log](box_audit.log) for 559 comparisons over 52 orders with maximum residual below \(10^{-13}\). This last diagnostic is separate from the integer proof.
