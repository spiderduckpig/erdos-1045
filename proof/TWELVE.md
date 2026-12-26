# The exact twelve-point diameter product has algebraic degree 52

## Result

With diameter two and the ordered product, the unique maximizing configuration up to isometries and labeling has a nine-cycle of diameters with three equally spaced pendant diameters. Its symmetry group is the dihedral group of order six. The maximum satisfies
\[
  |M_{12}-11503003235816.02418513926623249961|<10^{-18},\qquad
  |\log(M_{12}/12^{12})-0.25474947068830149339742550562512|<3\cdot10^{-32}.
\]

Here is a scalar formula. Write \(s=\sqrt3\), let \(z\in(0,2-s)\), and set
\[
 \begin{aligned}
 R&=\frac{1-3z^2}{s(1+z^2)}, & H&=R/2-2z/(1+z^2),\\
 T&=1/8-3H^2/2, & V&=3H/4-H^3,\\
 B&=2TR(1-R)(1/4+H^2)(R^3+(1-R)^3)\\
 &\hspace{1cm}\cdot (T^2+(V-R^3)^2)(T^2+(V+(1-R)^3)^2).
 \end{aligned}
\]
There is exactly one root \(z_*\) of \(B'(z)=0\) in the stated interval. It is about \(0.13167342266340967546\). Then
\[
             \boxed{M_{12}=2^{132}3^{12} B(z_*)^6.}
\]
The two real numbers \(z_*\) and \(M_{12}\) generate the same number field, of degree 52 over the rationals. That field also contains \(s\).

## Global comparison and uniqueness

Use [SATURATION.md](SATURATION.md) and the entirety of the proof in [SINE.md](SINE.md), replacing n by 12, the number of variable angles by 11, the winning block list by
\[
                        c=(1,1,2,1,1,2,1,1,2)
\]
and the threshold \(\mu_0\) by \(25473/100000\). Thus the graph descriptions, bounds, closure correction and contraction argument apply without inferring any extrapolation from ten to twelve sites. The certificate [sine12.json](sine12.json) has SHA-256
~~~text
2b8337f9ba19b2bcc5766e33b851387471f38efdd358c7cde8e63ff385977b7d
~~~
The entire numerical proof can be reproduced with the standalone checker [verify_sine.py](verify_sine.py) using only python-flint in addition to the standard library.

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 verify_sine.py sine12.json
~~~

The [recorded output](verify_sine12.log) shows the 101 dihedral classes. In total the data use 4604 A terms, 1239 B terms, 137 C terms, 2381 T terms, 151 F terms and 133 Z terms. No F or Z term is used on the winner, and every A and B term there has exactly \(r=1\). The winning correction has \(|\beta|<4.19\cdot10^{-12}\). The test proves strict global uniqueness on this graph in the normalized coordinates of SINE and excludes every other graph. This proof uses no conjecture about which contact patterns can occur for a local maximum beyond the proven saturation theorem. The floating point discovery scripts are not inputs to the verification.

## The one free angle

Let q be the gaps of [SINE.md](SINE.md). Choosing a new starting corner after three blocks advances the slots by four and preserves the block list. Therefore \(q_{j+4}=q_j\) by uniqueness. Reversal starting at slot 2 also preserves the order of block lengths. Reflect the configuration and start the new angular list there, using an opposite diameter direction if needed. This replaces \(q_j\) by \(q_{1-j}\), with indices modulo 12. Uniqueness now gives
\[
        (q_0,q_1,q_2,q_3)=(a,a,b,b),\qquad a+b=\pi/6,
        \qquad a,b>0 .
\]
The three leaves are attached at cycle separations \(3,3,3\). The shift and reversal induce symmetries cyclically permuting the leaves and transposing two leaves respectively. The leaves form an equilateral triangle, as also follows below. Every isometry of the whole set preserves them by the contact graph. Thus these six symmetries are the entire group.

Write \(x=e^{ia}, y=e^{i\pi/6}\) and \(\xi=-y^2\). At diameter one let the first four orbit representatives be
\[
    0,\quad 1,\quad 1-x,\quad W-xy,\qquad W=1-x+x^2.
\]
The first three are cycle vertices and the fourth is the leaf of the third block. After three blocks the points transform by \(w\mapsto W+\xi w\). Its center is \(O=W/(1-\xi)\) and its third iterate is the identity, so these coordinates close identically for the whole one-parameter family. Subtract O and divide by x. In the new coordinates the representatives become
\[
          Z_0=-R\bar y,\quad Z_1=1/2+iH,\quad Z_2=-1/2+iH,
          \quad Z_3=(R-1)y,
\]
where \(z=\tan(a/2)\) and \(R=(2\cos a-1)/\sqrt3\). Their cubes are \(iR^3,T+iV,-T+iV,i(R-1)^3\). The three points of one orbit have mutual distance \(\sqrt3|Z_i|\). The product of the nine distances between two orbits is \(|Z_i^3-Z_j^3|^3\). Squaring the unordered product thus gives \(3^{12} B(z)^6\) at diameter one. The scaling to diameter two proves the stated expression. All noncontact distances at the certified optimizer are strictly less than one and positive by the enclosure check. Consequently the parameter can vary in both directions there, and \(B(z)\ne0\) gives \(B'(z)=0\).

## Scalar root count and algebraic degree

The following small exact checks can be reproduced independently of the geometry certificate with [twelve_degree.py](twelve_degree.py), [log](twelve_degree.log).

~~~powershell
uv run --offline --no-project --managed-python --python 3.14 twelve_degree.py
~~~

Define
\[
 \begin{split}
 U &=24^{21}(1+z^2)^{15}B(z),\\
 P &=\frac{(1+z^2)U'-30zU}{z^2(z-2+s)^2}=P_0+sP_1,\\
 N &=P_0^2-3P_1^2 .
 \end{split}
\]
Direct polynomial arithmetic gives \(U,P\in\mathbb Z[s][z]\) with \(\deg P=26\). The coefficients of \((1+w)^{26}P((2-s)w/(1+w))\) have signs, in increasing order, thirteen positive followed by fourteen negative. Descartes' rule of signs or direct monotonicity after division by \(w^{13}\) proves the root count. The root found from the optimizer must therefore be this \(z_*\). [twelve.py](twelve.py) and [twelve.log](twelve.log) supply a separate symbolic expansion and numerical check.

For the degree, reduce modulo 43. Normalize N to be monic. It has degree 52, divides \(z^{43^{52}}-z\) and is relatively prime to \(z^{43^j}-z\) for \(j=26,4\). These three tests prove irreducibility by the finite-field factorization of Frobenius polynomials, as every proper divisor of 52 divides 26 or 4. Hence N is irreducible over the rationals. Its root \(z_*\) satisfies \(s=-P_0(z_*)/P_1(z_*)\) since the degree-26 denominator cannot vanish there. Thus the product belongs to \(\mathbb Q(z_*)\).

In \(\mathbb F_{43}[z]/(N)\) use the same substitution \(s=-P_0/P_1\) and evaluate \(m=2^{132}3^{12}B(z)^6\). All inverses exist and are checked. The reductions give \(m^{43^{26}}\ne m\) and \(m^{43^4}\ne m\), so m has degree 52. This proves the claimed degree of the characteristic-zero product. Indeed a rational relation between \(1,M_{12},\ldots,M_{12}^{51}\) could be made integral and primitive. It would reduce to a nontrivial relation modulo 43 because the monic polynomial obtained from N has coefficients integral at 43 and the denominators used to express the product are invertible modulo 43. In particular the degree of the product itself equals the full degree of its angle parameter.
