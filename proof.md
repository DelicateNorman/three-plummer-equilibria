# Equilibria of three Plummer spheres

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Softening replaces a singular point mass by a smooth core. In a triangle of such sources, can this produce more than seven distinct places at which a test particle at rest stays at rest?

## The question

Use a prescribed, time-independent Newtonian field in three dimensions. Three noncollinear centers $a_1,a_2,a_3$ have positive masses $m_i$ and a common Plummer radius $h>0$. Take $G=1$. The potential energy per unit test mass is $-U$, with
$$
       U(x)=\sum_{i=1}^3\frac{m_i}{\sqrt{|x-a_i|^2+h^2}} .
$$
This is the sum of three Plummer potentials [1]. The centers are held fixed. No rotating frame or background field is present. A force equilibrium satisfies
$$
       \nabla U(x)=\sum_{i=1}^3
          \frac{m_i(a_i-x)}{(|x-a_i|^2+h^2)^{3/2}}=0 .             \tag{1}
$$

**Is the number of distinct real equilibria always at most seven?** Count degenerate equilibria once each. All parameters may vary under the stated assumptions. A disproof must give at least eight points for one fixed system.

Equation (1) makes $x$ a strict convex combination of the centers. Hence every equilibrium lies inside their triangle, and the planar and spatial counts coincide. All Hessians and indices below refer to the restriction of the **positive** function $U$ to this plane. For example a planar maximum with negative definite Hessian is a local minimum of the full gravitational potential energy, since the normal second derivative of $U$ is strictly negative and the mixed normal derivatives vanish in the plane.

\newpage

## Results for review

Let $d,D$ be the shortest and longest sides, $m_*=\min_i m_i$ and $M=\sum_i m_i$.

1. Every system has finitely many equilibria, at most **43**, including degenerate points.
2. The proposed **seven** holds whenever
$$
                        h\le\frac{d}{6}\sqrt{\frac{m_*}{M}} .
$$
The proof extends a chord argument of Moran and Cordella [2] and uses an explicit bound near each core.
3. If $h\ge D/\sqrt2$ there is exactly one equilibrium. This constant is sharp for a uniqueness test using only $h/D$.
4. We classify the entire family with equal masses and an equilateral triangle. Seven occurs both with and without a central planar maximum. At each of two transition radii there are exactly four distinct equilibria.
5. For **unequal** masses $(100,101,102)$, opposite squared sides $(100,101,102)$ and $h^2=3$, the exact count is seven. Section 6 supplies a rational test for this example and other candidate systems.

### Relation to electrostatics

Raising each point source by $h$ normal to the plane gives the same potential on the plane. Thus (1) also counts zeros of the tangential field on a plane parallel to three point charges. Edelsbrunner, Fillmore and Oliveira [3, Conjecture 5] ask for an asymptotic linear bound on general plane and line restrictions. Our question asks for a particular sharp constant.

The four-equilibrium theorem for three positive point charges in their own plane [2] treats $h=0$ with the source locations excluded. The smoothed problem has regular extrema near the centers for small $h$, and even the sign of the planar Laplacian can change. Results for restrictions to lines [4] and counterexamples involving other configurations [5,6] give further context.

\newpage

## 1. Finiteness and a general bound

Put $R_i(x)=|x-a_i|^2+h^2$. At an equilibrium take $t_i=R_i(x)^{-1/2}$. In homogeneous coordinates $[t_1:t_2:t_3]$ set
$$
  u_i=m_i t_i^3,\quad S=\sum_i u_i,\quad W=\sum_i u_i a_i,\quad
  Q_i=(W-Sa_i)\cdot(W-Sa_i)+h^2S^2 .
$$
Use the bilinear dot product also over the complex numbers. Equation (1) gives $x=W/S$. The two octics
$$
          t_1^2 Q_1=t_3^2 Q_3,\qquad t_2^2 Q_2=t_3^2 Q_3          \tag{2}
$$
are exact on the positive projective region. Indeed $Q_i=S^2R_i(x)$ there, so (2) makes the $t_i$ a common positive multiple of $R_i(x)^{-1/2}$. This also proves the correspondence is one-to-one.

### No common component

There are no solutions with $t_3=0$, even over the complex numbers. If only one coordinate survives, its own $Q_i$ equals $h^2 S^2\ne0$. If $t_1,t_2$ both survive then $Q_1=Q_2=0$. With $c=|a_1-a_2|^2$ this requires
$$
             c u_2^2+h^2(u_1+u_2)^2=
             c u_1^2+h^2(u_1+u_2)^2=0 .
$$
Thus $u_1=\pm u_2$, both impossible since $c>0$. The same reasoning applies to each coordinate. Any common projective curve would meet the line $t_3=0$, so plane Bézout gives 64 intersections over $\mathbb C$ counted with multiplicities.

\newpage

### Discarding intersections

Exactly 18 distinct projective points satisfy $S=W\cdot W=0$. Indeed in the $u_i$ coordinates $S=0$ is a projective line. The linear map $u\mapsto W$ on the corresponding two-dimensional vector space is invertible onto the complexified plane by affine independence of the centers. The equation $W\cdot W=0$ picks out two distinct complex directions there. Neither preimage has any $u_i=0$, since the difference of two distinct real centers has nonzero squared length. Each direction hence has nine projective cube-root lifts to the $t_i$ coordinates. All 18 solve (2) and none is real.

There are at least three further distinct intersections outside the positive region. For each sign vector $\varepsilon_i\in\{1,-1\}$ with exactly one minus sign, consider the signed potential with masses $\varepsilon_i m_i$. If the signed sum of masses is nonzero, the signed potential tends to zero at infinity with leading term $\sum\varepsilon_i m_i/|x|$. It has a positive maximum or a negative minimum on the plane. At that critical point use $t_i=\varepsilon_i R_i(x)^{-1/2}$. Then $W=Sx$ and $S$ cannot vanish since $S=W=0$ forces all $u_i=0$. Thus this sign choice gives an intersection of (2).

If the signed sum vanishes, use $t_i=\varepsilon_i$ directly. Now $S=0$ and the three $Q_i$ coincide, also giving an intersection. The three sign patterns are distinct even up to projective rescaling. The resulting upper bound for (1) is
$$
                           64-18-3=43 .
$$
In particular no isolation or general position hypothesis on the real roots is required.

\newpage

## 2. At most one equilibrium with positive semidefinite Hessian

We adapt the simplex argument of Moran and Cordella [2, Sections 4, 6 and 7]. The extra constant $h^2$ preserves the quadratic denominator needed along a chord. We give the details for the Newtonian exponent.

For positive barycentric coordinates $\lambda_i$ with sum one put
$$
 \begin{aligned}
   p_\lambda &=\sum_i\lambda_i a_i,\qquad
   J(\lambda)=h^2+\sum_i\lambda_i |a_i|^2-|p_\lambda|^2,\\
   H(\lambda)&=\left(\sum_i m_i^{2/3}\lambda_i^{1/3}\right)^3,
   \qquad f=H/J,\qquad
   \Lambda_i(x)=\frac{m_i R_i(x)^{-3/2}}{\sum_j m_j R_j(x)^{-3/2}} .
 \end{aligned}
$$
Since $\sum_i\lambda_i R_i(x)=J(\lambda)+|x-p_\lambda|^2$, Hölder's inequality gives
$$
 \frac{H(\lambda)}{\sum_i\lambda_iR_i(x)}
              \le U(x)^2,\qquad
 \frac{H(\lambda)}{\sum_i\lambda_iR_i(x)}\le f(\lambda).
$$
The first follows by factoring the summands inside the cube as $(m_i/\sqrt{R_i})^{2/3}(\lambda_i R_i)^{1/3}$. It is an equality for $\lambda=\Lambda(x)$. Thus
$$
                   f(\Lambda(x))\ge U(x)^2
$$
with equality at each equilibrium since then $x=p_{\Lambda(x)}$.

At an equilibrium the planar differential of $\Lambda$ is invertible onto the tangent space of the simplex. A vector $v$ in its kernel would have all $(x-a_i)\cdot v/R_i(x)$ equal, by differentiation of ratios. The common value vanishes after multiplying by $\Lambda_i R_i$ and summing, so $v=0$. The touching inequality therefore maps an equilibrium with positive semidefinite Hessian to a critical point of $f$ with positive semidefinite Hessian. Indeed the difference has a local minimum zero, the gradient of $U^2$ vanishes and the Hessian of $U^2$ is positive semidefinite there.

\newpage

### Curvature along a chord

On a nonconstant affine segment $\lambda(t)$ inside the simplex, $H''<0$ and $H^{(4)}<0$. This is the case of order $1/3$ in [2, Lemma 6.1]. Here is a direct moment check.

At each $t$ let the variable $Y$ take the values $\lambda_i'/\lambda_i$ with probabilities proportional to $m_i^{2/3}\lambda_i^{1/3}$. Write $a=\mathbb E Y$, $v=\operatorname{Var}(Y)$ and $\mu_j=\mathbb E(Y-a)^j$. Then $v>0$ since the coordinates have constant sum and nonzero velocity. The exact identity for small $s$,
$$
              H(t+s)/H(t)=\big(\mathbb E(1+sY)^{1/3}\big)^3 ,
$$
gives by expansion
$$
       H''/H=-2v/3,\qquad
       -\frac{27 H^{(4)}}{8 H}
               = 10\mu_4+30a\mu_3+27a^2v-3v^2.
$$
Minimizing in $a$ and using $\mu_3^2\le v(\mu_4-v^2)$ by Cauchy–Schwarz gives a lower bound $(5\mu_4+16v^2)/3>0$.

Suppose two critical points of $f$ have positive semidefinite Hessian. On the chord between them $J''$ is a negative constant. Let $A$ be the larger endpoint value of $f$. At either endpoint $f'=0$ and $f''\ge0$, so $H''\ge fJ''\ge A J''$. Strict concavity of $H''$ now makes $H-AJ$ strictly convex between the endpoints. At the endpoint attaining $A$ it has value and derivative zero. Its other endpoint value would have to be positive, a contradiction. This is the quadratic comparison of [2, Lemma 6.2]. Since $p_{\Lambda(x)}=x$ at equilibrium, the corresponding points in the simplex are distinct, proving the claim.

\newpage

## 3. A range with at most seven equilibria

Assume $h/d\le \sqrt{m_*/M}/6$. The Hessian of a single summand of $U$ is
$$
    m_i R_i^{-3/2}\left(-I+
                  3\frac{(x-a_i)(x-a_i)^T}{R_i}\right).
$$
Its planar trace is $m_i(|x-a_i|^2-2h^2)R_i^{-5/2}$. Outside the three closed disks of radius $\sqrt2 h$ around the centers the trace of the sum is strictly positive.

Inside the $i$th disk, put $r=|x-a_i|$. At a critical point the field from the other sources must balance the field from $i$. Hence
$$
    \frac{m_i r}{3^{3/2}h^3}
           \le\frac{M}{(d-\sqrt2h)^2},\qquad
    \frac rh\le \frac{3^{3/2}}{36(1-\sqrt2/6)^2}<\frac13 .
$$
On the smaller disk $r\le h/3$ the largest eigenvalue of the $i$th Hessian is at most
$$
            -\frac{m_i}{h^3}\frac{7/9}{(10/9)^{5/2}}
                 <-\frac{m_i}{2h^3}.
$$
The other two Hessians together have norm at most $2M/(d-h/3)^3<m_i/(2h^3)$. Thus $U$ is strictly concave there. Its outward radial derivative is strictly negative on the boundary, since the same field comparison as above is strict in favor of source $i$ at $r=h/3$. There is a unique critical point in each disk, a nondegenerate maximum.

### Index count

The sum of the planar indices of $\nabla U$ is one. On a large circle the field points strictly inward, of winding number one, and all zeros are isolated by Section 1. The three maxima each contribute one. All remaining zeros have positive trace. Those with negative determinant are saddles of index $-1$. By Section 2 there is at most one other zero, with positive semidefinite Hessian.

\newpage

This last zero, if present, has index at most one even when degenerate. After rotating coordinates, $U_{xx}>0$ locally. Write the curve $U_x=0$ as $x=g(y)$ by the implicit function theorem. In local coordinates $(u,y)=(U_x,y)$, which preserve orientation, the vector field has components $(u,F(u,y))$. Replacing $F(u,y)$ by $F(0,y)$ via linear interpolation preserves isolation and the boundary degree on a small rectangle since a zero requires $u=0$. The index is the one-dimensional degree of $F(0,y)$, one of $-1,0,1$.

Thus there are at most three further negative-determinant saddles. With the three maxima and at most one exceptional zero this gives at most seven, including all degeneracies.

## 4. A sharp range for uniqueness

Suppose $h\ge D/\sqrt2$. At an equilibrium let $w_i=\Lambda_i(x)$, and for a unit planar vector $e$ put $Y_i=(a_i-x)\cdot e$. These variables have weighted mean zero and range at most $D$, so their second moment is at most $D^2/4$ by comparison with the midpoint of their range. The Hessian quadratic form divided by $\sum_i m_i R_i^{-3/2}$ is strictly below
$$
  -1+3\sum_i w_i\frac{Y_i^2}{Y_i^2+h^2}
       \le -1+3\frac{D^2}{D^2+4h^2}\le0.
$$
For strictness, the replacement of $|a_i-x|^2$ by $Y_i^2$ is strict in at least one term with $Y_i\ne0$. Otherwise all nonzero projections would come from centers on the line $x+\mathbb R e$. The projections cannot all vanish by noncollinearity. Since $\sum w_iY_i=0$, at least two centers would be on that line. The remaining one would have to lie there too by the barycenter condition. The weak inequality uses concavity. Thus every equilibrium is a nondegenerate maximum, and the index sum forces uniqueness.

\newpage

To see sharpness, take two equal masses at separation $D$ with $0<h<D/\sqrt2$. At the midpoint the Hessian of their sum has a strictly positive axial eigenvalue and a strictly negative transverse eigenvalue. A sufficiently small third positive mass at an off-line position within distance $D$ of both centers preserves this saddle by the implicit function theorem. The potential also attains a positive maximum, so uniqueness fails. The diameter is still $D$.

## 5. The equal equilateral family

Normalize the circumradius and the common mass to one. Write $a_i$ for the three unit vectors at angles $120^\circ$ from one another. For barycentric coordinates $\lambda_i$ of an equilibrium $x$,
$$
       R_i(x)=h^2+|x|^2+2-3\lambda_i=C\lambda_i^{-2/3}
$$
for one $C>0$ by (1). The function $3t+Ct^{-2/3}$ is strictly convex on $t>0$, so two barycentric coordinates must agree. Thus each noncentral equilibrium lies on one of the three medians.

On the line $x=s a_1$, $-1/2<s<1$, the axial field is
$$
          \frac{1-s}{R_1^{3/2}}-\frac{1+2s}{R_2^{3/2}},
 \qquad R_1=(1-s)^2+h^2,\quad R_2=R_1+3s .
$$
Symmetry annihilates the transverse component. The center is always a root. Use the increasing coordinate $t=((1+2s)/(1-s))^{1/3}$, so $s=(t^3-1)/(t^3+2)$. Away from $t=1$, the equality $R_2=t^2 R_1$ reduces to
$$
  h^2=B(t)=\frac{3(t^5+t^4+t^3+2t^2-t-1)}
                 {(t+1)(t^3+2)^2},\qquad t>0,\quad t\ne1 .          \tag{3}
$$

\newpage

The sign of $B'$ is the opposite of the sign of
$$
   2t^7+4t^6+6t^5+5t^4-14t^3-24t^2-16t-8 .
$$
This polynomial has exactly one positive zero $t_*$ by its single sign change and the endpoint signs, and $t_*>1$. We have $B(0)<0$, $B(1)=1/2$ and $B(t)\to0$ from above as $t\to\infty$. Write $h_*=\sqrt{B(t_*)}$. Counting each admissible $t$ on each of the three medians gives
$$
\begin{array}{c|ccccc}
h^2 &(0,1/2)&1/2&(1/2,h_*^2)&h_*^2&(h_*^2,\infty)\\ \hline
\text{points} &7&4&7&4&1
\end{array}
$$
At $h^2=1/2$, $t=1$ gives just the center, which must not be counted on each median.

At the center the planar Hessian is scalar, of sign $1/2-h^2$ by summing the three Hessians. At a noncentral root the axial Hessian eigenvalue has sign $(t^2-1) B'(t)$, since the axial field is a smooth positive factor times $R_2-t^2R_1=(t^2-1)(B(t)-h^2)$. The transverse eigenvalue has sign
$$
       \operatorname{sign}\left(\frac{9}{2R_2}-(t^3+2)\right)
                   =\operatorname{sign}(1-t).
$$
For the equality use $R_2=3s t^2/(t^2-1)$ and
$3(t+1)-2t^2(t^2+t+1)=(1-t)(2t^3+4t^2+6t+3)$.
Hence the increasing branch of (3) consists of saddles and the decreasing branch of maxima. In particular, for $1/2<h^2<h_*^2$ there are four planar maxima and three saddles.

![](branches.png){width=100%}

\newpage

## 6. An exact test for rational data

Inputs are the squared side lengths $(a,b,c)$ opposite centers $(1,2,3)$, the three masses and $h^2$, all positive rationals satisfying $4ab>(a+b-c)^2$. Set $t_3=1$, $x=t_1$, $y=t_2$. Section 1 proves this chart misses no solutions of (2). For example
$$
  Q_1=c u_2^2+b u_3^2+(b+c-a)u_2u_3+h^2 S^2.
$$
Use the cyclic analogues for $Q_2,Q_3$. Put $f=x^2 Q_1-Q_3$, $g=y^2 Q_2-Q_3$.

### Projection and recovery

In increasing powers $1,y,\ldots,y^{13}$ form the square matrix whose 14 rows are the coefficients of
$$
      g, yg,\ldots,y^5g,\quad f,yf,\ldots,y^7 f.
$$
Let $R(x)$ be its determinant. At fixed $x$ this determinant vanishes exactly when the two polynomials have a common complex root. Indeed $g$ has degree eight with nonzero constant leading coefficient $h^2 m_2^2$, and $f$ has degree at most six. Dependence means a relation $Ag+Bf=0$ with $\deg A<6,\deg B<8$. If coprime, $g$ would divide $B$, impossible for a nonzero relation. A common factor gives a relation by cancelling it, also allowing the case $f=0$.

Drop the last row. Denote by $L$ the minor keeping the columns of powers $1,2,\ldots,13$, and by $K$ the minor keeping powers $0,2,\ldots,13$. For a common root, the linear dependence of the columns with coefficients $1,y,\ldots,y^{13}$ implies
$$
                             K+yL=0.
$$
Consequently any positive real root of $R$ with $KL\ne0$ determines just one $y$, real and positive exactly when $-KL>0$. Distinct positive roots are counted once each.

\newpage

### Exact signs and scope

Write $P$ for the squarefree part of $R$, $B_0=\gcd(P,KL)$ and $P_0=P/B_0$. No root lies at $x=0$. Count the positive roots of $B_0$ separately as unresolved. For $P_0$ let $n$ be the number of positive roots and $s$ the sum of signs of $-KL$ at those roots. Then $(n+s)/2$ is the number of recovered equilibria. It is exact if no positive abscissa is unresolved, and otherwise a lower bound. Symmetry can cause two different equilibria to project to the same abscissa.

For any tested squarefree polynomial $A$ and sign polynomial $B$ coprime to $A$, start with $A$ and the remainder of $A'B$ modulo $A$. Continue with negative remainders until the last nonzero term, using only positive rescalings. The sign variations at zero minus those at positive infinity give the sum of signs of $B$ over positive roots of $A$. Indeed crossings of intermediate zeros do not affect the variation since neighboring terms have opposite signs. At a zero $\xi$ of $A$, the second term has sign of $A'(\xi)B(\xi)$, so the drop is the sign of $B(\xi)$. Take $B=1$ for ordinary counting. A constant $A$ gives zero. The checker uses sign-corrected integer pseudo-remainders.

For the unequal example on page 2, the degrees of $R,P,B_0$ are $64,52,6$. The last has no positive roots. We get $n=12$ and $s=2$, giving exactly seven distinct equilibria. For the same sides and masses with $h^2=21$, the count is five. The optional independent script checks the sample by isolating the positive roots and testing the polynomial signs on rational intervals.

A count or certified lower bound of at least eight would settle the question negatively. A proof of seven cannot be inferred from a finite set of inputs.

\newpage

## 7. Context and remaining range

Sections 3–4 leave a range of intermediate core radii. At such radii the planar trace need not have fixed sign away from three small regions dominated by individual sources. Section 5 shows that the number of local maxima can already exceed the number of sources. While Section 2 controls one possible type of equilibrium at every radius, it does not bound all the maxima or degenerate points.

### Sources

1. J. Tabatabaei, S. Baghram and B. Mashhoon, [McVittie–Plummer spacetime](https://arxiv.org/abs/2406.10990v3), equation (1) for the Newtonian Plummer potential. We use only that Newtonian model.
2. S. Moran and F. Cordella, [A sharp four-equilibrium bound for three positive Riesz charges and uniqueness of the minimum on a simplex](https://arxiv.org/abs/2612.22234v1), particularly Theorem 1.3, Lemmas 6.1–6.2 and Section 7. Section 2 of this note extends their argument by adding the squared core radius to the quadratic. The moment calculation there specializes the needed fourth derivative to order $1/3$.
3. H. Edelsbrunner, C. Fillmore and G. Oliveira, [Counting equilibria of the electrostatic potential](https://arxiv.org/abs/2501.05315v2), Sections 2 and 5.3. Their Bézout argument and general question on slices motivate the algebraic bound and the parallel-plane interpretation.
4. G. Oliveira, [Critical points of point charge potentials along lines](https://arxiv.org/abs/2609.00336v1), for the sharp bound on a line.
5. X. Duan, [Counterexamples to GNS Conjecture 1.8](https://arxiv.org/abs/2609.09637v1), for restrictions and the limitations of an effective Voronoi cell count.
6. P. Arathoon, G. Ball and M. D. Kvalheim, [The Maxwell conjecture is false](https://arxiv.org/abs/2607.27197v1), for a configuration of five point charges in space.

We found no resolution of the sharp count for three common-radius Plummer spheres in the sources checked. The results here concern equilibria in a prescribed field. They do not make the three sources a self-consistent dynamical equilibrium.
