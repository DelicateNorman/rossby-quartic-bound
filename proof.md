# Exact Rossby resonances on fixed ratio curves

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

18 December 2026. Equal contributions as problem proposers. Partial results for review.

**Problem from the literature.** On a square torus with infinite Rossby deformation radius, write a wavevector as a Gaussian integer $w=a+ib$. Suppress the common frequency factor $-\beta$. A decomposition $w=z+(w-z)$, $z=x+iy$, is a fully nonzonal resonance if
$$
 ax(a-x)\ne0,\qquad
 \frac{a}{a^2+b^2}=\frac{x}{x^2+y^2}+
               \frac{a-x}{(a-x)^2+(b-y)^2}.                          \tag{1}
$$
For positive $a,b$, must $a\le C b^4$ for some absolute constant $C$? Wu and Peng [1,2] leave this open after disproving the coefficient conjectured by Kopp [3]. The single old exception can be absorbed by increasing $C$. No bound on the other modes is imposed. One may take absolute values on the output coordinates, since conjugation and negating a triad preserve resonance. Scaling a primitive triad by $k>0$ multiplies the ratio $|a|/|b|^4$ by $k^{-3}$.

![Coordinates are defined in section 1. Near the marked points the factor that makes the meridional wavenumber small has different orders of vanishing.](contact.png){width=95%}

We obtain the proposed bound on each fixed line and conic of input/output ratios. Except for two lines and one ellipse, a cubic bound suffices. The constants are not uniform over the curves, and the original question is unresolved.

\newpage

## 1. The theorem and the shape of a triad

Normalize relative to the chosen output:
$$
 \frac zw=\frac{1+X-iY}{2}.
$$
Thus $X,Y$ are rational and encode the relative angle and length ratio of the two modes, not the physical position of a crest. Exchanging inputs sends $(X,Y)$ to $(-X,-Y)$. The sign of $Y$ agrees with Kopp's convention for the cross product in (1.23).

**Theorem.** Fix an irreducible line or conic $D$ over $\mathbb Q$ in the $(X,Y)$ plane. For all integer triads (1) with $(X,Y)\in D$ and $b\ne0$,
$$
 |a|\ll_D |b|^3
$$
except that on $X=1$, $X=-1$ and $2X^2+Y^2=3$ one must allow power four. On these three curves $|a|\le\sqrt{3}\,|b|^4$, and power four is necessary on each. On the circle $(4X-3)^2+16Y^2=65$, power three is necessary. In particular the quartic question has an affirmative answer on any **fixed finite union** of rational lines and conics, including reducible cases.

The use of Roth's theorem makes some constants ineffective. Even a sequence of triads with arbitrarily large $|a|/|b|^4$ could consist of just one point on each of many varying lines. The theorem rules out a fixed finite union as the source of such a sequence.

**Map to the resonant surface.** Use Kopp's homogeneous parameters $s,t,u$ with $u/s=(1+X)/2$, $t/s=Y/2$. Write
$$
 L=s-2u,\quad J=u(s-u),\quad F=t^2+u^2,\quad H=F-2su,\qquad
 Q=(t^2-J)^2-s^2J .
$$
Then $Q=FH-s^2uL$ as in [1]. The four homogeneous coordinates [3, (1.22)] are
$$
 A=s^3tL,\qquad B=sQ,\qquad R=tFH,\qquad I=F(uH-s^2L).              \tag{2}
$$
They satisfy $sR=uA+tB$, $sI=uB-tA$. We justify that there are no missing real triads relevant to the estimate. For $\zeta=z/w$, (1) says that the real part of
$$
 \frac{1}{w}\left(\frac{1}{\zeta(1-\zeta)}-1\right)
$$
vanishes. Here $\zeta\ne0,1$; the parenthesis is nonzero since $\zeta^2-\zeta+1=0$ has no root in $\mathbb Q(i)$. This fixes the direction of $w$ uniquely up to real scaling. Multiplying the parenthesis by the squared modulus of its denominator shows that its imaginary part and negative real part are proportional to $(A,B)$ (the common factor is immaterial). The real constraint therefore gives $[a:b:x:y]=[A:B:R:I]$. Conversely the same calculation gives resonance for (2) wherever the three real components are nonzero.

In homogeneous coordinates $[X:Y:Z]$ take $s=2Z$, $t=Y$, $u=X+Z$. The equation $Q=0$ becomes
$$
 (X^2+Y^2-Z^2)^2+4Z^2(X^2-Z^2)=0 .                               \tag{3}
$$
This is the horizontal-output locus before cancellation, not a set of admissible horizontal rational resonances.

## 2. Heights after cancellation

We may omit components carrying no admissible points, and may assume the conic smooth with a rational point. A singular conic over $\mathbb Q$ splits over the algebraic closure, and two nonrational conjugate lines can have a rational point only at their intersection. Finitely many ratio points give only finitely many primitive triads up to sign by section 1.

Parametrize the projective closure by $\mathbb P^1$ over $\mathbb Q$, by linear forms for a line and base-point-free quadratics for a smooth conic (project from a rational point). These are isomorphisms onto the curves. Write $e=1,2$ for their degrees. Restrict (2) to this parameter line, cancel all common homogeneous factors including those at infinity, then clear scalar denominators. Call the resulting integral forms $A_0,B_0,R_0,I_0$, of degree $d$. We need only curves where $A_0 B_0$ is not identically zero.

There is a curve-dependent upper bound for the numerical gcd of the four reduced forms evaluated at relatively prime integers $(m,k)$. On each affine chart their dehomogenizations generate the unit ideal over $\mathbb Q$ since there is no remaining common zero, even over $\mathbb C$. Clearing coefficients and homogenizing gives multiples of powers of $m$ and of $k$ in the integral ideal. Coprimality proves the bound. Thus for $H_0=\max(|m|,|k|)$ the maximum absolute coordinate of the primitive resonant quadruple is comparable to $H_0^d$, by compactness on the real unit square boundary. This is why a large gcd in an isolated numerical example need not persist on a fixed curve.

A divergent ratio $|a/b|$ requires a real zero of $B_0$. At $Z=0$ the value $Q=(X^2+Y^2)^2$ is nonzero over the reals and $A/B=s^2tL/Q$ stays bounded. At a finite point the identities after (2) show that common cancellation is exactly the minimum of the orders of $A,B$. In particular a remaining zero of $B_0$ there has $A_0\ne0$.

For a real zero of multiplicity $m_0$ above a finite ratio point, let $r_0$ denote the algebraic degree of its parameter. It equals the degree of the point by the rational inverse. Near that zero
$$
 |a|\asymp_D H_0^d,\qquad |b|\gg_D H_0^{d-\sigma m_0}               \tag{4}
$$
for primitive triads, with $\sigma=1$ for $r_0=1$, $\sigma=2$ for $r_0=2$, and any $\sigma>2$ for $r_0\ge3$ (constants then also depend on $\sigma$). Indeed use a local rational chart with denominator comparable to $H_0$. Distance to the root is bounded below by a constant times $H_0^{-\sigma}$, by integer separation, the quadratic minimal polynomial, or Roth [6] respectively. The zeros themselves are excluded. Multiplying by $H_0^d$ and applying the gcd bound gives (4). Away from neighborhoods of those finitely many points and the harmless real points at infinity, $|a/b|$ is bounded. A bound with exponent at least one for primitive triads passes to all integer multiples.

## 3. The available multiplicities

**Rational zeros.** On the real affine locus (3), put
$$
 H_c=(X^2+Y^2-1)/2,\qquad X^2+H_c^2=1,\qquad Y^2=H_c(H_c+2).       \tag{5}
$$
Thus $0\le H_c\le1$. The only rational points are $(\pm1,0)$. Otherwise $|X|<1$, $Y\ne0$, $X\ne0$ (at $X=0$ one needs $Y^2=3$); taking $w=1$, $z=(1+X-iY)/2$ gives a fully nonzonal rational resonance with horizontal output. Clearing denominators contradicts Kishimoto–Yoneda [5, Theorem 3]. That theorem does not exclude integer triads with a zero zonal component; their exclusion in (1) matters.

At either endpoint the tangent is vertical and $X=\pm(1-Y^4/8+O(Y^6))$. A smooth conic tangent there has exactly second order contact with this vertical line, by Bézout, and hence with (3). A nontangent curve has contact one. Locally $A$ is a unit times $Y$, so cancellation leaves multiplicity at most one, except for the two tangent lines themselves. Those lines are treated in section 5.

**Ordinary degree budget.** If $D$ is a line, or a conic not through the circular points $[1:\pm i:0]$, the part of $B_0$ over $Z=0$ has total degree $e$: at $s=0$, $R=t(t^2+u^2)^2$ and $I=u(t^2+u^2)^2$, so no cancellation occurs there. Thus
$$
                  m_0 r_0\le d-e,\qquad d\le5e .                     \tag{6}
$$
All conjugate roots occur with the same multiplicity, and $Z=0$ itself is rationally defined.

A conic through a circular point passes through both, thus is a circle with rational center and rational squared radius. In the $(u/s,t/s)$ plane, its equation has the form $F=s(\lambda u+\mu t+\nu s)$ with rational coefficients. Each circular point is a simple zero of $s$. At either one $F,H$ vanish to order one each, unless $(\lambda,\mu)$ is $(0,0)$ or $(2,0)$. In the ordinary case (2) cancels exactly order two there since $tFH$ has that order while $A,B$ have order at least three. Hence (6) still holds, now with $e=2,d\le6$.

**Circles centered at an endpoint.** By input exchange it suffices to take $F=c s^2$ with positive rational $c$. At infinity $H$ has order one and $A$ has order three. All four forms vanish to at least order three there, so the remaining degree before finite cancellations is four. In the affine chart $s=1$,
$$
 Q=2u^2-(2c+1)u+c^2 .
$$
If $c=1$, then $R=A$ identically and there is no fully nonzonal triad. Otherwise there is no finite cancellation: $L=0$ would require $c(c-1)=0$, and $t=0$ gives $u=\pm\sqrt c$ with $Q=u(u-1)(u^2-u+1)$, never zero here. The quadratic discriminant $1+4c-4c^2$ is nonzero for rational $c>0$. Projection to $u$ is unramified at its roots since $t\ne0$. All remaining real zeros are simple and $d=4$, so (4) gives a cubic bound even for degree greater than two, taking $2<\sigma<8/3$.

**What can violate the cubic estimate?** In (6), rational roots of multiplicity at most one cause no difficulty since then $d\ge2$. For a line, $r_0\ge2$ allows the borderline pair $(d,m_0)=(5,2)$; a double irrational root would have a distinct real quadratic conjugate, also double. This is impossible: the oval (5) has strictly concave upper graph and strictly convex lower graph on $(-1,1)$, since the upper graph is
$$
 Y=\sqrt{1-X^2+2\sqrt{1-X^2}}.
$$
It bounds a strictly convex body, so a tangent cannot touch twice. The endpoints also have unique vertical supporting lines.

For clarity the arithmetic of (4) is as follows. We want $\sigma m_0\le2d/3$. For $r_0\ge3$, (6) permits a sufficiently small positive increment above 2. For a quadratic root we need $3m_0\le d$. For a line the preceding argument gives $m_0=1$ and $d\ge3$. For a conic we have $2m_0\le d-2$, $d\le10$. The only failures are
$$
                  (d,m_0)=(10,4)\quad\text{or}\quad (8,3).            \tag{7}
$$
Both require a noncircular conic and a real conjugate pair. The second would still give a quartic estimate, but we classify it too.

## 4. Contact rigidity at a real conjugate pair

We give the details to rule out unaccounted contacts, especially the first case of (7), which could otherwise allow fifth-power growth.

**Reflection lemma.** A real quadratic point of (5) not rational has conjugate obtained by changing the sign of $X$ alone or of $Y$ alone. Indeed $H_c>0$. Write $r=Y/H_c$, so $H_c=2/(r^2-1)$. If $r$ is rational, $Y,H_c$ are rational and only $X$ can change. Otherwise write
$$
 (X+1)/H_c=\lambda r+\mu,\qquad \lambda,\mu\in\mathbb Q.
$$
The equation $X^2+H_c^2=1$ gives
$$
 (\lambda r+\mu)(r^2-1)-(\lambda r+\mu)^2-1=0 .
$$
If $\lambda\ne0$, this cubic has a third, rational root $r_1$ after the quadratic minimal factor is removed. Neither $1$ nor $-1$ is a root. The same formulas recover a rational point of (5) with $H_c\ne0$, contradicting section 3. Thus $\lambda=0$, whence $H_c=2\mu/(1+\mu^2)$ and $X$ are rational. This proves the lemma.

**Symmetry of the conic.** In either case of (7) there is contact of order at least three with (3) at both points, before cancellations. The reflected conic has the same property. The oval is smooth there by (5), so the two conics have mutual intersection multiplicity at least three at each point (use a local graph over their tangent). By Bézout they coincide. A defining quadratic must be even in the reflected variable: an odd polynomial of degree at most two would be reducible or linear.

**Reflection in $Y$.** The conic has $Y^2$ equal to a quadratic polynomial of $X$, hence $H_c$ on the conic is a polynomial of degree at most two in $X$. The coefficient of $Y^2$ cannot be zero for a smooth irreducible conic. At the contact write $p=X$, $q=H_c=\sqrt{1-p^2}>0$, both rational. The projection to $X$ is a local coordinate on the conic and the oval as $Y\ne0$. Contact forces that polynomial to be exactly
$$
 F(x)=q-\frac p q(x-p)-\frac{(x-p)^2}{2q^3}.
$$
In fact
$$
 4q^6(F(x)^2+x^2-1)=(x-p)^3(x-p+4p q^2).                           \tag{8}
$$
Contact four forces $p=0$, giving $2X^2+Y^2=3$. The two points have $X=0$, $Y=\pm\sqrt3$, so $A$ also vanishes at them (simply). The remaining multiplicity is three, not four.

If $p\ne0$, (7) would require two cancellations away from this pair since $d=8$. At a finite cancellation $XY=0$, and on (3) the only possible **rational** $X$ then are $0,\pm1$ (for $Y=0$ the other values are $\pm i\sqrt3$). But the remaining projection $p-4p q^2=4p^3-3p$ is rational and never in that list: zero requires $p=0$ or $p^2=3/4$, and $\pm1$ requires $p=\pm1$ or $\pm1/2$, incompatible with positive rational $q$. There is no cancellation at infinity on this noncircle.

**Reflection in $X$.** Here $Y$ is rational and $X$ is irrational. Write $p=Y$, $q=1+H_c=\sqrt{1+p^2}$, both rational. Now $1+H_c$ on the conic is a quadratic polynomial of $Y$ and contact forces
$$
 F(y)=q+\frac p q(y-p)+\frac{(y-p)^2}{2q^3},\qquad
 4q^6(F(y)^2-y^2-1)=(y-p)^3(y-p+4p q^2).
$$
Fourth contact would require $p=0$, impossible since $Y=0$ gives rational real endpoints. For third contact the remaining rational projection $-3p-4p^3$ is nonzero, whereas the only rational $Y$ at affine base points is zero: $X=0$ gives $Y=\pm\sqrt3,\pm i$. Again there cannot be two cancellations. This proves the cubic estimate off the three stated curves.

## 5. The three exceptional curves

On $X=-1$ we have $u=0$. After removing a common factor the four coordinates in (2) are
$$
                 (s^4,st^3,t^4,-s^3t),\qquad \gcd(s,t)=1.
$$
They are primitive by the two fourth powers. The ratio $|a|/|b|^4=1/|t|^{12}$ is at most one. Fixing $t=1$ and growing $s>1$ attains power four. Input exchange treats $X=1$. These are the classical pure-cube examples [3,5].

On $2X^2+Y^2=3$, start with coprime $s,t,u$, $s>0$. The equation
$$
             2(2u-s)^2+4t^2=3s^2
$$
forces $s$ even. Put $s=2n$, $u=n-h$, so $t^2=3n^2-2h^2$. We have $\gcd(n,h)=1$ since a prime dividing both divides $t$ as well. Reduction modulo four forces $n,h,t$ all odd; also $3\nmid h$, since otherwise $t^2\equiv3\bmod9$. With $G=4n^2-2nh-h^2$, (2) divided by the common factor $h\ne0$ becomes
$$
 (16n^3t,\ 2nh^3,\ t(2n-h)G,\ -G(6n^2+3nh-h^2)).                    \tag{9}
$$
Indeed $F=G$, $H=h(2n-h)$, $Q=h^4$. The third coordinate is odd. No odd prime dividing $n$ divides the fourth, whose value is $-h^4$ modulo $n$. For a prime dividing $h$ the fourth is $-24n^4$ modulo that prime, again nonzero for any possible odd prime. Thus (9) is primitive. This gives the exact ratio
$$
              \frac{|a|}{|b|^4}=\frac{|t|}{n|h|^{12}}<\sqrt3 .
$$
Wu and Peng [2, Theorem 3] exhibit the case $h=1$, $t^2-3n^2=-2$ with $(n,t)$ starting at $(1,1)$ and iterating $(2n+t,3n+2t)$. It gives unbounded $b$ and the ratio tends to $\sqrt3$. We used the entire ellipse rather than just this orbit.

In particular on any fixed finite union under consideration there are only finitely many primitive outputs violating the original coefficient $\sqrt3$: off the exceptional curves, $|a|/|b|^4\le C_D/|b|$; on them there are no such violations. The same finiteness holds with scaling allowed.

## 6. Sharpness of the cubic estimate elsewhere

Consider the circle
$$
                   (4X-3)^2+16Y^2=65 .
$$
It has rational points. Write $D_0=m^2+k^2$ and use the degree-two parametrization
$$
 [X:Y:Z]=[3D_0+m^2-k^2-16mk:\ 8(m^2-k^2)+2mk:\ 4D_0].
$$
This is the unit-circle parametrization followed by a similarity. After common cancellation in (2), the degree is six and the second coordinate, up to a nonzero fixed rational factor, is
$$
             D_0(11k^2-40km+16m^2)^2 .                               \tag{10}
$$
For instance $H_c=3X/4+5/4$ on the affine circle. Substitution gives $H_c^2+X^2-1=(5X+3)^2/16$. The two zeros have $X=-3/5$, $Y=\pm2\sqrt{14}/5$ so no finite cancellation occurs. The two circular points account for four degrees as in section 3. This also proves (10) directly.

For positive integers $j$ set $P+Q_1\sqrt{14}=(15+4\sqrt{14})^j$ and $m=P+5Q_1$, $k=4Q_1$. The norm is one, $P$ odd and $Q_1$ even, so $m,k$ are coprime. Then
$$
 11k^2-40km+16m^2=(4m-5k)^2-14k^2=16 .
$$
As $j$ grows the parameter approaches a double zero in (10); $A_0$ is nonzero there, and the other two real wave numbers are nonzero near it since $(1+X)/2$ tends to $1/5$ and $b/a\to0$. By the bounded numerical gcd, $|a|\asymp H_0^6$ and $|b|\asymp H_0^2$. Thus this fixed circle attains cubic growth, completing the theorem.

## 7. The remaining question and a check for potential counterexamples

Any sequence with unbounded $|a|/|b|^4$ must escape every fixed finite union of lines and conics along a subsequence with the ratio tending to infinity. The converse is not established. In particular there is no control here on curves of higher degree or on sequences for which the coefficients of the fitting curve grow with the wave numbers. The numerical gcd bound and Diophantine approximation constants in section 2 also depend on the chosen parametrization.

One practical test for a negative answer is implemented in **orbit.py**. Start at positive integers $P,Q_1$ on $P^2-DQ_1^2=K$ with $D>1$ nonsquare. Multiply repeatedly by a specified positive integral unit $U+V\sqrt D>1$ of norm one with $V>0$. Supply the four coordinates as integral polynomials in $P,Q_1$. Reduce modulo the norm equation; check the cleared frequency identity and that $a,b,x,a-x$ are nonzero in this quotient. For a reduced component $f(P)+Q_1 g(P)$ its growth order in $P$ is
$$
 \max(\deg f,1+\deg g),\qquad \deg 0=-\infty .
$$
The leading term cannot cancel: $Q_1/P\to1/\sqrt D$ is irrational while the coefficients are rational. Thus a nonzero component is eventually nonzero with a decidable sign. Positive output components and orders $d_a>4d_b$ suffice to disprove the uniform bound. This check requires neither a primitive input nor primitivity at later steps. At $d_a=4d_b>0$ such a family instead excludes all smaller exponents. The supplied [2] example verifies this last possibility. No orbit establishing unboundedness has been found.

**Cross-checks.** The accompanying scripts **algebra.py** and **integer.py** independently use symbolic homogeneous coordinates and exact rational frequency addition, respectively. The latter also checks the Gaussian circle identity of [2] for all five counterexamples in [1] and for 32 points each of the cubic and quartic families. The point $(334508643,34)$ in [1] gives $a/b^4=19676979/78608>250$. This is an obstruction to a proposed small constant, not to the existence of any constant.

## References

1. P. Wu and Q. Peng, [Counterexamples to Kopp's quartic bound for resonant Rossby waves](https://doi.org/10.5281/zenodo.24591008), v1.0.1, manuscript dated 28 November 2026, Theorem 1, p. 1 last paragraph and p. 2 table. The record description explicitly leaves the existence of a larger universal coefficient open.
2. P. Wu and Q. Peng, [Circle enumeration and a sharpness family for resonant Rossby wave triads](https://doi.org/10.5281/zenodo.24613761), v1.1.0, 28 November 2026, Theorems 1 and 3 and the paragraph after Theorem 3.
3. G. S. Kopp, [The arithmetic geometry of resonant Rossby wave triads](https://doi.org/10.1137/16M1077593), SIAM J. Appl. Algebra Geom. 1 (2017), 352–373; [preprint](https://arxiv.org/pdf/1605.04637v3), (1.15)–(1.23) and section 1.7. Its conjectures 1.5 and 1.6 correspond to the conjectures numbered 5 and 6 in [1,4].
4. P. Wu and Q. Peng, [Primitive resonant Rossby wavevectors on every vertical line](https://doi.org/10.5281/zenodo.24590353), v1.0.0, November 2026, Theorem 1. This fixes the zonal, not the meridional, coordinate.
5. N. Kishimoto and T. Yoneda, [A number theoretical observation of a resonant interaction of Rossby waves](https://doi.org/10.2996/kmj/1490083220), Kodai Math. J. 40 (2017), 16–20; [preprint](https://arxiv.org/pdf/1409.1031v1), Theorem 3.
6. K. F. Roth, [Rational approximations to algebraic numbers](https://doi.org/10.1112/S0025579300000644), Mathematika 2 (1955), 1–20. Used only for the degree-at-least-three case of (4).
