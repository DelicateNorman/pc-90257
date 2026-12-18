# Which complex locks survive quaternionic perturbations?

**PC-90257: Xinglang Zhang and Zhiqing Cui**

## 1. A branch theorem for every population

We use the quaternionic Kuramoto equations in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514), after removal of the mean frequency and with coupling coefficient one. A collinear non-real state has imaginary positions $s_i u$, $u$ a fixed unit vector and the $s_i$ not all equal. Let $z_i=w_i+\mathrm i s_i$. Its invariant complex plane has interaction $\sin(z_j-z_i)$.

**Theorem.** For any $N$, at a collinear non-real equilibrium with strict linear attraction in the complex plane modulo translation, strict attraction in the full quaternionic quotient is equivalent to
$$
 \operatorname{Re}\sum_{j=1}^N\cos(z_j-z_i)>0
 \qquad\text{for every } i .
 \tag{1}
$$
The sum includes $j=i$. In a canonical frame the surviving branch has every $w_i$ in $(-\pi/2,\pi/2)$. On that branch the two transverse blocks are automatically positive in the negative-Jacobian convention, after removal of exactly the symmetry directions. We give a rational-inequality formulation of the remaining existence test with auxiliary real variables. In particular no logarithm or transverse eigenvalue computation is needed to decide stability on this branch.

This is a partial result for the minimum problem. Our earlier [proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/19becc013aa67d973a20ff710e4da7d4505dde44/locks) gives the range four through seven, excludes noncollinear positions for four sites and settles at most three distinct states. Here the number of distinct states in a line is unrestricted.

### Linearization

Use the Laplacian convention $L_{ij}=-b_{ij}$ off the diagonal and zero row sums. The negative Jacobian splits into the realification of the complex Laplacian with weights $\cos(z_j-z_i)$, and two identical real symmetric Laplacians $B$ with weights
$$
 b_{ij}=\cos(w_j-w_i)\frac{\sinh(s_j-s_i)}{s_j-s_i},
$$
using the continuous limit.
Indeed along the plane this is ordinary complex differentiation; orthogonal displacement has zero first radial effect away from coincidence, and at coincidence the vector map has derivative the identity. Imaginary stationarity says $Bs=0$. Besides complex translation, in each transverse direction the symmetry vectors are $\mathbf1,s$ (translation and rotation of the line). Thus there are six real symmetry directions. It remains precisely to test $B\succeq0$ with kernel $\operatorname{span}(\mathbf1,s)$. See also [2, geometry.md].

## 2. Normalization and exceptional configurations

Put $c_i=(\cos w_i,\sin w_i)$ and
$$
 P=\sum e^{s_i}c_i,\qquad Q=\sum e^{-s_i}c_i.
$$
Plane attraction implies
$$
 P\cdot Q>N,\qquad
 e^{-s_i}c_i\cdot P=e^{s_i}c_i\cdot Q.
 \tag{2}
$$
The first follows by taking the real part of the complex Laplacian trace, $P\cdot Q-N$; the second is imaginary stationarity. The two equal quantities are the left side of (1). Translate heights so $|P|=|Q|$ and rotate the phases so the bisector is the positive horizontal axis. By reflecting the height axis if needed, $P,Q$ now have angles $\phi,-\phi$ with $0\le\phi<\pi/4$.

Antipodal phases at equal heights cannot occur under transverse nonnegativity: their two diagonal entries in $B$ add to $-2$ because the interactions with all other sites cancel.

### The parallel case

If $\phi=0$, every site at nonzero height has $\cos w_i=0$ by (2); in particular (1) fails. We show $B$ cannot be positive semidefinite either. Group by height $t_j$, and write $a_j$ for the sum of the phase sines at this height. At least one nonzero height has $a_j\ne0$ since antipodal coincidences are excluded.
On vectors constant by height the energy uses weights $a_i a_j\sinh(t_i-t_j)/(t_i-t_j)$ since one of each pair of heights is nonzero. Omit zero $a_i$ and order the rest by increasing $t_i$. The exponential sum
$$
 R(x)=\sum a_i e^{t_i x}
$$
vanishes at both $-1,1$. Nonnegativity of each grouped diagonal requires
$$
 a_i\int_{-1}^1 R(x)e^{-t_i x}\,dx\ge 2a_i^2 .
$$
If the coefficient list has $v$ sign changes, the transform on the left without the $a_i$ must have at least $v$ distinct real zeros as a function of $t_i$ by continuity.

But $R$ has at most $v$ real zeros counting multiplicity. For completeness divide by the smallest exponential and differentiate. The remaining coefficients have the signs of the tail. Rolle gives the induction if the first signs differ. If they agree, before the first zero the derivative must also vanish, since at $-\infty$ the function tends to the first coefficient and its derivative initially has that same sign. This proves the bound, with the one-term case immediate.

Consequently $R$ has at most $v-2$ sign changes in the open interval. If there are $k$ such changes, choose $k+1$ distinct zeros $\lambda_j$ of the transform. A nonzero real linear combination of $e^{-\lambda_j x}$ vanishing at the $k$ changes exists by dimension; it has no other zeros and all are simple by the just-proved bound. After changing sign its product with $R$ is nonnegative and not identically zero, contradicting orthogonality. This disposes of the parallel case.

## 3. The signed polygon

Assume $0<\phi<\pi/4$, and put $t=\tan\phi$. Equation (2) gives
$$
 \cos w_i\ne0,\qquad r_i=\tan w_i=\tanh(s_i)/t,\qquad
 p_i=\cos w_i\cosh s_i .
$$
In particular (1) is exactly $p_i>0$ for all $i$, since $c_i\cdot P$ has sign $\cos w_i$ by $1+t r_i>0$. The directions of $P,Q$ give
$$
 \sum p_i>0,\qquad \sum p_i r_i=0,\qquad
 \sum p_i r_i^2=\sum p_i .
 \tag{3}
$$
Indeed the half sum of the two vectors is $(\sum p_i,\sum p_i r_i)$, and their half difference is $t(\sum p_i r_i,\sum p_i r_i^2)$.

For necessity we can assume $B$ has the required nonnegativity and kernel, hence no antipodal coincidences; for sufficiency they are excluded by (1). Thus equal heights are identical states. Collapse them to $m$ distinct heights $s_1<\cdots<s_m$ and in (3) henceforth include their multiplicities in $p_i$. The energy on group-constant vectors has edge weights equal to the pair weights multiplied by both populations. Write $B_g$ for that symmetric energy matrix. Define
$$
 v_i=p_i(1-r_i^2,2r_i),\qquad
 \theta_i=2\arctan r_i\in(-\pi,\pi).
$$

Thus $\sum v_i=0$ and their directions are $\theta_i$ plus $\pi$ when $p_i<0$. If $m=2$, stationarity forces the between-group cosine to vanish, making the complex relative eigenvalue purely imaginary even with multiplicities. Thus $m\ge3$.

With $[a,b]=a_1 b_2-a_2 b_1$ the group weights are
$$
 \frac{t\,p_i p_j(1+r_i r_j)(r_j-r_i)}{s_j-s_i}
 =\frac t2\frac{[v_i,v_j]}{s_j-s_i}.
 \tag{4}
$$
These identities use $\sinh(s_j-s_i)=t\cosh s_i\cosh s_j(r_j-r_i)$. We analyze this matrix allowing arbitrary strictly increasing denominators in place of the heights.

## 4. A polynomial test for the energy

For strictly increasing real $x_i$ write $M$ for the Laplacian with weights $[v_i,v_j]/(x_j-x_i)$. Then $M$ kills $\mathbf1,x$. Form
$$
 D(z)=\prod_i(z-x_i),\quad b_i(z)=D(z)/(z-x_i),\quad
 (A(z),C(z))=\sum_i b_i(z)v_i,\quad H=A+\mathrm i C .
$$
The degrees of $A,C$ are at most $m-2$ by closure. A direct expansion gives the polynomial identity
$$
 b(z)^\top M b(w)=
 \frac{A(z)C(w)-C(z)A(w)}{z-w}.
 \tag{5}
$$
In fact $b_i(z)-b_j(z)=D(z)(x_i-x_j)/((z-x_i)(z-x_j))$, and combining the ordered pairs gives the right side.

Suppose $M\succeq0$ of rank $m-2$. For every finite complex $z$, $b(z)$ is outside the complexified kernel: away from the nodes a reciprocal cannot agree with an affine function at three distinct points, and at a node $b$ is a nonzero coordinate vector. Consequently (5) with $w=\bar z$ gives
$$
 |H(z)|^2-|A(z)-\mathrm i C(z)|^2
 =4\operatorname{Im}(z)\, b(z)^*M b(z)>0
 \quad(\operatorname{Im}z>0).
$$
At real arguments the diagonal value is $C A'-A C'>0$, so $H$ has no real root either. Its degree is exactly $m-2$: the coefficient of $z^{m-3}$ in $b(z)$ has entries $x_i^2$ plus an affine function, hence the coefficient of $z^{m-3}w^{m-3}$ on the left of (5) is positive. This would be impossible if both degrees were smaller. All roots of $H$ lie strictly below the real axis.

Conversely, if $H$ has degree $m-2$ and all roots strictly below, $M$ is positive semidefinite of rank $m-2$. Here are details so no polynomial stability criterion is needed. Put $H^\#=A-\mathrm i C$. The right side of (5) is
$$
 \frac{H(z)H^\#(w)-H^\#(z)H(w)}{-2\mathrm i(z-w)}.
$$

Factor $H$ with roots $\alpha_j$, retaining multiplicities. Telescope the products in the numerator, changing one root to its conjugate at a time. At real $z,w$ the kernel becomes the squared leading modulus times
$$
 \sum_j(-\operatorname{Im}\alpha_j)\, f_j(z)\overline{f_j(w)},
 \quad
 f_j(z)=\prod_{l<j}(z-\bar\alpha_l)\prod_{l>j}(z-\alpha_l).
$$
These $m-2$ polynomials are independent: in a zero combination insert $\bar\alpha_1$, then divide the remaining relation by $z-\bar\alpha_1$ and repeat. Evaluation at the $m$ nodes is injective by degree, and $b(x_i)$ are scaled coordinate vectors. This proves the converse.

### Necessity of a common sign

Apply the test to the heights in (4). The continuous argument of $H$ on the real axis is strictly decreasing, with total drop $(m-2)\pi$ by the location of the roots. At $s_i$, the vector represented by $H$ is $D'(s_i)v_i$, with derivative sign $(-1)^{m-i}$. For $\Delta_i=\theta_{i+1}-\theta_i\in(0,2\pi)$ the drop between successive nodes is therefore at least $\pi-\Delta_i$ if the signs $p_i$ agree, and at least $2\pi-\Delta_i$ if they disagree. In the latter case the two sign changes (one from $D'$) cancel. Even one disagreement forces the sum of drops to be at least $m\pi-(\theta_m-\theta_1)>(m-2)\pi$, impossible. So all signs agree and (3) forces positivity.

### Sufficiency for the positive branch

Now assume every $p_i>0$. The edge vectors $v_i$ are in strictly increasing angular order and sum to zero. For every cyclic shift of this list all nonempty proper partial sums lie in a common open half-plane through the origin. Indeed the cyclic angular gaps are strictly less than $\pi$: otherwise closure with positive lengths would force collinearity, impossible for $m\ge3$ distinct directions. Project onto the normal to the first edge pointing left. After the first zero projection, edge projections change from positive to negative only once (possibly with a zero), ending strictly negative. Thus proper partial sums after the first are strictly positive in projection. Tilt the normal slightly to give the first a positive projection too.

For any choice $x_1<\cdots<x_m$ this implies $H$ has degree $m-2$ and no real zeros. In fact a strictly increasing list of coefficients in a cyclic order gives a nonzero linear combination of the $v_i$ by summation by parts against those partial sums. This applies to the leading coefficient $\sum x_i v_i$ and also to the coefficients $1/(z-x_i)$ for real $z$ off the nodes: start just after the gap containing $z$, so the negatives increase, then the positives increase. At the nodes nonvanishing is immediate.

Start at $x_i=r_i$ and deform linearly to $x_i=s_i$, preserving strict order. At the start $M/2$ has weights $p_i p_j(1+r_i r_j)$, and its energy on values $y_i$ is
$$
 \left(\sum p_i\right)\sum p_i y_i^2
 -\left(\sum p_i y_i\right)^2
 -\left(\sum p_i r_i y_i\right)^2.
$$
By (3) this is a squared projection error times $\sum p_i$, with kernel exactly $\mathbf1,r$. Thus all roots start below the axis by (5). No root can cross the real line or go through infinity, by the degree and nonvanishing just proved. Apply the converse at the end to get the required group energy.

Finally the remaining transverse subspaces are within-group zero-sum vectors. For population $n_i$ the eigenvalue there is $n_i+(B_g)_{ii}/n_i>0$ (within-group weights are one). The two copies of $B$ therefore introduce no further obstruction. This proves the theorem.

## 5. A real parametrization by a single monotone equation

Here we return to **individual** sites, with no multiplicity factors. Choose real $u_i$ with $\sum u_i=0$, not all zero. For a positive branch put $u_i=\sin w_i\cosh s_i$, $p_i=\cos w_i\cosh s_i>0$. For $0<t<1$ set
$$
 v_i=u_i^2,\quad b_i=1-(1-t^2)v_i,\qquad
 p_i^2=\frac{b_i+\sqrt{b_i^2+4t^2v_i^2}}2.
$$
Indeed $p_i^2+v_i=\cosh^2 s_i$ and $\tanh s_i=t u_i/p_i$. Equivalently
$$
 (p_i^2-t^2 v_i)(p_i^2+v_i)=p_i^2 .
$$
This ensures $|tu_i/p_i|<1$. The only additional scalar equality required is
$$
 \sum_i (v_i/p_i-p_i)=0 .
 \tag{6}
$$
It is strictly decreasing in $t$: the positive root for $p_i^2$ increases strictly when $v_i>0$, directly by its quadratic. At $t=1$ every summand is negative. At $t\downarrow0$ the sum tends to positive infinity if $\max |u_i|\ge1$, otherwise to
$\sum_i(2v_i-1)/\sqrt{1-v_i}$. Thus a unique root exists exactly when this limiting value is positive.

Given the root take $w_i=\arctan(u_i/p_i)$, $s_i=\operatorname{artanh}(tu_i/p_i)$. The sum conditions give exactly (3) and (2)'s stationarity equality, and the real frequencies can be set by negating the real coupling forces, with zero sum by antisymmetry. The plane weights have a particularly simple form:
$$
 \cos(z_j-z_i)=
 p_i p_j\left[(1+r_i r_j)(1-t^2r_i r_j)
 -\mathrm i t(r_j-r_i)^2\right],
 \qquad r_i=u_i/p_i .
 \tag{7}
$$
This follows by expanding cosine and hyperbolic sine and cosine. Thus positivity of the real parts of all nontranslation eigenvalues in (7) is necessary and sufficient on this branch.

To write the condition just with real polynomial equalities and inequalities, use positive variables $p_i$ satisfying the displayed quartics and clear the positive denominators in (6), (7). Restrict the Laplacian to differences relative to the last site, using entries $L_{ij}-L_{Nj}$ for $i,j<N$. If $K$ is its realification, ask for a real symmetric $X$ with $X$ and $K^\top X+XK$ positive definite (positive leading minors). This is exact: evaluate on any complex eigenvector for necessity of positive real parts; conversely integrate $e^{-K^\top t}e^{-Kt}$ from zero to infinity.

### An explicit seven-site example with seven distinct frequencies

Take
$$
 1000u=(226,6,842,-134,-1032,51,41)
$$
and the root of (6) in $(1/64,1/4)$. Use the angles and heights just specified, and $\omega_i=(\sum p_j)(1+t^2)u_i$ as derived below. The sites and frequencies are pairwise distinct. The included interval certificate witness.py bisects with verified signs, brackets $t$ near $0.07779980258604$, and checks positivity of the 12 leading minors of each of $X$ and $K^\top X+X K-2X/10000$. The real symmetric integer $X$ is suggested by a floating Lyapunov solve, but both matrix tests and the root enclosure use only outward interval checks. This certifies in-plane decay greater than $10^{-4}$; the transverse directions have the strict signs from §4. The example illustrates the theorem; the prior proposal already proved existence at seven, including by perturbation to distinct frequencies.

## 6. Four oscillators: no symmetric frequency multiset

**Corollary.** For four sites with frequencies admitting the pairing
$(a,-a,b,-b)$, no attracting non-real lock in the sense of the question exists. This includes arbitrary real $a,b$, zeros and repetitions. No symmetry of the equilibrium is imposed.

First noncollinear positions at four sites are impossible by [2, geometry.md]; we also give the short rank argument in §7. On a line the preceding theorem requires the positive branch. Set $P_0=\sum p_i$ and
$$
 x_i=\frac{p_i}{p_i^2+u_i^2}=\frac{\cos w_i}{\cosh s_i}>0,\qquad
 m=\frac{1-t^2}2 .
$$
Directly,
$$
 \sin z_i=(1+\mathrm i t)u_i,\qquad
 \cos z_i=p_i-\mathrm i t u_i^2/p_i,\qquad
 \sum\cos z_i=P_0(1-\mathrm i t),\qquad\sum\sin z_i=0.
$$
Thus $\omega_i=P_0(1+t^2)u_i$, so $u_i$ occur in opposite pairs and the corresponding $p_i,x_i$ agree within pairs. The identities of §5 imply
$$
 (1-\mathrm i t)\cos z_i=x_i-\mathrm i t/x_i,\qquad
 (1+t^2)^2 u_i^2=(1-x_i^2)(1+t^2/x_i^2)=:W(x_i).
$$
Indeed $p_i-t^2 u_i^2/p_i=x_i$ and $p_i+u_i^2/p_i=1/x_i$. Summing gives $\sum x_i=2mP_0,\ \sum 1/x_i=2P_0$. If the two values by pair are $x,y$, then
$xy=m,\ P_0=(x+y)/m$.
Put $q=(x^2+y^2)/m\ge2$.

On variations odd under both pairs being reversed simultaneously, the complex Laplacian divided by $P_0$ acts as
$$
 \operatorname{diag}(d_x,d_y)-
 \frac{2(1+\mathrm i t)^2}{P_0}
 \binom{u_1}{u_3}\begin{pmatrix}u_1&u_3\end{pmatrix},
 \qquad d_x=x-\mathrm i t/x,\quad d_y=y-\mathrm i t/y .
$$
Indeed the cosine outer product kills these variations and the sine outer product gives the displayed update. The space contains no translation. For trace $A+\mathrm i B$ and determinant $C+\mathrm i E$, write $S=x+y$, $Z=4m-mq+t^2 q/m=W(x)+W(y)$. Expansion gives
$$
 \begin{aligned}
 SA&=m(q+2)-4m^2 Z/(1+t^2)^2,\\
 SB&=-t(q+2)-4tm Z/(1+t^2)^2,\\
 C&=-2t^2/m,\qquad E=-2t(q-1).
 \end{aligned}
$$
For example the determinant before simplification is
$d_x d_y-2(W(x)d_y+W(y)d_x)/(P_0(1-\mathrm i t)^2)$.

If the eigenvalues have real parts $a_1,a_2$ and imaginary parts $b_1,b_2$, then
$$
 A^2 C + A B E-E^2=a_1 a_2\{A^2+(b_1-b_2)^2\}.
$$
But substituting the displayed quantities, using $S^2=m(q+2)$ and putting $r=q-2$, yields
$$
 S^2(A^2 C+A B E-E^2)
 =-4mt^2r\left[
 1+\frac{2r(t^8+30t^4+1)+r^2((1-t^2)^4+16t^4)}{(1+t^2)^4}
 \right]\le0 .
$$
Both real parts cannot be positive, proving the corollary.

### Exact remaining four-site domain

The following reduces existence at four sites to an ordered scalar domain without any trigonometric variables. By [2] and §7 below the states must be distinct and collinear. Equal $u_i$ would force equal states by §5. Equal $|u_i|$ would thus give two opposite frequencies, forcing the remaining two also opposite, which was just excluded. Since $W$ decreases strictly on $(0,1]$, we can order
$$
 0<x_1<x_2<x_3<x_4\le1,\qquad
 m=\frac{\sum x_i}{\sum 1/x_i}<1/2,\qquad t=\sqrt{1-2m}.
$$
Set $W_i=W(x_i)$, $a_i=\sqrt{W_i}$ and $D=W_1+W_2-W_3-W_4>0$. The only balance equality needed is
$$
 (D^2-4W_1W_2-4W_3W_4)^2=64W_1W_2W_3W_4.
 \tag{8}
$$
Indeed, up to an overall reversal, the signed list $(1+t^2)u_i$ must be $(a_1,-a_2,-a_3,\pm a_4)$ by ordering and zero sum. Thus $a_1-a_2=a_3\pm a_4$ using the appropriate sign. Squaring gives (8). Conversely (8) forces $D=2(a_1a_2\pm a_3a_4)$ because $D>0$ and $a_1 a_2>a_3 a_4$. Both $a_1-a_2$ and $a_3\pm a_4$ are positive, so there is no spurious solution from squaring, including $x_4=1$.

Set $p_i=(x_i+t^2/x_i)/(1+t^2)$. Then $p_i^2+u_i^2=p_i/x_i$ and $p_i-t^2u_i^2/p_i=x_i$. The definition of $m$ gives (6) by summing $p_i$ and $1/x_i=p_i+u_i^2/p_i$. Thus every point on this domain yields a true equilibrium. It gives a solution at four sites **if and only if** the three-dimensional complex quotient in (7) passes the positivity test of §5. The earlier exploratory principal-root search in [2, explore.py] did not prove that just one branch suffices.

## 7. Five oscillators cannot span three imaginary dimensions

For arbitrary imaginary positions $v_i\in\mathbb R^3$ let $r$ be their affine dimension and define $B$ again by weights $b_{ij}=\cos(w_j-w_i)\sinh(d_{ij})/d_{ij}$, $d_{ij}=\|v_j-v_i\|$. It kills the constants and all three coordinate lists by stationarity, so has rank at most $N-1-r$. For $r<3$, variations along a fixed normal direction give the transverse block $B$ of the negative Jacobian; negative eigenvalues are forbidden and its kernel has to consist just of affine functions of the positions. For $r=3$ there is no such normal direction.

**Trace obstruction.** In any dimension of the affine span, $B\preceq0$ precludes strict attraction here. Indeed the trace of the full negative Jacobian is
$$
 2\sum_{i\ne j} b_{ij}(1+d_{ij}\coth d_{ij}),
$$
where $d\coth d$ at zero is one. Each ordered pair contributes a phase and radial derivative both equal to $\cos(w_j-w_i)\cosh d_{ij}$, plus two transverse terms. The symmetry contribution is zero and the quotient requires positive trace.

Write $-B$ as a Gram matrix of $a_i$, so $\sum a_i=0$ and $a_i\cdot a_j=b_{ij}$ off the diagonal. The kernel $d\coth d$ is conditionally negative semidefinite:
$$
 d\coth d=1+2\sum_{k\ge1}\frac{d^2}{d^2+k^2\pi^2}.
$$
This identity follows by expanding $\cosh(dx)$ on $[0,1]$ in its cosine series and evaluating at 1 (coefficients by integration, absolutely summable). Each term is a constant minus a positive semidefinite kernel by the exponential integral for $(d^2+k^2\pi^2)^{-1}$ and positivity of $e^{-t\|v_i-v_j\|^2}$, obtained by expanding $e^{2t v_i\cdot v_j}$ and diagonal scaling. Thus including the diagonal gives a nonpositive sum and removing it only decreases the sum.

For rank one the other possibility $B=bb^\top$ is impossible at $N\ge4$. If all entries of $b$ are nonzero, sign the planar phase vectors by $\operatorname{sgn} b_i$. They would have strictly negative pairwise dot products, impossible since all consecutive gaps would exceed $\pi/2$. If an entry vanishes, that phase vector is orthogonal to all others, which must therefore be parallel up to sign. No second entry can vanish, and the remaining signed vectors on that line cannot have all mutual products negative. This is the same planar obstruction used for four sites in [2].

Thus any candidate has $\operatorname{rank} B\ge2$, in particular $r\le N-3$. This proves both the four-site collinearity assertion and the five-site exclusion of full-dimensional positions.

### What remains

For $N=4$, [2] already rules out three or fewer states. Here there must be four distinct heights, hence four distinct frequencies by §5 and the formula in §6, with no pairing into opposite frequencies. Only the positive branch and the polynomial stability test remain in this case. For five sites the affine span can at most be a plane. The six-site case is not excluded. The global minimum remains in $[4,7]$ in this work.

## References

1. T.-Y. Hsiao, Y.-F. Lo and W. Wang, [Synchronization in the quaternionic Kuramoto model](https://arxiv.org/abs/2309.01893v3), equations (11)–(12), §4.
2. X. Zhang and Z. Cui, [#2514](https://github.com/OpenRSI-Foundation/physics-commons/issues/2514), [pinned proposal](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/19becc013aa67d973a20ff710e4da7d4505dde44/locks), geometry.md, three.md and elimination.md.
3. For the invariant complex-plane setting: M. Thümler et al., [Synchrony for weak coupling in the complexified Kuramoto model](https://arxiv.org/abs/2404.19637v1), Eq. (2) and Figs. 1 and 4; T.-Y. Hsiao et al., [Synchronization in the complexified Kuramoto model](https://arxiv.org/abs/2502.20614v2), §5.
