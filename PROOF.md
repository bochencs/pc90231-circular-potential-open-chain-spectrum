# The limiting logarithmic potential of a Dirichlet chain on a circular arc

**Theorem.** Let $0<\alpha\le 1/4$, $0<\theta<2\pi$ and $\varphi\in\mathbb R$.
For the $N$ by $N$ tridiagonal matrix $H_N$ with off-diagonals $\alpha$
and diagonal $e^{i(\varphi+j\theta/N)}$, $0\le j<N$, let $\mu_N$
give mass $1/N$ to each eigenvalue counted with algebraic multiplicity.
Then $\mu_N$ converges weakly to a probability measure $\mu$ with
$$
 \int\log|E-z|\,d\mu(z)=\log\alpha+
 \frac{\sum_{j=0}^m D_j-2 C_*}{\theta}
$$
for planar almost every $E$, with the angular interval integrals
$D_j$ and least cost $C_*$ of Section 1.

The method is based on B. Shapiro's switching analysis [1]. We compute
each switch on an auxiliary interval containing all relevant turning
points on one sheet. An exact identity separates the errors of replacing
the two neighbors. A lower bound for propagation on the opposite
semicircle makes even a change of sheet harmless. Thus the two switches
can use different sheets of the logarithm. We include the phase argument
of Zhang and Cui [2] for excluding ties.

## 1. Angular coordinates and growth

Use $a=\varphi$, $b=a+\theta$, $h=\theta/N$, and the lattice $a+h\mathbb Z$.
Fix $E$ off the real axis, the lines of imaginary parts
$\pm1,\sin a,\sin b$ and the circles $|E\pm2\alpha|=1$. Study
$$
 f(z+h)+f(z-h)=\alpha^{-1}(E-e^{iz})f(z),\qquad
 2\alpha\cos p(z)=E-e^{iz}.                                      \tag{1}
$$
Along the real line $p$ continues analytically, since $\sin p$ never
vanishes there. Any branches differ by a sign and an integral multiple
of $2\pi$. Define
$$
 d(x)=|\Im p(x)|,\qquad D(s,t)=\int_{\min(s,t)}^{\max(s,t)}d(x)\,dx.
$$
The half-angle identities give
$|\cos p+1|+|\cos p-1|=2\cosh(\Im p)$, so $d$ equals the arcosh
integrand in the question. Its zeros are the crossings, where
$e^{ix}=w(p_*)$, $w(p_*)=E-2\alpha\cos p_*$, $0<p_*<\pi$.
At each such point $\Im p$ changes sign, since
$p'=i e^{ix}/(2\alpha\sin p)$ and $\cos x\ne0$.

In $[a,b]$ mark $s_0=a,s_{m+1}=b$ and the crossings $s_1<\cdots<s_m$
in between. There are at most two, by injectivity on the interval.
Write $D_j=D(s_j,s_{j+1})=\theta A_j$. At each $s_k$ put
$$
 B_{k,t}=\int_{\min(p_*,t)}^{\max(p_*,t)}|\log|w(r)||\,dr,\qquad
 t\in\{0,\pi\},
$$
when the open path from $p_*$ to $t$ has no other intersection of
$w$ with the unit circle. These are exactly $\theta U_{k,t}$.
A history is a word of length $m+1$ in D and R with no adjacent R's,
with one such end chosen per DD. Its angular cost is the sum of
$D_j$ for each R and $B_{k,t}$ at each DD. Let $C_*$ be the minimum.
When $m=0$ the minimum is zero. We shall prove
$$
 h\log|\alpha^{-N}\det(EI-H_N)|\ \longrightarrow\
 \sum_{j=0}^m D_j-2C_*                                             \tag{2}
$$
off an additional null set. It suffices to treat $Y=\Im E>0$.
Indeed, replacing $E$ by $-E$ and $a$ by $a+\pi$ preserves the absolute
determinant by the diagonal similarity with entries $(-1)^j$ and an
overall sign. It preserves all costs by $r\mapsto\pi-r$.

We use $|X|\asymp e^{M/h}$ to mean upper and lower bounds by positive
constant multiples of $e^{M/h}$ for all sufficiently small $h$. Constants
may depend on the fixed energy and geometry.

## 2. Solutions on vertical and horizontal lines

### Construction and continuation of the local solutions

Within this construction the letters $a,b$ denote an amplitude and a height locally.
We give a direct complex WKB construction for the vertical lines used below.
Suppose $q$ is holomorphic near a closed vertical segment at abscissa $c$, with
$0<\Re q<\pi$ there, and $2\alpha\cos q=E-e^{iz}$. Fix $S'=q$ locally, with
$S(z_*)=0$ at a specified point of the segment. Then there are exact
holomorphic solutions on a horizontal strip containing the segment, with
$$
 f_\sigma(z)=a(z)\exp(i\sigma S(z)/h)(1+O(h)),\qquad
 a=(\sin q)^{-1/2},\qquad \sigma=\pm1 ,
$$
uniformly for $|\Re z-c|\le Ch$ over the segment's heights, for any fixed $C$.
A constant factor can of course change the square root convention for $-q$.
For either sign, the estimate propagates horizontally in either direction
on any fixed segment on which the phase and amplitude continue regularly
and the modulus of that exponential is nondecreasing in the direction of travel.
For propagation we require the initial estimate on a cell of length at least $2h$.
A terminal displacement of bounded multiples of $h$ in either direction is harmless.

To prove these statements, put $d_\sigma=e^{i\sigma S/h}$, $D=\operatorname{diag}(d_+,d_-)$,
$g_\sigma=a d_\sigma$, and let $B D$ have columns
$(g_\sigma(z),g_\sigma(z-h))^t$. The transfer matrix is
$$
 T(z)=\begin{pmatrix}2\cos q(z)&-1\\1&0\end{pmatrix}.
$$
On compact regular sets $B$ and $B^{-1}$ are uniformly bounded, since the
limiting columns are $a(1,e^{-i\sigma q})^t$. Taylor expansion gives
$$
 T(z)B(z)D(z)=(B(z+h)+O(h^2))D(z+h).
$$
Indeed, in $(g_\sigma(z+h)+g_\sigma(z-h))/g_\sigma(z)$ the linear
coefficient is $i\sigma(2\sin q\, a'/a+q'\cos q)=0$.
In coordinates relative to $B$, divided by the selected $d_\sigma$,
the forward step therefore has matrix
$$
 (I+O(h^2))\operatorname{diag}_{\tau=\pm1}
 \left(\frac{d_\tau(z+h)d_\sigma(z)}{d_\tau(z)d_\sigma(z+h)}\right).
$$
The diagonal entries are $1$ and $d_\sigma(z)^2/d_\sigma(z+h)^2$.
Their moduli are at most one along forward growth. For reverse travel
use the inverse step, whose diagonal part has the reciprocal ratios.
Both ratios are bounded above and away from zero since $q$ is bounded.
Thus along growth, in either direction, the distance $e_j$ to the
selected unit vector satisfies
$e_{j+1}\le(1+Ch^2)e_j+Ch^2$ for some fixed $C$.
The starting error is $O(h)$ from the two initial values.
Iteration gives $e_j\le(1+Ch^2)^j(1+e_0)-1=O(h)$ for $j=O(1/h)$.
This proves the propagation assertion once the initial solutions exist.

For existence slightly enlarge the height interval to $[b,t]$, keeping
$\eta\le\Re q\le\pi-\eta$ for some $\eta>0$ on a fixed neighborhood.
On the cell $c\le x=\Re z\le c+h$ interpolate between $B(z)D(z)$ at the
left and $T(z-h)B(z-h)D(z-h)$ at the right using a smooth cutoff of
$(x-c)/h$, constant near each boundary. Denote the interpolated matrix by $P$.
It is invertible for small $h$ and satisfies
$$
 P=(B+O(h^2))D,\qquad
 Q=P^{-1}\partial_{\bar z}P=D^{-1}O(h)D.
$$
Only the cutoff contributes a derivative. Extend $P$ smoothly by
$P(z+h)=T(z)P(z)$, which is consistent in collars of the two edges.
As $T$ is entire and invertible, $Q$ is periodic in $x$ with period $h$.

We construct a periodic column $v$ such that $Pv$ is holomorphic. For a
chosen $\sigma$ use the norm
$$
 \|v\|_\sigma=\max_{\tau=\pm1}\operatorname*{ess\,sup}_{x,y}
 |v_\tau(x+iy)|/w_\tau(y),\qquad
 w_\tau(y)=|d_\sigma(c+iy)/d_\tau(c+iy)|
$$
over the cell. The weights are comparable, with constants independent of
$h$, to the same ratios at $x+iy$, since $|x-c|\le h$.
Thus multiplication by $Q$ has norm $O(h)$.

For clarity we give the bounded right inverse $R$ of $\partial_{\bar z}$
used in this norm. Each component weight has the form $w=e^{\lambda/h}$
with $\lambda'=(\tau-\sigma)\Re q(c+iy)$, so the derivative is either
identically zero or lies in $[2\eta,2\pi-2\eta]$ or
$[-2\pi+2\eta,-2\eta]$. For Fourier coefficient $n$ in the basis
$e^{2\pi i n(x-c)/h}$ set
$$
 (RF)_n(y)=-2i\int_{b_n}^y e^{-2\pi n(y-s)/h}F_n(s)\,ds .
$$
Use $b_n=b$ if $2\pi n+\lambda'\ge0$ and $b_n=t$ otherwise.
This choice is constant in $y$. The coefficient equation
$(\partial_y+2\pi n/h)(RF)_n=-2i F_n$ is precisely the Fourier
form of $\partial_{\bar z}RF=F$. For $n=0$ the weighted norm bound is
$2(t-b)$. For all positive modes together, after writing $F_n$ as its
cell average and summing the geometric series, the absolute kernel in
the weighted norm, with normalized horizontal measure $dx'/h$, is bounded by
$$
 \frac{2e^{-2\eta u}}{|1-e^{-2\pi u+2\pi i(x-x')/h}|},
 \qquad u=(y-s)/h>0 .
$$
For the negative modes use $u=(s-y)/h>0$ and complex conjugation in
the denominator. These kernels have integral $O(h)$, since for $0<u\le1$
the denominator is bounded below by a positive constant times
$u+\operatorname{dist}((x-x')/h,\mathbb Z)$, by squaring its modulus.
Integrating in $x'$ thus costs $O(1+|\log u|)$ over this range.
For $u\ge1$ there is exponential decay, and $|ds|=h\,du$ throughout.
The same bounds with
twice the numerator hold for partial sums. This gives a bounded
operator on the stated space and justifies the coefficient calculation
in distributions by dominated convergence.

It follows that $v=e_\sigma-R(Qv)$ has a unique bounded solution in
this weighted norm by geometric series for small $h$, with
$\|v-e_\sigma\|_\sigma=O(h)$. Then $\partial_{\bar z}(Pv)=0$ in distributions
on the open strip. The column has a holomorphic representative
(as follows by local convolution with smooth approximate identities
and the mean-value estimate for holomorphic functions).
Its transfer relation holds everywhere by continuity, so its first
component solves the scalar recurrence and its second is the first
shifted back by $h$. The estimate on the cell follows from the norm,
and any fixed number of extra steps preserves it by bounded one-step
ratios. This finishes the construction.

### Real propagation and brackets

On a fixed real interval any continued branch is regular. Even at
points where its real part reaches a multiple of $\pi$ we can propagate
horizontally by the matrix estimate above, since only $\sin p\ne0$ is
needed there. On the lattice, arbitrary data propagated from $s$ to
$t$ grow by at most a constant times $e^{D(s,t)/h}$ in norm. In fact,
each step in the bounded $B$ coordinates costs at most $1+O(h^2)$ times
the larger of the two exponential ratios, at most
$\exp(\int d(x)\,dx/h)$ over that step in either direction. Endpoints
may be displaced to lattice points by $O(h)$ at bounded cost.

Write
$$
 [u,v]=u(z+h)v(z)-u(z)v(z+h).
$$
It is constant on the lattice and $h$-periodic wherever both solutions
are defined on a strip, by (1). Two solutions of opposite local phases
$\pm p$, evaluated on a common cell, have bracket of modulus comparable
to the product of their exponential moduli. Indeed the factors for
a forward shift are $e^{\pm ip}(1+O(h))$, whose difference tends to
$2i\sin p$ up to sign, and the amplitudes are bounded above and away from
zero. This also applies to phases differing from these by integral
multiples of $2\pi$.

Let $f$ have $f(a)=1,f(a-h)=0$, and $g$ have $g(b)=0,g(b-h)=1$.
Then $[f,g]=f(b)=\alpha^{-N}\det(EI-H_N)$ by tridiagonal determinant
expansion, whose leading minors satisfy
$P_{j+1}=(E-e^{i(a+jh)})P_j-\alpha^2P_{j-1}$, $P_0=1,P_{-1}=0$.
If $m=0$, take exact solutions $X,Z$ growing respectively from $a$
to $b$ and from $b$ to $a$, with initial exponential moduli one.
They exist by the vertical construction on short segments at the
endpoints (the excluded endpoint heights ensure a principal branch
there) and horizontal continuation. Thus
$|[X,Z]|\asymp e^{D_0/h}$, $|[f,Z]|=|Z(a-h)|\asymp e^{D_0/h}$
and $|[X,f]|=|X(a-h)|\asymp1$. In
$$
 f(b)=\frac{[f,Z]}{[X,Z]}X(b)+\frac{[X,f]}{[X,Z]}Z(b)
$$
the first term has modulus comparable to $e^{D_0/h}$ and the second
to $e^{-D_0/h}$. Since $D_0>0$, this proves (2).

For a crossing $s$ choose a solution $u_s$ normalized there and
growing along the real line away from $s$ on both sides up to the
next crossing. Its phase has positive imaginary part just to the left
and negative just to the right. The vertical construction applies along
any finite height interval at $s$, since $\Im(e^{i(s+iy)})=Y e^{-y}$
equals $Y$ only at $y=0$, and at that point the momentum is interior
to $(0,\pi)$ on the principal branch. All vertical segments used below
can be chosen with a common sufficiently large finite height before
any solution is constructed. In particular the same crossing solution
can be used in two computations.

Put $u_0=f,\ u_{m+1}=g,\ u_k=u_{s_k}$ for $1\le k\le m$. Then
$$
 |[u_j,u_{j+1}]|\asymp e^{D_j/h}.                               \tag{3}
$$
At two crossings evaluate inside the gap, using the opposite local
phases. At a Dirichlet boundary the bracket is, up to sign, the value
of the propagated crossing solution at $a-h$ or $b$.

## 3. An auxiliary interval for each crossing

Fix a crossing $s$ and translate angles by a multiple of $2\pi$ so
$0<s<\pi$, translating the lattice origin as well. Use the box of
abscissas $[-\pi,2\pi]$. In it all points with real momentum form
the one arc
$$
 \Gamma=\{z(r)=\arg w(r)-i\log|w(r)|:0\le r\le\pi\},\qquad
 0<\arg w(r)<\pi.                                                  \tag{4}
$$
Indeed $w$ lies in the open upper half-plane, and the other lifts have
abscissas outside the box. The real coordinate of (4) decreases
strictly with $r$, since $\arg(t+iY)$ decreases strictly with $t$.
Its height is positive on the portion inside the circle and negative
outside. Thus either there is just one crossing in the box, with
one end above and one below, or there are two crossings with an upper
arc between them and both ends below. The only turning points, where
$\sin p=0$, are the two ends, each simple since $(e^{iz})'\ne0$.

Choose $l<s<r_0$ by taking the nearest other crossing on each side
within this box if present, and otherwise the corresponding outer
boundary $-\pi$ or $2\pi$. Put
$$
 P=D(l,s),\qquad Q=D(s,r_0).
$$
Take $F,G$ normalized at $l,r_0$ and growing toward $s$. At a crossing
use the specified crossing solution. At either outer boundary the
vertical construction applies for arbitrary finite heights since
$\Im e^{iz}=0$ there. The real propagation estimate gives
$$
 |[F,u_s]|\asymp e^{P/h},\qquad |[u_s,G]|\asymp e^{Q/h}.            \tag{5}
$$

For the following calculation choose a phase $q$ having negative
imaginary part just left of $s$ and positive just right of $s$.
Let $p_0$ be the momentum with $0<\Re p_0<\pi$ near $s$. Take
$q=p_0$ there if $\cos s>0$, and $q=\pi-p_0$ if $\cos s<0$.
In the second case multiply both solutions $F,G$ by
$\exp(i\pi(z-a)/h)$, changing the recurrence coefficient to its negative.
Indeed the multiplier changes sign under either shift, and its square
is one on the lattice, so the lattice bracket changes sign. In both cases
the resulting solutions, denoted $F',G'$, have phases given by this
same $q$ continued along the real interval to their bases and then
along the verticals. Here we may multiply by
$\exp(2\pi i n(z-c)/h)$ at a real base $c$ to align branches, since this
changes the lattice values only by a constant of modulus one.
To see that these adjustments suffice, the momentum of $F'$ has
negative imaginary part in $(l,s)$, while that of $G'$ has positive
imaginary part in $(s,r_0)$. On each interval the corresponding
continuation of $q$ has that same sign, since it never takes a real
value there. Among the roots $\pm q+2\pi n$ of the transformed
dispersion relation this fixes the sign and leaves just one constant
integer shift to remove. Equality then extends along each base vertical
by continuation, even at a base which itself is a crossing.
The amplitudes can be written as
$(\sin q)^{-1/2}$ times nonzero constants of fixed modulus.

Along $\Gamma$ the continuation from $s$ has $q=r$ or $\pi-r$,
respectively. Its height near $s$ is positive in the direction
of decreasing $q$, as follows by differentiating
$-\log|w(r)|$ at the crossing. In the half-box above the real line
with abscissas $[l,r_0]$, there is therefore one turning point of
value $q_t=0$ if the upper end is admissible, and none if the upper
arc goes to the other crossing. In the lower half-box there is always
one turning point, of value $q_t=\pi$. In fact with two crossings,
their abscissas are in the order
$\Re z(\pi)<s_{\rm small}<s_{\rm large}<\Re z(0)$.
The auxiliary interval around either crossing stops at the other,
so the far exterior end lies strictly outside it. This description uses the
entire circle, including crossings absent from $[a,b]$. The subarc
to any included end lies strictly inside the corresponding half-box
apart from its start on the real line, for sufficiently large heights,
by strict monotonicity of the abscissa.

### Fourier computation of the bracket

Take $T>0$ larger than the absolute heights on $\Gamma$, to be
increased below, and use solutions on strips extending strictly past
both heights $\pm T$. Put $W(z)=[F',G'](z)$ and
$$
 J=\int_l^s q\,dz+\int_{r_0}^s q\,dz,\qquad \Im J=-P-Q.
$$
For each horizontal side with a turning point in its half-box we
claim, uniformly on a cell of length $h$ on the line,
$$
 W(z)=c_h\exp\left(\frac i h
 \left[J+2\int_s^{z_t}(q-q_t)\,dz+2q_t(z-s)\right]\right)(1+O(h)),
 \qquad |c_h|\asymp1.                                              \tag{6}
$$
The integral goes along (4) to the turn $z_t$.

To prove (6), continue $q$ from the left base vertically, then
horizontally toward the right base. Its imaginary part is strictly
negative along that horizontal segment. Indeed there is no point
of $\Gamma$ on the line. At an outer left base its sign stays
negative vertically. If the left base is the other crossing, only
the lower side has a turn. In that case $s$ is the larger crossing,
$q=\pi-p_0$ between them, and at the left crossing below the real
axis $\Im p_0>0$ since $\Im e^{iz}>Y$ there. Thus horizontal propagation
of $F'$ reaches $G'$ at the right vertical with relative error $O(h)$.

The incoming continuation at this meeting point equals $2q_t-q_R$,
where $q_R$ is the continuation from the right base. Indeed the two
routes from $s$ to the meeting point together wind once about the
single turn. Contracting the loop to an approach along (4), a small
circle and a return gives the reflection by the local square-root
expansion of $\cos q$ at $q_t$. More explicitly, the left route
from $s$ first follows the real line to $l$, then the left vertical
and the horizontal side. It deforms to a loop based at $s$ followed
by the right route. The integral around the loop is
$2\int_s^{z_t}(q-q_t)\,dz$, since the reflected value is used on the
return and the small circle contributes a quantity tending to zero.
On the remaining right route the continued integrand and $q_R$ sum
to $2q_t$. Restoring the two base-to-$s$ integrals gives the phase in
(6). Multiplication of the two amplitudes by the difference of the
shift factors gives a nonzero constant to leading order, since
$\sin(2q_t-q_R)=-\sin q_R$ and the shift difference is
$-2i\sin q_R$. This proves (6) also for the neighboring points of the
cell by regular continuation.

For the end of (4) indexed by $t$, integration by parts gives
$$
 \Im\int_s^{z_t}(q-q_t)\,dz
 =-\int_s^{z_t}\Im z\,dq=B_{k,t},\qquad s=s_k,
$$
since on the upper arc $q$ decreases and on the lower arc it increases,
with $|dq|=|dr|$. Consequently (6), divided by $e^{2iq_t z/h}$, is
a constant of modulus comparable to $e^{(P+Q-2B_{k,t})/h}$ up to
relative error $O(h)$.

If the upper half-box has no turn, $q$ is single-valued there and
along its boundary. Continue the solution which grows on the top side
to the opposite vertical at $z_*$. There is no zero of $\Im q$ on
this horizontal segment, so one direction works throughout.
The bracket is then bounded on a cell there by
$$
 |W|\le C\exp\big((P+Q-2H)/h\big),\qquad H=\Im\int_s^{z_*}q\,dz.
$$
Indeed the two solutions have summed phase $J+2\int_s^{z_*}q\,dz$
at that point, and displacements $O(h)$ cost bounded factors.
On the vertical from $s$, $q$ tends as the height increases to a
value with real part strictly between $0$ and $\pi$, since
$e^{iz}$ tends to zero and $E$ is nonreal. The horizontal integral
stays bounded, since the length is at most $3\pi$ and a regular
momentum near that limit applies uniformly there. Hence $H$ can
be made larger than all the finite costs at this energy, by fixing
$T$ sufficiently large.

For completeness, $W$ is holomorphic and $h$-periodic on the strip.
Its Fourier coefficients in $e^{2\pi i n z/h}$ are computed by averaging
$W(z)e^{-2\pi i n z/h}$ over any horizontal cell, independently of height
by contour shift. The series converges absolutely on the real line
by the exponential bounds from the two sides and represents $W$ by
Laurent expansion in $e^{2\pi iz/h}$. On top, if $W=C_h(1+O(h))$,
the sum of modes $n\le0$ on the lattice is $C_h(1+O(h))$ since the
errors are bounded by $O(h)|C_h|e^{-2\pi|n|T/h}$. A mere upper bound
on that side gives at most twice the same bound for this sum for small
$h$. On the bottom apply the analogous estimate for modes $n\ge0$
to $e^{-2\pi iz/h}W$ and restore the unit factor $e^{2\pi ia/h}$ on
the lattice. These are exactly modes $n\ge1$ of $W$.

For the normalized expression
$$
 K(A,X,B)=\frac{[A,B]}{[A,X][X,B]},
$$
(5) and the Fourier calculation therefore give
$$
 K(F,u_s,G)=\sum_{t\ {\rm admissible}} Z_t + R,\qquad
 |Z_t|\asymp e^{-2B_{k,t}/h},\qquad
 |R|\le C e^{-2H/h}.                                              \tag{7}
$$
Here $R=0$ if both ends are present. The changes of lattice phases made
for (6) affect only unit factors in recovering the numerator. No relative
estimate for the sum is assumed.

## 4. Replacing the auxiliary neighbors

For $X=u_s$, $A=u_{k-1}$, $B=u_{k+1}$ the exact identity
$$
 K(A,X,B)=K(F,X,G)
 +\frac{[F,A]}{[A,X][F,X]}
 +\frac{[B,G]}{[X,B][X,G]}                                      \tag{8}
$$
follows by clearing denominators using
$$
 [a_1,a_4][a_2,a_3]=[a_1,a_3][a_2,a_4]-[a_1,a_2][a_3,a_4],
$$
which follows by expanding the $2$ by $2$ determinants. The denominators
are nonzero for small $h$ by (3) and (5).

Consider the left correction in (8), with $\lambda=s_{k-1}$ in the
same translated coordinates as $s$. There are three possibilities.

* If $\lambda=l$ is another crossing, then $A=F$ and the correction
  is zero.
* If $\lambda\ge l$ and $A$ is the Dirichlet solution, then
  $|[F,A]|=|F(\lambda-h)|\asymp e^{(P-D_{k-1})/h}$
  by growth from $l$ and a bounded shift of one step. Thus the
  correction has modulus comparable to $e^{-2D_{k-1}/h}$.
* If $\lambda<l$, the auxiliary base must be $l=-\pi$, since no
  crossing can lie strictly between successive marks. Evaluating the
  bracket within $O(h)$ of $l$ gives
  $|[F,A]|\le C e^{(D_{k-1}-P)/h}$ by the real propagation bound,
  whether $A$ is a crossing solution or Dirichlet data. Thus the
  correction has modulus at most $C e^{-2P/h}$.

These exhaust all cases by the choice of $l$. On the right the same
argument gives zero at a shared crossing, a term of modulus comparable
to $e^{-2D_k/h}$ for a Dirichlet endpoint at or before $r_0$ (use
$|[B,G]|=|G(b)|$), and a bound $C e^{-2Q/h}$ for a farther neighbor,
which requires $r_0=2\pi$. In particular a crossing across the intervening
lower semicircle is a farther neighbor.

Every farther-neighbor error is negligible compared with at least
one available switch at this crossing. In fact along the real line
$$
 \sinh d(x)\ \ge\ |\Im\cos p(x)|=\frac{|Y-\sin x|}{2\alpha}.
$$
On the opposite semicircle $[-\pi,0]$ or $[\pi,2\pi]$ this gives
$d(x)\ge\operatorname{arsinh}(2|\sin x|)\ge|\sin x|\operatorname{arsinh}2$
by concavity, as follows from the derivative $(1+x^2)^{-1/2}$ on
$x\ge0$. Hence for the relevant exterior base
$$
 P\ \text{or}\ Q\ \ge 2\operatorname{arsinh}2
 =2\log(2+\sqrt5)>\pi\log2.                                      \tag{9}
$$
The strict inequality follows from $2+\sqrt5>4$ and $\pi<4$.
Meanwhile every crossing has an exterior admissible end along which
$1\le |w|\le 1+4\alpha\le2$, by comparison with the intersection
and the segment length. Its cost is at most $\pi\log2$.
If the farther neighbor is a Dirichlet boundary, its actual gap
cost also exceeds this switch cost, so no minimizer needs that boundary
R in place of the switch whenever the adjacent letter is D.

It follows from (7)–(9) that each physical $K$ has a term for every
admissible switch, a term for each adjacent Dirichlet boundary lying
within the auxiliary interval, and errors exponentially smaller than
a term of least cost among these. The respective moduli are comparable
to $e^{-2c/h}$ for the associated costs $c$. This conclusion uses only
the brackets on the actual lattice, so the auxiliary intervals for
two different $K$'s need not be on the same logarithm sheet.

## 5. Selecting the history

Suppose first that the angular costs of all distinct histories are
different. For $m=1$, (8) yields
$$
 \frac{[f,g]}{[f,u_1][u_1,g]}=K(f,u_1,g).
$$
Its costs consist of the DD options and the RD and DR options $D_0,D_1$,
except for possible omissions of strictly more expensive boundary
options just explained. Thus its modulus is comparable to
$e^{-2C_*/h}$. In detail, the leading term $z$ has modulus bounded below
by $c e^{-2C_*/h}$ for a fixed $c>0$. Every other term has modulus at most
$C e^{-2(C_*+\delta)/h}$ for some common $C,\delta>0$, by the
strict inequalities for the errors and the finite number of costs.
For small $h$ the sum of their moduli is therefore at most $|z|/2$,
so the whole modulus lies between $|z|/2$ and $3|z|/2$.

For $m=2$ put $X=u_1,\ Z=u_2$. The determinant identity gives
$$
 \frac{[f,g]}{[f,X][X,Z][Z,g]}
 =K(f,X,Z)K(X,Z,g)-\frac{1}{[X,Z]^2}.                            \tag{10}
$$
Each crossing now has just one allowed end, and these ends are
opposite. Denote their costs by $U,V$ in position order. By (3) and
(8), the five possible costs on the right of (10) are
$$
\begin{array}{c|ccccc}
  &\mathrm{DDD}&\mathrm{RDD}&\mathrm{DDR}&\mathrm{RDR}&\mathrm{DRD}\\ \hline
  &U+V&D_0+V&U+D_2&D_0+D_2&D_1.
\end{array}
$$
The final term is the subtraction in (10). All omissions from the
product cost strictly more than $\min(D_0,U)+\min(D_2,V)$, and
every product involving an error is exponentially smaller than
that product's largest main term. Again the unique least cost gives
modulus comparable to $e^{-2C_*/h}$. Together with (3) this proves
(2) under the stated distinctness assumption.

## 6. Exclusion of ties almost everywhere

Here we give the endpoint test of [2] in angular coordinates. Work
locally in energy away from the excluded lines and circles. The
crossings and eligible ends vary continuously, with the combinatorial
data fixed. Choose one branch $p$ along the entire physical interval
and continue it from each crossing along the chosen arc (4), translated
as necessary. For a history, write $\epsilon_j=\pm1$ for the sign of
the phase used on interval $j$, taking $\epsilon_j\Im p<0$ for D and
$\epsilon_j\Im p>0$ for R. Thus the sign changes exactly at DD.
Write $z_t$ for the corresponding lifted turn and $p_t$ for the
continued momentum there, a locally constant integral multiple of
$\pi$. Form
$$
 \Phi=i\sum_j\epsilon_j\int_{s_j}^{s_{j+1}}p\,dz
 +2i\sum_{k:\mathrm{DD}}\epsilon_{k-1}
       \left(\int_{s_k}^{z_t}p\,dz-p_t z_t\right).                 \tag{11}
$$
Then $\Re\Phi=\sum D_j-2c$ for the history cost $c$. Indeed on each
switch $\epsilon_{k-1}(p-p_t)=q-q_t$ with the local orientation of
Section 3. This follows from the common sign of growth on the left
of the crossing and the two choices $q=p_0$ or $q=\pi-p_0$.

The phases (11) are holomorphic in $E$. For a detailed justification,
take paths in small neighborhoods of the original paths, with the
branches continued from them. Near the simple turn $z_t(E)$ the local
series for $p-p_t$ is a holomorphic function of $E$ and
$\sqrt{z-z_t(E)}$ vanishing to first order in the square root, by
the cosine expansion and the nonzero derivative of $e^{iz}$.
Consequently the primitive to the turn after subtraction of $p_t$
has order $|z-z_t|^{3/2}$ there, and its derivative at a fixed point
is obtained by integrating $p_E$, whose singularity is integrable.
The turn varies holomorphically by a local logarithm. The subtraction
$p_t z_t$ cancels the upper endpoint motion. At a crossing the real
endpoint motion contributes $i(\epsilon_{k-1}-\epsilon_k)p(s_k)\,ds_k$,
canceled exactly by the lower endpoint motion of the switch if there
is one. Equivalently all crossing endpoints can first be moved to
fixed nearby points by cancellation of path integrals in a regular
neighborhood. Thus $\Phi'$ is given by (11) with $p$ replaced by
$p_E$ and the subtractions deleted.

Choose $\Delta^2=E^2-4\alpha^2$ locally, and set
$$
 \rho=\frac{E+\Delta}{2\alpha},\qquad
 \zeta=e^{ip},\qquad J_0(\zeta)=\frac{\zeta-\rho}{\rho\zeta-1}.
$$
Since $\rho+\rho^{-1}=E/\alpha$ and $\rho-\rho^{-1}=\Delta/\alpha$,
$$
 V=e^{iz}=-\alpha(\zeta-\rho)(\zeta-\rho^{-1})/\zeta,\qquad
 d\log J_0=-\Delta\frac{d\zeta}{\zeta V}.
$$
There are no zeros or poles of $J_0$ on the paths since $V\ne0$.
Differentiating (1) gives $p_E=-1/(2\alpha\sin p)$ and
$2\alpha\sin p\,dp=iV\,dz$ at fixed $E$. Hence
$$
 i p_E\,dz=-\frac{dp}{V}=-\frac i\Delta\, d\log J_0.
$$
Write $Y_a,Y_b$ for the values of $J_0$ at the physical boundaries.
Exponentiating the derivative of (11) yields
$$
 \exp(i\Delta\Phi')=Y_b^{\epsilon_m}/Y_a^{\epsilon_0}.
$$
Indeed crossing powers cancel by the sign rule, and turns contribute
even powers of $J_0(1)=-1$ or $J_0(-1)=1$.

Neither boundary value equals $\pm1$, since $J_0$ is an invertible
fractional linear map and there is no real turning point. Thus equal
derivatives are impossible if just one endpoint sign differs.
If both differ, equality requires $Y_b=\pm Y_a^{\pm1}$. Directly
putting the fractions over a common denominator and using the expression
for $V$ gives
$$
 J_0+J_0^{-1}=\frac E\alpha-\frac{\Delta^2}{\alpha V}.
$$
With $v_a=e^{ia},v_b=e^{ib}$ the positive sign is impossible because
$v_a\ne v_b$. The negative sign requires
$2E v_a v_b-(E^2-4\alpha^2)(v_a+v_b)=0$, a polynomial with nonzero
linear coefficient. Exclude its finitely many roots.

For equal endpoint signs, distinct histories must be the two DD
end choices for $m=1$ or DDD and DRD for $m=2$, by the list in
Section 5. There are two unmatched switches with opposite ends.
Apply the same calculation to $(\Phi_1'-\Phi_2')/2$.
All interval powers are still integers, all crossing powers cancel,
the boundary powers vanish, and each unmatched turn now contributes
an odd power. Therefore
$\exp(i\Delta(\Phi_1'-\Phi_2')/2)=-1$, precluding equality.
This argument also applies when the two switches use different lifts.

Thus differences of distinct phases have nonvanishing derivative
on the remaining charts. Equal real parts occur on sets of planar
measure zero by the implicit function theorem, using a countable
subcover of local charts. This proves (2) almost everywhere.

## 7. Weak convergence

The eigenvalues lie in the disk of radius $1+2\alpha$, by applying
the eigenvalue equation at a coordinate of maximal modulus. Thus
every subsequence of empirical measures has a weakly convergent
further subsequence, with probability limit $\nu$ on that disk.
Its potentials converge locally in the integral of absolute difference
to the potential of $\nu$. Indeed replace $\log|E-z|$ by
$\log\max(|E-z|,\delta)$ for $\delta>0$. The truncated potentials
converge pointwise by weak convergence and are bounded uniformly on
each compact set for fixed $\delta$. The integrated absolute truncation
error on any compact set is at most
$2\pi\int_0^\delta r\log(\delta/r)\,dr=\pi\delta^2/2$
for any probability measure, by integration first in $E$.

The original empirical potentials equal
$N^{-1}\log|\det(EI-H_N)|$. By (2) their almost-everywhere limit is
$\log\alpha+(\sum D_j-2C_*)/\theta$. Hence the potential of $\nu$
equals that function almost everywhere, by uniqueness of limits in
measure on compact sets. Finally
$\Delta_E\log|E-z|=2\pi\delta_z$ in distributions, as follows by
Green's formula outside a circle of radius $\delta$ about $z$ and
letting $\delta$ decrease to zero. The normal derivative term gives
$2\pi$ times the test function at $z$, and the other boundary term
is $O(\delta|\log\delta|)$. Local integrability and the same uniform
bound near the singularity allow integration against $\nu$.
Thus all subsequential limits have the same distributional Laplacian
of their potentials and are equal. Compactness proves weak convergence
of the entire sequence. $\square$

## References

[1] B. Shapiro, *The enigma of locally Toeplitz matrices. I. Discrete
Schrödinger operators with complex potential*, arXiv:2611.09301v2,
especially Sections 6, 7 and 10.

[2] X. Zhang and Z. Cui, *Removing the persistent-tie condition on a proper
circular arc*, supplementary note to the circular-arc problem,
[archived text](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/481d52d9907be4819021c163c67c3261e846805e/turns/phases.md).
