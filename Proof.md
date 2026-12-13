# Strict comparison at a rational exponent

Let $g=5827/5000$, $p=g+1$. In the scalar convention $-\Delta-V$,
$V\ge0$, we prove

$$L^{(1)}_{g,2}<L^{cl}_{g,2}=1/(4\pi p)
 <1.0000063 L^{cl}_{g,2}<L_{g,2}.$$

The last strict comparison holds already for the lowest band of the
potential in this directory. All finite numerical inequalities below use
the accompanying Python programs, not the discovery procedure.

## Geometry and continuum transfer

Take reciprocal generators $b_1=(1,0), b_2=(1/2,\sqrt3/2)$ and put
$\theta_i=b_i\cdot x$. The real cell has area $A=8\pi^2/\sqrt3$.
In `fourier`, a row `[m,n,c]` means coefficient $c/10^{12}$ of
$\exp(i(m\theta_1+n\theta_2))$ in **positive** $V$. Missing entries are
zero. Opposite coefficients agree, so a pair is a cosine with twice that
coefficient. Positivity is proved below. We use the whole reciprocal
parallelogram $k=(s b_1+t b_2)/2$, $-1\le s,t\le1$, with uniform
probability measure. No symmetry reduction is assumed.

Write $B=\mathbb E_k(-e_1(k))_+^g$ for the first-band moment and
$D=\mathbb E_\theta V^p$ for the real-cell **mean**. Frank, Gontier and
Lewin, *The periodic Lieb-Thirring inequality*, arXiv:2010.02981v2,
(1.2), (1.4) and Theorem 1.1, apply with their potential equal to $-V$.
Indeed their trace per unit area is the sum of band means divided by $A$,
since the reciprocal area is $(2\pi)^2/A$. Equivalently, Dirichlet
restriction to growing boxes, extension of trial functions by zero and
truncation of the potential to those boxes give the continuum inequality
before passage to their thermodynamic limit. Dropping all higher bands,

$$L_{g,2}/L^{cl}_{g,2}\ \ge\ \frac{\sqrt3\,p B}{2\pi D}.$$

## A polynomial minorant on every fiber

The ordered `modes` are indices of cell-normalized plane waves. `trial`
rows `[i,j,vector]` specify the vector coefficients of $T_i(s)T_j(t)$
divided by $10^{10}$ in a real trial field $u$, with $T_i$ the Chebyshev
polynomials of the first kind. Set $N=u^Tu$, $E=-u^TH(k)u$.
The matrix of $-H$ is the convolution by the stored coefficients minus
the diagonal $a^2+ab+b^2$ at $a=m+s/2,b=n+t/2$. This is an exact
compression, not an approximation whose omitted spectrum needs bounding.

Put $c=67/100$, $q=g/(g-1)$. Rayleigh–Ritz gives $E\le N(-e_1)_+$.
Maximizing the right side below over $N\ge0$ with $E$ replaced by
$N(-e_1)_+$ proves

$$(-e_1)_+^g\ge c^{g-1}\{gE-(g-1)cN^q\}.$$

Thus neither division by a varying norm nor interpolation of an eigenvalue
is required. For $z=N-1$ the sum of absolute Chebyshev coefficients is
checked at most $1/10$, so $|z|\le1/10$. Taylor's theorem gives

$$N^q\le 1+qz+q(q-1)z^2/2+q(q-1)(q-2)z^3/6+100z^4,$$

since $7<q<7.1$ and $7.1\cdot6.1\cdot5.1\cdot4.1(1.1)^4/24<100$.
The checker integrates the resulting polynomial exactly. Specifically
$2T_iT_j=T_{i+j}+T_{|i-j|}$, and the uniform mean of $T_i$ is zero for
odd indices and $1/(1-i^2)$ otherwise. `weight` inserts powers 0, 1 or
2 of the coordinate using the same identity. `accumulate` omits the two
factors of 1/2, hence the norm divisor $4\cdot10^{20}$ and the extra
factor 4 for `square`. `average_product` contracts two copies of the
one-dimensional Gram matrix, clearing its denominators by twice the LCM
of the even-index moment denominators. Symmetry permits doubling the
off-diagonal terms of the energy. After checking the mean bracket is
positive, a lower bound for $c^{g-1}$ is used.

## Certified real-cell quadrature

`constants` uses Machin's identity and alternating series for $\pi$,
squaring for $\sqrt3$, and integer powers for the fractional constants.
Use $U=10^{18}$, $M=512$. On the uniform $M^2$ grid in the angles,
`cosines` reduces to the first quadrant. Its degree-28 polynomial is also
the degree-29 Taylor polynomial, with error below $2^{30}/30!<1/U$.
The argument error is below $1/U$ and truncation costs at most $1/U$.
Sines are shifted cosines. Thus each table entry errs by at most $3/U$.
`grid_values` forms the real Fourier sum by two integer contractions.
Each cosine of a sum incurs at most $12/U+18/U^2$ error; the coefficient
sum is below 3. Including the final floor, 100 units more than suffice.

Every grid value is certified above $1/50$. Each pure second derivative
is bounded by 7 by the absolute Fourier sums. Linear interpolation on
an interval of length $h$ costs at most $7h^2/8$; successive interpolation
in each variable gives $V>1/50-14(2\pi/M)^2/8>0.019$ everywhere.
In either angle alone allow imaginary part at most $1/20$. Pairing
opposite frequencies, the real part changes by at most $7/400$, since
$\cosh y-1\le y^2$ for $|y|\le14/20$. Also $|V|<6$ by the cosine bound
$|\cos(x+iy)|\le\cosh y<2$. Thus the principal power is analytic there
and bounded by $6^3=216$. Shifting the Fourier coefficient contour gives
$216e^{-|j|/20}$ as a bound in that coordinate. The grid mean aliases
only nonzero multiples of $M$ into its error. Summing the geometric
series and telescoping the two averaging operations gives total error
at most $4\cdot216/(10^{10}-1)$, since $e^{M/20}>(2.7)^{25}>10^{10}$.
No simultaneous complex shift is needed.

For each upper grid sample $x$ in real units choose $j$ with
$y=x2^{-j}\in[1/2,1]$. Write $\alpha=g-1$. Evaluate
$x^2 2^{j\alpha} y^\alpha$ from above: use the upper endpoint for
$2^\alpha$ for nonnegative $j$, the lower for negative $j$. In
$y^\alpha=1-\sum_{n\ge1}d_n(1-y)^n$, all $d_n$ are positive,
$d_1=\alpha$, $d_n/d_{n-1}=(n-1-\alpha)/n$ for $n\ge2$.
Discarding terms after 20 and rounding the coefficients, gap and Horner
loss down gives an upper bound. The gap is rounded down by taking the
ceiling of the reduced value in units of $1/U$ before subtraction.

The run bounds $B\ge0.615287179546$, $D\le0.367277232403$ and the
normalized ratio from below by $1.000006332742$ (outward rounding).

## The independent one-state test

Set $a=1+2/g=15827/5827$ and $b=a+1$. Let $Q$ denote the positive
radial ground state of $-\Delta Q+Q=Q^a$. We use the existence of the
sharp interpolation optimizer and uniqueness of the positive finite-energy
solution, as in R. L. Frank, *Ground states of semi-linear PDEs*,
Theorems 1.1 and 1.2 (https://www.math.lmu.de/~frank/luminy140202.pdf).
In particular $Q$ minimizes $(\|\nabla u\|_2^2+\|u\|_2^2)/\|u\|_b^2$:
minimizing first over dilations gives the interpolation quotient times a
constant, and amplitude normalization gives the displayed equation.
By scaling a negative first eigenvalue to $-1$ and applying Hölder to
its eigenfunction, $\|V\|_p$ is at least that minimum, attained with
$V=Q^{a-1}$ (test with $Q$). Testing the equation with $Q$ therefore gives

$$L^{(1)}_{g,2}=1/\int Q^b=1/(2\pi I),\qquad I=\int_0^\infty rQ(r)^b\,dr.$$

It suffices to show $I>2p=4.3308$.

### Shooting bracket

Solve $u'=v$, $(rv)'=r(u-u^a)$, $v(0)=0$, for initial values
$u(0)=2.2503916229167\ \pm10^{-11}$. The interval checks below certify
positivity up to $R=13.5$ for both endpoints. At the lower endpoint
$0<u(R)<0.01$, $|v(R)|<0.9u(R)$. Hence the decreasing mechanical energy
$v^2/2-u^2/2+u^b/b$ is negative (its derivative is $-v^2/r$).
At the upper endpoint $27v(R)<-28u(R)$. Thus $w=\sqrt r\,u$ has
$w'(R)<-w(R)$ and $w''=(1-1/(4r^2)-u^{a-1})w\le w$ while positive.
Comparison with the solution of $y''=y$ with identical data forces a
finite zero.

Attaining negative energy before the first zero and reaching a first zero
are disjoint open conditions on the starting value. Indeed a first zero
is transverse by uniqueness, and one may extend the force using
$|u|^{a-1}u$; continuous dependence at zero follows from the integral
equation below. Energy bounds prevent finite blowup. Connectedness gives
a starting value in the bracket with neither event. Its solution decreases
strictly: it starts decreasing, and a first stationary point would require
$u\le1$ and negative energy. Its limit must be zero: a limit other than
0 or 1 contradicts $(rv)'=r(u-u^a)$, and limit 1 contradicts nonnegative
energy and convergence (the speed would stay bounded away from zero).
For large radius $\Delta u\ge u/2$; comparison with a multiple of
$e^{-r/2}$ gives exponential decay by the maximum principle. Integrating
the radial equation then gives the same type of decay for the derivative
($rv$ has limit zero by convergence). Thus uniqueness identifies this
solution with $Q$. Integrating the entire initial bracket to radius 4
gives $I\ge4.330830766763$ even after discarding the positive tail.

### Why the Taylor enclosures work

`one_state.py` uses closed intervals in units of $10^{-32}$. Products
use all endpoint combinations and floors/ceilings, reciprocals require
positivity. `power` multiplies the square by factors for 110 binary digits
of $a-2$, enclosing each repeated square root by integer square roots.
The remaining exponent is between 0 and $2^{-110}$, hence its factor
lies between 1 and the last root, in either order.

At the origin use step $h=1/8$ and complex disk radius $1/4$. With
$F(u)=u-u^a$, the integral equation is
$u(z)=u(0)+\int_0^z t^{-1}\int_0^t sF(u(s))\,ds\,dt$.
On $|u-u(0)|\le0.7$ the principal power is analytic, $|F|\le30$,
and the displacement is at most $30/64<0.7$. This gives the analytic
solution by contraction there ($|F'|\le28$ and the integral factor is
$1/64$). Also $|v|\le30/8$.

Subsequently $h=1/64$, $r_0=i/64$, $i\ge8$, and the complex radius is
$H=4h$. Let $l,U_0$ bound the starting value and $S$ bound the absolute
starting slope. Within half the true starting value of that value,
$|F|\le20U_0$ since $U_0<2.3$ and $|u|\le1.5U_0$. Integrating $(rv)'$
along radial segments bounds the speed by

$$K=\frac{iS+(i+4)20U_0/16}{i-4}.$$

The code checks $HK<l/2$. Consequently analytic continuation fills the
disk: no first exit is possible, the slope stays bounded, and neither
the singular radius nor the power cut is reached. This also proves
positivity between real nodes. Here $K<8l$, $|u|<4$, so each of
$u,v,u^{a+1}$ is bounded by 256 on the disk, also at the origin.

Expand in $t=(r-r_0)/h$. For coefficients $u_n,v_n,P_n$ of $u,v,u^a$,
put $F_n=u_n-P_n$. Then $n u_n=h v_{n-1}$ and at positive centers
$in v_n=h(iF_{n-1}+F_{n-2})-n v_{n-1}$, with negative subscripts zero
(here $in$ means the product of the index and the degree). At the origin
$(n+1)v_n=hF_{n-1}$. From $uP'=aPu'$,
$n u_0 P_n=\sum_{j=1}^n((a+1)j-n)u_jP_{n-j}$.
The integral uses the convolution for $uP$ through degree $d-1$, each
term weighted by $h^2(i/(n+1)+1/(n+2))$ with $i=0$ at the origin.
For radius $\rho=2$ or 4 in $t$, Cauchy's estimate bounds the tail after
degree $d$ by $256/((\rho-1)\rho^d)$. For the integral starting its
tail one degree earlier multiply by at most $\rho h(r_0+h)$, below 4
on the integration range. The common numerator 10000 safely covers both.
Orders are 90 and 42 respectively. No shooting monotonicity is assumed.

## A rational interval

For $0\le\delta\le3/10^6$, Jensen gives $B_{g+\delta}\ge B^{1+\delta/g}$,
and $D_{g+\delta}\le3^\delta D$. Since $B>0.6$, the normalized witness
ratio remains above $1.0000063\cdot5^{-\delta}>1$ (use $\log5<2$ and
$e^{-x}\ge1-x$). The one-state ratio to the semiclassical value cannot
increase: for $\delta>0$ integrate the first-eigenvalue estimate for
$(V-t)_+$ against $t^{\delta-1}dt$. By min-max the binding energy there
is at least $(|\lambda_1|-t)_+$. The beta integrals give the factor
$\mathrm B(\delta,g+2)/\mathrm B(\delta,g+1)=(g+1)/(g+1+\delta)$,
exactly the change in the semiclassical value. Thus the strict ordering
persists on $[1.165400,1.165403]$.
