# Ogata quadrature for Hankel transforms

## Problem

$$F(y) = \int_0^\infty db\  f(b)\  J_0(by)$$

It is the 2D Fourier transform of a radial function,
$\int d^2b\  e^{i \vec q \cdot \vec b} f(b) = 2\pi \int_0^\infty db\  b\  J_0(qb)\  f(b)$

Problems with normal quadratures methods: $J_0(x)$ oscillates and decays only like $1/\sqrt{x}$,
so the integral converges by cancellations of the oscillations (mapping $[0,\infty)$ to a finite interval $[a,b)$ moves
infinitely many oscillations to the edge $b$) and Gauss/Chebyshev/GK converge very slowly.

## Change of variable

With $x = b \  y$:

$$F(y) = \frac{1}{y}\int_0^\infty dx \  f(x/y) \  J_0(x)$$

$J_0(x)$ no longer depends on $y$ so one can compute nodes and weights once,
and $y$ only changes the points $b_k = x_k/y$ where $f$ is evaluated.

## The formula

$$\int_0^\infty dx \  g(x) \  J_0(x) \approx \sum_{n \geq 1} w_n \  g(z_n),
\qquad z_n = \frac{\pi}{h}\ \psi\Big(\frac{h \  \xi_n}{\pi}\Big),
\qquad \psi(t) = t\tanh \Big( \frac{\pi}{2} \sinh t \Big)$$

$$w_n = \pi \  \frac{Y_0(\xi_n)}{J_1(\xi_n)}\  J_0(z_n)\ \psi' \Big( \frac{h \ \xi_n}{\pi} \Big)$$

with $\xi_n$ the zeros of $J_0$.

- Small $n$: $\psi(t) \approx \frac{\pi}{2} t^2$, nodes clustered near $x=0$
- Large $n$: $z_n \to \xi_n$ and since $\xi_n$ is a zero of $J_0$, $J_0(z_n)\to 0$ and the terms of the sum become negligible:
  the oscillations are controlled and the sum converges very fast.

For the transform, with $g(x) = f(x/q)$:

$$F(q) = \int_0^\infty db\  f(b)\  J_0(bq) \approx \frac{1}{q}\sum_{n \geq 1} w_n \  f \Big( \frac{z_n}{q} \Big)$$

The same nodes and weights are used for every $f$ and $q$: $f$ is evaluated at $b_n = z_n/q$.

## Two parameters: h and N

On a finite domain N number of points is enought as it control also the grid scaling e.g. $h = \frac{b-a}{N}$

On an infinite domain there is no natural scale and we need a parameter $h$ that provides it.

**$h$ controls the resolution** the spacing of the interpolation nodes (asymptotically). Rescaling $x\to hx$ puts the interpolation nodes at $h\xi_n$, equispaced for large $n$ with step $\approx h \pi$

**$N$ controls the coverage** that is how far the nodes reach. Stopping the sum at $N$ ignores the terms $n>N$. $f$ has to be negligable already.

### How they resolve f

The function $f$ is sampled at $b_n = z_n/q$, $n=1,\dots,N$:
- For $b_n$ near zero, the spacing is set by $h$ and $1/q$: $h$ must be small enough to resolve the behaviour of $f$ at small $b$
- The last point $b_N = z_N/q$ is set by $h$ and $N$: $f$ must be negligible beyond it, otherwise the truncation error is large


## Notes

- Default $h = 10^{-3}$ with 1000 zeros so that $hN = 1$. It works when $f$ decays fast and the convergence comes from $f$, not from $\psi$. If $f$ decays slowly or is asymptotically constant, increase $N$ to cover more or at fixed $N$ increase $h$.
- 
- Small $q$: $f$ is sampled at large $b$, so it must be negligible before $x_N/y = x_{1000}/y$ ($N$ coverage matters)
  Large $q$: $f$ is sampled near $b = 0$ ($h$ spacing matters)

### Convergence

Let $S_N(h)$ be the sum truncated at $N$ terms and $S_\infty(h)$ the full series. The error splits as

$$|F - S_N(h)| \le |F - S_\infty(h)| + |S_\infty(h) - S_N(h)|$$

where the first term is the discretization error ($\sim e^{-c/h}$) and the second the truncation error.
The truncation is small only if $hN \gg 1$ (when the nodes reach the zeros of $J_0$), or if $f$ is already negligible after $z_N/q$.

- **The two limits**: at fixed $h>0$, $N \to \infty$ gives $S_\infty(h)$; then $h \to 0$:
  $$\lim_{h \to 0} \lim_{N \to \infty} S_N(h) = F$$
- **Order cannot be swapped**: at fixed $N$, $h\to0$ makes all nodes collapse to 0
  ($z_n \approx h \ \xi_n^2/2 \to 0$, $w_n \propto h$), so $\lim_{h \to 0} S_N(h) = 0$ and
  $\lim_{N \to \infty} \lim_{h \to 0} S_N(h) = 0 \neq F$.
- **No joint limit**: the result depends on how $(h,N)\to(0,\infty)$
- **Limit along a path** $N=N(h)$: it exists and equals $F$ whenever
  $$ h \  N(h) \xrightarrow{h \to 0} \infty$$
  e.g. $N = 1/h^2$, while $N = 1/h$ ($hN = 1$) is not enough in general if $f$ doesn't decays fast enough.

  So given $N$ or $h$, choose the other accordingly.

### Error estimate

The algorithm is not adaptive: nodes are fixed. The accuracy can be estimated by
- computing the result with two values of $h$ (e.g. $h$ and $h/2$)
- comparing the sums with $n$ and $n+m$ nodes

The first checks the discretization error, the second the truncation error. In theory one should check both.

**$h$ vs $h/2$** If both results are converged in $N$ (truncation negligible), they differ only by the discretization error, and decreasing $h$ would negligiably spoil the convergence in $N$.

Report $R(h/2)$ and use $|R(h)-R(h/2)|$ as a conservative error estimate, it's a true estimate for $R(h)$. In principle this can fail: $R(h/2)$ may no longer be fully converged in $N$ if the integrand is not negligable there. So first one should check that each result is stable in $N$ ($N$ vs $N+m$ truncation error), and only then compare $h$ and $h/2$ (discretization error).

1. $R(h)$: compare $N$ and $N+m$ terms, if it is stable then $E_{truncation}(h,N) \approx 0$
2. $R(h/2)$: compare $N$ and $N+m$ terms, if is it stable then $E_{truncation}(h/2,N) \approx 0$
3. Then compare $R(h)$ and $R(h/2)$ so that now the error has only the discretization part $|R(h)-R(h/2)| \approx E_{discretization}(h)$

**Choosing $h$ at fixed $N$.** When $h$ changes, the two errors move in opposite directions.

At larger $h$: the nodes reach the zeros of $J_0$ faster, so the truncation error decreases.
While the discretization error $\sim e^{-c/h}$ increases.
In general the total error has a minimum in $h$.

## Arbitrary order $\nu$

Same formulas for $J_\nu$, $\nu \ge 0$

$$w_n = \pi  \frac{Y_\nu (\xi_n)}{J_{\nu+1 }(\xi_n)}  J_\nu(z_n) \psi' \Big( \frac{h  \xi_n}{\pi} \Big)$$

## Zeros of $J_\nu$

Tabulated only for $\nu = 0, 1$
Computed with the following procedure:
- starting from the McMahon expansion (as in DLMF 10.21.19), taking the first 4 terms, with $\mu = 4\nu^2$ and $a = (m + \frac{\nu}{2} - \frac{1}{4} ) \pi$ (relative error $\approx \cdot10^{-3}$ for the first zero of $\nu=0$, worst case)
- refined with Newton's method $x_{k+1} = x_k - J_\nu(x_k)/J_\nu'(x_k)$, with $J_\nu'(x) = \frac{\nu}{x}J_\nu - J_{\nu+1}$ (as in DLMF 10.6.2), stopping when step is $< 10^{-12} x$ ($10^{-3}$ worst zero to $10^{-12}$)


## Overflow of $\psi'$

For $t > 6$, $\psi'$ becomes NaN. Since $\psi'(t) = 1$ at double precision already at $t = 6$,I put $\psi' = 1$ for $t \ge 6$

## Error estimates and adaptive integrator

- truncation: $E_{trunc} = |S_N(h) - S_{N/2}(h)|$
- discretization: $E_{disc} = |S_N(h) - S_N(h/2)|$, has only discretization component only if $S_N(h/2)$ has converged in $N$

Adaptive integrator starts from $h = 10^{-2}$, $N = 1000$, then if a sum is not converged in $N$ it doubles $N$, otherwise if $E_{disc}$ is too large it halves $h$, otherwise it returns $S_N(h/2)$.
Tolerance set as in the course tests for relative one $toll_{rel} = 10^{-10}$  and $toll_{abs} = 10^{-13}$, few order less for when the integral $I \approx 0$

## References

- NIST DLMF, https://dlmf.nist.gov, §10.21 and §10.6