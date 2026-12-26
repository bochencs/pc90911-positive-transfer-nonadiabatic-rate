# Positive imaginary-time transfer and local estimation of a golden-rule rate

## 1. Scope and prescription

The unknown in PC-90911 is a density of energy differences. Estimate the **whole positive spectral measure** using open imaginary-time paths. Then use a positive local estimator to read off the density at resonance. This separates the sampling problem from the issue of discrete spectral lines. The same estimator works on either side of the Marcus maximum and does not locate a saddle, a branch point or a crossing seam as part of the quantum computation.

There is a computational cost. The transfer matrices can grow exponentially in the number of coupled degrees of freedom. Spectral resolution and rare transitions can require high precision. I claim absence of a sampling sign problem and exact removal of spectators. I make no claim of polynomial work or uniformly small variance in the active system. The procedure estimates the golden-rule coefficient only.

Let \(H_i=T+V_i\), with real scalar potentials, and \(Z_0=\operatorname{Tr}e^{-\beta H_0}\). Use a finite box if needed and assume a finite reactant partition function. First remove every independent block on which both Hamiltonians agree. The proof of this step is below. Define \(w=(E_1-E_0)/\hbar\) and let \(\nu\) be its distribution under the two-energy measurement law
\[
 \nu(dw)=\sum_{i,j}\frac{e^{-\beta E_{0i}}}{Z_0}
   |\langle u_{0i},u_{1j}\rangle|^2
   \delta_{(E_{1j}-E_{0i})/\hbar}(dw).                            \tag{1}
\]
Use the spectral resolution for continuous energies. For example, the second spectral projection is evaluated in the vector \(u_{0i}\). This normalized positive measure satisfies
\[
 C(z)=c_{ff}(z)/Z_0=\int e^{-zw}\nu(dw).
\]
The identity holds wherever the trace converges absolutely. For dissociative products the endpoint product trace at \(z=\beta\hbar\) can be infinite in open space. Interpret the moments first in a box. The rate statistic uses the normalized reactant and the probability law (1) even in this case. With a smooth density at zero, the rate divided by \(|\Delta|^2\) is \(2\pi\nu'(0)/\hbar^2\), where \(\nu'\) denotes density with respect to frequency. A finite bound system has recurrences. A line resolution or short-time convention is then essential, as the question recognizes in benchmark 3.

Use a frequency resolution \(\eta>0\) and a fixed frequency \(r>0\). My rate estimate divided by \(|\Delta|^2\) is
\[
 \boxed{\displaystyle
 \frac{1}{\hbar^2}\min_{c\in\mathbb R} J(c),\qquad
 J(c)=\frac{\sqrt{2\pi}}{\eta}
    \int \exp\left[-\frac{w^2}{2\eta^2}-cw+\frac{r^4c^2}{2\eta^2}\right]\nu(dw).
 }                                                                 \tag{2}
\]
All exponents are dimensionless. The parameter \(c\) compensates for a local exponential slope of the density. The last term regularizes sparse spectra and suppresses the adjustment when the resolution is already very fine. This Gaussian-windowed statistic exists for every real \(c\), even when \(C(c)\) diverges. Its computation uses only measured frequencies and nonnegative probabilities. In particular it requires no fit to a free energy, no evaluation of \(C\) outside its convergence strip, and no negative propagation time.

For any trial \(c\), normalize the positive terms inside the integral and write \(m_c,v_c\) for their mean and variance of \(w\). The first two derivatives of \(\log J\) are
\[
                r^4c/\eta^2-m_c,\qquad r^4/\eta^2+v_c.
\]
The first derivative is strictly increasing and crosses zero. A bracket can be doubled and bisected. Coercivity follows by restricting the integral to any bounded interval of positive measure. For fixed \(\eta,r\), weak convergence of spectral probabilities implies convergence of (2). Indeed the integrands and their first derivatives are bounded continuous functions of \(w\), uniformly on compact \(c\)-sets. Strict convexity brackets all minimizers in a common finite interval once the measures are close enough.

At a continuum point with continuous positive density, take \(\eta\downarrow0\) after the spectrum has converged. Then \(J(0)\to 2\pi\nu'(0)\) and \(m_0=O(\eta)\) by Gaussian localization. Strong convexity bounds \(\log J(0)-\min_c\log J(c)\) by \(\eta^2m_0^2/(2r^4)\). This proves consistency. If the density vanishes continuously there, positivity and \(J(0)\to0\) suffice. This limit differs from narrowing the window around an isolated spectral line at fixed volume.

## 2. Sampling and the temperature convention

Here are details of the imaginary-time estimator of (1). Take an active spatial box and position quadrature, with positive weights. At inverse-energy step \(0<t\le\beta\), a primitive link in mass-scaled coordinates is
\[
 B_i(x,y;t)=(2\pi\hbar^2t)^{-f/2}
 \exp\left[-\frac{|x-y|^2}{2\hbar^2t}-\frac t2(V_i(x)+V_i(y))\right].
\]
Include square roots of the endpoint quadrature weights. Generate an open path by multiplying links. One may integrate intermediate beads by positive quadrature or sample them. For example, split at the middle bead \(z\) and let \(B_i^{1/2}(x,z)\) denote the open half-path kernel. The superscript here denotes half the propagation time. A midpoint quadrature with nodes \(z_k\) and weights \(d_k>0\) gives a positive semidefinite transfer
\[
                 M_i=\sum_k d_k B_i^{1/2}(\cdot,z_k)B_i^{1/2}(\cdot,z_k)^* .
\]
One option samples each midpoint uniformly in its own grid cell with weight equal to the cell volume. A common random shift of the grid is also unbiased in each cell. With more intermediate beads the half-path kernels themselves can be sampled by Brownian bridges or iterated quadrature. Use the same approximate half kernel on the two sides of the product. At finite sampling effort the product can have bias. Refinement of the half kernels removes that bias.

Use **full-rank** transfers on a common endpoint grid before numerical energy cutoffs. In particular the direct primitive Gaussian is strictly positive definite for distinct grid sites. Its free part has a strictly positive Fourier transform, and the other factors are positive diagonal scalings. In bath.py the shifted half-link matrix is invertible because a common displacement of the second grid changes the free Gaussian matrix only by invertible diagonal row and column scalings. This follows by expanding the squared distance. Thus the sampled Gram matrix is positive definite. For any other midpoint method one can ensure full rank by mixing in a fraction \(\delta>0\) of the Gram matrix from unshifted primitive half-links on the endpoint grid. Take \(\delta\downarrow0\) during refinement.

For eigenpairs \((b_{ij},u_{ij})\) of \(M_i\), assign the energies \(-\log b_{ij}/t\). Normalize the reactant weights \(b_{0i}^{\beta/t}\), sample \(i\), then sample \(j\) with the squared overlap in (1). Alternatively sum either conditional distribution exactly. For integer \(P=\beta/t\) and \(l=0,\ldots,P\), the Laplace moments of the discrete distribution are exactly
\[
 \int e^{-l t\hbar w}\nu_P(dw)=
 \frac{\operatorname{Tr} M_0^{P-l}M_1^l}{\operatorname{Tr} M_0^P}.
\]
The right side is the closed positive two-surface path integral. Noninteger \(\beta/t\) can be handled by the same spectral weights. A constant offset in \(V_1\) only shifts \(w\).

The diagonalizations and overlap squares are deterministic linear algebra. Path sampling uses real nonnegative kernels, and every sampled transition contributes a nonnegative number to \(J(c)\). There is no estimator obtained by dividing an oscillatory average by a small mean sign. Cancellation within a deterministic eigensolver can require extra arithmetic precision.

One explicit refinement protocol starts on bounded boxes with continuous bounded potentials. For fixed step and grid, the strong law gives entrywise convergence of the sampled matrices. Spectral projectors at isolated groups of eigenvalues then converge. Summing overlap weights within degenerate spaces makes the output independent of the eigenbasis. With positive cell quadrature the piecewise constant kernel approximations converge in Hilbert–Schmidt norm for fixed step. Products of two such kernels converge in trace norm. The continuum link limit follows by the Brownian bridge formula. The exponential potential weights converge on continuous paths by Riemann summation and are bounded by the exponential of the lower potential bound. On a bounded box one may use killed paths and the free-kernel bound. Applying this to half-time kernels and composing gives trace-norm convergence at fixed positive total time. Consequently the isolated low-energy spectral projectors converge and the discarded reactant thermal mass tends to zero. For each retained reactant state the total final spectral weight tends to one as the final cutoff increases. For open products the same argument uses weak convergence of the final spectral distribution, obtained from convergence of its positive heat transforms and unit mass. One may first expand the box with Dirichlet boundary and use monotone convergence of killed path kernels at each fixed positive time. A trace-class reactant Gibbs operator controls the reactant tails. These limits justify (1)–(2) in the usual finite-volume or scattering settings. They do not assert convergence at fixed computational cost as volume grows.

### One bead and the classical limit

Use a maximum imaginary-time bead spacing independent of temperature and of the number of spectators. For example form a nominal number of beads \(P=\lceil\beta\hbar/t_*\rceil\) with \(t_*>0\) fixed in time units. On the nominal closed path retain only primitive matrix entries that can occur as a link on a closed \(P\)-step walk. This leaves all integer Laplace moments unchanged. Since every primitive entry is positive, every entry can occur for \(P\ge2\). Use the open-path transfer above in that case, with refinement as needed. For \(P=1\) only diagonal entries can occur. With quadrature weights \(d_x\) the retained entries are
\[
 d_x (2\pi\hbar^2\beta)^{-f/2}\exp[-\beta V_i(x)] .
\]
The same spectral rule then samples \(x\) with weight proportional to \(d_x e^{-\beta V_0(x)}\). The common diagonal factors cancel in the energy gap. Thus for \(0\le\lambda\le\beta\) its generating function is
\[
 \frac{\int e^{-(\beta-\lambda)V_0(x)-\lambda V_1(x)}\,dx}
      {\int e^{-\beta V_0(x)}\,dx}.
\]
This is the positive spectral law of the multiplication operators \(V_0,V_1\) with the common free diagonal factor canceled. Draw the classical gap \((V_1-V_0)/\hbar\) on this bead and take the point-density limit of (2). One may use the coarea integral directly instead of a finite histogram width.

For all sufficiently small \(\beta\) the result is exactly
\[
 \frac{k_{\rm cl}}{|\Delta|^2}
  =\frac{2\pi}{\hbar}\,
    \frac{\int e^{-\beta V_0(x)}\delta(V_1(x)-V_0(x))\,dx}
         {\int e^{-\beta V_0(x)}\,dx}.                              \tag{3}
\]
This requires only existence of the classical density at the crossing, for example a regular seam with finite continuous coarea density. All components of a multiple crossing contribute. The classical limit is built into the one-bead discretization. It concerns the stated estimator as temperature increases at fixed nominal time resolution. No exchange of the fully converged quantum and high-temperature limits is needed. Take \(t_*\) below the shortest benchmark interval, for example \(0.05\) in benchmark 1. In the semiclassical scaling at fixed nonzero \(\beta\hbar\), use a spacing smaller than that interval and refine the transfer.

### Uncoupled degrees of freedom

If \(H_i=H_i^{\rm act}\otimes I+I\otimes H_{\rm spec}\), the common spectator Hamiltonian gives the same incoming and outgoing energy with probability one. The law (1) is convolved with \(\delta_0\). This includes degenerate levels by the spectral theorem. Identical spectator links give the same result at finite resolution. In (3) the spectator partition function cancels. In the sampler remove each common independent block before choosing the active mesh, linewidth and random draws. Equivalently condition on active variables and sum the spectator transition law to one. This makes the finite-sample active estimator identical path by path, including its variance, for any number of normalizable spectators. The argument allows interacting or anharmonic internal spectator Hamiltonians.

## 3. Semiclassical limits including a branch cut

Here is a sufficient-condition result for (2). It allows an arbitrary positive work spectrum, including line spectra. In particular the regularity assumptions apply to the **short-time** correlation. Global decay before recurrences is unnecessary. The argument verifies the hypotheses explicitly for benchmark 3 below.

Use fixed reference units and a large action scale \(s\), so the exponential in the short-time correlation is \(e^{sF(z)}\). With physical units \(sF=-\phi/\hbar\) and \(z\) has units of time. Assume the following isolated stationary-action or simple branch-point situation.

* In the stationary case, \(C_s(z)=A_s(z)e^{sF(z)}\) near a real \(a\), with \(F'(a)=0,\ F''(a)>0\). The measure tilted at \(a\) is finite. The functions are analytic in a fixed neighborhood, real on the real axis, and \(A_s(z)/A_s(a)\) is uniformly bounded there, with \(A_s(a)>0\).
* In the branch case the first obstructing real branch is \(b\), with \(F'(b)>0\). Locally on the slit disk,
\[
 C_s(z)=(z-b)^{-1/2} A_s(z)e^{sF(z)}
\]
with the cut extending left and with the same analytic amplitude assumptions at \(b\). A finite tilted measure exists at \(c_0=b+1/s\). In the stationary case put \(c_0=a\).

For the exact factorizations, finiteness of the tilt follows if \(C_s\) continues analytically along the real axis from the interior of its convergence strip up to and including \(c_0\). Indeed at any interior point \(d\) the even Taylor sum at displacement \(h\) equals \(\int \cosh(hw)e^{-dw}\nu_s(dw)\) by nonnegative summation. This gives finite exponential moments on both sides for \(|h|\) less than the radius of analyticity at \(d\). A finite chain of overlapping disks along the real segment gives the claim.

These are local nondegeneracy and analyticity hypotheses for the ordinary separated instanton formulas. The factorization can include analytic lower-order corrections absorbed into \(A_s\). A quantitative version for approximate factorizations is given below. A coalescing saddle and singularity would require a different uniform approximation. There is no general assumption that an arbitrary anharmonic system always has a single such instanton.

Choose \(\sqrt{\log s}\ll\eta_s\ll\sqrt s\) in frequency units, for example a positive affine function of \(\log s\). The physical energy width \(\hbar\eta_s\) then tends to zero under the usual scaling \(\hbar\propto1/s\). Keep \(r\) fixed. After transfer convergence the minimum in (2) is asymptotic to
\[
 \begin{array}{ll}
 A_s(a)e^{sF(a)}\sqrt{2\pi/(sF''(a))},&\text{stationary},\\[2mm]
 A_s(b)e^{sF(b)}\sqrt{4\pi/(sF'(b))},&\text{branch}.
 \end{array}                                                       \tag{4}
\]
In particular if \(C_s=\Theta^{-1/2}e^{-\phi/\hbar}/Z_0\), the branch amplitude is \(1/(Z_0\sqrt{\Theta'(b)})\). Also \(sF'(b)=-\phi'(b)/\hbar=\mathcal E_{\rm BP}/\hbar\), giving exactly the required branch-point prefactor after multiplication by \(|\Delta|^2/\hbar^2\). The first formula likewise has the stationary-action prefactor.

### Proof

Write \(\eta=\eta_s\). For real bounded \(u\), put \(c=c_0+u/\eta\). Completing the square in a Gaussian Fourier transform gives
\[
 J(c)=e^{r^4c^2/(2\eta^2)+u^2/2}
       \int_{\mathbb R} C_s(c_0+it)e^{-\eta^2t^2/2-i u\eta t}\,dt .   \tag{5}
\]
For instance a single frequency contributes a factor
\(\exp[-(w+u\eta)^2/(2\eta^2)]\) in the integral, which verifies the sign. The integral representation is used only to prove the limit. The algorithm never evaluates it.

For any fixed small \(t_0>0\) the part \(|t|\ge t_0\) is negligible on the scale (4). Indeed \(|C_s(c_0+it)|\le C_s(c_0)\) by positivity. The latter equals the leading exponential times its amplitude, times at most \(O(\sqrt s)\) in either case. The Gaussian tail decreases faster than any inverse power of \(s\). This is why distant recurrences cause no problem.

At a stationary point shrink \(t_0\) so \(\operatorname{Re}F(a+it)\le F(a)-\kappa t^2\) with \(\kappa>0\). On the scale \(t=y/\sqrt s\) the Gaussian and phase factors inside (5) approach one uniformly on bounded \(y,u\). The normalized amplitude has the same property by Cauchy's estimates. Gaussian domination gives the first line of (4) for the integral, uniformly on bounded \(u\)-sets.

At a branch point one can deform the local line to the two sides of the negative real cut without requiring quadratic decay. In a smaller fixed disk, Cauchy's estimates give \(|A_s(z)/A_s(b)|\ge1/2\). Apply \(|C_s(c_0+it)|\le C_s(c_0)\) and divide the logs by \(s\). Passing to the limit for fixed small \(t\) gives \(\operatorname{Re}F(b+it)\le F(b)\), since the square-root factor contributes only \(O(\log s)/s\). Also \(\operatorname{Re}F'(z)\ge F'(b)/2>0\) in a sufficiently small disk.

Take the rectangle from \(c_0\pm it_0\) to \(b-d\pm it_0\), with \(0<d<t_0/2\) fixed. On each horizontal side \(\operatorname{Re}F(z)\le F(b)+O(1/s)\). On the left vertical boundary it is at most \(F(b)-dF'(b)/2\). The additional multiplier
\[
 \exp\left[\eta^2(z-c_0)^2/2-u\eta(z-c_0)\right]
\]
has modulus at most \(\exp(o(s))\) on the rectangle and at most \(\exp(-\kappa\eta^2+O(\eta))\) on the horizontal sides for some fixed \(\kappa>0\). The latter bound decreases faster than any inverse power of \(s\). Thus all connecting segments are negligible. The small circle at the branch point vanishes by integrability. The two boundary values of the inverse square root give the positive cut integral
\[
 2\int_0^d x^{-1/2} A_s(b-x) e^{sF(b-x)}
       \exp\left[\tfrac12\eta^2(x+1/s)^2+u\eta(x+1/s)\right]\,dx .
\]
Here \(s[F(b-x)-F(b)]\le-\kappa' sx\) for some \(\kappa'>0\). The extra exponent is bounded by \(o(1)+o(s)x\) uniformly on \([0,d]\) for bounded \(u\). Substitution \(x=y/s\) and dominated convergence give the second line of (4), since \(\int_0^\infty y^{-1/2}e^{-F'(b)y}dy=\sqrt{\pi/F'(b)}\).

In both cases the ratio of \(J(c_0+u/\eta)\) to (4) converges to \(e^{u^2/2}\), uniformly for \(|u|\le1\). The endpoints thus exceed the value at zero. Convexity puts the global minimum inside this interval, proving (4). In particular a finite-sample or discretized implementation can refine for each \(s\) before increasing \(s\). Uniform relative error tending to zero on this interval suffices for a joint limit. The proof does not guarantee adequate accuracy at fixed grid size as actions diverge.

### Approximate factorizations

Here is one sufficient error estimate for a local semiclassical approximation. Write \(\widehat C_s\) for the factored model above. Let \(L_s=A_s(q)e^{sF(q)}\), where \(q=a\) or \(b\). Suppose the true spectrum has a finite tilt at \(c_0\) and that
\[
 \sup_{|t|\le t_0}|C_s(c_0+it)-\widehat C_s(c_0+it)|
          =O(L_s/\sqrt s) .                                         \tag{6}
\]
A uniform relative error \(O(1/s)\) compared with the model suffices. Indeed the true value at \(c_0\) is then \(O(\sqrt s\,L_s)\), which by positivity bounds the true transform on the full line. The relative estimate therefore bounds the model by \(O(\sqrt s\,L_s)\) on the local segment. Under (6) the same two bounds follow directly. The latter bound on the model still implies \(\operatorname{Re}F(b+it)\le F(b)\) by the same logarithmic argument. The error in the local part of (5) is \(O(L_s/(\sqrt s\,\eta))\) uniformly for \(|u|\le1\). This is negligible compared to (4). The tails of (5) are controlled as before, so (4) follows.

Even when the full tilt diverges, one can impose (6) on the transform of the positive spectrum restricted to \(|w|\le s^2\) in fixed units. Do not renormalize this restriction. If \(L_s\ge e^{-O(s)}\), the omitted mass changes \(J(c)\) by at most \(O(\eta^{-1}e^{-s^4/(4\eta^2)})=o(L_s/\sqrt s)\) for bounded \(c\), since \(\eta^2=o(s)\). Thus convexity applied to the original statistic gives the same conclusion. These sufficient conditions require error control for the correlation near the instanton. A formal saddle expansion of the potential alone does not establish them.

## 4. The unequal-frequency model

Use benchmark 3 with \(\beta=3,\ \Lambda=32s,\ \varepsilon=64s\), and write \(p=\omega_{\rm P}\). Here \(\hbar=m=\omega_1=\omega_{\rm R}=1\). The first oscillator has a difference-of-Poissons spectrum displaced by \(-64s\). Its transform is \(\exp[sF(z)]\), where
\[
 F(z)=32\{(1+n)(e^{-z}-1)+n(e^z-1)+2z\},\qquad
 n=(e^3-1)^{-1}.
\]
For the second oscillator put \(h=(p-1)/(p+1)\), \(x=e^{-3+z},y=e^{-pz}\). Its transform is
\[
 G(z)=\frac{(1-e^{-3})\sqrt{1-h^2}\,e^{-(p-1)z/2}}
              {\sqrt{(1-xy)^2-h^2(x-y)^2}} .                         \tag{7}
\]
Thus \(C_s=e^{sF}G\). These formulas follow by multiplying the two Gaussian Mehler kernels and integrating their two endpoints. Equivalently, the exponential generating function of the real overlaps \(D_{ij}\) between frequency 1 and frequency \(p\) is
\[
 \sum_{i,j\ge0}\frac{D_{ij}u^iv^j}{\sqrt{i!j!}}
  =(1-h^2)^{1/4}\exp\left[-hu^2/2+\sqrt{1-h^2}\,uv+hv^2/2\right].
\]
To derive it, integrate the two normalized oscillator ground states multiplied by the Hermite generating factors \(e^{\sqrt 2 xu-u^2/2}\) and \(e^{\sqrt{2p} xv-v^2/2}\) in the common position \(x\). Squaring and summing with weights \(x^iy^j\), now with \(x,y\) from (7), gives the reciprocal square root in (7) times \(\sqrt{1-h^2}\). This can also be seen by taking the squared norm of the generating function at \((\sqrt x\,U,\sqrt y\,V)\) for independent circular standard complex Gaussians \(U,V\). The two real Gaussian determinants are \(1-xy\pm h(y-x)\). Both are positive up to the first real zero on continuing left from zero. This proves convergence of the tilted spectrum there, including the times required in (5). The equal-frequency displaced formula follows from the same calculation with a shift of the oscillator center.

The action satisfies \(F''>0\), and
\[
 a=\log\frac{1+n}{1+\sqrt{1+n(1+n)}}=-0.6555866\ldots .
\]
For \(p=1\), \(G=1\). For \(p>1\), the first zero to the left of zero is the zero of \(1-xy-h(y-x)\). The derivative is \((p-1)xy+h(py+x)>0\), and the other factor is positive there. This gives a simple branch at \(b\). For \(p=1.5,2,3,4\) one finds \(b\) approximately \(-1.017931,-0.511367,-0.211869,-0.116453\). Thus the stationary limit applies to the first two benchmark frequencies including 1. The branch limit applies for \(2,3,4\) as \(s\) increases with these parameters fixed. The separation for 2 is small, so an isolated branch approximation need not be accurate at moderate action. The estimator uses the full spectrum without selecting a branch.

One can check (4) independently against the exact short-time integral over \(-\pi\le t\le\pi\). Move its line from 0 to \(c_0\). The horizontal segments are exponentially negligible because
\[
 \operatorname{Re}F(d+it)=F(d)
   -32[(1+n)e^{-d}+n e^d](1-\cos t).
\]
For \(a\le d\le0\), \(F(d)\le0,\ F(a)>-13\), and the loss at \(t=\pm\pi\) is at least 64. The modulus of \(G\) is bounded by its real value there, at most \(O(\sqrt s)\) on the whole connecting segment. The remaining portions with \(t_0\le|t|\le\pi\) on the shifted line are negligible by the same cosine identity. The local proof of (4) now applies without a Gaussian multiplier. At the branch, the horizontal segments of the local rectangle have a fixed strict loss by the cosine identity and monotonicity of \(\operatorname{Re}F\) in the real direction near \(b\). This verifies agreement of the estimator and the short-time convention at the full leading prefactor level.

## 5. Numerical checks

All four tests use (2), implemented in positive.py. The width \(\eta\) is an explicit resolution choice. I use \(r=1/2\) in each model's frequency unit. The tests below are numerical comparisons on the stated finite meshes. They are not interval certificates at every intermediate driving force or temperature. All comparison rates are divided by \(|\Delta|^2\). For dimensionless time \(u=\omega_{\rm unit}t\) the reported integral omits the common factor \(1/(\hbar^2\omega_{\rm unit})\).

Here is a reproduction command for Python with NumPy and SciPy. The recorded runs used Python 3.12.13, NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B benchmark.py
~~~

The arguments wall, spin, branch, coupled and spectators select individual tests. The complete runs in validation.log and replay.log agree byte for byte in the recorded environment. Other eigensolvers may produce slightly different final digits.

### Predissociation

Use \(V_0=x^2/2,\ V_1=2e^{-0.4(x-5)}-\varepsilon,\ \Lambda=2e^2\) in the units of the question. I evaluated the positive primitive kernels by deterministic endpoint quadrature. The product offset shifts all its energies equally. The left boundary is \(-14\). Retain reactant energies below 36 and product energies before shifting below 96. Diagonalize the two transfer matrices and use their squared overlaps in (2).

For an independent reference, lobatto.py solves the outgoing resolvent equation of Lawrence and Manolopoulos, arXiv:2010.11492, Eq. (81). Use 56 elements of degree 11 on \([-8,48]\), a zero left boundary and a right logarithmic derivative \(i\sqrt{2E}\) for the unshifted product at energy \(E\). For a normalized reactant oscillator source the outgoing flux is \(\sqrt{2E}|u(48)|^2\), equal to minus twice the imaginary part of its resolvent expectation by integration by parts. Sum 10 thermal levels in the driving-force sweep and 52 in the temperature sweep. The independent continuum wave calculation in scattering.py uses a Numerov recursion and asymptotic unit-amplitude normalization on \([-8,50]\) with spacing \(0.01\). The two references differed by at most \(3.87\cdot10^{-7}\) and \(1.12\cdot10^{-8}\) in relative terms on the respective sweeps.

Use 501 uniform points over \(0\le\varepsilon\le2\Lambda\) at \(\beta=3\) and 221 over \(0.5\le\beta\le6\) at \(\varepsilon=0\), including endpoints. The last two columns give ranges of the ratio to the Lobatto calculation.

| Position spacing | Right boundary | Link step | Width | Driving force | Inverse temperature |
|---:|---:|---:|---:|---:|---:|
| 0.075 | 92 | 0.0625 | 0.10 | 0.92575–1.08555 | 0.99985–1.08199 |
| 0.060 | 120 | 0.0400 | 0.10 | 0.99282–1.01741 | 1.00019–1.08514 |
| 0.050 | 160 | 0.0320 | 0.08 | 0.99712–1.01112 | 1.00012–1.05383 |

### Exponentially damped Ohmic bath

Use frequency unit \(\omega_c\), \(\beta\hbar\omega_c=8\), \(A=\Lambda/(\hbar\omega_c)=50/(8\cdot300\cdot0.00198720425864083)\). For the Gauss–Legendre nodes \(x_j\) and weights \(d_j\) on \([0,1]\), define
\[
 v_j=-\log x_j,\quad S_j=Ad_j/v_j,\quad n_j=(e^{8v_j}-1)^{-1}.
\]
These are the discretization of arXiv:2010.11492, Eqs. (90)–(92). Each single-mode imaginary-time path integral is Gaussian and can be done analytically. In general a displacement with reorganization energy \(\Lambda_j\) at frequency \(v_j\) has \(S_j=\Lambda_j/(\hbar\omega_c v_j)\). Its normalized heat transform is
\[
 \exp\{S_j[(n_j+1)(e^{-zv_j}-1)+n_j(e^{zv_j}-1)]\}.
\]
For example this follows by inserting the Mehler kernels on the two arcs. The displacement changes the integral by the exponential of minus
\(S_j(1-e^{-zv_j})(1-e^{-(8-z)v_j})/(1-e^{-8v_j})\).
Therefore the law in (1) is that of \(\sum_jv_j(X_j-Y_j)-x\), \(x=\varepsilon/(\hbar\omega_c)\), with independent Poisson variables of means \(S_j(n_j+1), S_jn_j\). I summed these conditional probabilities directly. No high-dimensional matrix is needed for these independent harmonic factors.

The code assigns a line to the two bracketing grid points by linear interpolation. It uses nonnegative convolution on \([-8,32]\) before subtracting the driving force, keeping contributions down to \(10^{-20}\) per shift. The one-mode probabilities are checked to sum to one within \(2\cdot10^{-11}\). To read out (2) use \(\eta=(1/8+x/5)/f\) and keep the window \(|w|\le20\eta\). The baseline width uses the thermal frequency and the second part uses relative resolution. I selected this resolution after examining the finite-mode drift. It decreases with \(f\) and only counts active modes.

The reference is the continuum correlation of Eqs. (87)–(88) integrated numerically. In drift.py its undriven characteristic function at time \(u\) is
\[
 \exp\{-A[\log(1+iu)
      +2\log\Gamma(9/8)-2\operatorname{Re}\log\Gamma(9/8+iu/8)]\}.
\]
Indeed expanding \(n(v)=\sum_{l\ge1}e^{-8lv}\) in the mode integral yields the logarithmic series \(\sum_{l\ge1}\log(1+u^2/(1+8l)^2)\) in addition to \(\log(1+iu)\). The gamma product sums this series. Multiply by \(e^{ixu}\) and integrate twice the real part on \([0,16]\) using 500 Gauss–Legendre nodes.

For 1,001 equally spaced driving forces on \([0,2\Lambda]\) the final grid spacing \(1/2048\) gave the following ratios.

| Active modes | Minimum | Maximum |
|---:|---:|---:|
| 8 | 0.965987 | 1.012169 |
| 16 | 0.995962 | 1.006007 |
| 32 | 0.999712 | 1.002274 |
| 64 | 0.999934 | 1.000845 |

The maximum absolute relative change from 64 to 16 modes was \(0.54467\%\). Grid spacing \(1/1024\) gave \(0.54465\%\). As a control, directly integrating each unbroadened finite-mode correlation over the same time interval gave a \(1.30374\%\) change. Thus the observed one-percent agreement depends on the line-resolution rule. The finite-mode correlations themselves exhibit a larger difference.

To check sensitivity I also used \(\eta=(1/8+\alpha x)/f\). For \(\alpha=0.125,0.15,0.175,0.20,0.225,0.25,0.275\), the respective maximum 16-to-64 differences were \(0.9304,0.7824,0.6192,0.5447,0.6199,0.7000,0.7790\) percent. At \(\alpha=0.10\) the difference increased to \(1.0572\%\). Recomputing the continuum reference with 400 nodes up to time 12, 720 up to 16 and 1,000 up to 24 changed the values by less than \(5.6\cdot10^{-7}\) in relative terms. The file sensitivity.py reproduces this check.

### Unequal frequencies

Use the probabilities of §4 with \(\eta_s=0.75(1+\log(s)/5)\). I formed the first oscillator probabilities by summing products of two nonnegative Poisson distributions. For the second oscillator use the overlap recurrence obtained by differentiating its generating function in §4. Square the amplitudes, multiply by thermal probabilities and group the lines on the exact quarter-unit lattice for the five frequencies. Use 24 reactant levels and \(200+120s\) product levels for the second oscillator. Doubling the reactant count changed no listed ratio by \(3\cdot10^{-12}\) or more for \(s=1,2,4,8\). The reference below integrates the closed transform directly for \(|t|\le\pi\) with 512 Gauss–Legendre nodes per half. The last column compares the estimate and the applicable isolated instanton formula (4) at a larger action.

| Product frequency | Reference at \(s=1\) | Estimate at \(s=1\) | Ratio at \(s=1\) | Estimate / instanton at \(s=8\) |
|---:|---:|---:|---:|---:|
| 1.0 | 2.916696e−6 | 2.964207e−6 | 1.01629 | 1.01023 |
| 1.5 | 4.086602e−6 | 4.149949e−6 | 1.01550 | 1.00689 |
| 2.0 | 1.378692e−5 | 1.395352e−5 | 1.01208 | 1.05030 |
| 3.0 | 8.539154e−4 | 8.564972e−4 | 1.00302 | 1.00365 |
| 4.0 | 6.938452e−3 | 6.945917e−3 | 1.00108 | 1.00177 |

The convergence asserted in §3 is asymptotic. In particular the isolated branch formula for \(p=2\) has a larger relative discrepancy at \(s=2\) than at \(s=1\).

### Spectators and an anharmonic bath

I augmented the zero-driving predissociation model and the \(p=4,\ s=1\) unequal-frequency model by 1,000 independent quartic oscillators at \(\beta=3\). Each has unit frequency and potential \(q^2/2+0.08 q^4\). For this check I kept 40 oscillator levels, computed both spectral resolutions, drew 100 sets of 1,000 initial thermal levels and then sampled the conditional final labels using squared overlaps. The total added gap was zero in every replicate. The active conditional rates \(5.5484189214\cdot10^{-6}\) and \(0.006945917119\) were unchanged. The first uses the middle predissociation grid. The variance claim for arbitrary spectators follows from §2 independently of this numerical test.

For a coupled anharmonic bath use unit masses, \(\hbar=1,\ \beta=2\) and
\[
 V_0(x,y)=\tfrac12(x^2+y^2)+0.15xy^2+0.08y^4,\qquad
 V_1=V_0-1.4x+0.2y+0.5.
\]
The bath coordinate \(y\) is anharmonic and cannot be removed. This bound system is tested at a specified finite resolution \(\eta=0.35\). The samples in bath.py use the random common shifts in §2 on \([-6,6]^2\). Average two independently shifted midpoint sums for each transfer, using common shifts on the two surfaces. Retain energies below 13. Three independent seeds (11, 37 and 85) gave the following mean rates. The observed range over the three seeds was below \(1.7\cdot10^{-8}\) at each resolution. This spread does not measure discretization bias.

| Grid per axis | Full link step | Mean estimate |
|---:|---:|---:|
| 24 | \(2/3\) | 1.762568 |
| 30 | \(1/2\) | 1.766021 |
| 36 | \(2/5\) | 1.767657 |
| 42 | \(1/3\) | 1.768557 |
| 48 | \(1/4\) | 1.769458 |

Independent Galerkin diagonalization of the Hamiltonians in a harmonic oscillator basis, followed by the same finite-resolution statistic, gave \(1.77063197,\ 1.77062897,\ 1.77062897\) at 12, 20 and 28 states per axis. These numbers check convergence of the coupled path calculation. They do not assign a unique infinite-time decay rate to an isolated finite bound system.

The required benchmarks thus use one positive spectral statistic, with explicit finite resolutions. The path estimator uses analytic conditional integration where harmonicity permits it, direct positive spatial quadrature for the one-dimensional wall, and randomized positive path quadrature for the coupled anharmonic example. The optional Debye test and arbitrary electronic coupling lie outside the checks reported here.
