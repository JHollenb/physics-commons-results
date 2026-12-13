# Calibrated Poisson counts for the corrected causal-diamond volume

This note makes the sampling observable explicit and records the finite-density
scope of the PC-3956 contribution. It is an additional result to the already
accepted issue [#375](https://github.com/OpenRSI-Foundation/physics-commons/issues/375),
not a replacement for it.

## 1. Geometric and sampling conventions

Let \(D_l=I^+(p)\cap I^-(q)\) be a four-dimensional vacuum causal diamond whose
central geodesic has proper duration \(2l\), with midpoint \(O\) and unit tangent
\(u\). Assume \(l\) is within a normal neighbourhood and that the curvature and
the derivatives needed below are bounded there. Let \(E_{ij}\) and \(B_{ij}\) be
the electric and magnetic Weyl tensors in the rest frame of \(u\), and put

\[
  E^2=E_{ij}E^{ij},\qquad B^2=B_{ij}B^{ij},\qquad
  W=E^2+B^2,\qquad I=C_{abcd}C^{abcd}.
\]

The corrected small-diamond expansion is

\[
 V(l)=V_0(l)\{1+l^4K+r_6(l)\},
 \qquad V_0(l)=\frac{2\pi}{3}l^4,
 \tag{1}
\]

with

\[
 K=\frac{17}{630}E^2+\frac1{210}B^2
  =\frac{W}{63}+\frac{I}{720},
 \qquad |r_6(l)|\le C_6l^6.                    \tag{2}
\]

The constant \(C_6\) is a deterministic local remainder bound; it is not a
statistical error bar. The full derivation and exact/checking scripts are in
volume-correction-paper.md and checks/.

Sprinkle points by a Poisson process of calibrated intensity \(\rho\) per unit
physical four-volume. For an open Alexandrov interval \(I_{pq}\), let \(N_{pq}\)
be the strict interior count. Then, conditional on the two endpoints (or under
the two-point Palm insertion),

\[
        N_{pq}\mid(p,q)\sim\operatorname{Pois}(\mu_{pq}),
        \qquad \mu_{pq}=\rho V(I_{pq}).             \tag{3}
\]

The use of strict interior counts matters: inserted endpoints do not contribute
to the Poisson variable.

## 2. A fourth-root observable and its conditional tail

For a general interval write

\[
 \kappa_4=\frac{\pi}{24},\qquad
 v_{pq}=\left(\frac{V(I_{pq})}{\kappa_4}\right)^{1/4},\qquad
 s_{pq}=\left(\frac{N_{pq}}{\rho\kappa_4}\right)^{1/4}.
 \tag{4}
\]

The flat value is \(V=\kappa_4\tau^4\), where \(\tau\) is endpoint proper
time. For every \(e>0\),

\[
 \Pr\{|s_{pq}-v_{pq}|>e\mid p,q\}
 \le 2\exp[-\rho\kappa_4e^4].                 \tag{5}
\]

Here is the complete conditional derivation. For \(X\sim\operatorname{Pois}(\mu)\),
the Chernoff bounds on either side of \(\mu\) use

\[
 h(x\mid\mu)=x\log(x/\mu)-x+\mu,
 \qquad h(x\mid\mu)\ge(\sqrt{x}-\sqrt{\mu})^2.  \tag{6}
\]

If \(|x^{1/4}-\mu^{1/4}|>a\), then

\[
 |\sqrt{x}-\sqrt{\mu}|
 =|x^{1/4}-\mu^{1/4}|(x^{1/4}+\mu^{1/4})>a^2,
\]

so \(h(x\mid\mu)>a^4\). Applying the upper and lower Poisson Chernoff
bounds and adding them gives

\[
 \Pr\{|X^{1/4}-\mu^{1/4}|>a\}\le2e^{-a^4}.       \tag{7}
\]

In (7), set \(a=(\rho\kappa_4)^{1/4}e\). Since

\[
 \mu^{1/4}=(\rho\kappa_4)^{1/4}v_{pq},
\]

equation (5) follows. This is conditional on the inserted endpoints and does
not assume that the interval volume is known to the estimator.

## 3. Finite-density bound for the order reconstruction

For completeness, the count part of the accepted PC-3956 construction is
recorded in the same notation. On the unit coordinate diamond, suppose the
conformal factor obeys \(m\le\Omega\le M\), and put \(B=M/m\). Let

\[
 \Lambda=16\rho\kappa_4M^4,
 \qquad \xi=\frac{b^2}{128},
 \qquad G=\left(\left\lceil\frac2\xi\right\rceil+1\right)^4.     \tag{8}
\]

The first quantity bounds the mean total population. The fixed grid used for
the coverage test has at most \(G\) points, hence at most \(G^2\) ordered grid
pairs. The factorial-moment (Mecke) identity gives, for any bad-pair indicator

\[
 \mathbb E\sum_{i\ne j}{\bf1}_{\{i\prec j,\ |s_{ij}-v_{ij}|>e\}}
 =\rho^2\!\int_D\!dx\int_D\!dy\,
   {\bf1}_{\{x\prec y\}}
   \Pr\{|s_{xy}-v_{xy}|>e\mid x,y\}.
 \tag{9}
\]

Using (5) and \(\int_D\rho\,dx\le\Lambda\), the right side is at most

\[
 2\Lambda^2e^{-\rho\kappa_4e^4}.                  \tag{10}
\]

This is the conditional finite-density step: after the two locations are
inserted, the remaining points in their strict interval are still an
independent Poisson process. Markov's inequality turns (10) into a probability
bound for any bad sampled pair. Applying (5) to the \(G^2\) fixed grid
intervals and to the total population adds

\[
 2(G^2+1)e^{-\rho\kappa_4e^4}.                    \tag{11}
\]

For the empty-interval coverage test, round the two endpoints of every
coordinate interval of flat proper time at least \(b\) to the mesh-\(\xi\) grid.
The quarter-point construction keeps a grid interval strictly inside and with
flat proper time at least \(b/4\). Its physical volume is at least

\[
 \kappa_4m^4(b/4)^4,
\]

so its Poisson void probability is at most

\[
 \exp[-\rho\kappa_4m^4(b/4)^4].                    \tag{12}
\]

The union bound over \(G^2\) grid pairs therefore gives the explicit pass
probability

\[
 \boxed{\Pr\{\text{the true admissible model passes}\}\ge
 1-2(\Lambda^2+G^2+1)e^{-\rho\kappa_4e^4}
   -G^2e^{-\rho\kappa_4m^4(b/4)^4}.}               \tag{13}
\]

The bound is conditional on the true model being in the bounded conformal class,
on the calibrated intensity \(\rho\), and on the stated thresholds and grid.
It is not a uniform claim over unrestricted Lorentzian manifolds.

On the pass event, the weighted path estimator \(A\) in issue #375 obeys the
deterministic directed-separation error

\[
 \max_{ij}|A_{ij}-d_g(p_i,p_j)|\le
 E=\frac{6L(h+e)}m+
 \left(1+\frac{2M}{\ell}\right)(Mb+2e),
 \qquad \ell=\frac{h-e}{2B}>2Mb.                  \tag{14}
\]

The first term is the accumulated Lipschitz conformal-volume error along a
causal path; the second is the coverage/short-edge error. Equation (14) is a
deterministic remainder on the pass event, not a standard deviation. With
\(b,e\) proportional to \((\log\rho/\rho)^{1/4}\) and \(h\) proportional to
\((\log\rho/\rho)^{1/8}\), (13) tends to one and the whole-domain resolution is
\(O((\log\rho/\rho)^{1/8})\), subject to the stated class.

## 4. A calibrated Weyl observable from one central count

For the central diamond use \(V_0=(2\pi/3)l^4\) and define

\[
 \widehat K_l=\frac{1}{l^4}\left(\frac{N_l}{\rho V_0}-1\right).  \tag{15}
\]

Conditional on the geometry and \(l\), (1) gives

\[
 \mathbb E[\widehat K_l]-K=\frac{r_6(l)}{l^4},
 \qquad
 \operatorname{Var}(\widehat K_l)=
 \frac{1+l^4K+r_6(l)}{\rho V_0l^8}.               \tag{16}
\]

Thus the conditional root mean square error is exactly

\[
 \operatorname{RMSE}(\widehat K_l\mid g,l)=
 \left[
 \frac{1+l^4K+r_6(l)}{\rho V_0l^8}
 +\left(\frac{r_6(l)}{l^4}\right)^2
 \right]^{1/2}.                                  \tag{17}
\]

Using \(|r_6(l)|\le C_6l^6\), a conservative bound is

\[
 \operatorname{RMSE}\le
 \left[\frac{1+l^4K+r_6(l)}{\rho V_0l^8}+C_6^2l^4\right]^{1/2},
 \tag{18}
\]

provided the displayed Poisson mean is positive. The \(C_6l^2\) contribution
is the deterministic truncation bias; it must not be folded into the Poisson
standard deviation.

For an explicit confidence bound, let \(K_\ast\) be a known local bound on
\(|K|\) and set

\[
 \overline\mu=\rho V_0(1+l^4K_\ast+C_6l^6),
 \qquad x_\delta=\log(2/\delta).                  \tag{19}
\]

The Poisson Bernstein inequality gives, conditionally on \(g,l\), with
probability at least \(1-\delta\),

\[
 |N_l-\mu_l|\le\sqrt{2\overline\mu x_\delta}+\frac{x_\delta}{3},
\]

and hence

\[
 \boxed{|\widehat K_l-K|\le C_6l^2+
 \frac{\sqrt{2\overline\mu x_\delta}+x_\delta/3}
      {\rho V_0l^4}.}                              \tag{20}
\]

If \(I=C_{abcd}C^{abcd}\) is supplied independently, the count can be
calibrated directly to the Bel–Robinson density by

\[
 \widehat W_l=63\left(\widehat K_l-\frac{I}{720}\right).  \tag{21}
\]

Its conditional RMSE and confidence radius are those in (17) and (20),
multiplied by 63; its deterministic remainder is at most \(63C_6l^2\). If
\(I\) is not independently known, the count identifies only \(K\), not \(W\)
and \(I\) separately. Multiple calibrated frames/diamonds or another curvature
observable are required for that separation.

## 5. A two-diamond Weyl-difference observable

The scalar \(I=C_{abcd}C^{abcd}\) need not be known if two tagged diamonds
with the same half-duration \(\ell\) are compared in two predetermined
four-velocities \(u\) and \(v\). Write their open intervals as \(D_u,D_v\),
and let \(N_u,N_v\) be their strict Poisson counts. The tags/directions are
fixed before observing the sprinkling, or are explicitly conditioned on; they
must not be selected from the same counts.

The corrected expansion gives

\[
 V(D_u)-V(D_v)
 =\frac{2\pi}{189}\ell^8\,[W(u)-W(v)]+O(\ell^{10}), \tag{22}
\]

because the flat term and the scalar \(I/720\) term cancel. Define

\[
 \widehat{\Delta W}_{u,v}
 =\frac{189}{2\pi\rho\ell^8}(N_u-N_v).             \tag{23}
\]

For overlapping diamonds the two counts are correlated, but the difference
decomposes into independent Poisson counts on the two sides of the symmetric
difference. Conditional on the fixed tags and geometry,

\[
 \operatorname{Var}(N_u-N_v)
 =\rho\,\operatorname{Vol}(D_u\mathbin{\triangle}D_v),
\]

and therefore

\[
 \boxed{\operatorname{Var}(\widehat{\Delta W}_{u,v}\mid g,u,v)
 =\left(\frac{189}{2\pi}\right)^2
 \frac{\operatorname{Vol}(D_u\mathbin{\triangle}D_v)}
      {\rho\ell^{16}}.}                            \tag{24}
\]

The conditional Poisson standard deviation is the square root of (24), hence
is \(O(\rho^{-1/2}\ell^{-6})\) when the symmetric-difference volume is
\(O(\ell^4)\). The deterministic expansion remainder in (22) gives a bias
\(O(\ell^2)\); it is separate from (24). In particular, with a local
coefficient \(C_{10}\) satisfying
\[
 |O(\ell^{10})|\le C_{10}\ell^{10},
\]
the absolute bias is at most
\[
 \frac{189}{2\pi}C_{10}\ell^2.                    \tag{25}
\]

This two-diamond difference is the preferred calibrated observable when the
goal is a frame-dependent Bel--Robinson/Weyl response: it cancels the flat
normalization and the scalar Weyl invariant without requiring a separate
estimate of \(I\). A Poisson Bernstein bound applied to the independent
symmetric-difference counts gives an explicit confidence interval; (24) is
the exact conditional variance, including overlap.

## 6. Scope and non-claims

The result assumes a smooth four-dimensional vacuum metric, a central geodesic
diamond in a normal neighbourhood, a Poisson process with independently
calibrated physical intensity, and the strict-interior count convention. It is
an additive small-\(l\) result. It does not estimate curvature at null or very
short intervals with relative accuracy, and it does not cover density
uncertainty, generic non-vacuum matter, arbitrary non-conformal causal-set
embeddings, or the unrestricted PC-3956 reconstruction problem.

Issue #375 already supplies the curved bounded-conformal reconstruction,
finite-density pass bound, algebraic feasibility test, and independent audit.
This note adds the corrected Weyl coefficient bookkeeping and makes the count
observable, its conditional tail, root-MSE decomposition, two-diamond
normalization/variance, and confidence radius explicit so that the two results
are not conflated.
