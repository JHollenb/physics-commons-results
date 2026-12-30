---
title: "The Volume of a Small Causal Diamond in Vacuum: Corrected Weyl-Squared Coefficients"
type: research-paper
status: draft
date: 2026-11-26
tags: [general-relativity, causal-diamond, alexandrov-interval, weyl-tensor, bel-robinson, riemann-normal-coordinates, plane-wave, schwarzschild, erratum]
---

# The Volume of a Small Causal Diamond in Vacuum: Corrected Weyl-Squared Coefficients

Jacob Hollenbeck

*Draft, 26 November 2026. Every computational statement in this paper is checked by an exact-arithmetic SymPy script in [`checks/`](checks/), and the script is named next to the statement. All twelve scripts pass; the full suite takes about 4 minutes on a laptop and the slowest script takes 76 s ([`checks/out/summary.txt`](checks/out/summary.txt)). The [README](README.md) gives the run command and the expected output.*

## Abstract

Let $p$ and $q$ be two timelike-separated events joined by a geodesic of proper duration $2l$. The causal diamond (Alexandrov interval) is the set $I^+(p)\cap I^-(q)$ of events that lie in the chronological future of $p$ and the chronological past of $q$. We ask how its volume depends on curvature in a four-dimensional vacuum spacetime, where the Ricci tensor vanishes and only the Weyl tensor remains. The first curvature correction is quadratic in the Weyl tensor and of relative order $l^4$. We find

$$
V=\frac{2\pi}{3}\,l^4\left[1+l^4\left(\frac{17}{630}\,E^2+\frac{1}{210}\,B^2\right)+O(l^6)\right],
$$

where $E^2=E_{ij}E^{ij}$ and $B^2=B_{ij}B^{ij}$ are the squared electric and magnetic parts of the Weyl tensor at the midpoint of the diamond, measured in the rest frame of the central geodesic. In covariant form the bracket is $1+l^4\,W/63+l^4\,C_{abcd}C^{abcd}/720$, where $W$ is the Bel–Robinson superenergy density in that rest frame. This corrects Eq. 79 of J. Wang, arXiv:1904.01034, which gives $127/4725$ for the $E^2$ coefficient and $1/105$ for the $B^2$ coefficient. Wang's $B^2$ coefficient is exactly twice the correct value. We trace the difference to two steps in Wang's derivation. First, the mixed $r^2t^2$ term of the volume element in his Eq. 77 does not follow from his Eq. 76. Second, the $H^2$ coefficient in the step from his Eq. 78 to Eq. 79 does not follow from his own inputs. We confirm the result in three ways. (i) A Riemann-normal-coordinate calculation uses cone boundaries from Synge's world function. (ii) An exact calculation for a vacuum plane wave in Brinkmann coordinates gives $V/V_{\rm flat}=1+\kappa^2\tau^4/1008$. (iii) Schwarzschild evaluated in two frames determines both coefficients separately, and there the second covariant derivative of the curvature contributes exactly zero. The corrected formula in general dimension agrees with a full independent calculation in five dimensions, in which the derivative-of-curvature term is omitted.

## 1. Introduction

This section states the problem, the result, and exactly what is and is not proved.

The volume of a small causal diamond is one of the simplest geometric quantities attached to a pair of events. Its leading curvature correction was found by Myrheim [1] and was rederived and extended by Gibbons and Solodukhin [2] and by Khetrapal and Surya [3]. Comparison theorems for finite diamonds are given in Ref. [10]. In four dimensions, with $\tau=2l$ the proper duration of the central geodesic and $u$ its unit tangent at the midpoint,

$$
\frac{V}{V_{\rm flat}}=1+\frac{\tau^2}{30}\Big(R_{ab}u^au^b-\frac{R}{6}\Big)+O(\tau^3),\qquad V_{\rm flat}=\frac{\pi\tau^4}{24}=\frac{2\pi}{3}l^4. \tag{1.1}
$$

Here $R_{ab}$ is the Ricci tensor and $R$ the Ricci scalar. This term vanishes in vacuum, so the leading correction there is quadratic in the Weyl tensor and of relative order $l^4$. Wang computed it in arbitrary dimension $d$ (Ref. [4], Sec. VI, Eq. 79). In $d=4$ that equation gives

$$
\left(\frac{V}{V_{\rm flat}}-1\right)_{\rm Wang}=l^4\left(\frac{127}{4725}E^2+\frac{1}{105}B^2\right). \tag{1.2}
$$

We show that the correct coefficients are

$$
\boxed{\;\frac{V}{V_{\rm flat}}-1=l^4\left(\frac{17}{630}E^2+\frac{1}{210}B^2\right)+O(l^6)\;} \tag{1.3}
$$

The $B^2$ coefficient in Eq. 1.2 is exactly twice the correct value. The $E^2$ coefficient differs by $1/9450$, about 0.4%. The magnetic part of the Weyl tensor vanishes in the rest frame of a static vacuum spacetime, so a test in that frame is almost insensitive to the error. A boosted frame or a gravitational wave is sensitive to it.

**What is proved, and what is not.** Equation 1.3 is derived in four dimensions in Sec. 3 and confirmed by two further calculations (Secs. 4 and 5). Each computational step is an exact-arithmetic check, with one exception: the plane-wave integral is also confirmed by numerical quadrature. Three points rest on arguments rather than computations: the absence of odd orders in $l$ beyond the tested cubic term (Sec. 2.4), the vanishing of the $\nabla\nabla C$ contribution for $d\ge5$ (Sec. 3.7), and the dimension independence of the coordinate-expansion coefficients (Sec. 2.3). We give the corrected formula in general dimension (Eq. 6.3), and test it in $d=5$ without the $\nabla\nabla C$ term. We do not re-examine other results of Ref. [4]. Sec. 7.3 lists the limitations.

**Outline.** Sec. 2 fixes notation. Sec. 3 gives the derivation in Riemann normal coordinates (RNC), that is, coordinates built from geodesics through one point. Secs. 4 and 5 give the two further checks: an exact plane wave and Schwarzschild in two frames. Sec. 6 locates each discrepancy with Wang's equation numbers and gives the corrected formula in general $d$. Sec. 7 discusses what the volume measures. Appendix A lists every check script.

**Prior work.** We searched for an earlier correction. INSPIRE lists 19 records citing Ref. [4] as of 26 November 2026, and we read the relevant ones. None revisits the vacuum volume coefficient. The closest is Machet and Wang [9], which uses Ref. [4] at Ricci order and names the Weyl-squared extension of their causal-set calculation as future work. Crossref lists no erratum for the published version (Phys. Rev. D 100, 064020), and arXiv v2 (22 August 2019) is the latest version. As far as we can tell, the correction is new.

## 2. Setup and notation

This section fixes conventions, defines the electric and magnetic parts of the Weyl tensor, states the metric expansion we use, and explains why the first correction is of order $l^4$.

### 2.1 The diamond

We use units with $c=1$, signature $(-,+,+,+)$, and the curvature convention $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\Gamma^a_{ce}\Gamma^e_{db}-\Gamma^a_{de}\Gamma^e_{cb}$, under which a round sphere has positive curvature. Let $\gamma$ be a timelike geodesic from $p$ to $q$ with proper duration $2l$. Let $O$ be its midpoint and $u$ its unit future tangent at $O$. The diamond is $\mathcal D=I^+(p)\cap I^-(q)$. We assume $l$ is small compared with every curvature length at $O$, so the diamond lies in a normal neighbourhood of $O$ (a region where the exponential map is a diffeomorphism). Its volume in flat spacetime is $V_{\rm flat}=\tfrac{2\pi}{3}l^4$.

We use an orthonormal frame $\{e_0=u,e_1,e_2,e_3\}$ at $O$ and Riemann normal coordinates $x^a=(t,x^i)$ built on it. Spatial position is written $x^i=r\,n^i$, where $n$ is a unit 3-vector. In these coordinates $p=(-l,\mathbf 0)$ and $q=(l,\mathbf 0)$ exactly, because geodesics through $O$ are straight lines in RNC. We often set $l=1$ and restore $l$ by dimensional analysis: the relative correction at order four is $l^4$ times a quantity quadratic in the curvature.

### 2.2 Electric and magnetic parts

Following Ref. [4], define the frame components of the Weyl tensor $C_{abcd}$ at $O$ by

$$
E_{ij}=C_{0i0j},\qquad H_{ijk}=C_{0ijk},\qquad D_{ijkl}=C_{ijkl},\qquad B_{ij}=\tfrac12\epsilon_{jkl}H_i{}^{kl}. \tag{2.1}
$$

$E_{ij}$ is the electric part (the tidal tensor seen by an observer with 4-velocity $u$) and $B_{ij}$ is the magnetic part. Indices $i,j,k,l$ are spatial and are raised with $\delta_{ij}$. In a four-dimensional vacuum, $E$ and $B$ are symmetric and trace-free, and

$$
H^2=2B^2,\quad D^2=4E^2,\quad C_{abcd}C^{abcd}=8(E^2-B^2),\quad W\equiv T_{abcd}u^au^bu^cu^d=E^2+B^2, \tag{2.2}
$$

where $T_{abcd}=C_{aecf}C_b{}^e{}_d{}^f+{}^*C_{aecf}{}^*C_b{}^e{}_d{}^f$ is the Bel–Robinson tensor in the normalization of Ref. [4], Eqs. 4–5 (${}^*C$ is the dual Weyl tensor). $W$ is the Bel–Robinson superenergy density measured by $u$. All of Eq. 2.2 is checked exactly for random $E,B$, in the original frame and in a boosted frame, by [`check_weyl_algebra.py`](checks/check_weyl_algebra.py). The quantities $E^2$ and $B^2$ depend on $u$. The combination $E^2-B^2$ does not. We also write $E\!\cdot\!B=E_{ij}B^{ij}$, a parity-odd invariant that changes sign under spatial reflection.

### 2.3 Metric in Riemann normal coordinates

Through quartic order in $x$ the metric in RNC is [4, 5]

$$
g_{ab}(x)=\eta_{ab}-\tfrac13R_{acbd}x^cx^d-\tfrac16\nabla_eR_{acbd}x^ex^cx^d+\Big(\tfrac{2}{45}R_{acgd}R^g{}_{ebf}-\tfrac1{20}\nabla_c\nabla_dR_{aebf}\Big)x^cx^dx^ex^f+O(x^5). \tag{2.3}
$$

We checked the four numerical coefficients $-\tfrac13,-\tfrac16,\tfrac{2}{45},-\tfrac1{20}$ independently with [`check_rnc_coefficients.py`](checks/check_rnc_coefficients.py). The script starts from a generic polynomial Lorentzian metric in three dimensions and builds the exponential map at the origin by solving the geodesic equation order by order. It then pulls the metric back to normal coordinates and fits Eq. 2.3, with four unknown coefficients, to all 216 component and monomial equations. The over-determined system has the unique solution $(-\tfrac13,-\tfrac16,\tfrac2{45},-\tfrac1{20})$ with zero residual. Both quartic structures are nonzero in the test metric. The derivation is the same formal power series in any dimension and signature, so we take the three-dimensional test as representative.

### 2.4 Power counting

We introduce a bookkeeping parameter $\lambda$ that counts one power of inverse curvature length. The terms of Eq. 2.3 beyond $\eta_{ab}$ are then $h_2=O(\lambda^2)$, $h_3=O(\lambda^3)$ and $h_4=O(\lambda^4)$, where $h_n$ is the term of order $n$ in $x$. Relative order $l^4$ receives three kinds of contribution: $h_2$ at second order, $h_4$ at first order, and $h_3$ at first order. The last vanishes. Under the reflection $x\mapsto-x$ the diamond maps to itself with $p\leftrightarrow q$, while $h_3$ changes sign. So the first-order volume change from $h_3$ cancels between the two halves of the diamond. [`check_parity_cubic.py`](checks/check_parity_cubic.py) confirms this for random cubic perturbations, which need not come from a curvature tensor. In the check, the boundary and volume-element contributions are exactly zero, while the lower cone alone gives a nonzero value.

More generally, a scalar built from $u$, the metric, the curvature and its derivatives is odd under $u\to-u$ when it carries an odd number of derivatives. (Each curvature factor carries four indices and each derivative one. Indices not contracted with $g$ or $\epsilon$ must be contracted with $u$, so the number of $u$'s has the parity of the number of derivatives.) The diamond is unchanged by $u\to-u$, so no term of odd order in $l$ appears in $V/V_{\rm flat}$. The remainder in Eq. 1.3 is therefore $O(l^6)$. Only the cubic term was tested directly; the rest of this argument is not checked by computation.

## 3. Derivation in Riemann normal coordinates

This section derives Eq. 1.3. The steps are as follows. (i) Split the volume into a boundary part and a volume-element part (Sec. 3.1). (ii) Find the light-cone boundaries to the needed order from the world function (Secs. 3.2–3.4). (iii) Check that the edge where the two cones meet contributes nothing (Sec. 3.5). (iv) Compute the volume-element part (Sec. 3.6). (v) Show that the $\nabla\nabla R$ term contributes nothing (Sec. 3.7). (vi) Add the pieces (Sec. 3.8).

### 3.1 Decomposition of the volume

For each direction $n$ and time $t$, the diamond is the interval $0\le r\le\min\{r_-(t,n),r_+(t,n)\}$. Here $r_-$ is the future light cone of $p$ and $r_+$ is the past light cone of $q$. Write $\sqrt{-g}=1+s_2+s_4+\dots$, where $s_n$ is of order $\lambda^n$. Through relative order $\lambda^4$,

$$
V=\underbrace{\int d\Omega\int dt\,\frac{\min(r_-,r_+)^3}{3}}_{\text{flat measure, curved boundary}}+\underbrace{\int_{\mathcal D_{\rm flat}}(s_2+s_4)\,d^4x}_{\text{volume element}}+O(\lambda^6), \tag{3.1}
$$

because products of boundary shifts with $s_2$ and $s_4$ are of higher order. Here $\mathcal D_{\rm flat}$ is the diamond of flat spacetime and $d\Omega$ is the element of solid angle. In vacuum $s_2=\tfrac12\eta^{ab}h_{2\,ab}=-\tfrac16R_{ab}x^ax^b=0$.

### 3.2 Cone boundaries from the world function

Synge's world function $\sigma(A,B)$ is half the squared geodesic interval between $A$ and $B$ [6, 7]. It equals the stationary value of $S[z]=\tfrac12\int_0^1g_{ab}(z)\dot z^a\dot z^b\,ds$ over curves with $z(0)=A$ and $z(1)=B$. The boundary of $I^+(p)$ near the diamond is $\{\sigma(p,x)=0\}$, and the boundary of $I^-(q)$ is $\{\sigma(x,q)=0\}$. Write $g=\eta+h$, $D=B-A$, $z=z_0+\zeta$ with $z_0(s)=A+sD$ and $\zeta(0)=\zeta(1)=0$, and expand $S$:

$$
\sigma=\sigma_0+\sigma_2+\sigma_4+O(\lambda^6),\qquad \sigma_0=\tfrac12\eta_{ab}D^aD^b,\qquad \sigma_2=\tfrac12\int_0^1h_{2\,ab}(z_0)D^aD^b\,ds,
$$
$$
\sigma_4=\tfrac12\int_0^1h_{4\,ab}(z_0)D^aD^b\,ds+\tfrac12\int_0^1J_a\zeta^a\,ds,\qquad J_a=\tfrac12\partial_ah_{2\,bc}(z_0)D^bD^c-\frac{d}{ds}\big[h_{2\,ab}(z_0)D^b\big], \tag{3.2}
$$

where $\zeta$ solves $\eta_{ab}\ddot\zeta^b=J_a$ with $\zeta(0)=\zeta(1)=0$. The second term of $\sigma_4$ is the second-order correction from the deviation of the true geodesic from the straight line. It follows because the part of $S$ linear in $\zeta$ is $\int J\cdot\zeta$ and the quadratic part is $\tfrac12\int\eta(\dot\zeta,\dot\zeta)$. Stationarity gives $\eta\ddot\zeta=J$, and the stationary value is $\int J\zeta-\tfrac12\int J\zeta$. All other cross terms are $O(\lambda^6)$.

On the lower cone set $w=1+t$ (with $l=1$) and write $r=w(1+e_2+e_4)$, where $e_n$ is the shift of order $\lambda^n$. On the upper cone set $w=1-t$ and use the same form. (The scripts call $w$ `u`; it is unrelated to the unit tangent $u$.) Solving $\sigma=0$ order by order with $\sigma_0=\tfrac12(r^2-w^2)$ gives

$$
e_2=-\frac{\sigma_2}{w^2}\Big|_{r=w},\qquad e_4=-\frac1{w^2}\Big[\sigma_4+w\,e_2\,\partial_r\sigma_2+\tfrac12w^2e_2^2\Big]_{r=w}. \tag{3.3}
$$

The implementation is [`checks/acd.py`](checks/acd.py), with all integrals done exactly.

### 3.3 Order $l^2$: the boundary to first order

The order-$l^2$ quantities $\sigma_2$ and $e_2$ can be computed by hand. With $h_2(z)(D,D)=-\tfrac13R(D,z,D,z)$ and $z_0=p+sD$, antisymmetry gives $R(D,p+sD,D,p+sD)=R(D,p,D,p)$, independent of $s$. With $p=-u$ (in units of $l$), $R(D,u,D,u)=R_{0i0j}D^iD^j=r^2E_{ij}n^in^j$. Hence

$$
\sigma_2(p,x)=-\tfrac16\,l^2r^2\,E_{nn},\qquad e_2=\tfrac16\,l^2E_{nn},\qquad E_{nn}\equiv E_{ij}n^in^j, \tag{3.4}
$$

on both cones and for every $w$. [`check_boundary.py`](checks/check_boundary.py) confirms this pointwise. Since $E$ is trace-free, $\langle E_{nn}\rangle=0$ when averaged over the sphere of directions. Since $s_2=0$, the order-$l^2$ correction vanishes in vacuum, as expected from Eq. 1.1.

### 3.4 Order $l^4$: the boundary

Expanding $r^3/3=\tfrac13w^3(1+e)^3$ on each cone to fourth order leaves $w^3(e_4+e_2^2)$. Its angular average $\langle\cdot\rangle$ is computed from Eqs. 3.2–3.3 by [`check_boundary.py`](checks/check_boundary.py), and is identical on the two cones:

$$
\big\langle e_4+e_2^2\big\rangle(w)=E^2\Big(\frac{w^2}{450}+\frac{w}{135}+\frac{1}{540}\Big)+B^2\,\frac{w^2}{450}. \tag{3.5}
$$

Summing both cones, $\Delta V_{\rm bdy}=2\cdot4\pi\int_0^1w^3\langle e_4+e_2^2\rangle dw$, and dividing by $V_{\rm flat}=2\pi/3$ gives

$$
\frac{\Delta V_{\rm bdy}}{V_{\rm flat}}=l^4\left(\frac{E^2}{36}+\frac{B^2}{225}\right). \tag{3.6}
$$

### 3.5 The edge

The two cones meet on a 2-surface, the edge, at $t=t_*(n)$. Integrating the lower cone over $t\in[-1,0]$ and the upper cone over $[0,1]$ places this edge at $t=0$, which is not exactly where it is. Near $t=0$ write $r_-\simeq1+t+a(n)$ and $r_+\simeq1-t+b(n)$, where $a$ and $b$ are the $O(\lambda^2)$ shifts. Then $t_*=(b-a)/2$, and the correction per unit solid angle is $\int_0^{t_*}(r_--r_+)\,dt=-(a-b)^2/4$, which is $O(\lambda^4)$. By Eq. 3.4, $a=b=E_{nn}/6$, so the edge correction vanishes at this order. The scripts retain the edge term for completeness, and it evaluates to zero in every test.

### 3.6 Order $l^4$: the volume element

From Eq. 2.3, with $\eta^{ab}h_{2\,ab}=0$ and the $\nabla\nabla R$ term set aside (it is treated in Sec. 3.7),

$$
\sqrt{-g}=1-\frac1{180}\,C^\gamma{}_\mu{}^\alpha{}_\nu\,C_{\gamma\rho\alpha\sigma}\,x^\mu x^\nu x^\rho x^\sigma+O(\lambda^5). \tag{3.7}
$$

This is Wang's Eq. 76. Our series for $\sqrt{-\det g}$, computed from $h_2$ and $h_4$, agrees with it pointwise ([`check_jacobian_wang77.py`](checks/check_jacobian_wang77.py)). With $x=(t,rn)$, sort the contraction in Eq. 3.7 (the factor multiplying $-1/180$) by powers of $t$. The coefficient of $t^4$ is $E^2$. The $t^3r$ and $tr^3$ terms are odd in $n$ and average to zero. The other two terms are

$$
t^2r^2:\;\;Q_{ij}n^in^j,\qquad Q_{ij}=2E_{kl}D_{kilj}-2E_{ik}E_{kj}+2H_{kli}H_{klj}+2H_{kli}H_{lkj}, \tag{3.8}
$$
$$
r^4:\;\;\big(E_{ij}E_{kl}-2H_{imj}H_{kml}+D_{minj}D_{mknl}\big)n^in^jn^kn^l. \tag{3.9}
$$

The script checks Eq. 3.8 pointwise. The trace is $\operatorname{tr}Q=3H^2=6B^2$. To see this, note that the vacuum condition $D_{kili}=E_{kl}$ makes the first two terms of $Q$ cancel in the trace, and the cyclic identity gives $H_{kli}H_{lki}=H^2/2$. For the angular average of Eq. 3.9, use $\langle n^in^jn^kn^l\rangle=\delta^{(4)}_{ijkl}/15$, where $\delta^{(4)}_{ijkl}=\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}$, with the contractions $E_{ij}E_{kl}\delta^{(4)}=2E^2$, $H_{imj}H_{kml}\delta^{(4)}=\tfrac32H^2$ and $D_{minj}D_{mknl}\delta^{(4)}=\tfrac32D^2+E^2$. The result is $(3E^2-2B^2)/5$. The flat-diamond moments per unit solid angle and per half are

$$
\int_0^1\!dt\int_0^{1-t}\!dr\,r^2\{t^4,\;t^2r^2,\;r^4\}=\Big\{\tfrac1{840},\;\tfrac1{840},\;\tfrac1{56}\Big\}. \tag{3.10}
$$

Hence

$$
\frac{\Delta V_{\rm vol\,el}}{V_{\rm flat}}=-\frac{12}{180}\left[\frac{E^2}{840}+\frac{2B^2}{840}+\frac{3E^2-2B^2}{5\cdot56}\right]l^4=l^4\left(-\frac{E^2}{1260}+\frac{B^2}{3150}\right). \tag{3.11}
$$

### 3.7 The $\nabla\nabla R$ term contributes nothing

The term $-\tfrac1{20}\nabla\nabla R\,x^4$ in Eq. 2.3 enters at first order, through $\sigma_4$ and through $\sqrt{-g}$. Its contribution is a linear functional $F$ of $T_{abcdef}=\nabla_a\nabla_bC_{cdef}$ at $O$. $F$ is invariant under rotations about $u$, so it is a sum of full contractions of $T$ with $u$, $g$ and $\epsilon$.

In every such contraction, at least one Weyl index meets a derivative index. A Weyl tensor accepts at most one $u$ per antisymmetric pair, and its traces vanish. Contracting with the inner derivative gives $\nabla^cC_{cdef}=0$ in vacuum, which is the Bianchi identity. Contracting with the outer derivative becomes the same after one commutation of the derivatives, and the commutator is quadratic in $C$. So in vacuum $F=aE^2+bB^2+c\,E\!\cdot\!B$ with universal constants. The volume does not depend on the orientation of the frame, while $E\!\cdot\!B$ changes sign under reflection, so $c=0$.

The values of $a$ and $b$ are then fixed by computation. [`check_schwarzschild.py`](checks/check_schwarzschild.py) computes the exact $\nabla\nabla R$ of Schwarzschild in the static frame, where $B=0$, and in a boosted frame, where $B\neq0$. It checks Ricci-flatness and the Ricci identity component by component. With that $T$ inserted, the volume is unchanged in both frames, which gives $a=b=0$. To show that the code path is live, a random 6-index array in the same slot gives a nonzero volume ($5603/42000$). Ref. [4] reaches the same conclusion through its identity (11g).

### 3.8 Result

Adding Eqs. 3.6 and 3.11 and the zero edge term gives

$$
\frac{V}{V_{\rm flat}}-1=l^4\Big[\Big(\tfrac1{36}-\tfrac1{1260}\Big)E^2+\Big(\tfrac1{225}+\tfrac1{3150}\Big)B^2\Big]=l^4\left(\frac{17}{630}E^2+\frac1{210}B^2\right). \tag{3.12}
$$

[`check_volume_generic.py`](checks/check_volume_generic.py) runs the whole pipeline on six random vacuum Weyl tensors: one pure-$E$, one pure-$B$ and four generic. It fits each piece to $\alpha E^2+\beta B^2+\gamma E\!\cdot\!B$ on three samples and verifies the fit on the other three with zero residual. The output is boundary $(1/36,1/225,0)$, edge $(0,0,0)$, volume element $(-1/1260,1/3150,0)$ and total $(17/630,1/210,0)$.

With Eq. 2.2 the result takes a covariant form:

$$
\frac{V}{V_{\rm flat}}=1+\frac{l^4}{63}\,T_{abcd}u^au^bu^cu^d+\frac{l^4}{720}\,C_{abcd}C^{abcd}+O(l^6), \tag{3.13}
$$

since $17E^2+3B^2=10(E^2+B^2)+7(E^2-B^2)$ ([`check_weyl_algebra.py`](checks/check_weyl_algebra.py), also in a boosted frame).

## 4. Independent check I: an exact vacuum plane wave

This section tests Eq. 3.12 on an exactly solvable spacetime. It uses neither RNC nor the world-function expansion.

### 4.1 Metric, curvature and frame

The Brinkmann metric (the standard form of a plane-wave metric, with a null coordinate $u$ and a transverse profile)

$$
ds^2=-2\,du\,dv+dx^2+dy^2+\kappa\,(x^2-y^2)\,du^2,\qquad k=\sqrt\kappa, \tag{4.1}
$$

is a constant-amplitude, linearly polarized vacuum plane wave. In this section $u$ denotes the Brinkmann null coordinate; the unit tangent of the central geodesic is $e_0$ below. [`check_planewave_exact.py`](checks/check_planewave_exact.py) verifies that the metric is Ricci-flat with $\sqrt{-g}=1$. Take $p=(u,v,x,y)=(0,0,0,0)$ and $q=(L,L,0,0)$. The straight line through them is a geodesic, which the script also verifies, with proper duration $\tau=\sqrt{2L\cdot L}=\sqrt2L$, so $l=\tau/2$. Its unit tangent is $e_0=(\partial_u+\partial_v)/\sqrt2$. With $e_1=\partial_x$, $e_2=\partial_y$ and $e_3=(\partial_u-\partial_v)/\sqrt2$ the frame is orthonormal on the axis. In that frame $E=\operatorname{diag}(-\kappa/2,\kappa/2,0)$ and $E^2=B^2=\kappa^2/2$.

### 4.2 Exact cone boundaries and volume

The vector $\partial_v$ is null and parallel. For future-directed causal curves $g(\partial_v,\dot z)=-\dot u\le0$, so $u$ is non-decreasing. The diamond therefore lies in $0\le u\le L$. Parametrize a causal curve by $u$, and write $\mathbf x=(x,y)$ for the transverse position. Causality, $-2v'+|\mathbf x'|^2+\mathbf x^{\mathsf T}K\mathbf x\le0$ with $K=\operatorname{diag}(\kappa,-\kappa)$, gives $v'\ge\tfrac12(|\mathbf x'|^2+\mathbf x^{\mathsf T}K\mathbf x)$, and equality is attained by null curves. So the slice of the causal future $J^+(p)$ at $u=s$ is $v\ge\tfrac12\mathbf x^{\mathsf T}P(s)\mathbf x$. Here $\mathbf x^{\mathsf T}P\mathbf x$ is the minimum of $\int_0^s(|\mathbf x'|^2+\mathbf x^{\mathsf T}K\mathbf x)\,du$ over transverse paths from $\mathbf 0$ to $\mathbf x$. Likewise the slice of the causal past $J^-(q)$ is $v\le L-\tfrac12\mathbf x^{\mathsf T}Q(s)\mathbf x$, with the minimum taken over $[s,L]$. The minimizers solve $\mathbf x''=K\mathbf x$, which gives

$$
P=\operatorname{diag}\big(k\coth ks,\;k\cot ks\big),\qquad Q=\operatorname{diag}\big(k\coth k(L-s),\;k\cot k(L-s)\big). \tag{4.2}
$$

The script verifies the Euler–Lagrange equation and the minimal costs. The minimizers are unique for $kL<\pi$, and the matrix $S=P+Q$ that enters below is positive definite there (individually $P$ and $Q$ are positive only for $kL<\pi/2$); this range keeps the slice before the first focal point of the transverse geodesics [11]. Only small $kL$ matters for the series. Set $S=P+Q$. Since $\sqrt{-g}=1$, each slice contributes $\int d^2x\,(L-\tfrac12\mathbf x^{\mathsf T}S\mathbf x)_+=\pi L^2/\sqrt{\det S}$, and

$$
V=\pi L^2\int_0^L\frac{ds}{\sqrt{S_+S_-}},\qquad S_+=\frac{k\sinh kL}{\sinh ks\,\sinh k(L-s)},\quad S_-=\frac{k\sin kL}{\sin ks\,\sin k(L-s)}. \tag{4.3}
$$

At $\kappa=0$ this gives $\pi\tau^4/24=V_{\rm flat}$.

### 4.3 Result

Expanding Eq. 4.3 in $k$ and integrating exactly gives

$$
\frac{V}{V_{\rm flat}}=1+\frac{\kappa^2\tau^4}{1008}+O(\kappa^4\tau^8)=1+\frac{\kappa^2l^4}{63}+\dots \tag{4.4}
$$

Eq. 3.12 with $E^2=B^2=\kappa^2/2$ gives $(17/630+3/630)\kappa^2/2=\kappa^2/63$, in agreement. Wang's Eq. 79 gives $43\,\kappa^2\tau^4/37800$, which is $86/75$ times larger. As a numerical cross-check, quadrature of the exact Eq. 4.3 at $\tau=1$ and $\kappa=10^{-1},10^{-2},10^{-3}$ gives $(V/V_{\rm flat}-1)/\kappa^2=0.00099208,\;0.000992063692,\;0.000992063494059$. These tend to $1/1008=0.000992063492$. The RNC pipeline, run on the same curvature ([`check_planewave_rnc.py`](checks/check_planewave_rnc.py)), gives the same total, $\kappa^2l^4/63$. It splits as boundary $29/1800$ and volume element $-1/4200$, in units of $\kappa^2l^4$.

This check fixes only the sum $\alpha+\beta=2/63$ of the coefficients $\alpha$ of $E^2$ and $\beta$ of $B^2$, because $E^2=B^2$ for any plane wave. Sec. 5 separates the two coefficients.

## 5. Check II: Schwarzschild in two frames (same expansion, different curvature data)

This section determines $\alpha$ and $\beta$ separately by evaluating the Schwarzschild vacuum solution in a static frame, where $B=0$, and in a boosted frame, where $B\neq0$.

[`check_schwarzschild.py`](checks/check_schwarzschild.py) computes the Riemann tensor and $\nabla\nabla$Riemann of Schwarzschild from the metric. It evaluates them at $r_0=32/7$ with $M=1$ on the equator. This radius is chosen because $1-2M/r_0=9/16$ makes every frame component rational. The tensors are transformed to two orthonormal frames, (a) the static frame and (b) a frame boosted tangentially with speed $v=3/5$. The full RNC pipeline, including the $\nabla\nabla R$ term, is then run in each frame. This check uses the same RNC pipeline as Sec. 3 but on different curvature data.

- Static frame: $E=\tfrac{M}{r^3}\operatorname{diag}(-2,1,1)$, $E^2=6M^2/r^6$, $B=0$. The computed correction is $\tfrac{17}{630}E^2l^4=\tfrac{17M^2l^4}{105\,r^6}$. Wang's Eq. 79 gives $\tfrac{254M^2l^4}{1575\,r^6}$, which is $254/255$ of the correct value.
- Boosted frame: $E'^2=\tfrac{6M^2}{r^6}\tfrac{1+v^2+v^4}{(1-v^2)^2}$ and $B'^2=\tfrac{18M^2}{r^6}\tfrac{v^2}{(1-v^2)^2}$, with $E'^2-B'^2$ unchanged. The two frames give two independent linear equations for $\alpha,\beta$ in $\alpha E^2+\beta B^2$. Their solution is $\alpha=17/630$ and $\beta=1/210$, with or without the $\nabla\nabla R$ term.

For a tangential boost of any speed $v$ the corrected result is therefore

$$
\frac{V}{V_{\rm flat}}-1=\frac{M^2l^4}{r^6}\,\frac{17+26v^2+17v^4}{105\,(1-v^2)^2}, \tag{5.1}
$$

compared with $(254+524v^2+254v^4)/(1575(1-v^2)^2)$ from Wang's Eq. 79. The script checks Eq. 5.1 against the full computation at $v=3/5$.

## 6. Correction to Wang's Eq. 79

This section locates the two points at which Ref. [4] departs from our result, and gives the corrected formula in general dimension.

Ref. [4] is careful and its framework is the one we use. We checked its intermediate equations one at a time (arXiv v2) and found that most of them hold:

- **Eq. 74**, the abridged cone boundary $r^\pm(t,\theta)$, is correct where it matters. Its angular average equals ours, Eq. 3.5, as a polynomial in $t$ for pure-$E$, pure-$B$ and generic data ([`check_boundary.py`](checks/check_boundary.py)). It reproduces the boundary term $E^2/36+B^2/225$.
- **Eq. 76** is correct and matches our $\sqrt{-g}$ pointwise.
- **Identities (11b)–(11f)** as printed are correct. We verified them for random Weyl tensors in $d=4$ and $d=5$ ([`check_wang_general_d.py`](checks/check_wang_general_d.py)).

We found two discrepancies.

### 6.1 Eq. 76 to Eq. 77: the $r^2t^2$ term

Wang's Eq. 77 replaces the $t^2r^2$ coefficient of Eq. 76 by

$$
\big(2E^{lk}D_{likj}+4H^{l}{}_{i}{}^{k}H_{(l|j|k)}+2E_{ik}E^k{}_j\big)n^in^j. \tag{6.1}
$$

In a spatial orthonormal frame the magnetic term is $2\sum_{l,k}H_{lik}(H_{ljk}+H_{kjl})$. Antisymmetry in the last two slots and relabeling the summed indices give $2\sum_{k,l}H_{kli}(H_{klj}+H_{lkj})$, precisely the magnetic term of Eq. 3.8. Its trace is $3H^2$. The electric-square term changes sign between Eqs. 76 and 77, so their mixed traces are $3H^2$ and $4E^2+3H^2$, respectively. For the purely magnetic fixture $B=\operatorname{diag}(1,-1,0)$ both traces equal 12. With Eq. 77 the integrated volume-element term is $-17E^2/18900+B^2/3150$, a shift of $-E^2/9450$ from Eq. 3.11. [Component and integration checks](checks/check_jacobian_wang77.py)

Xinglang Zhang and Zhiqing Cui identified the transposition of the first two indices of $H_{lik}$ in the earlier audit, independently derived the corrected intermediate coefficients below, and confirmed the final four-dimensional coefficients. [Community review of PC-3956](https://github.com/OpenRSI-Foundation/physics-commons/issues/2702)

### 6.2 Eq. 78 to Eq. 79: the $H^2$ coefficient

[`check_wang_general_d.py`](checks/check_wang_general_d.py) integrates Wang's Eq. 78 in general $d$ from his Eqs. 74 and 77 and identities (11b)–(11f), with the sphere averages $\langle n^in^j\rangle=\delta_{ij}/(d-1)$ and $\langle n^in^jn^kn^l\rangle=\delta^{(4)}_{ijkl}/((d-1)(d+1))$. Over the denominator $90(d-1)(d+1)(d+2)(d+3)(d+4)$, the numerator is

$$
(7d^3+58d^2+146d+108)E^2+3(d+2)(d+6)H^2-\tfrac32(d+2)D^2. \tag{6.2}
$$

The $E^2$ and $D^2$ parts reproduce Eq. 79 exactly. The $H^2$ part does not: Eq. 79 prints $6(d+2)(d+6)$. At $d=4$, Eqs. 74 and 77 yield a magnetic numerator of $180H^2$. The printed Eq. 79 doubles it to $360H^2$, changing the relative magnetic coefficient from $1/210$ to $1/105$. The electric discrepancy enters at Eq. 77 and the magnetic discrepancy enters at Eq. 79.

### 6.3 Corrected Eq. 79 in general dimension

Take Wang's derivation and replace the trace from Eq. 6.1 by the trace from Eq. 3.8, which is $3H^2$ in every dimension. Integrating Eq. 78 correctly then gives

$$
V^{(d)}=\frac{2\Omega_{d-2}l^d}{d(d-1)}+\Omega_{d-2}\,l^{d+4}\,\frac{(d+2)(7d^2+44d+58)E^2+3(d+2)(d+6)H^2-\tfrac32(d+2)D^2}{90(d-1)(d+1)(d+2)(d+3)(d+4)}+\dots \tag{6.3}
$$

where $\Omega_{d-2}$ is the area of the unit $(d-2)$-sphere. Note that $(d+2)(7d^2+44d+58)=7d^3+58d^2+146d+116$. Relative to Wang's Eq. 79 the $E^2$ polynomial gains $+8$ and the $H^2$ coefficient is halved. At $d=4$, with $H^2=2B^2$ and $D^2=4E^2$, Eq. 6.3 reduces to Eq. 3.12.

The $d=4$ case is established by Secs. 3–5. For $d=5$, [`check_general_d5.py`](checks/check_general_d5.py) runs a dimension-general version of the full pipeline ([`acd_d.py`](checks/acd_d.py)). It first reproduces the $d=4$ pipeline exactly, then evaluates two random five-dimensional Weyl tensors, for which $E^2$, $H^2$ and $D^2$ are independent. Both agree exactly with Eq. 6.3, and both disagree with the printed Eq. 79. That test omits the $\nabla\nabla C$ term. Its vanishing in $d\ge5$ rests on the argument of Sec. 3.7 and on Wang's identity (11g). We checked it numerically only in $d=4$.

### 6.4 Summary of numerical impact ($d=4$)

| | $E^2$ coefficient | $B^2$ coefficient | plane wave, coefficient of $\kappa^2\tau^4$ | static Schwarzschild, coefficient of $M^2l^4/r^6$ |
|---|---|---|---|---|
| Wang Eq. 79 | $127/4725$ | $1/105$ | $43/37800$ | $254/1575$ |
| Wang Eqs. 74 + 77 integrated | $127/4725$ | $1/210$ | — | $254/1575$ |
| This paper | $17/630$ $(=127/4725+1/9450)$ | $1/210$ | $1/1008$ | $17/105$ |

## 7. Discussion

This section explains what a diamond volume measures in vacuum, adds a related statement at order $l^2$, and lists the limitations of the paper.

### 7.1 What a diamond volume measures in vacuum

One diamond gives one number at relative order $l^4$. By Eq. 3.13, that number is $10\,W(u)+\tfrac78C_{abcd}C^{abcd}$ (divided by 630). The first term depends on $u$ through the Bel–Robinson superenergy. The second is frame-independent. In a static spacetime the rest frame has $B=0$, so a single static diamond tests only $\alpha$. The boosted frame of Sec. 5 tests the other direction, and Eq. 5.1 shows how strongly the correction grows with the boost speed.

**Proposition.** The volumes of diamonds with every central tangent $u$ through a point determine both the Bel–Robinson tensor and $C_{abcd}C^{abcd}$ there.

*Proof.* Define the totally symmetric tensor $P_{abcd}=10\,T_{abcd}+\tfrac78(C\cdot C)\,g_{(ab}g_{cd)}$, where $C\cdot C=C_{abcd}C^{abcd}$. On unit future timelike $u$ we have $g(u,u)^2=1$, so the measured coefficient equals $P(u,u,u,u)$. A homogeneous quartic is determined by its values on the open cone of future timelike vectors, and by homogeneity by its values on the unit hyperboloid. So the volumes determine $P$. $T$ is traceless in four dimensions, and the double trace of $g_{(ab}g_{cd)}$ is 8. Hence $C\cdot C=P^a{}_a{}^c{}_c/7$, and then $T=(P-\tfrac78(C\cdot C)gg)/10$. These traces are checked in [`check_weyl_algebra.py`](checks/check_weyl_algebra.py). $\square$

**Corollary.** The same vacuum volume coefficients determine $J^2$ and hence $J^4$, with $J=C_{abcd}{}^*C^{abcd}$. The signed $J$ has a twofold ambiguity when $J\ne0$.

In the normalization of Eq. 2.2, the four-dimensional identity is $4T_{abcd}T^{abcd}=I^2+J^2$, where $I=C\cdot C$. In spinor form $T$ is proportional to the product of the Weyl spinor and its conjugate. Its full contraction is therefore proportional to the squared modulus of the self-dual Weyl invariant, $|I+iJ|^2$. The normalization follows from the purely electric tensor with $E=\operatorname{diag}(-2,1,1)$, for which $I=48$ and $T_{abcd}T^{abcd}=576$. The existing algebra check verifies the identity exactly for nonzero $E$ and $B$ and verifies the recovered $J^2$ in a boosted frame. Thus $J^2=4T_{abcd}T^{abcd}-I^2$. A Weyl duality rotation leaves $T$ fixed and rotates $I+iJ$ by twice its angle. The rotation taking $I+iJ$ to $I-iJ$ leaves all the recovered volume coefficients fixed and reverses $J$. [Bel–Robinson spinor form](https://doi.org/10.1007/JHEP08%282018%29197) · [Exact contractions](checks/check_weyl_algebra.py)

A finite sufficient choice is 35 diamond directions. Evaluate the homogeneous quartic at the unit timelike vectors proportional to $(1,i/10,j/10,k/10)$, for nonnegative $i,j,k$ with $i+j+k\le4$, and undo the unit normalization by homogeneity. The resulting values give the degree-four polynomial on this simplex grid. In the falling-factorial basis, ordering the nodes and basis by total degree makes the interpolation triangular with nonzero diagonal. This gives an exact inversion with ideal aperture data. Estimating $J^2$ by subtracting two curvature squares becomes poorly conditioned near $J=0$. Kerr coupling calibration and null control

Wang [4] found that the edge area of a light-cone-cut diamond is proportional to $W$ alone in four dimensions. Jacobson, Senovilla and Speranza [8] related geodesic-ball area deficits to the Bel–Robinson tensor. For the Alexandrov interval the volume carries the additional invariant $C\cdot C$.

#### An oriented tidal read determines the sign of J

Choose a future-pointing time axis $\mathbf e_0$ and a right-handed orthonormal spatial triad with $\epsilon_{0123}=+1$. First measure the electric Weyl tensor $E$ at the common event and use an oriented principal triad $\mathbf e_i$, with eigenvalues $e_1,e_2,e_3$. In vacuum this is the signed rest-frame tidal tensor. With Ricci curvature, subtract its contribution using the Ricci tensor at the same event, for example from Sec. 7.2. For each cyclic triple $(i,j,k)=(1,2,3),(2,3,1)$, take the cross-tidal reading $K^\pm_{ij}=R(u_\pm,\mathbf e_i,u_\pm,\mathbf e_j)$ with $u_\pm=\gamma(\mathbf e_0\pm\beta\mathbf e_k)$, $0<\beta<1$, $\gamma=(1-\beta^2)^{-1/2}$. Geodesic deviation reads $-K^\pm_{ij}$ as the signed relative-acceleration gradient. All readings refer to the same event and marked transverse axes. [Gravitational compass](https://arxiv.org/abs/1511.08465) · Prior golden-boost cross-tidal read

For each pair of axes the observer reads the quadratic form $Q_{ij}(u)=R(u,\mathbf e_i,u,\mathbf e_j)$. Comparing $u_+$ and $u_-$ leaves only its bilinear term between the time and boost axes.

$$
\frac{K^+_{ij}-K^-_{ij}}{2\gamma^2\beta}
=R_{0ikj}+R_{ki0j}
=\epsilon_{kj\ell}B_{i\ell}+\epsilon_{ki\ell}B_{j\ell}
=B_{jj}-B_{ii}\equiv d_{ij}.
$$

The second equality holds even with Ricci curvature because the mixed components use four distinct orthonormal indices, so every metric factor in the Ricci subtraction vanishes. With the dual on the first pair and this orientation, $({}^\star C)_{0i0j}=B_{ij}$ and $J=16E_{ij}B^{ij}$. Since $e_1+e_2+e_3=0$, the two boost pairs give

$$
J=16\bigl(-e_1 d_{12}+e_3 d_{23}\bigr).
$$

The calibrated reversal is the real version of the displaced quadratic read in the Linearization Boundary paper and the trace polarization in the tower paper. The boost speed $\beta=\sqrt5/3=\tanh(2\log\varphi)$ gives an explicit golden setting with $\gamma=3/2$. The algebra works at any common nonzero speed. It uses the local limit of the tidal measurements. Finite baselines require their own calibration. Linearization Boundary, §4.3 · Tower paper, Theorem 4.3

In the arithmetic encoding on the branch $\varphi\equiv11\bmod109$, $\beta\equiv7$ and the gain $2\gamma^2\beta=3\sqrt5/2$ has residue $86$. The gain is a 109-adic unit, so each nonzero $d_{ij}$ and its paired tidal difference first appear at the same digit. Reversing the order of the pair changes the sign of that digit. Exact boost settings and replay

The check uses two algebraic vacuum Weyl tensors with $E=\operatorname{diag}(2,1,-3)$ and $B=\pm2E$. They have identical leading diamond volumes in every direction, since they have the same $I$ and are related by the duality rotation with cosine $-3/5$ and sine $4/5$. The two oriented boost pairs give $J=+448$ and $J=-448$, in agreement with direct dual contraction. A separate tensor with nonzero Ricci components and nonaligned $E,B$ gives $J=176$ after the rest-frame Ricci subtraction. Both results hold exactly at the golden speed and at $\beta=3/5$. [Reproduction code](checks/check_oriented_pontryagin.py) · Exact tidal records

### 7.2 A related statement at order $l^2$, with matter

The same pipeline reproduces Eq. 1.1, which is Eq. 73 of Gibbons and Solodukhin [2] at $d=4$. It also reproduces their edge-area result $A/A_{\rm flat}=1-R\tau^2/72$ (their Eq. 81), whose $R_{ab}u^au^b$ term vanishes in $d=4$ ([`check_ricci_order.py`](checks/check_ricci_order.py)). These give the following statement about diamonds whose central tangents share one speed. It lies outside the vacuum calculation; we include it because it uses the same machinery.

**Proposition.** Volumes of diamonds whose central velocities $u=\gamma(1,\beta\mathbf n)$ all share one speed $0<\beta<1$ determine the Ricci tensor up to exactly one direction, $\widehat R\equiv R_{ab}+\tfrac R6g_{ab}\propto\operatorname{diag}(-\beta^2,1,1,1)$. A single edge area, at any speed, removes it.

*Proof.* By Eq. 1.1 each volume measures $\widehat R(u,u)$. Let $\widehat R(u,u)=0$ for all unit $\mathbf n$. The part odd in $\mathbf n$ gives $\widehat R_{0i}=0$. The even part gives $\widehat R_{00}+\beta^2\widehat R_{ij}n^in^j=0$ for all $\mathbf n$, so $\widehat R_{ij}=-\widehat R_{00}\beta^{-2}\delta_{ij}$. That is the stated one-dimensional kernel. On it the trace is $g^{ab}\widehat R_{ab}=c(3+\beta^2)$ for $\widehat R=c\operatorname{diag}(-\beta^2,1,1,1)$, and $g^{ab}\widehat R_{ab}=\tfrac53R$, so $R=\tfrac35(3+\beta^2)c\neq0$. The edge area measures $R$ alone. $\square$

The script confirms rank 9 for the nine directions $\pm e_i$ and $(e_i+e_j)/\sqrt2$, and rank 10 once the edge area is added, at $\beta=3/5$ and $\beta=\sqrt5/3$. This proposition is the Gibbons–Solodukhin Ricci inverse; a 2026-12-01 review found the proof complete and kept it here as part of this paper rather than as a separate note (Appendix B).

### 7.3 Limitations

- The coefficients are established in $d=4$ by three routes. In $d=5$ the full pipeline agrees with Eq. 6.3, but without the $\nabla\nabla C$ term. That term's vanishing for $d\ge5$ is argued, not tested.
- The RNC coefficients of Eq. 2.3 were fitted from a three-dimensional Lorentzian test metric. Their dimension independence is assumed, as is standard.
- The absence of odd orders, and hence the $O(l^6)$ remainder, rests on the $u\to-u$ argument of Sec. 2.4. Only the cubic RNC term was tested directly.
- The generic-$E,B$ fit uses finitely many random samples. Because the correction must be a combination of the three quadratic invariants $E^2$, $B^2$ and $E\!\cdot\!B$, three samples determine it, and three held-out samples agree exactly.
- We did not re-examine Wang's other results, such as the edge areas, maximal-slice volumes and Table II.

## Appendix A. Verification

Run `checks/run_all.sh` to execute every script in sequence. It writes `checks/out/<name>.txt` and `checks/out/summary.txt`. The run reported here used Python 3.10.14, SymPy 1.14.0 and mpmath 1.3.0 on an Apple M3 Pro laptop, one script at a time. All arithmetic is exact except for the quadrature in `check_planewave_exact.py`. Times are wall-clock. Each script can also be run alone with `python3 checks/<name>.py` and prints a line containing PASS or FAIL.

| Script | Claim checked | Result | Time |
|---|---|---|---|
| `check_rnc_coefficients.py` | Eq. 2.3 coefficients $-\frac13,-\frac16,\frac2{45},-\frac1{20}$ from the exponential map of a generic metric | PASS | 36 s |
| `check_weyl_algebra.py` | Eq. 2.2 for two frames; $17E^2+3B^2=10W+\frac78C^2$; double trace for Sec. 7.1 | PASS | 1 s |
| `check_boundary.py` | Eq. 3.4 pointwise; Eq. 3.5; Eq. 3.6; Wang Eq. 74 averages equal ours | PASS | 9 s |
| `check_jacobian_wang77.py` | Eq. 3.7 = Wang Eq. 76; Eq. 3.8 and $\operatorname{tr}Q=3H^2$; Eq. 3.11; Wang Eq. 77 trace $4E^2+3H^2$ and its volume term | PASS | 4 s |
| `check_parity_cubic.py` | cubic RNC term contributes zero at first order (Sec. 2.4) | PASS | 9 s |
| `check_volume_generic.py` | Eq. 3.12 for generic $E,B$; pieces; no $E\!\cdot\!B$ term | PASS | 40 s |
| `check_planewave_rnc.py` | RNC pipeline on plane-wave curvature: $1/63$, split $29/1800$, $-1/4200$ | PASS | 1 s |
| `check_planewave_exact.py` | Sec. 4: curvature and frame, minimal costs, Eq. 4.3, Eq. 4.4, quadrature | PASS | 10 s |
| `check_schwarzschild.py` | Sec. 5 and Sec. 3.7: two frames, $\alpha=17/630$, $\beta=1/210$, $\nabla\nabla R$ contributes 0, Eq. 5.1 | PASS | 28 s |
| `check_wang_general_d.py` | Eq. 6.2 from Wang's inputs; printed Eq. 79 differs only in $H^2$; Eq. 6.3; (11b)–(11f) in $d=4,5$ | PASS | 1 s |
| `check_general_d5.py` | full pipeline in $d=5$ agrees with Eq. 6.3 (two random Weyl tensors) | PASS | 76 s |
| `check_ricci_order.py` | Eq. 1.1 and edge area (GS Eqs. 73, 81); fixed-speed ranks 9 and 10 | PASS | 24 s |
| `check_planewave_series_and_golden_frame.py` | Appendix B: closed-form $\kappa^2$ series of Eq. 4.3; boosted Schwarzschild $E'^2$, $B'^2$; golden frame | PASS | 0.6 s |

## Appendix B. 2026-12-01 verification

Labels: **PROVED** means the argument is given here. **CHECKED** means a computation was run and its output is quoted. **REPLAYED** means a stored repo output was read, not recomputed. Predictions were written down before the runs.

**Plane wave, by hand (PROVED, and CHECKED by [`check_planewave_series_and_golden_frame.py`](checks/check_planewave_series_and_golden_frame.py), [output](checks/out/check_planewave_series_and_golden_frame.txt)).** Write $h(x)=\sinh x\sin x/x^2=1-x^4/90+O(x^8)$. Eq. 4.3 factors as $S_+S_-=\dfrac{L^2}{s^2(L-s)^2}\,\dfrac{h(kL)}{h(ks)\,h(k(L-s))}$. Since $h$ depends only on $x^4=\kappa^2(\cdot)^4$, the $\kappa^1$ term vanishes and

$$\frac{V}{V_{\rm flat}}-1=-\frac{\kappa^2}{180}\,\frac{\int_0^L s(L-s)\big(s^4+(L-s)^4-L^4\big)\,ds}{\int_0^L s(L-s)\,ds}=\frac{\kappa^2L^4}{252}=\frac{\kappa^2\tau^4}{1008}.$$

Quadrature of the exact Eq. 4.3 at $\tau=1$, $\kappa=10^{-3}$ gives $0.000992063494$, against $1/1008=0.000992063492$. The corrected coefficients give the same $\kappa^2\tau^4/1008$, and Wang's give $43\kappa^2\tau^4/37800$, which is $86/75$ times larger. **Scope:** because $E^2=B^2$ for every plane wave, this tests only the sum $\alpha+\beta=2/63$.

**Golden frame (CHECKED).** The script builds the Schwarzschild Weyl tensor from $E=(M/r^3)\operatorname{diag}(-2,1,1)$, $B=0$, boosts it tangentially at speed $v$, and reads $E'^2=6(1+v^2+v^4)/(1-v^2)^2$ and $B'^2=18v^2/(1-v^2)^2$ in units of $M^2/r^6$. At the golden rapidity $2\ln\varphi$, where $v=\sqrt5/3$ and $\gamma=3/2$:

- $E'^2=453/8$ and $B'^2=405/8$;
- the corrected bracket is $743/420$ and Wang's Eq. 79 gives $6313/3150$;
- the ratio is $12626/11145=1.1329$, so Wang's formula is $13.3\%$ too high;
- in the static frame the ratio is $254/255$, so Wang's formula is $0.39\%$ too low.

The ratio $R(w)$, with $w=v^2$, satisfies $dR/dw=768(1-w)(1+w)/\big(5(17w^2+26w+17)^2\big)>0$. It therefore rises monotonically from $254/255$ at rest to $86/75$ as $v\to1$, which is the plane-wave ratio. The golden frame sits near the top of that range. All of this matched the prediction written before the run. The static observer is blind to $\beta$ because $B=0$ in its frame; the golden boost turns the doubled $\beta$ into a 13% effect.

**What the golden-frame number rests on (REPLAYED).** It uses $\alpha$ and $\beta$ separately, and those come from the two-frame Schwarzschild run of Sec. 5. Its stored output (`checks/out/check_schwarzschild.txt`, 26.8 s) reports $\alpha=17/630$ and $\beta=1/210$ with and without the $\nabla\nabla R$ term, and the boosted $E^2$, $B^2$ forms agree with the independent construction above. It was not re-run on 2026-12-01.

**Record state (CITED).** arXiv:1904.01034 still has v2 of 22 August 2019 as its latest version, with the comment "published version", and no erratum is listed.

**Base-109 reading.** No coefficient contains a factor of 109 ($630=2\cdot3^2\cdot5\cdot7$, $1008=2^4\cdot3^2\cdot7$). The useful golden read is the frame, not a residue.

**Status: ready to send to Wang or to submit as a comment.** The open points are unchanged and are listed in Sec. 7.3.

## References

1. J. Myrheim, *Statistical geometry*, CERN preprint CERN-TH-2538 (1978).
2. G. W. Gibbons and S. N. Solodukhin, *The geometry of small causal diamonds*, Phys. Lett. B 649, 317 (2007), arXiv:hep-th/0703098.
3. S. Khetrapal and S. Surya, *Boundary term contribution to the volume of a small causal diamond*, Class. Quantum Grav. 30, 065005 (2013), arXiv:1212.0629.
4. J. Wang, *Geometry of small causal diamonds*, Phys. Rev. D 100, 064020 (2019), arXiv:1904.01034 (v2 used throughout).
5. L. Brewin, *Riemann normal coordinate expansions using Cadabra*, Class. Quantum Grav. 26, 175017 (2009), arXiv:0903.2087.
6. J. L. Synge, *Relativity: The General Theory* (North-Holland, Amsterdam, 1960).
7. E. Poisson, A. Pound and I. Vega, *The motion of point particles in curved spacetime*, Living Rev. Relativ. 14, 7 (2011), arXiv:1102.0529.
8. T. Jacobson, J. M. M. Senovilla and A. J. Speranza, *Area deficits and the Bel–Robinson tensor*, Class. Quantum Grav. 35, 085005 (2018), arXiv:1710.07379.
9. L. Machet and J. Wang, *On the continuum limit of Benincasa–Dowker–Glaser causal set action*, Class. Quantum Grav. 38, 015010 (2021), arXiv:2007.13192.
10. C. Berthiere, G. Gibbons and S. N. Solodukhin, *Comparison theorems for causal diamonds*, Phys. Rev. D 92, 064036 (2015), arXiv:1507.03619.
11. A. I. Harte and T. D. Drivas, *Caustics and wave propagation in curved spacetimes*, Phys. Rev. D 85, 124039 (2012), arXiv:1202.0540.
