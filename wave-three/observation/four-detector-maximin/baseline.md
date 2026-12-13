# Polarization blindness of gravitational-wave detector networks

## Abstract

A ground-based interferometer, in the long-wavelength limit, records one linear combination of the strain components of a passing gravitational wave. For a wave from a known direction the two tensor polarizations can be recovered from a network exactly when no nonzero transverse trace-free strain from that direction is invisible to every detector. We prove three statements. (A) Every network of at most three detectors, of any orientation, is blind to some nonzero tensor polarization from at least one sky axis; when the network's blind space is exactly two-dimensional and not made of singular tensors only, there are one, two or three such axes, generically one or three. (B) A four-detector network recovers both polarizations from every direction if and only if its response map has rank four and the trace-free tensor $K$ spanning its one-dimensional kernel is invertible; when $\det K=0$ the blind axis is the null axis of $K$. (C) In the good case the worst-direction sensitivity is at least $s_4\sqrt{3/2}\,|\lambda_{\rm mid}(K)|$, where $s_4$ is the smallest nonzero singular value of the response map and $\lambda_{\rm mid}$ the middle eigenvalue of the unit-norm $K$; the bound is attained. The proofs are elementary linear algebra. As a worked example (numerical), the nominal Hanford–Livingston–Virgo geometry has exactly three blind axes, and adding KAGRA removes them with a certified worst-case response of at least $0.0349$.

## Problem

A plane gravitational wave from a fixed direction has two tensor polarizations, plus and cross. Each detector of a network records a single time series. With $N$ detectors and the source direction known (for example from an electromagnetic counterpart), when can the network recover both polarization waveforms, and how badly conditioned can that recovery become over the sky? The phenomenon of weak sensitivity to the second polarization over parts of the sky is well known in data analysis [KMRM05; Sch11]. The question here is the exact one: for which networks is there a direction from which some nonzero polarization produces identically zero output in every detector, and what replaces "identically zero" by a quantitative bound when there is none.

## Main result

Notation is fixed in the next section; in brief, $\mathcal S$ is the five-dimensional space of real symmetric trace-free $3\times3$ matrices, $T_n\subset\mathcal S$ is the two-dimensional space of strains transverse to the unit vector $n$, and the network map is $\mathcal D:\mathcal S\to\mathbb R^N$, $\mathcal D(H)=(\langle D_1,H\rangle,\dots,\langle D_N,H\rangle)$. A unit vector $n$ is a *blind axis* if $\ker\mathcal D\cap T_n\neq\{0\}$.

**Hypotheses.** (H1) Each detector's output, after removal of its known arrival-time delay, is a fixed real linear functional of the strain tensor, $d_i(t)=\langle D_i,H(t)\rangle$ with $D_i\in\mathcal S$ (long-wavelength limit, calibrated, noise-free model). (H2) The wave is a plane wave of tensor type from a known direction $n$, so $H(t)\in T_n$ for all $t$. No source model is assumed, and the $D_i$ need not come from L-shaped interferometers.

**Theorem A (three detectors are blind somewhere).** Under (H1), for $N\le3$ and any $D_1,\dots,D_N\in\mathcal S$, there is a unit vector $n$ and a unit-norm $K\in T_n$ with $\mathcal DK=0$. The wave $H(t)=h(t)K$ from direction $\pm n$ produces identically zero output in every detector for every waveform $h$.

**Proposition A′ (how many blind axes).** If $\dim\ker\mathcal D=2$ and $\det$ does not vanish identically on $\ker\mathcal D$, the network has one, two or three blind axes (each up to sign), and for kernels with nonzero cubic discriminant it has one or three. If $\det$ vanishes identically on $\ker\mathcal D$, there can be infinitely many; an example is blind along a whole great circle.

**Theorem B (when four detectors suffice).** Under (H1) with $N=4$, both polarizations are recoverable from every direction if and only if $\operatorname{rank}\mathcal D=4$ and the generator $K$ of the one-dimensional kernel satisfies $\det K\neq0$. If $\operatorname{rank}\mathcal D=4$ and $\det K=0$, there is exactly one blind axis (up to sign), the null axis of $K$. More generally, for any $N$: rank at most $3$ forces a blind axis, rank $5$ excludes one, and rank $4$ behaves as stated.

**Theorem C (stability bound).** Suppose $\operatorname{rank}\mathcal D=4$, $K$ spans $\ker\mathcal D$ with $\|K\|_F=1$, and $s_4$ is the smallest nonzero singular value of $\mathcal D$. Let
$$\sigma_{\min}=\min_{|n|=1}\sigma_2\bigl(\mathcal D|_{T_n}\bigr),$$
where $\sigma_2$ is the smaller singular value of the $N\times2$ antenna matrix of direction $n$ in an orthonormal plus/cross basis. Then
$$\sigma_{\min}\ \ge\ s_4\sqrt{\tfrac32}\,|\lambda_{\rm mid}(K)|,$$
the right side is positive exactly when $\det K\neq0$, and equality holds for the network of Example 5 below.

## Setup and notation

$\mathcal S$ is the space of real symmetric trace-free $3\times3$ matrices with the Frobenius inner product $\langle A,B\rangle=\operatorname{tr}(AB)$ and norm $\|A\|_F$; $\dim\mathcal S=5$. For a unit vector $n$,
$$T_n=\{H\in\mathcal S:Hn=0\},$$
the transverse trace-free strains for propagation along $\pm n$. It is two-dimensional: in an orthonormal frame $(p,q,n)$ it is spanned by the plus and cross patterns $e_+=(pp^{\mathsf T}-qq^{\mathsf T})/\sqrt2$ and $e_\times=(pq^{\mathsf T}+qp^{\mathsf T})/\sqrt2$, which we normalize to unit Frobenius norm.

An L-shaped interferometer with orthogonal unit arm vectors $a,b$ has detector tensor $D=\tfrac12(aa^{\mathsf T}-bb^{\mathsf T})\in\mathcal S$ and reads $\langle D,H\rangle$. Every linear functional on $\mathcal S$ has the form $\langle D,\cdot\rangle$ for a unique $D\in\mathcal S$, so (H1) covers any linear detector. The usual antenna patterns $F_{+,\times}$ use polarization tensors of Frobenius norm $\sqrt2$, so they are $\sqrt2$ times the responses in our normalization.

Both polarizations are recoverable from direction $n$ exactly when $\mathcal D|_{T_n}$ is one-to-one, that is, $\ker\mathcal D\cap T_n=\{0\}$. Its smallest singular value $\sigma_2(\mathcal D|_{T_n})=\min\{\|\mathcal DH\|_2:H\in T_n,\ \|H\|_F=1\}$ controls noise amplification in least-squares recovery.

For a symmetric matrix $A$ write $\lambda_1(A)\le\lambda_2(A)\le\lambda_3(A)$ for its eigenvalues; $\lambda_{\rm mid}=\lambda_2$.

## Proof

### Lemma 1 (which trace-free matrices are transverse)

*A nonzero $K\in\mathcal S$ lies in $T_n$ for some unit $n$ if and only if $\det K=0$. In that case the eigenvalues of $K$ are $(-\lambda,0,\lambda)$ with $\lambda>0$, the null space is one-dimensional, and the axis $\pm n$ is unique.*

*Proof.* If $Kn=0$ with $n\neq0$ then $\det K=0$. Conversely, if $\det K=0$ choose a unit $n$ with $Kn=0$; then $K$ is symmetric, trace-free and annihilates $n$, so $K\in T_n$. Its eigenvalues contain $0$ and sum to $0$, so they are $(-\lambda,0,\lambda)$, and $\lambda\neq0$ because $K\neq0$. So $0$ is a simple eigenvalue and the null space is a line. ∎

Consequently the set of unit $H\in\mathcal S$ with $\det H=0$ is exactly the union over $n$ of the unit spheres of $T_n$, and
$$\sigma_{\min}=\min\{\|\mathcal DH\|_2:\ H\in\mathcal S,\ \|H\|_F=1,\ \det H=0\},$$
a minimum of a continuous function over a compact set, hence attained.

### Lemma 2 (overlap of a transverse tensor with a fixed trace-free tensor)

*Let $K\in\mathcal S$ with $\|K\|_F=1$ and eigenvalues $k_1\le k_2\le k_3$. For every $H\in\mathcal S$ with $\|H\|_F=1$ and $\det H=0$,*
$$1-\langle H,K\rangle^2\ \ge\ \tfrac32k_2^2,$$
*with equality when $H=(v_3v_3^{\mathsf T}-v_1v_1^{\mathsf T})/\sqrt2$ for orthonormal eigenvectors $v_1,v_3$ of $K$ with eigenvalues $k_1,k_3$.*

*Proof.* By Lemma 1 and $\|H\|_F=1$, the eigenvalues of $H$ are $(-1,0,1)/\sqrt2$. Von Neumann's trace inequality [VN37] for real symmetric matrices, $\operatorname{tr}(HK)\le\sum_i\lambda_i(H)\lambda_i(K)$, gives $\langle H,K\rangle\le(k_3-k_1)/\sqrt2$; applied to $-H$, which has the same eigenvalues, it gives $-\langle H,K\rangle\le(k_3-k_1)/\sqrt2$. For the stated $H$ the inner product equals $(k_3-k_1)/\sqrt2$. Now $k_1+k_2+k_3=0$ and $k_1^2+k_2^2+k_3^2=1$. Substituting $k_2=-(k_1+k_3)$ gives $k_2^2=k_1^2+k_3^2+2k_1k_3$ and $1=2(k_1^2+k_3^2+k_1k_3)$, hence $k_1^2+k_3^2=\tfrac12-k_1k_3$ and $k_1k_3=k_2^2-\tfrac12$. Therefore
$$1-\frac{(k_3-k_1)^2}2=1-\frac{k_1^2+k_3^2}2+k_1k_3=\frac34+\frac32k_1k_3=\frac32k_2^2 .\qquad ∎$$

Since $K\neq0$ is trace-free, $k_1<0<k_3$, so $\det K=k_1k_2k_3=0$ exactly when $k_2=0$.

### Proof of Theorem A

$\dim\ker\mathcal D\ge5-N\ge2$. Choose orthonormal $A,B\in\ker\mathcal D$ and put $K_\theta=\cos\theta\,A+\sin\theta\,B$, a unit-norm element of $\ker\mathcal D$, and $f(\theta)=\det K_\theta$, a continuous function. Because the matrices are $3\times3$,
$$f(\theta+\pi)=\det(-K_\theta)=-\det K_\theta=-f(\theta).$$
If $f(0)=0$ put $\theta^*=0$. Otherwise $f(0)$ and $f(\pi)=-f(0)$ have opposite signs and the intermediate value theorem gives $\theta^*\in(0,\pi)$ with $f(\theta^*)=0$. By Lemma 1, $K_{\theta^*}\in T_n$ for its null axis $n$, and $\mathcal DK_{\theta^*}=0$. The wave $h(t)K_{\theta^*}$ then gives $d_i(t)=h(t)\langle D_i,K_{\theta^*}\rangle=0$ for all $i$ and $t$. ∎

### Proof of Proposition A′

Let $\ker\mathcal D=\operatorname{span}(A,B)$. A unit $n$ is a blind axis exactly when some nonzero $K\in\ker\mathcal D$ satisfies $Kn=0$, and by Lemma 1 such $K$ are exactly the nonzero singular elements of $\ker\mathcal D$, each with a unique axis. If two linearly independent kernel elements had the same null axis $n$, every element of their span, which is all of $\ker\mathcal D$, would annihilate $n$, and $\det$ would vanish identically on $\ker\mathcal D$. So when $\det$ is not identically zero on the kernel, blind axes (up to sign) are in bijection with the lines $[K]\subset\ker\mathcal D$ on which $\det$ vanishes, that is, with the distinct real projective zeros of the binary cubic form $(c,s)\mapsto\det(cA+sB)$. A nonzero real binary cubic has one, two or three distinct real projective zeros (at least one because the degree is odd, and exactly two only when one of them is a double zero); when its discriminant is nonzero the zeros are simple and their number is one or three.

*Example (identically singular kernel).* Take detectors with arms $(e_1,e_2)$, $(e_1,e_3)$ and $((e_2+e_3)/\sqrt2,(e_2-e_3)/\sqrt2)$, with tensors $\tfrac12\operatorname{diag}(1,-1,0)$, $\tfrac12\operatorname{diag}(1,0,-1)$ and $\tfrac12(e_2e_3^{\mathsf T}+e_3e_2^{\mathsf T})$. A trace-free diagonal matrix orthogonal to the first two is zero, so the kernel is spanned by $e_1e_2^{\mathsf T}+e_2e_1^{\mathsf T}$ and $e_1e_3^{\mathsf T}+e_3e_1^{\mathsf T}$. The element $\alpha(e_1e_2^{\mathsf T}+e_2e_1^{\mathsf T})+\beta(e_1e_3^{\mathsf T}+e_3e_1^{\mathsf T})$ has rank at most $2$ and annihilates $(0,\beta,-\alpha)$. So every unit vector orthogonal to $e_1$ is a blind axis. ∎

### Proof of Theorem B

If $\operatorname{rank}\mathcal D\le3$, then $\dim\ker\mathcal D\ge2$ and the proof of Theorem A gives a blind axis. If $\operatorname{rank}\mathcal D=5$, $\ker\mathcal D=\{0\}$ and there is none. If $\operatorname{rank}\mathcal D=4$, $\ker\mathcal D=\mathbb RK$, so $\ker\mathcal D\cap T_n\neq\{0\}$ exactly when $K\in T_n$, that is, $Kn=0$. By Lemma 1 such an $n$ exists exactly when $\det K=0$, and then it is the unique null axis of $K$. With $N=4$ the rank is at most $4$, which gives the stated equivalence. ∎

### Proof of Theorem C

Let $H\in\mathcal S$ with $\|H\|_F=1$ and $\det H=0$. The component $H-\langle H,K\rangle K$ is orthogonal to $\ker\mathcal D$, on whose orthogonal complement $\mathcal D$ has singular values $s_1\ge\dots\ge s_4>0$, and $\mathcal DH=\mathcal D(H-\langle H,K\rangle K)$. Hence
$$\|\mathcal DH\|_2\ \ge\ s_4\,\|H-\langle H,K\rangle K\|_F=s_4\sqrt{1-\langle H,K\rangle^2}\ \ge\ s_4\sqrt{\tfrac32}\,|k_2|$$
by Lemma 2. Minimizing over such $H$ and using the characterization of $\sigma_{\min}$ after Lemma 1 gives the bound. The right side is positive exactly when $k_2\neq0$, that is, $\det K\neq0$. ∎

### Example 5 (an ideal network where the bound is attained)

Take four detectors with arm pairs $((e_i+e_j)/\sqrt2,(e_i-e_j)/\sqrt2)$ for $(i,j)=(1,2),(1,3),(2,3)$, whose tensors are $\tfrac12(e_ie_j^{\mathsf T}+e_je_i^{\mathsf T})$, and a fourth with arms $(e_1,e_2)$, tensor $\tfrac12\operatorname{diag}(1,-1,0)$. Each of these four tensors is $1/\sqrt2$ times a unit vector of an orthonormal set in $\mathcal S$, so $\operatorname{rank}\mathcal D=4$, $s_1=\dots=s_4=1/\sqrt2$, and $\mathcal D$ acts on $(\ker\mathcal D)^\perp$ as $1/\sqrt2$ times an isometry. The kernel is spanned by the unit tensor $K=\operatorname{diag}(1,1,-2)/\sqrt6$, which is invertible, so by Theorem B this four-detector network recovers both polarizations from every direction. Its eigenvalues are $k_1=-2/\sqrt6$, $k_2=k_3=1/\sqrt6$, and the bound is $s_4\sqrt{3/2}/\sqrt6=s_4/2=1/(2\sqrt2)=0.35355\ldots$. For $H=(uu^{\mathsf T}-e_3e_3^{\mathsf T})/\sqrt2$ with $u$ a unit vector in the $(e_1,e_2)$ plane, Lemma 2 holds with equality, and because all $s_i$ are equal the first inequality in the proof of Theorem C is an equality too. So $\sigma_{\min}=1/(2\sqrt2)$, attained at the directions $n\perp e_3$, $n\perp u$, that is, on the equator of $e_3$. (Numerically, a sky scan with local refinement finds $0.3535533905932736$ at a direction with $e_3$-component $-1.6\times10^{-9}$.)

### Remark (frequency domain, delays and noise weighting)

In the frequency domain the arrival-time delays multiply detector $i$'s row by a unit-modulus phase, and noise whitening multiplies it by a positive weight. Both replace $\mathcal D$ by $\Lambda\mathcal D$ with $\Lambda$ diagonal and invertible, which does not change $\ker\mathcal D$. Over $\mathbb C$, the complexified map has kernel $(\ker\mathcal D)\otimes\mathbb C$ because $\mathcal D$ is real, and $(\ker\mathcal D\otimes\mathbb C)\cap(T_n\otimes\mathbb C)=(\ker\mathcal D\cap T_n)\otimes\mathbb C$, so complex polarization amplitudes are blind from the same axes. Hence Theorems A and B and Proposition A′ hold frequency by frequency and do not depend on noise curves. The quantities $s_4$ and $\sigma_{\min}$ in Theorem C do depend on the weights: Theorem C applies to the weighted map $\Lambda\mathcal D$ with its own $s_4$ (the unit-norm kernel generator $K$ is unchanged).

## Checks and worked example

Theorems A, B, C, Proposition A′ and Example 5 are proved above. The following checks test each step on random inputs and compute the worked example. The worked-example numbers use double precision and nominal geometry. Run `sh checks/run_all.sh` with Python 3, NumPy and SciPy. The [check package](checks/) takes about 20 seconds on a laptop and ends with `ALL CHECKS PASS`.

| Script | What it checks | Result |
|---|---|---|
| `check_lemmas.py` | Lemma 1 on 2000 random pencils; Lemma 2 (von Neumann maximum attained by aligned eigenvectors; the $\tfrac32k_2^2$ identity) on 300 random $K$; Theorem A on 300 random three-detector networks of L-shaped detectors (response at each predicted blind axis); Theorems B and C on 40 random four-detector networks (sky scan of 3000 directions plus local refinement versus the bound); the converse of Theorem B on 100 networks built to have singular $K$; invariance of the kernel under positive weights | blind-axis responses $\le8\times10^{-16}$; axis counts 170 networks with one, 130 with three; measured $\sigma_{\min}/\text{bound}\in[1.06,9.51]$ |
| `check_edge_cases.py` | a repeated detector (rank 2); the great-circle example of Proposition A′; a rank-3 four-detector network; Example 5 | responses $\le4\times10^{-15}$ on predicted blind axes and $0$ on the great circle; Example 5 sky minimum equals the bound $0.35355339$ |
| `check_real_network.py` | the worked example below | values below |

**Worked example (numerical).** Arm unit vectors are the Earth-fixed constants of LALSuite [LAL18] for LIGO Hanford (H), LIGO Livingston (L), Virgo (V) and KAGRA (K), with equal weights. Axes are given as Earth-fixed longitude and latitude, with antipodes implied.

- *HLV.* $\operatorname{rank}\mathcal D=3$, singular values $(0.9799,0.7100,0.1891)$, and the kernel cubic has three real zeros, so (Proposition A′) there are exactly three blind axes:

  | blind axis (lon, lat) | HLV response | HLVK response |
  |---|---|---|
  | $(-142.207^\circ,\ 49.198^\circ)$ | $1.4\times10^{-16}$ | $0.1099$ |
  | $(57.230^\circ,\ 57.913^\circ)$ | $2.1\times10^{-17}$ | $0.3499$ |
  | $(134.817^\circ,\ 0.057^\circ)$ | $1.5\times10^{-16}$ | $0.4431$ |

  On a 40,000-point near-uniform sky grid, 2.1% of directions have $\sigma_2<0.05$ and 10.3% have $\sigma_2<0.1$.
- *HLVK.* $\operatorname{rank}\mathcal D=4$ with singular values $(1.0286,0.8190,0.4898,0.1770)$. The unit kernel tensor has eigenvalues $(-0.77374,0.16104,0.61270)$, so $\det K=-0.0763\neq0$ and by Theorem B the four-detector network recovers both polarizations from every direction. Theorem C gives $\sigma_{\min}\ge0.034917$. The measured minimum (grid plus Nelder–Mead refinement) is $0.048563$ at $(-158.06^\circ,58.42^\circ)$, a ratio of $1.39$ to the bound.

These are nominal-geometry, equal-weight numbers in the unit-Frobenius normalization (multiply by $\sqrt2$ for the usual $F_{+,\times}$ normalization). Real noise weights change $s_4$ and $\sigma_{\min}$ but not the rank test or the blind axes, and detector duty cycles decide which subnetwork applies to a given event.

## Scope and remarks

**What is proved.** Exact statements (A, A′, B, C) in the calibrated, long-wavelength, known-direction model with tensor polarizations only. The bound of Theorem C certifies a positive worst case over the continuous sky without a sky grid.

**What is not claimed.**

- Finite-arm-length (high-frequency) response, calibration errors, and unknown source direction are outside the model.
- Non-tensor (scalar, vector) polarizations are not treated; with them the strain space is larger and the counting changes.
- The statements are model-free. A source model that ties the two polarizations together (for example a compact-binary waveform with known inclination dependence) can constrain a polarization to which the network is blind.
- The bound of Theorem C is attained by Example 5 but can be loose: on 40 random four-detector networks the measured ratio $\sigma_{\min}/\text{bound}$ ranged from $1.06$ to $9.5$.

**Relation to the literature.** That three detectors are redundant for the two polarizations, so that a three-detector network has a null stream, is standard [GT89; WS05; Cha06], as is weak sensitivity to the second polarization over parts of the sky. Klimenko et al. [KMRM05] define a network alignment factor, note that the second polarization cannot be detected by co-aligned detectors, and report that it is small over large fractions of the sky for realistic networks; they do not claim exact zeros for every three-detector network. Rakhmanov [Rak06] relates inconsistencies of burst likelihood methods to rank deficiency of the network response matrix and discusses why both singular values cannot vanish at once for a general network; that is a statement about total blindness, not about one polarization. Schutz [Sch11] notes that, because Hanford and Livingston are nearly aligned, polarization and sky position depend on Virgo seeing the signal comparably. Boyle [Boy10] constructs isotropic networks; the minimal two-arm one has five detectors and measures all five trace-free strain components, and three- and four-detector networks are not treated there. We also searched the polarization-test literature: a full-text keyword search of eight papers [TNM18; TNN19; TNN20; IWMP15; IW17; CYC12; HEIA18; Svi17], with the closest passages read, found none of the statements A, B or C. Hagihara et al. [HEIA18] come closest: they locate sky points where scalar modes drop out of four-detector null streams, which is a different statement. INSPIRE full-text searches for phrases such as "blind to one polarization" and "insensitive to one polarization" with "three detectors" returned only unrelated hits. This is a limited search, not a proof of novelty. The linear algebra is elementary (a real pencil of odd-size symmetric matrices contains a singular member), and a specialist may reasonably regard Theorem A as folklore; its value here is that it is exact, network-independent and easy to check.

## References

- [Boy10] L. Boyle, arXiv:1003.4946 (2010).
- [Cha06] S. Chatterji et al., Phys. Rev. D 74 (2006) 082005, arXiv:gr-qc/0605002.
- [CYC12] K. Chatziioannou, N. Yunes and N. Cornish, *Model-independent test of general relativity: an extended post-Einsteinian framework with complete polarization content*, Phys. Rev. D 86 (2012) 022004, arXiv:1204.2585.
- [GT89] Y. Gürsel and M. Tinto, Phys. Rev. D 40 (1989) 3884.
- [HEIA18] Y. Hagihara, N. Era, D. Iikawa and H. Asada, *Probing gravitational wave polarizations with Advanced LIGO, Advanced Virgo and KAGRA*, Phys. Rev. D 98 (2018) 064035, arXiv:1807.07234.
- [IW17] M. Isi and A. J. Weinstein, *Probing gravitational wave polarizations with signals from compact binary coalescences*, arXiv:1710.03794 (2017).
- [IWMP15] M. Isi, A. J. Weinstein, C. Mead and M. Pitkin, *Detecting beyond-Einstein polarizations of continuous gravitational waves*, Phys. Rev. D 91 (2015) 082002, arXiv:1502.00333.
- [KMRM05] S. Klimenko, S. Mohanty, M. Rakhmanov and G. Mitselmakher, Phys. Rev. D 72 (2005) 122002, arXiv:gr-qc/0508068.
- [LAL18] LIGO Scientific Collaboration, *LIGO Algorithm Library – LALSuite*, free software (GPL), doi:10.7935/GT1W-FZ16 (detector arm constants in `lal/lib/tools/LALDetectors.h`).
- [Rak06] M. Rakhmanov, Class. Quantum Grav. 23 (2006) S673, arXiv:gr-qc/0604005.
- [Sch11] B. F. Schutz, Class. Quantum Grav. 28 (2011) 125023, arXiv:1102.5421.
- [Svi17] A. A. Svidzinsky, *Comment on "Probing gravitational wave polarizations with signals from compact binary coalescences"*, arXiv:1712.07181 (2017).
- [TNM18] H. Takeda, A. Nishizawa et al., *Polarization test of gravitational waves from compact binary coalescences*, Phys. Rev. D 98 (2018) 022008, arXiv:1806.02182.
- [TNN19] H. Takeda, A. Nishizawa, K. Nagano, Y. Michimura, K. Komori, M. Ando and K. Hayama, *Prospects for gravitational-wave polarization test from compact binary mergers with future ground-based detectors*, arXiv:1904.09989 (2019).
- [TNN20] H. Takeda et al., *Pure polarization test of GW170814 and GW170817*, arXiv:2010.14538 (2020).
- [VN37] J. von Neumann, *Some matrix-inequalities and metrization of matric-space*, Tomsk Univ. Rev. 1 (1937) 286–300.
- [WS05] L. Wen and B. F. Schutz, Class. Quantum Grav. 22 (2005) S1321, arXiv:gr-qc/0508042.
