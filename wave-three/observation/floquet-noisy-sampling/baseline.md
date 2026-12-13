# Portable baseline for the noisy finite-snapshot problem

This is a sufficient bound, not the claimed sharp answer. It makes the open target precise.

Let \(k\in\mathbb T^2\) and let \(U_a(k,t)\), \(a\in\{1,2\}\), be two continuous
two-band propagators with
\[
i\partial_t U_a(k,t)=(H_a(k,t)/\hbar)U_a(k,t),\qquad U_a(k,0)=I.
\]
Assume
\[
\|H_a(k,t)\|_{\rm op}/\hbar\le\Omega,\qquad
\|H_a(k,t)-H_a(k',t)\|_{\rm op}/\hbar\le L\,d_{\mathbb T^2}(k,k')
\]
for every \(a,t,k,k'\). Let \(G\subset\mathbb T^2\) be a \(\delta\)-net and let
\(0=t_0<\cdots<t_m=T\) have maximum gap \(\Delta\). A common noisy snapshot record
\(Y(q,t_\ell)\) means
\[
\|U_a(q,t_\ell)-Y(q,t_\ell)\|_{\rm op}\le\varepsilon
\quad(a=1,2;\ q\in G;\ \ell=0,\ldots,m).
\]
Suppose the exact endpoint spectra have a common branch-cut gap: for every \(a,k\), the
angular distance of \(\operatorname{spec}U_a(k,T)\) from \(-1\) is at least
\(\gamma\in(0,\pi]\).

Define
\[
E=2\varepsilon+2LT\delta,\qquad
\alpha=2\arcsin(E/2)\quad(0\le E<2).
\]
Then the conservative baseline certificate is
\[
\boxed{\quad \alpha<\gamma\quad\text{and}\quad \Omega\Delta+\alpha<\pi
\quad\Longrightarrow\quad W[U_1]=W[U_2].\quad}
\]
Here \(W\) is the Rudner/Floquet winding in the chosen endpoint gap, with the usual
periodization by the continuous principal logarithm.

## Proof

For a snapshot time \(t_\ell\), choose \(q\in G\) within \(\delta\) of \(k\). Duhamel's
formula and the Lipschitz hypothesis give
\[
\|U_a(k,t_\ell)-U_a(q,t_\ell)\|_{\rm op}\le Lt_\ell\delta\le LT\delta.
\]
The two exact propagators therefore differ by at most
\(E=2\varepsilon+2LT\delta\) at every snapshot and every \(k\). For unitaries,
\(\|U_2^\dagger U_1-I\|=2\sin(\theta_{\max}/2)\), where \(\theta_{\max}\) is the
largest eigenangle of \(U_2^\dagger U_1\); hence its relative eigenangle is at most
\(\alpha=2\arcsin(E/2)\).

In every interval between consecutive snapshots, use the nearer endpoint, at time
distance at most \(\Delta/2\). The generator bound gives an eigenangle distance at
most \(\Omega\Delta/2\) for each propagator, so the relative unitary
\[
V(k,t)=U_2(k,t)^\dagger U_1(k,t)
\]
has every eigenangle in \((-\pi,\pi)\) whenever
\(\Omega\Delta+\alpha<\pi\). Thus \(V\) has a continuous principal logarithm on
\(\mathbb T^2\times[0,T]\). The interpolation
\[
F_s(k,t)=U_2(k,t)\exp\!\big(s\,\operatorname{Log}V(k,t)\big),\qquad 0\le s\le1,
\]
is a homotopy from \(U_2\) to \(U_1\), fixed at \(t=0\). At \(t=T\), its relative
eigenangle from \(U_2\) is at most \(\alpha<\gamma\). If an interpolated endpoint
had eigenvalue \(-1\), the distance from \(U_2(k,T)\) to \(-1\) would be at most
\(2\sin(\alpha/2)<2\sin(\gamma/2)\), contradicting the endpoint gap. The endpoint
gap therefore remains open throughout the homotopy. The winding in that gap is
homotopy invariant, so \(W[U_1]=W[U_2]\).

When \(\varepsilon=\delta=0\), this reduces to the noiseless \(\Omega\Delta<\pi\)
criterion. The reversed four-swap loop and the retraced two-swap prefix agree at their
listed complete snapshots and have \(\Omega\Delta=\pi\). The reversed loop translates
an edge orbital by one cell while the retraced prefix returns every orbital. This gives
the noiseless equality-case obstruction.
