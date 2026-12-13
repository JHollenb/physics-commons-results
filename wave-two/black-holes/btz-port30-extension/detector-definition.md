# Exact detector definition for compact BTZ port 30

This is the portable definition of the baseline used by the port-30 receipts. It is
written from the executable source rather than inferred from the numerical values. All
repository paths below are relative to the research workspace; no local absolute path is
part of the definition.

## Geometry, clock, and selected design

Use the prescribed non-rotating BTZ path in
`research/papers/mathematics-of-hidden-information/code/results/btz-quantum-absorbing-ring.json`.
Select the `compactness = 1/50`, `arm = coupled` panel. The ray/clock coordinate
`x(t)` is the exact piecewise-cubic Hermite interpolation of that panel's stored clock
samples, with the stored clock-rate derivatives. The propagator is evaluated in reverse
collar time on this fixed path; no geometry is re-optimized for the continuum claim.

The frozen receiver design is the `chosen` object in
`code/results/btz-affine-oscillator-design/job-5def8201dd70/report.json`:

```json
{
  "coupling": 1.3,
  "options": {
    "chirped": false,
    "gap_factor": 0.9,
    "halfwidth": 0.15,
    "offset": -0.045
  }
}
```

The constants used by the native implementation are

```text
CENTER             = 0.24
MEAN_MOMENTUM      = 419
ORDER              = 4
DECAY              = ORDER / MEAN_MOMENTUM = 4/419
OPENING            = 0.40
STATION_CENTER     = -log(OPENING - CENTER) = -log(0.16)
OSCILLATOR_GAP     = MEAN_MOMENTUM*(OPENING-CENTER) = 67.04
METER_HALF_LENGTH  = 0.008
METER_WAVE_SPEED   = 0.10
APERTURE           = 0.045
```

Thus the switch center is `STATION_CENTER - 0.045`, its halfwidth is `0.15`, the
oscillator gap is `0.9*67.04 = 60.336`, and the coupling is `g=1.3`. The switch is
unchirped. With `b(z)=exp(1-1/(1-z^2))` for `|z|<1` and zero otherwise,

```text
s(t) = b((t - (STATION_CENTER - 0.045))/0.15).
```

The clock map supplies `x(t)` and `v(t)=x'(t)`; the switch is zero outside this compact
time interval.

## Affine input packet and field mesh

For positive momentum the unnormalized analytic affine packet is exactly

```text
a(p) = exp((8*log(2*DECAY) - log(Gamma(8)))/2
           + (ORDER - 1/2)*log(p) - DECAY*p + i*CENTER*p).
```

Because `ORDER=4`, its squared density is the Gamma density
`(2*DECAY)^8 p^7 exp(-2*DECAY*p)/Gamma(8)`, so the continuum packet has unit norm.
On the archived finite field mesh the code uses

```text
dp = bandwidth/modes = 6400/1536 = 25/6
p_j = (j + 1/2)*dp,          j=0,...,1535
wave_j = sqrt(dp)*a(p_j)
wave <- wave / sqrt(sum_j |wave_j|^2).
```

The baseline comparison therefore uses 1536 positive field modes up to momentum 6400,
65 Neumann meter modes, and 2048 midpoint time steps. The continuum problem removes all
three cutoffs/meshes, rather than declaring this finite replay to be the final theorem.

The field carrier and meter oscillator data are

```text
carrier(p) = sqrt(dp*p/(2*pi))
k_n        = pi*n/(2*METER_HALF_LENGTH),              n=0,...,64
E_n        = sqrt(gap^2 + (METER_WAVE_SPEED*k_n)^2)
norm_0     = 1
norm_n     = sqrt(gap/E_n)/sqrt(2),                    n>0
phase_n(t) = exp(i*(t - STATION_CENTER)*E_n).
```

The source implementation is `code/btz_row_defect_certificate.py`, class `Model`,
methods `kernel_value` and `meter_phase_value`. The finite archive record is selected
by `(modes, cutoff, compactness, meter_modes, steps)=(1536,6400,0.02,65,2048)`.

## Port-30 optical window and collector rows

Port 30 is the witness window with center `c_w=0.246` and halfwidth `h_w=0.023`.
Its label interval is `[c_w-h_w,c_w+h_w]=[0.223,0.269]`. Set

```text
FIELD_STEP = 25/6
spacing    = FIELD_STEP*h_w
period     = 2*pi/spacing
```

For normalized window coordinate `z`, define the compact smooth bump `b(z)` above and,
for row `r=0,1`,

```text
profile_r(z) = sum_{j=1}^8 W[r,j-1]       * cos(pi*j*z)
             + sum_{j=1}^8 W[r,8+j-1]     * sin(pi*j*z).
```

The exact frozen port-30 weight matrix is

```text
W[0] = [
  0.07962409221684252,  0.31095496534922934,  0.2682840518850193,
  0.19781731393280688, -0.027100140083777653, -0.0020767027382230926,
 -0.03227926429958333,  0.005267912436897387,  0.18219232954505846,
 -0.162945838615712,     0.03789599371757964, -0.276949090800718,
  0.04729230822492647,  -0.08806551521494249,  0.04263637892412502,
 -0.013393557279884047
]
W[1] = [
 -0.986720548299959,     0.48004391454694695, -0.4268738256969953,
  0.5322085261746047,    -0.21972392246154449,  0.19961395347440486,
 -0.10063494049695489,   0.034228791961103504,  0.2599861567181579,
  0.2792693406454487,     0.2991820578284214,  0.1380627380162517,
 -0.0009081628847106433, -0.019673822356907723, -0.020704308295335573,
  0.0007829591337276172
]
```

The collector is the exact frozen implementation (equivalent to the following
pseudocode, with NumPy's `ifft` convention):

```python
count = 2**max(15, (2*len(p)).bit_length())
z = fftfreq(count)*period
inside = abs(z) < 1
angles = pi*arange(1, 9)[:, None]*z[inside]
profile = W @ concatenate((cos(angles), sin(angles)))
samples = zeros((2, count), complex)
samples[:, inside] = profile*bump(z[inside])*exp(0.5j*spacing*z[inside])
transformed = ifft(samples, axis=-1)[:, :len(p)]*period
detector = 1j*h_w*carrier(p)*exp(1j*c_w*p)*transformed
```

This is `btz_port30_far_tail.py:frozen_collector`. The rows are already frozen from
the calibration archive; the implementation checks that their first 1536 field
entries agree with the native calibrated port to `1e-11` in row norm. The optical
canonical pairing is the real-current pairing used by `current_templates` and the
row bracket; no extra postselection or hidden renormalization is introduced at readout.

## Interaction and both coupling terms

For `n>0`, the complex meter-to-field kernel used by the projected real symplectic
generator is

```text
K[n,p](t) = i*g*s(t)*v(t)*carrier(p)*exp(i*x(t)*p)*norm_n
            * ( i^n*sinc(A*v(t)*(p+k_n)/(6*pi))^6
                + (-i)^n*sinc(A*v(t)*(p-k_n)/(6*pi))^6 ).
```

Here `sinc(y)=sin(y)/y`. For `n=0` the bracket is replaced by the single term
`sinc(A*v(t)*p/(6*pi))^6` (the Neumann zero mode is not double counted). The meter
phase is `phase_n(t)` above. The real quadrature action in the executable checker uses
both the number-preserving and counter-rotating pieces; it is not a rotating-wave-only
model. The six-fold sinc aperture has total support `A=0.045` in the source collar.

## Flagged two-rail channel convention

Prepare one photon in two independent rails (the logical one-photon subspace), propagate
the joint Gaussian system with the detector rows and the Neumann meters, and trace out
field and meter modes. The output is the two-dimensional one-photon sector together
with an explicit erasure flag for its orthogonal complement. The success Choi block and
the erasure block are both retained. A fair coin may be used only when quoting the
sign-guess probability on the flagged erasure outcome; no successful-click
postselection is used in the coherent-information or full-Choi target.

The baseline receipts in `receipts/` preserve the finite readback and the continuum
ledger. Their arithmetic qualification is part of the baseline: binary64 dot products,
four-ulp elementary-function allowances, and audited extended phase evaluation. The
open extension asks for a representation-independent exact/validated continuum proof,
so those assumptions cannot be silently promoted to the final result.

## Source map and custody

- `code/btz_row_defect_certificate.py`: model constants, meter normalization, kernel,
  and Hermite-clock selection.
- `code/btz_port30_far_tail.py`: frozen collector and field/meter mesh conventions.
- `code/btz_port30_witness_budget.py`: continuum rate transfer and charge ledger.
- `code/btz_rail_coherence_check.py`: flagged Choi read, dephasing control, and continuum
  phase/coherence ledger.
- `code/results/btz-mellin-tail/ports_W.json`: exact port-30 weight matrix (copied above).
- `code/results/btz-outgoing-field-recovery.json`: fixed archive record and native clock
  path custody.
- `receipts/port30-witness-budget.json` and `receipts/port30-rail-coherence.json`:
  portable key receipt copies; `checks/check_output.txt` records their source hashes.
