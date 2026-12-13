# A certified numerical Fibonacci–Lucas SIC at dimension 2208

We searched for a numerical Weyl–Heisenberg fiducial in the fixed space of the Grassl–Scott Fibonacci antiunitary. The supplied coefficients are IEEE binary64, written as real and imaginary parts on each line. All 4,875,263 nonidentity squared overlaps of the normalized vector are within $9.09\times10^{-18}$ of $1/2209$. The order-48 Fibonacci matrix induces a projective antiunitary residual of less than $10^{-13}$ on this stored vector. Both inequalities are checked in ball arithmetic.

For translation $a$, take the discrete Fourier transform of the row $\bar\psi_{j+a}\psi_j$. The displacement convention contributes a unit scalar that disappears from the squared modulus. Dividing by the square of the squared vector norm gives the normalized overlap. The symmetry check uses the positive-sign unitary Fourier transform, the quadratic diagonal $\tau^{j^2}$ for $\tau=-e^{i\pi/d}$, and coefficientwise conjugation, and compares the result with the complex line spanned by the vector.

Grassl and Scott previously reported numerical work at dimension 2208, and Zach Mayer's repository published a Fibonacci-symmetric numerical vector before our December search. This contribution gives a reproduced numerical instance and a portable certificate for the supplied vector. The bounds quantify approximation and do not certify a nearby exact solution or decide the conjecture across dimensions.

Run `uv run --with python-flint==0.9.0 python certify.py`. The verifier checks every bound against the stated decimal threshold using Arb and prints the SHA-256 of the input. [Replay output](check_output.txt)

[Fibonacci–Lucas conjecture](https://arxiv.org/abs/1707.02944) · [Prior report](https://arxiv.org/abs/1811.00947) · [Prior public vector](https://github.com/zachmayer/sic-povms/blob/a34dc8ed01cfa07b186ad93f1890b245e8187434/fibonacci/fiducial_2208.txt) · [Physics Commons statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90002)
