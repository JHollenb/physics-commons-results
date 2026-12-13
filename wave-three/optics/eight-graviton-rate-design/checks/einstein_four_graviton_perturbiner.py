"""Compute the four-graviton tree residue directly from the reduced Ricci tensor."""

from itertools import product
import json

import numpy as np


ETA = np.diag([-1, 1, 1, 1])
LABELS = (1, 2, 4)


def submasks(mask):
    subset = mask
    while True:
        yield subset
        if subset == 0:
            return
        subset = (subset - 1) & mask


class FourierJet:
    """Square-free products of wave labels with exact Fourier derivatives."""

    def __init__(self, momenta, prime=None):
        self.prime = prime
        self.imaginary = 1j if prime is None else imaginary_109(prime)
        self.half = 0.5 if prime is None else pow(2, -1, prime)
        self.mode = [sum((p for j, p in enumerate(momenta) if (1 << j) & mask), np.zeros(4, dtype=momenta.dtype))
                     for mask in range(1 << len(momenta))]

    def reduce(self, value):
        return value if self.prime is None else value % self.prime

    def divide(self, value, divisor):
        if self.prime is None:
            return value / divisor
        return self.reduce(value * pow(int(divisor), -1, self.prime))

    def times(self, equation, left, right):
        return self.reduce(np.stack([
            sum(np.einsum(equation, left[a], right[i ^ a]) for a in submasks(i))
            for i in range(len(left))
        ]))

    def derivative(self, tensor):
        return self.reduce(np.stack([
            self.imaginary * self.reduce(np.multiply.outer(self.mode[mask], coefficient))
            for mask, coefficient in enumerate(tensor)
        ]))

    def inverse(self, metric):
        inverse = np.zeros_like(metric)
        inverse[0] = ETA
        for i in range(1, len(metric)):
            inverse[i] = self.reduce(-ETA @ sum(metric[a] @ inverse[i ^ a] for a in submasks(i) if a))
        return inverse

    def connection(self, metric, inverse):
        derivative = self.derivative(metric)
        return self.reduce(self.half * self.times(
            "ab,ijb->aij", inverse,
            derivative + derivative.swapaxes(1, 2) - derivative.transpose(0, 2, 3, 1),
        ))

    def equations(self, metric):
        inverse = self.inverse(metric)
        connection = self.connection(metric, inverse)
        dc = self.derivative(connection)
        ricci = self.reduce(
            np.einsum("zaaij->zij", dc) - np.einsum("zjaia->zij", dc)
            + self.times("aab,bij->ij", connection, connection)
            - self.times("ajb,bia->ij", connection, connection)
        )
        harmonic = self.times("ij,aij->a", inverse, connection)
        harmonic_lower = self.times("ij,j->i", metric, harmonic)
        dh = self.derivative(harmonic_lower)
        reduced = self.reduce(ricci - self.half*(dh + dh.swapaxes(1, 2))
                              + self.times("aij,a->ij", connection, harmonic_lower))
        return reduced, ricci, harmonic


def imaginary_109(modulus):
    """Lift the selected square root of -1 in a base-109 precision ring."""
    root, precision = 33, 109
    while precision < modulus:
        digit = (-(root*root+1)//precision)*pow(2*root, -1, 109) % 109
        root += digit*precision
        precision *= 109
    if precision != modulus:
        raise ValueError('Expected a power of 109')
    return root


def kinematics(x, transverse, prime=None):
    """All-outgoing vectors, with s=1 and t=(p2+p3)^2 in mostly-minus invariants."""
    half = 0.5 if prime is None else pow(2, -1, prime)
    mu = 2*x - 1
    four = half * np.array([[-1, 0, 0, -1], [-1, 0, 0, 1],
                             [1, transverse, 0, mu], [1, -transverse, 0, -mu]])
    return four if prime is None else four % prime


def polarizations(momenta, helicities, arithmetic):
    vectors = []
    for p, h in zip(momenta, helicities):
        direction = arithmetic.divide(p[1:], p[0])
        tangent = np.array([0, direction[2], 0, -direction[0]])
        vector = tangent + arithmetic.imaginary*h*np.array([0, 0, 1, 0])
        vectors.append(arithmetic.divide(arithmetic.reduce(np.outer(vector, vector)), 2))
    return vectors


def tree_residue(momenta, helicities, prime=None, ward_leg=None, exchange=True, wave_tensors=None):
    lowered = momenta @ ETA
    jet = FourierJet(lowered[:3], prime)
    waves = polarizations(momenta, helicities, jet) if wave_tensors is None else list(wave_tensors)
    if ward_leg is not None:
        p = lowered[ward_leg]
        ref = np.array([0, -p[2], p[1], 0]) if np.any(p[1:3]) else np.array([0, 0, 1, 0])
        waves[ward_leg] = jet.reduce(np.outer(p, ref) + np.outer(ref, p))

    metric = np.zeros((8, 4, 4), dtype=complex if prime is None else np.int64)
    metric[0] = ETA
    for label, tensor in zip(LABELS, waves):
        metric[label] = tensor

    pair_sources = jet.equations(metric)[0]
    if exchange:
        for mask in (3, 5, 6):
            p = jet.mode[mask]
            metric[mask] = jet.divide(-2*pair_sources[mask], p @ ETA @ p)
    reduced, ricci, harmonic = jet.equations(metric)
    outgoing = ETA @ waves[3] @ ETA
    # This is the current's amputated coefficient, with the common i and kappa^2 omitted.
    amplitude = jet.reduce(np.sum(-2*reduced[7] * outgoing))
    return amplitude, ricci, harmonic, metric, jet


def complex_azimuth_fixture(x, helicities, prime=109):
    """Realize either golden address, including its base-109 lifts."""
    imaginary = imaginary_109(prime)
    half = pow(2, -1, prime)
    sine_squared = 4*x*(1-x) % prime
    a = (1+sine_squared)*half % prime
    b = (1-sine_squared)*pow(2*imaginary, -1, prime) % prime
    mu = (2*x-1) % prime
    momenta = half * np.array([[-1, 0, 0, -1], [-1, 0, 0, 1],
                                [1, a, b, mu], [1, -a, -b, -mu]]) % prime
    jet = FourierJet((momenta @ ETA)[:3], prime)
    waves = polarizations(momenta[:2], helicities[:2], jet)
    for sign, h in zip((1,-1), helicities[2:]):
        vector = np.array([0, sign*mu*a, sign*mu*b, -sign*sine_squared])
        vector += imaginary*h*np.array([0, -b, a, 0])
        vector %= prime
        waves.append(jet.divide(jet.reduce(np.outer(vector, vector)), 2*sine_squared))

    # The fixed +z and -z frames omit their respective azimuth phases.
    h1, h2 = helicities[:2]
    phase = (pow(a-imaginary*h1*b, 2, prime) * pow(a+imaginary*h2*b, 2, prime)
             * pow(sine_squared, -2, prime)) % prime
    return momenta, waves, phase


def main():
    rows = []
    channels = [(-1,-1,1,1), (-1,1,-1,1), (-1,1,1,-1), (1,1,1,1), (-1,1,1,1)]
    for x in (0.5, (3-np.sqrt(5))/2, (np.sqrt(5)-1)/2, 0.36):
        momenta = kinematics(x, 2*np.sqrt(x*(1-x)))
        for helicities in channels:
            amplitude, ricci, harmonic, _, _ = tree_residue(momenta, helicities)
            ward = max(abs(tree_residue(momenta, helicities, ward_leg=leg)[0]) for leg in range(4))
            contact = tree_residue(momenta, helicities, exchange=False)[0]
            rows.append({"x": float(x), "helicities": ''.join('+' if h>0 else '-' for h in helicities),
                         "residue": [amplitude.real, amplitude.imag], "ward_max": float(ward),
                         "pair_ricci_max": float(np.max(np.abs(ricci[[3,5,6]]))),
                         "pair_harmonic_max": float(np.max(np.abs(harmonic[[3,5,6]]))),
                         "contact_only": [contact.real, contact.imag]})
    modular = []
    for x in (55, 100, 12):
        for hs in channels:
            momenta, waves, phase = complex_azimuth_fixture(x, hs)
            result = tree_residue(momenta, hs, prime=109, wave_tensors=waves)[0]
            ward = [int(tree_residue(momenta, hs, prime=109, wave_tensors=waves, ward_leg=i)[0])
                    for i in range(4)]
            modular.append({"x": x, "helicities": ''.join('+' if h>0 else '-' for h in hs),
                            "residue": int(result*phase % 109), "ward": ward})
    print(json.dumps({"real_kinematics": rows, "modulo_109": modular}, indent=2))


if __name__ == '__main__':
    main()
