"""Pointwise multilinear curvature engine (numpy, vectorized over points).

A metric is g = g0 + sum_L delta_L, each perturbation carrying one formal label L that appears at most linearly.
Each piece is given by its 2-jet at the points: val (N,4,4), d1 (N,a,4,4), d2 (N,a,b,4,4).
Quantities are dicts {frozenset(labels): array}; products drop terms with a repeated label.
Coordinates (t, r, theta, phi); [t r theta phi] = +1 in the Levi-Civita symbol.
sqrtgJ = (1/2) [rho sig al be] R_{mu nu rho sig} R^{mu nu}_{al be}  (equals sqrt(-g) J, J = C.*C, same convention as
stationary.py, where slow Kerr gives J = +288 a cos(th)/r^7)."""
import itertools
import numpy as np

E = frozenset()


def mlmul(A, B, spec):
    out = {}
    for ka, a in A.items():
        for kb, b in B.items():
            if ka & kb:
                continue
            k = ka | kb
            v = np.einsum(spec, a, b, optimize=True)
            out[k] = out[k] + v if k in out else v
    return out


def mladd(*terms, coef=None):
    out = {}
    coef = coef or [1]*len(terms)
    for c, T in zip(coef, terms):
        for k, v in T.items():
            out[k] = out[k] + c*v if k in out else c*v
    return out


def mlscale(A, c):
    return {k: c*v for k, v in A.items()}


def levi():
    L = np.zeros((4, 4, 4, 4))
    for p in itertools.permutations(range(4)):
        s = 1
        p_ = list(p)
        for i in range(4):
            for j in range(i + 1, 4):
                if p_[i] > p_[j]:
                    s = -s
        L[p] = s
    return L


LC = levi()


class Geometry:
    def __init__(self, pieces, labels, need=('G', 'R', 'J'), sqrtg0=None):
        """pieces: dict label -> (val, d1, d2); label '' is the background."""
        self.labels = labels
        g = {}; dg = {}; ddg = {}
        for lab, (v, d1, d2) in pieces.items():
            k = frozenset([lab]) if lab else E
            g[k], dg[k], ddg[k] = v, d1, d2
        g0 = g[E]
        g0i = np.linalg.inv(g0)
        delta = {k: v for k, v in g.items() if k != E}
        # inverse metric
        gi = {E: g0i}
        term = {E: g0i}
        for n in range(len(labels)):
            term = mlmul(mlmul(term, delta, 'nab,nbc->nac'), {E: g0i}, 'nab,nbc->nac')
            term = mlscale(term, -1)
            gi = mladd(gi, term)
        self.g, self.gi = g, gi
        # derivative of inverse: d_e g^{ab} = - g^{ac} d_e g_{cd} g^{db}
        dgi = mlscale(mlmul(mlmul(gi, dg, 'nac,necd->nead'), gi, 'nead,ndb->neab'), -1)
        # Christoffel first kind Gam_{d b c} and its derivative
        Gl = {k: 0.5*(np.einsum('nbdc->ndbc', v) + np.einsum('ncdb->ndbc', v) - np.einsum('ndbc->ndbc', v))
              for k, v in dg.items()}
        dGl = {k: 0.5*(np.einsum('nebdc->nedbc', v) + np.einsum('necdb->nedbc', v) - v) for k, v in ddg.items()}
        Gam = mlmul(gi, Gl, 'nad,ndbc->nabc')
        dGam = mladd(mlmul(dgi, Gl, 'nead,ndbc->neabc'), mlmul(gi, dGl, 'nad,nedbc->neabc'))
        # Riemann R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{ce} Gam^e_{db} - Gam^a_{de} Gam^e_{cb}
        Rud = mladd({k: np.einsum('ncadb->nabcd', v) - np.einsum('ndacb->nabcd', v) for k, v in dGam.items()},
                    mlmul(Gam, Gam, 'nace,nedb->nabcd'), mlscale(mlmul(Gam, Gam, 'nade,necb->nabcd'), -1))
        self.Rud = Rud
        # sqrt(-g): sqrt(-g0) exp(1/2 tr log(1 + X)), X = g0^-1 delta
        X = mlmul({E: g0i}, delta, 'nab,nbc->nac')
        logt = {}
        P = {E: np.broadcast_to(np.eye(4), g0.shape).copy()}
        for n in range(1, len(labels) + 1):
            P = mlmul(P, X, 'nab,nbc->nac')
            logt = mladd(logt, {k: ((-1)**(n + 1)/n)*np.einsum('naa->n', v) for k, v in P.items()})
        y = mlscale(logt, 0.5)
        ex = {E: np.ones(g0.shape[0], complex)}
        yp = {E: np.ones(g0.shape[0], complex)}
        fact = 1.0
        for n in range(1, len(labels) + 1):
            yp = mlmul(yp, y, 'n,n->n'); fact *= n
            ex = mladd(ex, mlscale(yp, 1/fact))
        # sqrt(-g0) must be the analytic continuation along the complex contour (principal sqrt flips sign)
        sg0 = sqrtg0 if sqrtg0 is not None else np.sqrt(-np.linalg.det(g0) + 0j)
        self.sqrtg = mlscale(ex, 1)
        self.sqrtg = {k: sg0*v for k, v in ex.items()}
        if 'G' in need or 'R' in need:
            Ric = {k: np.einsum('nabad->nbd', v) for k, v in Rud.items()}
            Rs = mlmul(gi, Ric, 'nbd,nbd->n')
            self.Ric, self.Rs = Ric, Rs
            if 'R' in need:
                self.sqrtgR = mlmul(self.sqrtg, Rs, 'n,n->n')
            if 'G' in need:
                Gl_ = mladd(Ric, mlscale(mlmul(g, Rs, 'nab,n->nab'), -0.5))
                Gup = mlmul(mlmul(gi, Gl_, 'nma,nab->nmb'), gi, 'nmb,nbv->nmv')
                self.sqrtgGup = mlmul(self.sqrtg, Gup, 'n,nmv->nmv')
        if 'J' in need:
            Rl = mlmul(g, Rud, 'nae,nebcd->nabcd')
            Rup2 = mlmul(mlmul(gi, gi, 'nmk,nvl->nmvkl'), Rl, 'nmvkl,nklab->nmvab')
            self.sqrtgJ = mlscale(mlmul(Rl, {E: np.broadcast_to(LC, (g0.shape[0], 4, 4, 4, 4))}, 'nmvrs,nrsab->nmvab'), 1)
            self.sqrtgJ = mlscale(mlmul(self.sqrtgJ, Rup2, 'nmvab,nmvab->n'), 0.5)
