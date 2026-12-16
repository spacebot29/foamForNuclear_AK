"""
Amplitudes of the SP3 fundamental mode of a bare slab after a uniform step of
nuSigmaEff, one group and one delayed group (used by check.py).

With zero flux on both moments, sin(pi z/L) at the cell centres is an
eigenvector of the discrete Laplacian (eigenvalue mu), so that
Phi0 = a(t) sin, Phi2 = b(t) sin and the precursors C(t) sin solve, with
f = nuSigmaEff'/keff, phi = a - 2 b and Q = (1 - beta) f phi + lambda C,
the equations of SP3Neutronics (one group, discontinuity factor 1):
    (1/v) d(a - 2b)/dt + D mu a + Sr (a - 2b) = Q
    (3/v) db/dt - (2/3)(1/v) da/dt + (D2 mu + SR2) b - (2/3) Sr a = -(2/3) Q
    dC/dt = beta f phi - lambda C
D2 = 3/(7 St), SR2 = (5/3) St + (4/3) Sr: M dX/dt + K X = 0, X = (a, b, C).
implicit_euler: (M/dt + K) X' = (M/dt) X, the time scheme of the solver
with its iterations converged; exact: X(t) = expm(-M^-1 K t) X(0)
(scaling and squaring of a Taylor series). Standard library only.
"""

import math


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(c + 1, n):
            f = M[r][c]/M[c][c]
            for k in range(c, n + 1):
                M[r][k] -= f*M[c][k]
    x = [0.0]*n
    for r in range(n - 1, -1, -1):
        x[r] = (M[r][n] - sum(M[r][k]*x[k] for k in range(r + 1, n)))/M[r][r]
    return x


def matmul(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def expm(A):
    n = len(A)
    norm = max(sum(abs(x) for x in row) for row in A)
    s = max(0, int(math.ceil(math.log2(norm))) + 1) if norm > 0 else 0
    As = [[x/2**s for x in row] for row in A]
    E = [[float(i == j) for j in range(n)] for i in range(n)]
    term = [row[:] for row in E]
    for k in range(1, 30):
        term = [[x/k for x in row] for row in matmul(term, As)]
        E = [[E[i][j] + term[i][j] for j in range(n)] for i in range(n)]
    for _ in range(s):
        E = matmul(E, E)
    return E


class Model:
    def __init__(self, D, Sr, St, nsfBefore, nsfAfter, keff, IV, beta, lam,
                 mu):
        D2, SR2 = 3/(7*St), 5/3*St + 4/3*Sr
        f = nsfAfter/keff
        self.M = [[IV, -2*IV, 0.0], [-2/3*IV, 3*IV, 0.0], [0.0, 0.0, 1.0]]
        p = (1 - beta)*f
        self.K = [[D*mu + Sr - p, -2*Sr + 2*p, -lam],
                  [-2/3*Sr + 2/3*p, D2*mu + SR2 - 4/3*p, 2/3*lam],
                  [-beta*f, 2*beta*f, lam]]
        # Initial state: the eigenvector of the eigenvalue stage, precursors at
        # equilibrium with the fission before the step
        A = [[D*mu + Sr, -2*Sr], [-2/3*Sr, D2*mu + SR2]]
        a0, b0 = solve(A, [1.0, -2/3])
        phi0 = a0 - 2*b0
        self.X0 = [a0/phi0, b0/phi0, beta*nsfBefore/keff/lam]
        self.keffEigen = nsfBefore*phi0

    def implicit_euler(self, dt, times):
        X, out, n = self.X0[:], {}, round(max(times)/dt)
        A = [[self.M[i][j]/dt + self.K[i][j] for j in range(3)] for i in range(3)]
        for i in range(1, n + 1):
            X = solve(A, [sum(self.M[r][j]*X[j] for j in range(3))/dt
                          for r in range(3)])
            for t in times:
                if i == round(t/dt):
                    out[t] = X[0] - 2*X[1]
        return out

    def exact(self, t):
        Minv = [solve(self.M, [float(i == j) for i in range(3)]) for j in range(3)]
        Minv = [[Minv[j][i] for j in range(3)] for i in range(3)]
        G = matmul(Minv, self.K)
        E = expm([[-x*t for x in row] for row in G])
        X = [sum(E[i][j]*self.X0[j] for j in range(3)) for i in range(3)]
        return X[0] - 2*X[1]
