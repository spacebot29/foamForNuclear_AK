"""
Analytical solutions of the point-kinetics equations, as integrated by the
pointKinetics solver (Lambda = promptGenerationTime, beta_k = Beta,
lambda_k = lambda, P the fission power, C_k the precursor powers):

    dP/dt   = (rho - beta)/Lambda P + sum_k lambda_k C_k
    dC_k/dt = beta_k/Lambda P - lambda_k C_k

Standard library only.
"""

import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '../../../common'))
import verification as v  # noqa: E402


def inhour_roots(rho, Lambda, beta, lam):
    """The roots omega of rho = omega Lambda + sum_k beta_k omega/(omega +
    lambda_k), one more than the number of groups: one above -min(lambda),
    one between each pair of consecutive -lambda_k, one below -max(lambda).
    The right-hand side grows between its poles, so each root is found by
    bisection."""
    G = lambda w: (w*Lambda + sum(b*w/(w + l) for b, l in zip(beta, lam))  # noqa: E731
                   - rho)
    poles = sorted(-l for l in lam)[::-1]          # -lambda_min first
    eps = 1e-12
    hi = 1.0
    while G(hi) < 0:
        hi *= 2
    roots = [v.bisect(G, poles[0]*(1 - eps), hi, tol=1e-15)]
    for a, c in zip(poles[1:], poles[:-1]):
        roots.append(v.bisect(G, a*(1 - eps), c*(1 + eps), tol=1e-15))
    lo = poles[-1] - 10*(sum(beta) + abs(rho))/Lambda
    roots.append(v.bisect(G, lo, poles[-1]*(1 + eps), tol=1e-15))
    return roots


def step_response(rho, Lambda, beta, lam, t):
    """P(t)/P(0) after a reactivity step rho at t = 0 from equilibrium
    precursors: sum_j A_j exp(omega_j t), with the residues of the Laplace
    transform A_j = (Lambda + sum_k beta_k/(omega_j + lambda_k))
    /(Lambda + sum_k beta_k lambda_k/(omega_j + lambda_k)^2). Returns the
    value and the sum of the A_j (1 by construction)."""
    total, sumA = 0.0, 0.0
    for w in inhour_roots(rho, Lambda, beta, lam):
        A = ((Lambda + sum(b/(w + l) for b, l in zip(beta, lam)))
             / (Lambda + sum(b*l/(w + l)**2 for b, l in zip(beta, lam))))
        sumA += A
        total += A*math.exp(w*t)
    return total, sumA
