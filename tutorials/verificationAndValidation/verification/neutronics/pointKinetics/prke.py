"""
Analytical solutions of the point-kinetics equations, as integrated by the
pointKinetics solver (Lambda = promptGenerationTime, beta_k = Beta,
lambda_k = lambda, P the fission power, C_k the precursor powers):

    dP/dt   = (rho - zeta - beta)/Lambda P + sum_k lambda_k C_k + S/Lambda
    dC_k/dt = beta_k/Lambda P - lambda_k C_k

with the subcritical index zeta and the source power S of the external
source (both 0 without it).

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


def step_response(rho, Lambda, beta, lam, t, gamma=1.0):
    """P(t)/P(0) after a reactivity step rho at t = 0, with the precursors at
    gamma times their equilibrium with P(0), C_k(0) = gamma beta_k P(0)
    /(lambda_k Lambda) (gamma = 1: equilibrium; a step of the fission cross
    section by 1/(1 - rho) leaves them at gamma = 1 - rho of the new
    equilibrium): sum_j A_j exp(omega_j t), with the residues of the Laplace
    transform A_j = (Lambda + gamma sum_k beta_k/(omega_j + lambda_k))
    /(Lambda + sum_k beta_k lambda_k/(omega_j + lambda_k)^2). Returns the
    value and the sum of the A_j (1 by construction)."""
    total, sumA = 0.0, 0.0
    for w in inhour_roots(rho, Lambda, beta, lam):
        A = ((Lambda + gamma*sum(b/(w + l) for b, l in zip(beta, lam)))
             / (Lambda + sum(b*l/(w + l)**2 for b, l in zip(beta, lam))))
        sumA += A
        total += A*math.exp(w*t)
    return total, sumA


def source_step_response(m, zeta, rho, Lambda, beta, lam, t):
    """P(t)/P(0) of a subcritical system (index zeta) at equilibrium with the
    source S = zeta P(0), after the source is multiplied by m and the
    reactivity set to rho at t = 0: the Laplace transform gives
        P(t)/P(0) = m zeta/(zeta - rho)
                  + sum_j (Lambda + sum_k beta_k/(omega_j + lambda_k)
                           + m zeta/omega_j)
                          /(Lambda + sum_k beta_k lambda_k/(omega_j + lambda_k)^2)
                    exp(omega_j t)
    with omega_j the inhour roots for the reactivity rho - zeta (all
    negative when rho < zeta)."""
    total = m*zeta/(zeta - rho)
    for w in inhour_roots(rho - zeta, Lambda, beta, lam):
        A = ((Lambda + sum(b/(w + l) for b, l in zip(beta, lam)) + m*zeta/w)
             / (Lambda + sum(b*l/(w + l)**2 for b, l in zip(beta, lam))))
        total += A*math.exp(w*t)
    return total
