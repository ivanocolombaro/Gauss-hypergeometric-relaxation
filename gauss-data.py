"""Generate the numerical tables used by .tex version of A passive Gauss hypergeometric bridge between Havriliak–Negami and Tricomi relaxation (standard library only)."""
import math

A = 0.6
B = 1.2
P = A - B + 1.0
C_VALUES = (0.5, A, 2.0, 10.0)

# Composite midpoint quadrature in v=log(t/(1-t)); beta(t) dt becomes
# proportional to t**p (1-t)**(c-p) dv and has exponentially decaying tails.
N_BETA = 20001
V_LIMIT = 250.0
H_BETA = 2 * V_LIMIT / N_BETA
V_BETA = [-V_LIMIT + (i + 0.5) * H_BETA for i in range(N_BETA)]

def logistic_pair(v):
    if v >= 0:
        e = math.exp(-v)
        return 1.0 / (1.0 + e), e / (1.0 + e)
    e = math.exp(v)
    return e / (1.0 + e), 1.0 / (1.0 + e)

def beta_nodes(c):
    out = []
    for v in V_BETA:
        t, omt = logistic_pair(v)
        w = math.exp(P * math.log(t) + (c - P) * math.log(omt)) * H_BETA
        out.append((t, w))
    return out

BETA_NODES = {c: beta_nodes(c) for c in C_VALUES}

def phi_q(c, s):
    den = num = 0.0
    for t, w in BETA_NODES[c]:
        st = s + c * t
        term = w * st ** (-A)
        den += term
        num += term * s * A / st
    return den, num / den

NU = math.log10(81.0) / 3.9320287800537037
S50_GAUSS_C2 = 0.23399839288634627
LAMBDA_P = S50_GAUSS_C2 ** NU

def phi_prabhakar(s):
    return s ** (-A) * (1.0 + LAMBDA_P * s ** (-NU)) ** (-P / NU)

def q_prabhakar(s):
    return A - P * LAMBDA_P / (s ** NU + LAMBDA_P)

def phi_hn(s):
    return (s + P) ** (-A)

def q_hn(s):
    return A * s / (s + P)

S_VALUES = [10.0 ** (-6.0 + 10.0 * i / 240.0) for i in range(241)]
with open("gauss-transition.dat", "w", encoding="ascii") as f:
    f.write("s phi_hn phi_c05 phi_diag phi_c2 phi_c10 phi_prabhakar "
            "q_hn q_c05 q_diag q_c2 q_c10 q_prabhakar\n")
    base = {c: phi_q(c, 1.0)[0] for c in C_VALUES}
    phn = phi_hn(1.0)
    pp = phi_prabhakar(1.0)
    for s in S_VALUES:
        vals = {c: phi_q(c, s) for c in C_VALUES}
        phis = [phi_hn(s) / phn,
                vals[0.5][0] / base[0.5],
                vals[A][0] / base[A],
                vals[2.0][0] / base[2.0],
                vals[10.0][0] / base[10.0],
                phi_prabhakar(s) / pp]
        qs = [q_hn(s), vals[0.5][1], vals[A][1], vals[2.0][1],
              vals[10.0][1], q_prabhakar(s)]
        f.write(" ".join([f"{s:.12g}"] + [f"{v:.12g}" for v in phis + qs]) + "\n")

# For the density, integrate in a logit coordinate to resolve the integrable
# endpoint singularities at x=c and the HN threshold. The density values at
# the exact singular locations are written as NaN, leaving visible gaps.
N_RHO = 20001
V_RHO = 250.0
H_RHO = 2 * V_RHO / N_RHO

def rho_beta(c, x):
    if abs(x - c) < 1e-12:
        return float("nan")
    delta = c - P
    total = 0.0
    if x < c:
        upper = x / c
        for i in range(N_RHO):
            v = -V_RHO + (i + 0.5) * H_RHO
            y, omt = logistic_pair(v)
            logterm = (P * math.log(upper) - A * math.log(x)
                       + P * math.log(y) + (1.0 - A) * math.log(omt)
                       + (delta - 1.0) * math.log1p(-upper * y))
            total += math.exp(logterm) * H_RHO
    else:
        for i in range(N_RHO):
            v = -V_RHO + (i + 0.5) * H_RHO
            t, omt = logistic_pair(v)
            logterm = (P * math.log(t) + delta * math.log(omt)
                       - A * math.log(x - c * t))
            total += math.exp(logterm) * H_RHO
    log_beta = math.lgamma(P) + math.lgamma(delta) - math.lgamma(c)
    return math.sin(math.pi * A) / math.pi * total / math.exp(log_beta)

def rho_hn(x):
    if x <= P:
        return float("nan")
    return math.sin(math.pi * A) / math.pi * (x - P) ** (-A)

xs = sorted(set([10.0 ** (-4.0 + 5.0 * i / 180.0) for i in range(181)]
                + [0.39, 0.399, 0.4, 0.401, 0.41,
                   0.49, 0.499, 0.5, 0.501, 0.51,
                   0.59, 0.599, 0.6, 0.601, 0.61]))
with open("gauss-density.dat", "w", encoding="ascii") as f:
    f.write("x rho_hn rho_c05 rho_diag rho_c2\n")
    for x in xs:
        values = [rho_hn(x), rho_beta(0.5, x), rho_beta(A, x), rho_beta(2.0, x)]
        f.write(" ".join([f"{x:.12g}"] +
                         ["nan" if not math.isfinite(v) else f"{v:.12g}" for v in values]) + "\n")

print(f"Prabhakar comparator: nu={NU:.12g}, lambda={LAMBDA_P:.12g}")
