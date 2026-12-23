# a7 (post hoc): minimum detectable AUC for the Class B against Overlap comparison (98 versus 38 proteins).
# No data files are needed: two estimates at 80% power and two-sided alpha 0.05.
#  (1) Hanley-McNeil normal approximation for independent samples (does not allow for CD-HIT clusters, so it is optimistic).
#  (2) From the width of the reported cluster-bootstrap 95% intervals (Suppl. Table S9.1): SE = (upper - lower) / (2 * 1.96).
# Run: python code/a7_mde.py
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq

n1, n2 = 98, 38   # Class B, Overlap
a, pw = 0.05, 0.80
za, zb = norm.ppf(1 - a / 2), norm.ppf(pw)


def se_hm(auc, n1, n2):
    q1 = auc / (2 - auc)
    q2 = 2 * auc ** 2 / (1 + auc)
    v = (auc * (1 - auc) + (n1 - 1) * (q1 - auc ** 2) + (n2 - 1) * (q2 - auc ** 2)) / (n1 * n2)
    return np.sqrt(v)


se0 = np.sqrt((n1 + n2 + 1) / (12 * n1 * n2))
f = lambda A: (A - 0.5) - za * se0 - zb * se_hm(A, n1, n2)
print("Null SE of AUC (independent samples):", round(se0, 4))
print("Analytic minimum detectable AUC at 80% power, two-sided 0.05:", round(brentq(f, 0.51, 0.99), 3))

for name, lo, hi in [("AgeMatrix-LR", 0.466, 0.658), ("MCNN", 0.525, 0.692)]:
    se = (hi - lo) / (2 * za)
    print(name, "bootstrap SE", round(se, 4), "-> minimum detectable AUC", round(0.5 + (za + zb) * se, 3))
print("Observed AUCs: LR 0.558, MCNN 0.611")
