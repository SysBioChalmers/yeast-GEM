"""Lumped model of the NADH stall in the anaerobic gpd1 gpd2 knockout.

State: x, the NAD+ fraction of a cytosolic pool of T mmol/gDW.
- Glucose flux g = G * sat(x), limited by NAD+ (GAPDH).
- NADH is made by GAPDH (2 g) and by biosynthesis (S per unit growth rate).
- NADH is oxidised by ADH, at most as fast as acetaldehyde is supplied (2 g), and by a
  saturable sink of capacity C (the Hom3 route).
- Growth is paid for by glycolytic ATP: mu = (2 g - ATPM) / Y.
Parameters (T, saturation constant, ATP yield Y from the wild type 0.33 1/h at G = 20) are
assumed, not fitted.
"""
from scipy.integrate import solve_ivp

G, K, T, ATPM, S = 20.0, 0.1, 2.0, 1.0, 10.28
Y = 39 / 0.33
VADH = 2 * G


def sat(u):
    return 1.1 * u / (u + K)


def rhs(t, y, C):
    x = y[0]
    g = G * sat(x)
    mu = max(0.0, (2 * g - ATPM) / Y)
    nadh = 1 - x
    prod = 2 * g + S * mu
    cons = 2 * g * min(1.0, VADH * sat(nadh) / (2 * G)) + C * sat(nadh)
    return [-(prod - cons) / T]


print("C (mmol/gDW/h)  growth (1/h)  growth/wt  NAD+ fraction  glycolysis/G  C/S")
for C in [0.1, 0.2, 0.4, 0.6, 1.0, 2.0, 3.0, 10.0]:
    s = solve_ivp(rhs, [0, 5000], [0.5], args=(C,), method="LSODA", rtol=1e-9, atol=1e-12)
    x = s.y[0, -1]
    g = G * sat(x)
    mu = max(0.0, (2 * g - ATPM) / Y)
    print(f"{C:6.2f}  {mu:9.4f}  {mu / 0.33:9.3f}  {x:9.3f}  {g / G:9.3f}  {C / S:6.4f}")
