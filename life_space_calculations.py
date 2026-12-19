#!/usr/bin/env python3
"""
Calculations for "The Life Space and the conditions for biological persistence"
(T. Kennedy, submitted to Journal of the Royal Society Interface).

Reproduces every numerical value reported in the main text and in tables S3-S8
of the electronic supplementary material (ESM):

  1. Proton-leak cell (main-text section 5.3; ESM section S5, tables S5-S7)
  2. Diatom replacement concentrations and growth rates
     (main-text section 5.4; ESM section S4, tables S3-S4)
  3. Water activity of liquid in equilibrium with ice
     (main-text section 6.2; ESM section S6.4, table S8)
  4. Scaled boundary examples (main-text figures 1a,b and 2; ESM section S3)

Run:  python life_space_calculations.py
Requires only Python >= 3.8 (standard library). The expected output is in
expected_output.txt.
"""
import math

# ---------------------------------------------------------------------------
# Physical constants (ESM table S5)
# ---------------------------------------------------------------------------
R = 8.31446          # gas constant, J mol^-1 K^-1
F = 96485.33         # Faraday constant, C mol^-1
NA = 6.02214e23      # Avogadro constant, mol^-1

# ---------------------------------------------------------------------------
# 1. Proton-leak cell  (ESM section S5; all values illustrative assumptions)
# ---------------------------------------------------------------------------
R_CELL = 0.50e-6                 # cell radius, m
A_M = 4 * math.pi * R_CELL**2    # membrane area, m^2
PH_IN = 7.0                      # internal pH
DPSI = 0.100                     # |psi_in - psi_out|, V (inside negative)
T0 = 303.15                      # reference temperature, K (30 C)
KH0 = 1e-6                       # proton permeability at T0, m s^-1
EA = 40e3                        # activation energy of permeability, J mol^-1
E_ATP = 50e3                     # energy per mole ATP hydrolysed, J mol^-1 (1 H+ per ATP)
J_MAX = 3e5 / NA                 # maximum proton export, mol per cell s^-1
E_B = 3e-10                      # energy to build one new cell, J
D_LOSS = 0.020 / 3600            # population loss rate, s^-1
FW = 1e-15                       # 1 femtowatt, W


def conc(pH):
    """Proton concentration in mol m^-3 from pH (dilute, buffered solution)."""
    return 10 ** (3 - pH)


C_IN = conc(PH_IN)


def k_H(t_c):
    """Arrhenius proton permeability, m s^-1 (ESM eq. S8)."""
    T = t_c + 273.15
    return KH0 * math.exp(EA / R * (1 / T0 - 1 / T))


def u_of(t_c):
    """Dimensionless membrane potential F|dpsi|/RT."""
    return F * DPSI / (R * (t_c + 273.15))


def J_H(t_c, pH_out):
    """Inward proton leak, mol per cell s^-1 (constant-field form, ESM eq. S7)."""
    u = u_of(t_c)
    return A_M * k_H(t_c) * u * (conc(pH_out) - C_IN * math.exp(-u)) / (1 - math.exp(-u))


def w_H(t_c, pH_out):
    """Minimum work to export one mole of protons, J mol^-1 (ESM eq. S6)."""
    T = t_c + 273.15
    return R * T * math.log(conc(pH_out) / C_IN) + F * DPSI


def P0(t_c, case):
    """Maintenance other than proton pumping, W per cell."""
    if case == "reference":
        return 5 * FW
    if case == "rising_repair":
        return (3 + 2 * 2 ** ((t_c - 30) / 10)) * FW
    raise ValueError(case)


def net_growth(t_c, pH_out, P_avail=20 * FW, case="reference"):
    """Return (power margin for growth in fW, net growth rate in h^-1 or None)."""
    margin = P_avail - P0(t_c, case) - J_H(t_c, pH_out) * E_ATP
    if margin < 0:
        return margin / FW, None            # maintenance fails; no growth rate assigned
    return margin / FW, (margin / E_B - D_LOSS) * 3600


def acid_boundary(t_c, P_avail, case="reference", k_scale=1.0):
    """Acid-side pH limit and its type ('energy' or 'transport') (ESM eqs S9-S10)."""
    B = P_avail - P0(t_c, case) - E_B * D_LOSS
    J_E = B / E_ATP
    J_b = min(J_E, J_MAX)
    u = u_of(t_c)
    c_b = J_b * (1 - math.exp(-u)) / (A_M * k_scale * k_H(t_c) * u) + C_IN * math.exp(-u)
    return 3 - math.log10(c_b), ("energy" if J_E < J_MAX else "transport")


def proton_leak_report():
    print("=" * 72)
    print("1. PROTON-LEAK CELL (main text 5.3; ESM S5)")
    print("=" * 72)
    t, pH = 30, 5.0
    print(f"Membrane area A_m            = {A_M:.4e} m^2")
    print(f"u at 30 C                    = {u_of(t):.3f}")
    print(f"w_H at 30 C, pH 5            = {w_H(t, pH)/1e3:.2f} kJ mol^-1 "
          f"(conc. {R*303.15*math.log(100)/1e3:.2f} + electrical {F*DPSI/1e3:.2f})")
    jh = J_H(t, pH)
    print(f"Leak J_H at 30 C, pH 5       = {jh:.3e} mol/cell/s = {jh*NA:.3e} H+/s")
    print(f"Pumping power P_H            = {jh*E_ATP/FW:.3f} fW")
    m, lam = net_growth(t, pH)
    print(f"Left for growth              = {m:.3f} fW")
    print(f"Gross / net growth           = {m*FW/E_B*3600:.4f} / {lam:.4f} h^-1 "
          f"(doubling time {math.log(2)/lam:.1f} h)")
    print(f"E_B d                        = {E_B*D_LOSS/FW:.3f} fW")
    B = 20 * FW - 5 * FW - E_B * D_LOSS
    print(f"Stress budget B, J_E         = {B/FW:.3f} fW, {B/E_ATP:.3e} mol/cell/s")
    print(f"Energy/transport crossover   = {(5*FW + E_B*D_LOSS + E_ATP*J_MAX)/FW:.3f} fW (30 C)")

    print("\nTable S6. 20 fW, external pH 5")
    print(f"{'T (C)':>6} {'kH/kH0':>8} {'P_H (fW)':>9} {'net, ref':>14} {'net, rising':>14}")
    for t in (30, 40, 50):
        fmt = lambda r: "fails" if r is None else f"{r:.4f} h^-1"
        print(f"{t:>6} {k_H(t)/KH0:>8.3f} {J_H(t,5)*E_ATP/FW:>9.3f} "
              f"{fmt(net_growth(t,5)[1]):>14} {fmt(net_growth(t,5,case='rising_repair')[1]):>14}")

    print("\nTable S7. Acid-side pH limits")
    print(f"{'T (C)':>6} {'20 fW ref':>14} {'20 fW rising':>14} {'40 fW either':>14}")
    wmax = 0.0
    for t in (30, 40, 50):
        a = acid_boundary(t, 20 * FW)
        b = acid_boundary(t, 20 * FW, "rising_repair")
        c = acid_boundary(t, 40 * FW)
        c2 = acid_boundary(t, 40 * FW, "rising_repair")
        assert abs(c[0] - c2[0]) < 1e-12  # transport-limited: cases coincide
        wmax = max(wmax, *(w_H(t, x[0]) for x in (a, b, c)))
        print(f"{t:>6} {a[0]:>8.3f} ({a[1][0]}) {b[0]:>8.3f} ({b[1][0]}) {c[0]:>8.3f} ({c[1][0]})")
    print(f"Max w_H at any tabulated limit = {wmax/1e3:.2f} kJ mol^-1 (< e_ATP = 50)")
    pump = J_MAX * E_ATP
    left = 40 * FW - 5 * FW - pump
    print(f"40 fW, 30 C: pumping at limit {pump/FW:.3f} fW, left {left/FW:.3f} fW, "
          f"net growth {(left/E_B - D_LOSS)*3600:.3f} h^-1")

    print("\nWorked cases in the text")
    for t in (30, 40):
        m, lam = net_growth(t, 4.75)
        print(f"  pH 4.75, {t} C: margin {m:+.2f} fW, net growth "
              f"{'fails' if lam is None else f'{lam:.3f} h^-1'}")
    for case in ("reference", "rising_repair"):
        m, lam = net_growth(40, 4.90, case=case)
        print(f"  pH 4.90, 40 C, {case}: pumping {J_H(40,4.9)*E_ATP/FW:.2f} fW, "
              f"left {m:.2f} fW, net {lam:+.3f} h^-1")
    print("  Sensitivity at 30 C, 20 fW (figure 3b curves): doubling / halving k_H")
    base = acid_boundary(30, 20 * FW)[0]
    for f, label in ((2, "x2"), (0.5, "x0.5")):
        print(f"    k_H {label}: pH limit {acid_boundary(30, 20*FW, k_scale=f)[0]:.3f} (base {base:.3f})")


# ---------------------------------------------------------------------------
# 2. Diatoms (Tilman 1977; Tilman & Kilham 1976) -- ESM S4, tables S3-S4
# ---------------------------------------------------------------------------
# (K in umol l^-1, r in doublings d^-1). Check against the original papers.
DIATOM = {
    ("A. formosa", "P"): (0.02, 0.9),
    ("A. formosa", "Si"): (3.94, 1.1),
    ("C. meneghiniana", "P"): (0.25, 0.8),
    ("C. meneghiniana", "Si"): (1.44, 1.3),
}


def s_star(K, r, d):
    """Replacement concentration S* = K d / (r - d), for 0 < d < r."""
    return K * d / (r - d)


def diatom_net(species, P, Si, d=0.4):
    """Net growth (doublings d^-1): minimum of the two Monod rates minus loss."""
    KP, rP = DIATOM[(species, "P")]
    KS, rS = DIATOM[(species, "Si")]
    return min(rP * P / (KP + P), rS * Si / (KS + Si)) - d


def diatom_report():
    print("\n" + "=" * 72)
    print("2. DIATOMS (main text 5.4; ESM S4)")
    print("=" * 72)
    print("Table S3. S* (umol l^-1)")
    print(f"{'species, nutrient':<26}{'K':>6}{'r':>6}{'d=0.2':>9}{'d=0.4':>9}{'d=0.6':>9}")
    for (sp, nut), (K, r) in DIATOM.items():
        vals = "".join(f"{s_star(K, r, d):>9.4g}" for d in (0.2, 0.4, 0.6))
        print(f"{sp + ', ' + nut:<26}{K:>6}{r:>6}{vals}")
    print("\nTable S4. Net growth at d = 0.4 doublings d^-1")
    waters = [((0.05, 3.0), ""), ((0.40, 1.0), ""), ((0.05, 1.0), " (recombined)"),
              ((0.225, 2.0), " (midpoint)")]
    for (P, Si), lab in waters:
        print(f"  P {P:<5} Si {Si:<4}{lab:<14} A. formosa {diatom_net('A. formosa', P, Si):+.3f}"
              f"   C. meneghiniana {diatom_net('C. meneghiniana', P, Si):+.3f}")


# ---------------------------------------------------------------------------
# 3. Ice line: a_w of liquid in equilibrium with ice (Murphy & Koop 2005)
# ---------------------------------------------------------------------------
def p_ice(T):
    """Vapour pressure of ice, Pa (T in K; valid T > 110 K)."""
    return math.exp(9.550426 - 5723.265 / T + 3.53068 * math.log(T) - 0.00728332 * T)


def p_liq(T):
    """Vapour pressure of (supercooled) liquid water, Pa (123 K < T < 332 K)."""
    return math.exp(54.842763 - 6763.22 / T - 4.210 * math.log(T) + 0.000367 * T
                    + math.tanh(0.0415 * (T - 218.8))
                    * (53.878 - 1331.22 / T - 9.44523 * math.log(T) + 0.014025 * T))


def aw_ice(t_c):
    T = t_c + 273.15
    return p_ice(T) / p_liq(T)


def t_at_aw(target, lo=-80.0, hi=-30.0):
    """Temperature (C) at which the ice line reaches a given water activity."""
    for _ in range(100):  # bisection; aw_ice increases with temperature
        mid = 0.5 * (lo + hi)
        if aw_ice(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ice_report():
    print("\n" + "=" * 72)
    print("3. ICE LINE (main text 6.2; ESM S6.4, table S8)")
    print("=" * 72)
    for t in (-2, -15, -20, -35, -47.7, -50, -58.8):
        print(f"  {t:>6} C : a_w = {aw_ice(t):.3f}")
    print(f"  Ice line reaches a_w = 0.585 (cell division) at {t_at_aw(0.585):.1f} C")
    print(f"  Ice line reaches a_w = 0.635 (population growth) at {t_at_aw(0.635):.1f} C")


# ---------------------------------------------------------------------------
# 4. Scaled boundary examples (figures 1a,b and 2; ESM S3)
# ---------------------------------------------------------------------------
def boundary_report():
    print("\n" + "=" * 72)
    print("4. SCALED BOUNDARIES (figures 1a,b and 2; ESM S3)")
    print("=" * 72)
    # Figure 1a: s1 = 0.5
    print(f"  Fig 1a, s1 = 0.5: quadratic costs allow s2 = {math.sqrt(1-0.25):.2f}; "
          f"linear costs allow s2 = 0.50")
    # Figure 1b: s1^2 + s2^2 + kappa s1^2 s2^2 = 1, diagonal position
    for kappa in (0.6, 0.0, -0.6):
        s2 = 0.5 if kappa == 0 else (-2 + math.sqrt(4 + 4 * kappa)) / (2 * kappa)
        print(f"  Fig 1b, kappa = {kappa:+.1f}: boundary on diagonal at s = {math.sqrt(s2):.3f}")
    # Figure 2b: P_maint = 1, E_B = 1, g_M = 0.6, g_K = 1.0, d = 0.1
    g_M, g_K, d = 0.6, 1.0, 0.1
    print(f"  Fig 2b: net growth crosses zero at P_use = {1 + d:.1f}; "
          f"plateau {min(g_M, g_K) - d:.1f} reached at P_use = {1 + g_M:.1f}")


if __name__ == "__main__":
    proton_leak_report()
    diatom_report()
    ice_report()
    boundary_report()
