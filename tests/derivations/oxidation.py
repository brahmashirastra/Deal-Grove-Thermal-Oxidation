"""Independent symbolic derivations (rigor layer R1, item 3). Imports SymPy only, never the package.

Each function starts from stated assumptions and returns SymPy expressions; tests/test_derivations.py checks the
derivations and their limiting cases, tests/test_derivations_vs_code.py compares them with the package numerically.
"""
from __future__ import annotations

import sympy as sp

x, t, tau, xi, X = sp.symbols("x t tau x_i X", nonnegative=True)
A, B, D, h, ks, Cstar, N1, C0, Ci = sp.symbols("A B D h k_s C^* N_1 C_0 C_i", positive=True)
K, L, C2 = sp.symbols("K L C_2", positive=True)


def deal_grove_flux():
    """Assumptions (Deal & Grove 1965): steady state, F1 = h(C* - C0) gas -> oxide surface,
    F2 = D (C0 - Ci)/x through the oxide, F3 = ks Ci at the interface, F1 = F2 = F3 = F, growth dx/dt = F/N1.
    Returns (F/N1, A, B) with A and B as the model defines them."""
    F = sp.symbols("F", positive=True)
    sol = sp.solve([sp.Eq(F, h * (Cstar - C0)), sp.Eq(F, D * (C0 - Ci) / x), sp.Eq(F, ks * Ci)], [F, C0, Ci],
                   dict=True)[0]
    rate = sp.simplify(sol[F] / N1)
    A_def = 2 * D * (1 / ks + 1 / h)
    B_def = 2 * D * Cstar / N1
    return rate, A_def, B_def


def deal_grove_closed_form():
    """Integrate dx/dt = B/(2x + A) from x(0) = x_i: x^2 + A x = B (t + tau). Returns (x(t), tau, t(x))."""
    tau_def = (xi ** 2 + A * xi) / B
    sols = sp.solve(sp.Eq(x ** 2 + A * x, B * (t + tau_def)), x)
    xt = [s for s in sols if sp.simplify(s.subs({t: 0, xi: 0})) == 0][0]
    tx = sp.solve(sp.Eq(x ** 2 + A * x, B * (t + tau_def)), t)[0]
    return sp.simplify(xt), tau_def, sp.simplify(tx)


def orientation_chain():
    """ICF eq 6.20: (B/A)111 = 1.4 (B/A)110 = 1.68 (B/A)100. Returns (B/A)110 / (B/A)100."""
    r111, r110, r100 = sp.symbols("r111 r110 r100", positive=True)
    s = sp.solve([sp.Eq(r111, sp.Rational(14, 10) * r110), sp.Eq(r111, sp.Rational(168, 100) * r100)], [r110, r100],
                 dict=True)[0]
    return sp.nsimplify(s[r110] / s[r100])


def silicon_consumed():
    """Mass balance: each SiO2 unit takes one Si atom. Per unit area, oxide thickness x holds N_ox x Si atoms, which
    came from a silicon layer of thickness N_ox x / N_Si. Returns the consumed fraction and its value for the two
    sets of printed inputs the repo cites (densities 2.2e22 / 5.0e22, and a 2.2x volume expansion)."""
    Nox, NSi, V = sp.symbols("N_ox N_Si V", positive=True)
    frac = Nox * x / NSi / x
    from_densities = frac.subs({Nox: sp.Rational(22, 10) * 10 ** 22, NSi: 5 * 10 ** 22})
    from_expansion = 1 / V          # expansion V = oxide volume / consumed Si volume
    return sp.simplify(frac), from_densities, from_expansion.subs(V, sp.Rational(22, 10))


def massoud_rate():
    """Massoud 1985 Part I (C2 form): dX/dt = B/(2X + A) + C2 exp(-X/L). Returns (rate, Deal-Grove part)."""
    dg = B / (2 * X + A)
    return dg + C2 * sp.exp(-X / L), dg


def oed_average_deal_grove():
    """AM82 eq 5a, <C_I>/C_I* = 1 + (K/t) integral_0^t (dX/dt')^0.5 dt', for pure Deal-Grove growth from a bare
    surface. Change variable t' -> X with dt' = (2X + A)/B dX. Returns the average as a function of X(t) and t."""
    integrand = sp.sqrt(B / (2 * X + A)) * (2 * X + A) / B
    integral = sp.integrate(integrand, (X, 0, x))
    return sp.simplify(1 + K / t * integral)
