#!/usr/bin/env python3

"""Similarity solution of the non-isothermal variable-density mushy Stefan problem.

Implements the self-similar three-region (solid/mushy/liquid) Stefan analysis of
Swami & Bhalla, arXiv:2608.00960, generalized to the constitutive relations used
by MOOSE's low-Mach enthalpy solver (LowMachEnthalpyThermodynamics.h):

- formulation 'original' (Thirumalaisamy & Bhalla, IJMF 169:104605, 2023; what
  the MOOSE solver implements): linear T(h) in the mush, constant mushy heat
  capacity A = (C_S + C_L)/2 + L/dT, nonlinear liquid fraction phi(T);
- formulation 'improved' (arXiv:2608.00960 Sec. 3.2): linear phi(T),
  temperature-dependent volumetric heat capacity Gamma = rho_L rho_S A / rho(T);
- mushy conductivity 'blend' (MOOSE): kappa = kappa_S + (kappa_L - kappa_S) phi,
  or 'mean' (paper): kappa = (kappa_S + kappa_L)/2, constant.

Similarity variable eta = x / (2 sqrt(t)); solidus and liquidus fronts at
eta = lambda_s and eta = lambda_l. The solid and liquid regions have closed-form
erf/erfc solutions; the mushy region is a nonlinear boundary-value problem in
(Theta, q = kappa dTheta/deta, V) with (lambda_s, lambda_l) as unknown
parameters, closed by temperature and heat-flux continuity at both fronts and
V(lambda_s) = 0. Solved with scipy's solve_bvp using continuation in the
solid/liquid density ratio, seeded from the equal-density closed form.
"""

import argparse
import math
from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq, fsolve
from scipy.special import erf, erfc, erfcx

from stefan_reference import CASES as SHARP_CASES, StefanProblem, solve_lambda


@dataclass(frozen=True)
class MushyStefanProblem:
    rho_solid: float
    rho_liquid: float
    cp_solid: float = 910.0
    cp_liquid: float = 1042.4
    k_solid: float = 211.0
    k_liquid: float = 91.0
    latent_heat: float = 383840.0
    temperature_cold: float = 298.6
    temperature_initial: float = 973.6
    temperature_melt: float = 933.6
    temperature_solidus: float = 928.6
    temperature_liquidus: float = 938.6
    formulation: str = "original"
    mushy_conductivity: str = "blend"

    @property
    def delta_T(self):
        return self.temperature_liquidus - self.temperature_solidus

    @property
    def mushy_heat_capacity(self):
        """A = (C_S + C_L)/2 + L/dT (constant dh/dT of the original formulation)."""
        return 0.5 * (self.cp_solid + self.cp_liquid) + self.latent_heat / self.delta_T

    @property
    def mean_conductivity(self):
        return 0.5 * (self.k_solid + self.k_liquid)

    @property
    def diffusivity_solid(self):
        return self.k_solid / (self.rho_solid * self.cp_solid)

    @property
    def diffusivity_liquid(self):
        return self.k_liquid / (self.rho_liquid * self.cp_liquid)

    @property
    def half_fraction_temperature(self):
        """Temperature of the phi = 0.5 iso-contour (the numerical front definition)."""
        if self.formulation == "improved":
            return 0.5 * (self.temperature_solidus + self.temperature_liquidus)
        return self.temperature_solidus + self.rho_liquid * self.delta_T / (
            self.rho_solid + self.rho_liquid
        )


CASES = {
    name: MushyStefanProblem(sharp.rho_solid, sharp.rho_liquid)
    for name, sharp in SHARP_CASES.items()
}


# Mushy-region constitutive relations (functions of temperature, array-safe).


def liquid_fraction(p, temperature):
    u = np.clip(np.asarray(temperature, dtype=float) - p.temperature_solidus, 0.0, p.delta_T)
    if p.formulation == "improved":
        return u / p.delta_T
    denominator = p.rho_liquid * p.delta_T - (p.rho_liquid - p.rho_solid) * u
    return p.rho_solid * u / denominator


def mush_density(p, temperature):
    u = np.clip(np.asarray(temperature, dtype=float) - p.temperature_solidus, 0.0, p.delta_T)
    if p.formulation == "improved":
        return p.rho_solid + (p.rho_liquid - p.rho_solid) * u / p.delta_T
    denominator = p.rho_liquid * p.delta_T - (p.rho_liquid - p.rho_solid) * u
    return p.rho_solid * p.rho_liquid * p.delta_T / denominator


def mush_ddensity_dtemperature(p, temperature):
    if p.formulation == "improved":
        return (p.rho_liquid - p.rho_solid) / p.delta_T + 0.0 * np.asarray(temperature)
    u = np.clip(np.asarray(temperature, dtype=float) - p.temperature_solidus, 0.0, p.delta_T)
    denominator = p.rho_liquid * p.delta_T - (p.rho_liquid - p.rho_solid) * u
    return (
        p.rho_solid
        * p.rho_liquid
        * p.delta_T
        * (p.rho_liquid - p.rho_solid)
        / (denominator * denominator)
    )


def mush_conductivity(p, temperature):
    if p.mushy_conductivity == "mean":
        return p.mean_conductivity + 0.0 * np.asarray(temperature)
    return p.k_solid + (p.k_liquid - p.k_solid) * liquid_fraction(p, temperature)


def mush_volumetric_heat_capacity(p, temperature):
    """Gamma(T) = rho(T) dh/dT: rho A (original) or rho_L rho_S A / rho (improved)."""
    if p.formulation == "improved":
        return p.rho_liquid * p.rho_solid * p.mushy_heat_capacity / mush_density(p, temperature)
    return mush_density(p, temperature) * p.mushy_heat_capacity


# Closed-form solid/liquid similarity solutions and their fronts' heat fluxes.


def solidus_flux(p, lambda_s):
    alpha = p.diffusivity_solid
    return (
        p.k_solid
        * (p.temperature_solidus - p.temperature_cold)
        * (2.0 / math.sqrt(math.pi * alpha))
        * np.exp(-lambda_s * lambda_s / alpha)
        / erf(lambda_s / math.sqrt(alpha))
    )


def liquidus_flux(p, lambda_l, liquid_drift):
    alpha = p.diffusivity_liquid
    z = (lambda_l - liquid_drift) / math.sqrt(alpha)
    return (
        p.k_liquid
        * (p.temperature_initial - p.temperature_liquidus)
        * (2.0 / math.sqrt(math.pi * alpha))
        * np.exp(-z * z)
        / erfc(z)
    )


def _scaled_mush_span(a, b):
    """(erfc(a) - erfc(b)) * exp(a^2), computed stably for large a < b via erfcx."""
    return erfcx(a) - erfcx(b) * np.exp(a * a - b * b)


def equal_density_lambdas(p, rho):
    """Closed-form mushy front constants (paper Eqs. 24/26): equal density, mean kappa.

    The mushy diffusivity alpha_M = kappa_M/(rho A) is small because A contains
    L/dT, making lambda/sqrt(alpha_M) large; the erf-difference form of Eq. (26)
    cancels catastrophically, so the fluxes are evaluated in the scaled erfcx form.
    """
    kappa_m = p.mean_conductivity
    alpha_s = p.k_solid / (rho * p.cp_solid)
    alpha_m = kappa_m / (rho * p.mushy_heat_capacity)
    alpha_l = p.k_liquid / (rho * p.cp_liquid)
    T0, Ts = p.temperature_cold, p.temperature_solidus
    Tl, Ti = p.temperature_liquidus, p.temperature_initial

    def residual(lams):
        ls = max(lams[0], 1.0e-12)
        ll = max(lams[1], ls * (1.0 + 1.0e-10))
        a = ls / math.sqrt(alpha_m)
        b = ll / math.sqrt(alpha_m)
        span_scaled = _scaled_mush_span(a, b)
        # exp(-a^2)/(erfc(a) - erfc(b)) == 1/span_scaled; at b it gains exp(a^2-b^2).
        mush_s = kappa_m * (Tl - Ts) / math.sqrt(alpha_m) / span_scaled
        mush_l = mush_s * math.exp(a * a - b * b)
        solid = (
            p.k_solid
            * (Ts - T0)
            / math.sqrt(alpha_s)
            * math.exp(-ls * ls / alpha_s)
            / erf(ls / math.sqrt(alpha_s))
        )
        liquid = (
            p.k_liquid
            * (Ti - Tl)
            / math.sqrt(alpha_l)
            * math.exp(-ll * ll / alpha_l)
            / erfc(ll / math.sqrt(alpha_l))
        )
        # Log-ratio residuals: the two flux balances differ by orders of
        # magnitude, which ill-conditions the plain difference form.
        return [math.log(solid / mush_s), math.log(mush_l / liquid)]

    sharp = StefanProblem(
        rho,
        rho,
        cp_solid=p.cp_solid,
        cp_liquid=p.cp_liquid,
        k_solid=p.k_solid,
        k_liquid=p.k_liquid,
        latent_heat=p.latent_heat,
        temperature_cold=p.temperature_cold,
        temperature_initial=p.temperature_initial,
        temperature_melt=p.temperature_melt,
        temperature_reference=p.temperature_melt,
    )
    eta_star = solve_lambda(sharp, 1.0) * math.sqrt(sharp.diffusivity_liquid)
    solution, info, ier, message = fsolve(
        residual, [0.98 * eta_star, 1.02 * eta_star], full_output=True
    )
    if ier != 1:
        raise RuntimeError(f"equal-density mushy front solve failed: {message}")
    lambda_s, lambda_l = float(solution[0]), float(solution[1])
    if not 0.0 < lambda_s < lambda_l:
        raise RuntimeError("equal-density mushy fronts are not ordered")
    return lambda_s, lambda_l


def _solve_mush_bvp(p, lambda_s, lambda_l, z, Y):
    Ts, Tl = p.temperature_solidus, p.temperature_liquidus

    def rhs(z_, y, params):
        ls, ll = params
        dl = ll - ls
        eta = ls + dl * z_
        theta, q, V = y
        dtheta = q / mush_conductivity(p, theta)
        advect = eta - V
        return np.vstack(
            (
                dl * dtheta,
                -2.0 * dl * mush_volumetric_heat_capacity(p, theta) * advect * dtheta,
                dl * mush_ddensity_dtemperature(p, theta) * dtheta * advect
                / mush_density(p, theta),
            )
        )

    def bc(ya, yb, params):
        ls, ll = params
        return np.array(
            (
                ya[0] - Ts,
                yb[0] - Tl,
                ya[2],
                ya[1] - solidus_flux(p, ls),
                yb[1] - liquidus_flux(p, ll, yb[2]),
            )
        )

    result = solve_bvp(
        rhs, bc, z, Y, p=np.array((lambda_s, lambda_l)), tol=1.0e-6, max_nodes=1000000
    )
    if not result.success:
        raise RuntimeError(f"mushy Stefan BVP failed: {result.message}")
    return result


def _equal_density_guess(p, rho):
    """Initial mesh/state from the equal-density closed form (V = 0)."""
    lambda_s, lambda_l = equal_density_lambdas(p, rho)
    alpha_m = p.mean_conductivity / (rho * p.mushy_heat_capacity)
    z = np.linspace(0.0, 1.0, 1001)
    eta = lambda_s + (lambda_l - lambda_s) * z
    # Scaled erfcx forms of the paper's Eq. (24b) profile (see equal_density_lambdas).
    a = lambda_s / math.sqrt(alpha_m)
    b = lambda_l / math.sqrt(alpha_m)
    x = eta / math.sqrt(alpha_m)
    span_scaled = _scaled_mush_span(a, b)
    theta = p.temperature_solidus + p.delta_T * _scaled_mush_span(a, x) / span_scaled
    dtheta = (
        p.delta_T
        * (2.0 / math.sqrt(math.pi * alpha_m))
        * np.exp(a * a - x * x)
        / span_scaled
    )
    q = mush_conductivity(p, theta) * dtheta
    return lambda_s, lambda_l, z, np.vstack((theta, q, np.zeros_like(z)))


class MushySimilaritySolution:
    """Dense similarity solution with front constants and field evaluators."""

    def __init__(self, problem, bvp_result):
        self.problem = problem
        self._bvp = bvp_result
        self.lambda_s = float(bvp_result.p[0])
        self.lambda_l = float(bvp_result.p[1])
        self.liquid_drift = float(bvp_result.y[2, -1])  # V_l: u_L(t) = V_l / sqrt(t)
        self.lambda_m = self.eta_at_temperature(problem.temperature_melt)
        self.lambda_half = self.eta_at_temperature(problem.half_fraction_temperature)

    def mush_state(self, eta):
        z = np.clip(
            (np.asarray(eta, dtype=float) - self.lambda_s)
            / (self.lambda_l - self.lambda_s),
            0.0,
            1.0,
        )
        return self._bvp.sol(z)

    def eta_at_temperature(self, temperature):
        return brentq(
            lambda eta: float(self.mush_state(eta)[0]) - temperature,
            self.lambda_s,
            self.lambda_l,
        )

    def temperature(self, x, t):
        p = self.problem
        eta = x / (2.0 * math.sqrt(t))
        if eta <= self.lambda_s:
            alpha = p.diffusivity_solid
            return p.temperature_cold + (
                p.temperature_solidus - p.temperature_cold
            ) * math.erf(eta / math.sqrt(alpha)) / math.erf(
                self.lambda_s / math.sqrt(alpha)
            )
        if eta >= self.lambda_l:
            alpha = p.diffusivity_liquid
            return p.temperature_initial + (
                p.temperature_liquidus - p.temperature_initial
            ) * erfc((eta - self.liquid_drift) / math.sqrt(alpha)) / erfc(
                (self.lambda_l - self.liquid_drift) / math.sqrt(alpha)
            )
        return float(self.mush_state(eta)[0])

    def velocity(self, x, t):
        eta = x / (2.0 * math.sqrt(t))
        if eta <= self.lambda_s:
            return 0.0
        if eta >= self.lambda_l:
            return self.liquid_drift / math.sqrt(t)
        return float(self.mush_state(eta)[2]) / math.sqrt(t)

    def interface_position(self, t):
        """Position of the phi = 0.5 iso-contour (matches the numerical extraction)."""
        return 2.0 * self.lambda_half * math.sqrt(t)

    def melt_front_position(self, t):
        """Position of the T = T_m isotherm."""
        return 2.0 * self.lambda_m * math.sqrt(t)

    def liquid_velocity(self, t):
        return self.liquid_drift / math.sqrt(t)


def solve_similarity(problem):
    """Solve the mushy similarity BVP with continuation in the density ratio."""
    ratio = problem.rho_solid / problem.rho_liquid
    lambda_s, lambda_l, z, Y = _equal_density_guess(
        problem, min(problem.rho_solid, problem.rho_liquid)
    )
    if ratio == 1.0:
        sequence = [problem.rho_solid]
    else:
        steps = max(2, math.ceil(5.0 * abs(math.log(ratio))))
        sequence = [
            problem.rho_liquid * ratio ** (k / steps) for k in range(0, steps + 1)
        ]
        sequence[-1] = problem.rho_solid
    result = None
    for rho_solid in sequence:
        stage = replace(problem, rho_solid=rho_solid)
        result = _solve_mush_bvp(stage, lambda_s, lambda_l, z, Y)
        z, Y = result.x, result.y
        lambda_s, lambda_l = float(result.p[0]), float(result.p[1])
    return MushySimilaritySolution(problem, result)


def _sharp_front_eta(case_problem):
    sharp = SHARP_CASES_LOOKUP(case_problem)
    return solve_lambda(sharp, 10.0) * math.sqrt(sharp.diffusivity_liquid)


def SHARP_CASES_LOOKUP(p):
    return StefanProblem(
        p.rho_solid,
        p.rho_liquid,
        cp_solid=p.cp_solid,
        cp_liquid=p.cp_liquid,
        k_solid=p.k_solid,
        k_liquid=p.k_liquid,
        latent_heat=p.latent_heat,
        temperature_cold=p.temperature_cold,
        temperature_initial=p.temperature_initial,
        temperature_melt=p.temperature_melt,
        temperature_reference=p.temperature_melt,
    )


def run_validation():
    # (a) Equal-density, paper variant: BVP must reproduce the closed form.
    base = replace(
        CASES["shrinkage"],
        rho_solid=2700.0,
        rho_liquid=2700.0,
        formulation="improved",
        mushy_conductivity="mean",
    )
    ls_closed, ll_closed = equal_density_lambdas(base, 2700.0)
    solution = solve_similarity(base)
    print(
        "(a) equal-density closed form: "
        f"lambda_s rel diff {abs(solution.lambda_s - ls_closed) / ls_closed:.2e}, "
        f"lambda_l rel diff {abs(solution.lambda_l - ll_closed) / ll_closed:.2e}"
    )

    # (b) Sharp-interface limit dT -> 0 for both formulations (shrinkage case).
    eta_sharp = _sharp_front_eta(CASES["shrinkage"])
    print(f"(b) sharp-interface front eta* = {eta_sharp:.8f}")
    Tm = CASES["shrinkage"].temperature_melt
    for formulation, kappa in (("original", "blend"), ("improved", "mean")):
        for delta_T in (10.0, 5.0, 2.0, 1.0):
            case = replace(
                CASES["shrinkage"],
                temperature_solidus=Tm - 0.5 * delta_T,
                temperature_liquidus=Tm + 0.5 * delta_T,
                formulation=formulation,
                mushy_conductivity=kappa,
            )
            sol = solve_similarity(case)
            print(
                f"    {formulation:>8}/{kappa:<5} dT={delta_T:5.1f} K: "
                f"lambda_m={sol.lambda_m:.8f} ({sol.lambda_m / eta_sharp - 1.0:+.4%}) "
                f"lambda_half={sol.lambda_half:.8f} "
                f"({sol.lambda_half / eta_sharp - 1.0:+.4%})"
            )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--case", choices=CASES, default="shrinkage")
    parser.add_argument("--formulation", choices=("original", "improved"),
                        default="original")
    parser.add_argument("--mushy-conductivity", choices=("blend", "mean"),
                        default="blend")
    parser.add_argument("--delta-T", type=float, default=None,
                        help="override phase-change interval, symmetric about T_m")
    parser.add_argument("--time", type=float, default=10.0)
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()

    if args.validate:
        run_validation()
        return

    problem = replace(
        CASES[args.case],
        formulation=args.formulation,
        mushy_conductivity=args.mushy_conductivity,
    )
    if args.delta_T is not None:
        problem = replace(
            problem,
            temperature_solidus=problem.temperature_melt - 0.5 * args.delta_T,
            temperature_liquidus=problem.temperature_melt + 0.5 * args.delta_T,
        )
    solution = solve_similarity(problem)
    eta_sharp = _sharp_front_eta(problem)
    t = args.time
    print(
        f"lambda_s={solution.lambda_s:.10g} lambda_l={solution.lambda_l:.10g} "
        f"lambda_m={solution.lambda_m:.10g} lambda_half={solution.lambda_half:.10g}"
    )
    print(
        f"sharp eta*={eta_sharp:.10g} "
        f"(lambda_half/eta* - 1 = {solution.lambda_half / eta_sharp - 1.0:+.4%})"
    )
    print(
        f"V_l={solution.liquid_drift:.10g} "
        f"interface(t={t:g})={solution.interface_position(t):.10g} "
        f"melt_front(t={t:g})={solution.melt_front_position(t):.10g} "
        f"u_L(t={t:g})={solution.liquid_velocity(t):.10g} "
        f"mushy_width(t={t:g})={2.0 * (solution.lambda_l - solution.lambda_s) * math.sqrt(t):.6g}"
    )


if __name__ == "__main__":
    main()
