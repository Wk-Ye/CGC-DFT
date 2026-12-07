#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
Programme for CGC-DFT

Author: Wenkai Ye
Data: 2026-12-03
Version: 1.0

Example: H2O in Au(100)

'''

'''
========================================= Citation Requirement=========================================
Please cite the following literature when performing the program:
1. W. Ye, T. Jin, X. Deng, et al. Chemical Engineering Science, 2027, 125830.
2. W. Ye, T. Ji, L. Mu, et al. The Journal of Physical Chemistry C, 2026, 130(11): 4315–4322.
=======================================================================================================
'''

import numpy as np
from scipy.special import erf
import os

# ==================== Physical Constants ====================
R = 8.314          # J/(mol·K)
RT = R * T / 1000  # kJ/mol
epsilon_0 = 8.854e-12  # F/m
k_B = 1.381e-23    # J/K
N_A = 6.022e23     # mol^-1
e_charge = 1.602e-19   # C

# ==================== Parameters Collection ====================
def read_params_exec(filepath):
    # Create an empty dictionary to store the variables
    local_vars = {}
    with open(filepath, 'r', encoding='utf-8') as f:
        code_content = f.read()

    # Execute the file content to store the variables into the dictionary
    exec(code_content, {}, local_vars)

    # Filter out Python's built-in hidden variables (those starting with __)
    params = {k: v for k, v in local_vars.items() if not k.startswith('__')}
    return params

parameters_Env = read_params_exec('Env.dat')
parameters_Obj = read_params_exec('Obj.dat')

# ==================== Interface Parameters ====================
'''
sigma = {input}    # e/Å^2
D = {input}       # Morse potential parameters
k = {input}
A = {input}        # Born-Mayer potential parameters
K_bm = {input}       
d_eq = {input}      # unit: Å
E = {input}      # unit: V/m
'''

sigma = parameters_Env['sigma']    # e/Å^2
D = parameters_Env['D']         # Morse potential parameters
k = parameters_Env['k']
A = parameters_Env['A']         # Born-Mayer potential parameters
K_bm = parameters_Env['K_bm']
d_eq = parameters_Env['d_eq']       # unit: Å
Eext = (1e10)*parameters_Env['Eext']       # unit: V/m
T = parameters_Env['T']       # unit: K


# ==================== Electrolyte Environment ====================
'''
C_cation = {input}    # mol/m^3
charge_cation = {input}
C_anion = {input}     # mol/m^3
charge_anion = {input}    # absolute value
'''

C_cation = parameters_Env['C_cation']    # mol/m^3
charge_cation = parameters_Env['charge_cation']
C_anion = parameters_Env['C_anion']     # mol/m^3
charge_anion = parameters_Env['charge_anion']    # absolute value

I = 0.5 * (C_cation * charge_cation**2 + C_anion * charge_anion**2)  # ionic strength

# ==================== Basic Data for Fluid Clusters====================
'''
clusters = [xx,xx,xx,...]      # Labels for every fluid cluster 
n_clusters = len(clusters)

E_base = np.array([xx,xx,xx,...])      # Relative energy, kJ/mol
mu = np.array([xx,xx,xx,...], dtype=float)      # Dipole moment, Debye
alpha = np.array([xx,xx,xx,...], dtype=float) # Polarizability, a.u.
d0 = np.array([xx,xx,xx,...], dtype=float)      # Distance at equilibrium adsorption
SII = np.array([xx,xx,xx,...], dtype=float)      # Parallel projection area
S_I = np.array([xx,xx,xx,...], dtype=float)      # Vertical projection area
epsilon_r_i = np.array([xx,xx,xx,...], dtype=float)       # Relative dielectric constant
'''

clusters = parameters_Obj['clusters']      # Labels for every fluid cluster
n_clusters = len(clusters)

E_base = np.array(parameters_Obj['E_base'])      # Relative energy, kJ/mol
mu = np.array(parameters_Obj['mu'], dtype=float)      # Dipole moment, Debye
alpha = np.array(parameters_Obj['alpha'], dtype=float) # Polarizability, a.u.
d0 = np.array(parameters_Obj['d0'], dtype=float)      # Distance at equilibrium adsorption
SII = np.array(parameters_Obj['SII'], dtype=float)      # Parallel projection area
S_I = np.array(parameters_Obj['S_I'], dtype=float)      # Vertical projection area
epsilon_r_i = np.array(parameters_Obj['epsilon_r_i'], dtype=float)       # Relative dielectric constant

# ==================== Interfacial Interaction Calculations ====================

def calculate_Ui(d, d0_i, epsilon_r, sigma, mu_i, alpha_i, Eext):
    """Calculation of Ui (Dipole interaction)"""
    lambda_D = 1e10 * np.sqrt((epsilon_0 * epsilon_r * k_B * T) / (2 * N_A * e_charge**2 * I))

    exp_term = np.exp(-d / lambda_D)

    eff_dipole = (mu_i + 7.915e-11 * alpha_i * (sigma / (epsilon_0 * epsilon_r)+Eext) * exp_term) * 3.3356e-30
    numerator = eff_dipole ** 2
    denominator = 32 * np.pi * (epsilon_0 * epsilon_r) * ((d * 1e-10) ** 3) # Default cluster dipole parallel to electric field

    Stark_eff = -3.3356e-30 * (mu_i + 7.915e-11 * alpha_i * (sigma / (epsilon_0 * epsilon_r)) + 0.5 * 7.915e-11 * alpha_i * Eext * exp_term) * (Eext * exp_term)
    Ui = N_A * (-(numerator / denominator) + Stark_eff) / 1000  # kJ/mol

    return Ui


def calculate_Pi(d, d0_i, d_eq, D, k, A, K_bm_param, mu_i):
    """Calculation of Pi (Non-dipole correction)"""
    delta_d = d - d_eq - (d0_i - d0[0])
    
    exp_1 = np.exp(-2 * k * delta_d)
    exp_2 = np.exp(-k * delta_d)
    exp_3 = np.exp(-K_bm_param * delta_d)
    
    Ec = D * (exp_1 - 2 * exp_2) + A * exp_3  # kJ/mol
    
    Udd = -(N_A * (mu_i * 3.3356e-30) ** 2 /
           (32 * np.pi * epsilon_0 * ((d * 1e-10) ** 3))) / 1000  # kJ/mol

    Pi = Ec - Udd
    return Pi


def calculate_Si(Ui, SII_i, S_I_i):
    """Calculation of Si (Thermodynamical average projection area)"""
    term1 = -1 / Ui
    erf_val = erf(np.sqrt(-Ui))
    term2 = 2 * np.exp(Ui) / (np.sqrt(-np.pi * Ui) * erf_val)
    Si = (SII_i + S_I_i) / 2 + (term1 + term2 - 1) * (SII_i - S_I_i) / 2
    return Si


def calculate_cluster_energy(d, epsilon_r, i):
    """Calculation of interfacial interaction for cluster i"""
    Ei = E_base[i]
    Ui = calculate_Ui(d, d0[i], epsilon_r, sigma, mu[i], alpha[i], Eext)
    Pi = calculate_Pi(d, d0[i], d_eq, D, k, A, K_bm, mu[0])
    Si = calculate_Si(Ui, SII[i], S_I[i])
    Uref = calculate_Ui(d, d0[0], epsilon_r, sigma, mu[0], alpha[0], Eext)
    Sref = calculate_Si(Uref, SII[0], S_I[0])
    E_total = Ei + Ui + Pi * Si / Sref

    return E_total, Ui, Pi, Si


def calculate_all_energies(d, epsilon_r):
    """Calculation of interfacial interaction for every cluster"""
    E_totals = np.zeros(n_clusters)
    Uis = np.zeros(n_clusters)
    Pis = np.zeros(n_clusters)
    Sis = np.zeros(n_clusters)

    for i in range(n_clusters):
        E_tot, Ui, Pi, Si = calculate_cluster_energy(d, epsilon_r, i)
        E_totals[i] = E_tot
        Uis[i] = Ui
        Pis[i] = Pi
        Sis[i] = Si

    return E_totals, Uis, Pis, Sis


# ==================== Chemical Equilibrium Calculation ====================

def calculate_equilibrium_constants(E_totals):
    """Calculation of equilibrium constant K_n between clusters and isolated molecule (W1)"""
    K = np.zeros(n_clusters)
    K[0] = 1.0
    for i in range(1, n_clusters):
        n_molecules = i + 1
        delta_G = E_totals[i] - n_molecules * E_totals[0]  # kJ/mol
        K[i] = np.exp(-delta_G / RT)
    return K

def solve_mass_balance(K, C_total, tol=1e-12, max_iter=500, verbose=False):
    """
    Solve the fluid-cluster mass balance with Newton's method:

        C_total = Σₙ n · Kₙ · xⁿ          (n = 1..N)
        Cₙ      = Kₙ · xⁿ                  (cluster concentrations)
        Xₙ      = Cₙ / Σₘ Cₘ               (normalized distribution)

    Parameters
    ----------
    K        : array-like, coefficients [K₁, K₂, ..., K_N]
    C_total  : target total mass/concentration
    tol      : relative residual tolerance, |Σn·Cₙ − C_total| < tol·max(1,|C_total|)
    max_iter : maximum Newton iterations
    verbose  : print each iteration

    Returns
    -------
    X              : normalized distribution (sums to 1)
    concentrations : unnormalized Cₙ
    n_iter         : number of iterations performed
    """
    K = np.asarray(K, dtype=float)
    n = np.arange(1, K.size + 1, dtype=float)
    scale = max(1.0, abs(C_total))

    def evaluate(x):
        """Return (Σ n·Cₙ, d(Σ n·Cₙ)/dx, Cₙ)."""
        if x <= 0:
            return K[0] * x, K[0], K * x
        xn = x ** n
        conc = K * xn
        total = float(n @ conc)
        dfdx = float((n**2 * K * x**(n - 1)) @ np.ones_like(n))
        return total, dfdx, conc

    # Initial guess: linear approximation from the monomer term
    x = C_total / K[0] if K[0] > 0 else 0.3 * C_total
    converged = False

    for it in range(1, max_iter + 1):
        total, dfdx, _ = evaluate(x)
        f = total - C_total

        # --- Main convergence test: mass-balance residual ---
        if abs(f) < tol * scale:
            converged = True
            break

        # Guard against overflow or vanishing derivative
        if not (np.isfinite(total) and np.isfinite(dfdx)) or abs(dfdx) < 1e-30:
            x *= 0.5
            continue

        # --- Newton step with backtracking (ensures x > 0 and |f| decreases) ---
        step = -f / dfdx
        alpha, accepted = 1.0, False
        for _ in range(60):
            x_new = x + alpha * step
            if x_new > 0:
                total_new, _, _ = evaluate(x_new)
                if np.isfinite(total_new) and abs(total_new - C_total) < abs(f):
                    accepted = True
                    break
            alpha *= 0.5

        if not accepted:
            x_new = 0.9 * x if x > 0 else 0.1 * C_total

        if verbose:
            print(f"[{it:3d}] x={x:.6e}  f={f:.3e}  f'={dfdx:.3e}  "
                  f"alpha={alpha:.3e}  x_new={x_new:.6e}  ok={accepted}")

        x = x_new

    # --- Recompute distribution from final x (never return stale values) ---
    total, _, concentrations = evaluate(x)
    total_conc = float(concentrations.sum())
    X = concentrations / total_conc if total_conc > 0 else np.zeros(K.size)

    if not converged:
        print(f"Warning: Newton did not converge in {max_iter} iters. "
              f"x={x:.6e}, residual={total - C_total:.3e}")

    return X, concentrations, it


# ==================== Self Consistent Iterative Calculations ====================

def self_consistent_iteration(d, epsilon_r_initial=50, tol_er=0.01, max_iter_outer=1000):
    """
    εᵣ iteration: (|εᵣ - εᵣ*| < F)
    """
    epsilon_r = epsilon_r_initial
    C_total = parameters_Env['C_total']  # mol/L
    
    print(f"\n Iterations start...(d = {d} Å)")
    
    for outer_iter in range(max_iter_outer):
        E_totals, Uis, Pis, Sis = calculate_all_energies(d, epsilon_r)
        K = calculate_equilibrium_constants(E_totals)
        X, concentrations, inner_iter = solve_mass_balance(K, C_total)
        epsilon_r_new = np.sum(X * epsilon_r_i)
        
        diff_er = abs(epsilon_r_new - epsilon_r)

        if diff_er < tol_er:
            print(f"\n Iteration converged! εᵣ = {epsilon_r_new:.6f}")
            break
        
        damping = 0.3
        epsilon_r = epsilon_r * (1 - damping) + epsilon_r_new * damping
    else:
        print(f"\n Reaching the maximum number of iterations, ultimately εᵣ = {epsilon_r:.6f}")
    
    return epsilon_r, E_totals, X, K, Uis, Pis, Sis, concentrations


# ==================== Main ====================
'''
d_input = {input}    # Distance from the surface for CGC-DFT calculation
'''
d_input = parameters_Env['d_input']     # Distance from the surface for CGC-DFT calculation
epsilon_r_initial = parameters_Env['epsilon_r_initial']

epsilon_r_final, E_final, x_final, K_final, U_final, P_final, S_final, conc_final = \
    self_consistent_iteration(d_input, epsilon_r_initial) # self_consistent_iteration(d_input, epsilon_r_init)

print("\n" + "=" * 70)
print("Final results")
print("=" * 70)
print(f"Distance: d = {d_input} Å")
print(f"Self consistent dielectric constant: εr = {epsilon_r_final:.6f}")

print(f"\n Energies for every cluster (kJ/mol):")
for i in range(n_clusters):
    print(f"  {clusters[i]}: E_total = {E_final[i]:.4f}, Ui = {U_final[i]:.6f}, "
          f"Pi = {P_final[i]:.4f}, Si = {S_final[i]:.4f}")

print(f"\n Equilibrium constant K_n (relative to W1):")
for i in range(n_clusters):
    print(f"  {clusters[i]}: K = {K_final[i]:.6e}")

print(f"\n Mole fraction X_n:")
for i in range(n_clusters):
    print(f"  {clusters[i]}: X = {x_final[i]:.6f} ({x_final[i] * 100:.4f}%)")

print("=" * 70)

os.system("pause")
