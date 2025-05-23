"""
Expanding Universe Simulation: Friedmann-Lemaître Model

This module implements numerical solutions to the Friedmann equations
for different cosmological parameters.
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from sympy import symbols, solve, simplify


class FriedmannUniverse:
    """
    Class implementing the Friedmann equations for an expanding universe.
    
    The Friedmann equations describe how a universe expands or contracts
    with time under different cosmological parameters.
    """
    
    def __init__(self, omega_m=0.3, omega_lambda=0.7, omega_r=0.0, omega_k=0.0, H0=70.0):
        """
        Initialize the cosmological parameters.
        
        Parameters:
        -----------
        omega_m : float
            Density parameter for matter (default: 0.3)
        omega_lambda : float
            Density parameter for dark energy / cosmological constant (default: 0.7)
        omega_r : float
            Density parameter for radiation (default: 0.0)
        omega_k : float
            Density parameter for curvature (default: 0.0)
        H0 : float
            Hubble parameter at present time in km/s/Mpc (default: 70.0)
        """
        self.omega_m = omega_m
        self.omega_lambda = omega_lambda
        self.omega_r = omega_r
        self.omega_k = omega_k
        self.H0 = H0
        
        # Convert H0 from km/s/Mpc to appropriate units
        # H0 / (100 km/s/Mpc) = h
        self.h = H0 / 100.0
        
        # Critical density at present time
        # ρ_crit = 3H0²/(8πG)
        self.rho_crit = 3 * (H0 * 1000 / 3.086e22)**2 / (8 * np.pi * 6.674e-11)
          # Validate parameters
        self._validate_parameters()
    
    def _validate_parameters(self):
        """Ensure that the density parameters sum to approximately 1."""
        total = self.omega_m + self.omega_lambda + self.omega_r + self.omega_k
        if not np.isclose(total, 1.0, rtol=1e-4, atol=1e-4):
            raise ValueError(f"Density parameters must sum to 1.0, got {total}")
    
    def friedmann_eq(self, t, y):
        """
        Differential equation for the scale factor a(t).
        
        Parameters:
        -----------
        t : float
            Time
        y : array-like
            y[0] is scale factor a(t)
            y[1] is da/dt
            
        Returns:
        --------
        dydt : array-like
            Derivatives [da/dt, d²a/dt²]
        """
        a, da_dt = y
        
        # Compute H(t)² = H0² * (Ωm/a³ + Ωr/a⁴ + Ωk/a² + ΩΛ)
        H_squared = (self.H0**2) * (
            self.omega_m / a**3 + 
            self.omega_r / a**4 + 
            self.omega_k / a**2 + 
            self.omega_lambda
        )
        
        # Second derivative of scale factor: d²a/dt² = -4πG/3 * (ρ + 3p/c²) * a
        # For matter: p = 0
        # For radiation: p = ρc²/3
        # For cosmological constant: p = -ρc²
        accel = (
            -self.H0**2 * (
                0.5 * self.omega_m / a**2 +
                self.omega_r / a**3 -
                self.omega_lambda * a
            )
        )
        
        return [da_dt, accel]
    
    def solve_evolution(self, t_span=(0, 20), a_initial=0.01, t_points=1000):
        """
        Solve the Friedmann equation from t_start to t_end.
        
        Parameters:
        -----------
        t_span : tuple
            (t_start, t_end) in billions of years
        a_initial : float
            Initial scale factor (default: 0.01)
        t_points : int
            Number of time points to sample (default: 1000)
            
        Returns:
        --------
        t : array
            Time points in billions of years
        a : array
            Scale factor a(t)
        da_dt : array
            Time derivative of scale factor (expansion rate)
        """
        # Convert time span to appropriate units
        t_span_scaled = np.array(t_span) * 3.154e16  # convert Gyr to seconds
        
        # Initial conditions: [a(0), da/dt(0)]
        # a(0) = a_initial
        # da/dt(0) = H0 * a_initial (at very early times)
        y0 = [a_initial, self.H0 * a_initial]
        
        # Solve the differential equation
        t_eval = np.linspace(t_span_scaled[0], t_span_scaled[1], t_points)
        sol = solve_ivp(
            self.friedmann_eq, 
            t_span_scaled, 
            y0, 
            method='RK45',
            t_eval=t_eval
        )
          # Convert time back to billions of years
        t = np.array(sol.t) / 3.154e16
        a = np.array(sol.y[0])
        da_dt = np.array(sol.y[1])
        
        return t, a, da_dt
    
    def calculate_densities(self, a):
        """
        Calculate energy densities for different components.
        
        Parameters:
        -----------
        a : array-like
            Scale factor
            
        Returns:
        --------
        dict
            Dictionary containing density arrays for matter, radiation,
            dark energy, and total density
        """
        rho_m = self.rho_crit * self.omega_m / a**3
        rho_r = self.rho_crit * self.omega_r / a**4
        rho_lambda = self.rho_crit * self.omega_lambda
        rho_total = rho_m + rho_r + rho_lambda
        
        return {
            'matter': rho_m,
            'radiation': rho_r,
            'dark_energy': rho_lambda,
            'total': rho_total
        }
    
    def calculate_age(self):
        """
        Calculate the current age of the universe based on cosmological parameters.
        
        Returns:
        --------
        age : float
            Age of the universe in billions of years
        """
        # For simple cases, we can use analytical solutions
        if self.omega_m == 1 and self.omega_lambda == 0:
            # Matter-dominated universe
            age = 2 / (3 * self.H0) * 3.086e19 / 3.154e16  # Convert to Gyr
            return age
        
        if self.omega_lambda == 1 and self.omega_m == 0:
            # Dark energy dominated universe
            return float('inf')  # Eternal expansion
        
        # For general case, we need numerical integration
        _, a, _ = self.solve_evolution(t_span=(0, 20), t_points=500)
        # Find when a ≈ 1 (current time)
        idx = np.argmin(np.abs(a - 1.0))
        t_age = self.t[idx]
        
        return t_age
    
    def plot_scale_factor(self, t=None, a=None, save_path=None):
        """
        Plot the evolution of the scale factor.
        
        Parameters:
        -----------
        t : array-like, optional
            Time points (if None, will be computed)
        a : array-like, optional
            Scale factor values (if None, will be computed)
        save_path : str, optional
            Path to save the figure (if None, will display)
        """
        if t is None or a is None:
            t, a, _ = self.solve_evolution()
        
        plt.figure(figsize=(10, 6))
        plt.plot(t, a, 'b-', linewidth=2)
        plt.axhline(y=1, color='k', linestyle='--', alpha=0.5)
        plt.grid(True, alpha=0.3)
        plt.xlabel('Time (billions of years)', fontsize=12)
        plt.ylabel('Scale Factor $a(t)$', fontsize=12)
        plt.title(f'Evolution of Scale Factor - $\\Omega_m={self.omega_m}$, $\\Omega_\\Lambda={self.omega_lambda}$', 
                  fontsize=14)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        else:
            plt.show()
    
    def plot_energy_density(self, t=None, a=None, save_path=None):
        """
        Plot the evolution of energy densities.
        
        Parameters:
        -----------
        t : array-like, optional
            Time points (if None, will be computed)
        a : array-like, optional
            Scale factor values (if None, will be computed)
        save_path : str, optional
            Path to save the figure (if None, will display)
        """
        if t is None or a is None:
            t, a, _ = self.solve_evolution()
        
        densities = self.calculate_densities(a)
        
        plt.figure(figsize=(10, 6))
        plt.loglog(a, densities['matter'], 'r-', linewidth=2, label='Matter')
        plt.loglog(a, densities['radiation'], 'b-', linewidth=2, label='Radiation')
        plt.loglog(a, densities['dark_energy'], 'g-', linewidth=2, label='Dark Energy')
        
        plt.grid(True, which="both", alpha=0.3)
        plt.xlabel('Scale Factor $a(t)$', fontsize=12)
        plt.ylabel('Energy Density $\\rho$ (kg/m$^3$)', fontsize=12)
        plt.title('Evolution of Energy Densities', fontsize=14)
        plt.legend()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
        else:
            plt.show()
    
    def find_critical_points(self):
        """
        Find critical points in the evolution of the universe.
        
        Returns:
        --------
        dict
            Dictionary containing critical points like transition from
            deceleration to acceleration
        """
        # Use sympy to solve for where acceleration is zero
        a = symbols('a', positive=True, real=True)
        
        # d²a/dt² = 0 when:
        # -4πG/3 * (ρ + 3p/c²) * a = 0
        # For standard ΛCDM: 
        # Ωm/a³ = 2ΩΛ
        
        if self.omega_lambda > 0:
            equation = self.omega_m / (a**3) - 2 * self.omega_lambda
            solutions = solve(equation, a)
            
            # Filter out non-real or negative solutions
            real_solutions = [float(sol) for sol in solutions if sol.is_real and sol > 0]
            
            if real_solutions:
                a_transition = min(real_solutions)
                # Compute corresponding time
                t, a_vals, _ = self.solve_evolution(t_span=(0, 20), t_points=1000)
                idx = np.argmin(np.abs(a_vals - a_transition))
                t_transition = t[idx]
                
                return {
                    'a_decel_to_accel': a_transition,
                    't_decel_to_accel': t_transition
                }
        
        # If no transition or no dark energy
        return {'a_decel_to_accel': None, 't_decel_to_accel': None}
