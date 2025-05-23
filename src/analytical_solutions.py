"""
Analytical Solutions for the Friedmann Equations

This module provides analytical solutions to the Friedmann equations
for special cases where closed-form solutions are available.
"""

import numpy as np
import sympy as sp
from sympy import symbols, Eq, dsolve, Function, solve, simplify


class AnalyticalFriedmann:
    """
    Class for analytical solutions to the Friedmann equations for special cases.
    """
    
    @staticmethod
    def flat_matter_dominated(t, H0=70.0):
        """
        Analytical solution for a flat, matter-dominated universe (Einstein-de Sitter).
        
        In this case: a(t) ∝ t^(2/3)
        
        Parameters:
        -----------
        t : array-like
            Time in billions of years
        H0 : float
            Hubble parameter in km/s/Mpc
            
        Returns:
        --------
        a : array-like
            Scale factor as a function of time
        """
        # Convert H0 to appropriate units
        H0_Gyr = H0 * 1.023e-3  # Convert to 1/Gyr
        
        # Calculate the current age of the universe in this model
        t0 = 2 / (3 * H0_Gyr)
        
        # Calculate scale factor (normalized to a(t0) = 1)
        a = (t / t0)**(2/3)
        
        return a
    
    @staticmethod
    def flat_radiation_dominated(t, H0=70.0):
        """
        Analytical solution for a flat, radiation-dominated universe.
        
        In this case: a(t) ∝ t^(1/2)
        
        Parameters:
        -----------
        t : array-like
            Time in billions of years
        H0 : float
            Hubble parameter in km/s/Mpc
            
        Returns:
        --------
        a : array-like
            Scale factor as a function of time
        """
        # Convert H0 to appropriate units
        H0_Gyr = H0 * 1.023e-3  # Convert to 1/Gyr
        
        # Calculate the current age of the universe in this model
        t0 = 1 / (2 * H0_Gyr)
        
        # Calculate scale factor (normalized to a(t0) = 1)
        a = (t / t0)**(1/2)
        
        return a
    
    @staticmethod
    def flat_lambda_dominated(t, H0=70.0):
        """
        Analytical solution for a flat, dark energy-dominated universe.
        
        In this case: a(t) ∝ exp(H0 * t)
        
        Parameters:
        -----------
        t : array-like
            Time in billions of years
        H0 : float
            Hubble parameter in km/s/Mpc
            
        Returns:
        --------
        a : array-like
            Scale factor as a function of time
        """
        # Convert H0 to appropriate units
        H0_Gyr = H0 * 1.023e-3  # Convert to 1/Gyr
        
        # We need to normalize so that a(t0) = 1
        # For exponential growth, need to determine t0
        # In a purely Lambda-dominated universe, t0 could be arbitrary
        # We'll use t0 = 13.8 Gyr as reference
        t0 = 13.8
        
        # Calculate scale factor
        a = np.exp(H0_Gyr * (t - t0))
        
        return a
    
    @staticmethod
    def derive_standard_cosmology_equations():
        """
        Use SymPy to derive the standard cosmology equations.
        
        Returns:
        --------
        dict
            Dictionary containing symbolic expressions for various cosmological equations
        """
        # Define symbolic variables
        t, H0, a = symbols('t H_0 a', positive=True)
        omega_m, omega_lambda, omega_r, omega_k = symbols('Omega_m Omega_Lambda Omega_r Omega_k')
        
        # Define scale factor as a function of time
        a_t = Function('a')(t)
        
        # First Friedmann equation
        H_squared = (sp.Derivative(a_t, t) / a_t)**2
        friedmann1 = Eq(
            H_squared,
            H0**2 * (omega_m / a_t**3 + omega_r / a_t**4 + omega_k / a_t**2 + omega_lambda)
        )
        
        # Second Friedmann equation (acceleration equation)
        acceleration = sp.Derivative(a_t, (t, 2)) / a_t
        friedmann2 = Eq(
            acceleration,
            -H0**2 * (omega_m / (2 * a_t**3) + omega_r / a_t**4 - omega_lambda)
        )
        
        # Energy conservation equation (continuity equation)
        rho = symbols('rho')
        p = symbols('p')
        continuity = Eq(
            sp.Derivative(rho, t) + 3 * (sp.Derivative(a_t, t) / a_t) * (rho + p),
            0
        )
        
        # For matter domination (p = 0) with a(t) ∝ t^(2/3)
        matter_solution = Eq(a_t, (t / symbols('t_0'))**(2/3))
        
        # For radiation domination (p = rho/3) with a(t) ∝ t^(1/2)
        radiation_solution = Eq(a_t, (t / symbols('t_0'))**(1/2))
        
        # For dark energy domination (p = -rho) with a(t) ∝ exp(H0 * t)
        lambda_solution = Eq(a_t, sp.exp(H0 * (t - symbols('t_0'))))
        
        return {
            'friedmann1': friedmann1,
            'friedmann2': friedmann2,
            'continuity': continuity,
            'matter_solution': matter_solution,
            'radiation_solution': radiation_solution,
            'lambda_solution': lambda_solution
        }
    
    @staticmethod
    def critical_density(H0=70.0):
        """
        Calculate the critical density of the universe.
        
        Parameters:
        -----------
        H0 : float
            Hubble parameter in km/s/Mpc
            
        Returns:
        --------
        rho_crit : float
            Critical density in kg/m^3
        """
        # Constants
        G = 6.67430e-11  # Gravitational constant in m^3 kg^-1 s^-2
        
        # Convert H0 from km/s/Mpc to 1/s
        H0_SI = H0 * 1000 / (3.086e22)  # 1 Mpc = 3.086e22 m
        
        # Critical density: ρ_crit = 3H0²/(8πG)
        rho_crit = 3 * H0_SI**2 / (8 * np.pi * G)
        
        return rho_crit
