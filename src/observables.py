"""
Cosmological Observables Calculator

This module calculates various observable quantities in cosmology based on
the Friedmann-Lemaître model.
"""

import numpy as np
from scipy.integrate import quad


class CosmologicalObservables:
    """
    Class for calculating observable quantities in cosmology.
    """
    
    def __init__(self, universe):
        """
        Initialize with a FriedmannUniverse instance.
        
        Parameters:
        -----------
        universe : FriedmannUniverse
            The universe model to use for calculations
        """
        self.universe = universe
        
        # Constants
        self.c = 299792.458  # Speed of light in km/s
        self.H0 = universe.H0  # Hubble constant in km/s/Mpc
    
    def hubble_distance(self):
        """
        Calculate the Hubble distance (c/H0).
        
        Returns:
        --------
        d_H : float
            Hubble distance in Mpc
        """
        return self.c / self.H0
    
    def hubble_time(self):
        """
        Calculate the Hubble time (1/H0).
        
        Returns:
        --------
        t_H : float
            Hubble time in Gyr
        """
        # Convert H0 from km/s/Mpc to 1/Gyr
        H0_Gyr = self.H0 * 1.023e-3
        return 1 / H0_Gyr
    
    def _E(self, z):
        """
        Calculate E(z) = H(z)/H0.
        
        Parameters:
        -----------
        z : float or array-like
            Redshift
        
        Returns:
        --------
        E : float or array-like
            E(z) value(s)
        """
        a = 1 / (1 + z)
        
        return np.sqrt(
            self.universe.omega_m / a**3 +
            self.universe.omega_r / a**4 +
            self.universe.omega_k / a**2 +
            self.universe.omega_lambda
        )
    
    def comoving_distance(self, z):
        """
        Calculate the line-of-sight comoving distance.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        d_C : float
            Comoving distance in Mpc
        """
        # Function to integrate: c/(H0*E(z))
        integrand = lambda z_prime: self.c / (self.H0 * self._E(z_prime))
        
        # Integrate from 0 to z
        result, _ = quad(integrand, 0, z)
        
        return result
    
    def transverse_comoving_distance(self, z):
        """
        Calculate the transverse comoving distance.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        d_M : float
            Transverse comoving distance in Mpc
        """
        d_C = self.comoving_distance(z)
        
        # For flat universe
        if np.isclose(self.universe.omega_k, 0):
            return d_C
        
        # For open universe (Ωk > 0)
        elif self.universe.omega_k > 0:
            d_H = self.hubble_distance()
            return d_H / np.sqrt(self.universe.omega_k) * np.sinh(np.sqrt(self.universe.omega_k) * d_C / d_H)
        
        # For closed universe (Ωk < 0)
        else:
            d_H = self.hubble_distance()
            return d_H / np.sqrt(abs(self.universe.omega_k)) * np.sin(np.sqrt(abs(self.universe.omega_k)) * d_C / d_H)
    
    def angular_diameter_distance(self, z):
        """
        Calculate the angular diameter distance.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        d_A : float
            Angular diameter distance in Mpc
        """
        d_M = self.transverse_comoving_distance(z)
        return d_M / (1 + z)
    
    def luminosity_distance(self, z):
        """
        Calculate the luminosity distance.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        d_L : float
            Luminosity distance in Mpc
        """
        d_A = self.angular_diameter_distance(z)
        return d_A * (1 + z)**2
    
    def distance_modulus(self, z):
        """
        Calculate the distance modulus.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        mu : float
            Distance modulus (m - M)
        """
        d_L = self.luminosity_distance(z)
        return 5 * np.log10(d_L * 1e6 / 10)  # Convert Mpc to pc
    
    def lookback_time(self, z):
        """
        Calculate the lookback time to redshift z.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        t_L : float
            Lookback time in Gyr
        """
        # Function to integrate: 1/(H(z)*(1+z))
        integrand = lambda z_prime: 1 / ((1 + z_prime) * self._E(z_prime))
        
        # Convert H0 from km/s/Mpc to 1/Gyr
        H0_Gyr = self.H0 * 1.023e-3
        
        # Integrate from 0 to z
        result, _ = quad(integrand, 0, z)
        
        return result / H0_Gyr
    
    def age(self, z=0):
        """
        Calculate the age of the universe at redshift z.
        
        Parameters:
        -----------
        z : float, optional
            Redshift (default: 0 for present day)
        
        Returns:
        --------
        t : float
            Age in Gyr
        """
        # Function to integrate: 1/(H(z)*(1+z))
        integrand = lambda z_prime: 1 / ((1 + z_prime) * self._E(z_prime))
        
        # Convert H0 from km/s/Mpc to 1/Gyr
        H0_Gyr = self.H0 * 1.023e-3
        
        # Integrate from z to infinity (approximated as a large number)
        # In practice, integrating to z=1000 is sufficient
        result, _ = quad(integrand, z, 1000)
        
        return result / H0_Gyr
    
    def critical_density(self, z=0):
        """
        Calculate the critical density at redshift z.
        
        Parameters:
        -----------
        z : float, optional
            Redshift (default: 0 for present day)
        
        Returns:
        --------
        rho_crit : float
            Critical density in kg/m^3
        """
        # Constants
        G = 6.67430e-11  # Gravitational constant in m^3 kg^-1 s^-2
        
        # H(z) = H0 * E(z)
        H_z = self.H0 * self._E(z)
        
        # Convert H(z) from km/s/Mpc to 1/s
        H_z_SI = H_z * 1000 / (3.086e22)  # 1 Mpc = 3.086e22 m
        
        # Critical density: ρ_crit(z) = 3H(z)²/(8πG)
        rho_crit = 3 * H_z_SI**2 / (8 * np.pi * G)
        
        return rho_crit
    
    def comoving_volume(self, z):
        """
        Calculate the comoving volume out to redshift z.
        
        Parameters:
        -----------
        z : float
            Redshift
        
        Returns:
        --------
        V_C : float
            Comoving volume in Gpc^3
        """
        d_M = self.transverse_comoving_distance(z)
        d_H = self.hubble_distance()
        
        # For flat universe
        if np.isclose(self.universe.omega_k, 0):
            return (4 * np.pi / 3) * (d_M**3) / 1e9  # Convert to Gpc^3
        
        # For non-flat universe
        else:
            term1 = 4 * np.pi * d_H**3 / (2 * abs(self.universe.omega_k))
            
            if self.universe.omega_k > 0:
                # Open universe
                term2 = d_M / d_H * np.sqrt(1 + self.universe.omega_k * (d_M / d_H)**2)
                term3 = 1 / np.sqrt(abs(self.universe.omega_k)) * np.arcsinh(np.sqrt(abs(self.universe.omega_k)) * d_M / d_H)
            else:
                # Closed universe
                term2 = d_M / d_H * np.sqrt(1 + self.universe.omega_k * (d_M / d_H)**2)
                term3 = 1 / np.sqrt(abs(self.universe.omega_k)) * np.arcsin(np.sqrt(abs(self.universe.omega_k)) * d_M / d_H)
            
            return term1 * (term2 - term3) / 1e9  # Convert to Gpc^3
