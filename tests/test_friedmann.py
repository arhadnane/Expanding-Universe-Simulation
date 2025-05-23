"""
Tests for the Friedmann Universe simulation.
"""

import os
import sys
import numpy as np
import unittest

# Add the src directory to the Python path
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.friedmann_universe import FriedmannUniverse
from src.analytical_solutions import AnalyticalFriedmann
from src.observables import CosmologicalObservables


class TestFriedmannUniverse(unittest.TestCase):
    """Test cases for the FriedmannUniverse class."""
    
    def setUp(self):
        """Set up test fixtures."""
        # Create a standard ΛCDM universe
        self.std_universe = FriedmannUniverse(
            omega_m=0.3, 
            omega_lambda=0.7, 
            omega_r=8.4e-5,
            omega_k=0.0,
            H0=70.0
        )
        
        # Create a matter-dominated universe
        self.matter_universe = FriedmannUniverse(
            omega_m=1.0, 
            omega_lambda=0.0, 
            omega_r=0.0,
            omega_k=0.0,
            H0=70.0
        )
        
        # Create a dark energy-dominated universe
        self.lambda_universe = FriedmannUniverse(
            omega_m=0.0, 
            omega_lambda=1.0, 
            omega_r=0.0,
            omega_k=0.0,
            H0=70.0
        )
    
    def test_parameter_validation(self):
        """Test that parameter validation works correctly."""
        # Parameters should sum to 1
        with self.assertRaises(ValueError):
            FriedmannUniverse(omega_m=0.5, omega_lambda=0.7)
    
    def test_scale_factor_evolution(self):
        """Test that the scale factor always starts small and increases."""
        t, a, da_dt = self.std_universe.solve_evolution()
        
        # Scale factor should start small
        self.assertLess(a[0], 0.1)
        
        # Scale factor should always be increasing for standard ΛCDM
        self.assertTrue(np.all(np.diff(a) > 0))
        
        # Derivative should match numerical difference approximation
        da_dt_numerical = np.diff(a) / np.diff(t)
        idx = len(da_dt_numerical) // 2  # Check middle of the array
        self.assertAlmostEqual(
            da_dt_numerical[idx], 
            da_dt[idx+1], 
            delta=da_dt[idx+1] * 0.1  # Allow 10% relative error
        )
    
    def test_matter_dominated_universe(self):
        """Test that a matter-dominated universe follows a^(2/3) scaling."""
        t, a, _ = self.matter_universe.solve_evolution(t_span=(0.1, 10))
        
        # In matter-dominated universe, a(t) ~ t^(2/3)
        # Calculate expected scale factors using analytical solution
        analytical = AnalyticalFriedmann()
        a_expected = analytical.flat_matter_dominated(t, self.matter_universe.H0)
        
        # Compare numerical and analytical solutions
        # Allow for some numerical error, especially at early times
        for i in range(len(t)):
            if t[i] > 1.0:  # Only compare after t > 1 Gyr to avoid early-time instabilities
                self.assertAlmostEqual(
                    a[i], 
                    a_expected[i], 
                    delta=a_expected[i] * 0.1  # Allow 10% relative error
                )
    
    def test_critical_points_standard_universe(self):
        """Test that the standard universe has a transition from deceleration to acceleration."""
        critical_points = self.std_universe.find_critical_points()
        
        # Standard ΛCDM should have a transition
        self.assertIsNotNone(critical_points['a_decel_to_accel'])
        
        # Transition should occur at a < 1 (in the past)
        self.assertLess(critical_points['a_decel_to_accel'], 1.0)
        
        # Expected transition scale factor for Ωm=0.3, ΩΛ=0.7 is around a=0.6
        self.assertAlmostEqual(
            critical_points['a_decel_to_accel'], 
            0.6, 
            delta=0.1
        )
    
    def test_critical_points_matter_universe(self):
        """Test that a matter-dominated universe has no transition to acceleration."""
        critical_points = self.matter_universe.find_critical_points()
        
        # Matter-dominated universe should not have a transition
        self.assertIsNone(critical_points['a_decel_to_accel'])
    
    def test_energy_densities(self):
        """Test that energy densities scale correctly with the scale factor."""
        # Get scale factors
        a = np.array([0.1, 0.5, 1.0, 2.0])
        
        # Calculate densities
        densities = self.std_universe.calculate_densities(a)
        
        # Matter density should scale as a^-3
        rho_m_expected = self.std_universe.rho_crit * self.std_universe.omega_m / a**3
        np.testing.assert_allclose(densities['matter'], rho_m_expected)
        
        # Radiation density should scale as a^-4
        rho_r_expected = self.std_universe.rho_crit * self.std_universe.omega_r / a**4
        np.testing.assert_allclose(densities['radiation'], rho_r_expected)
        
        # Dark energy density should be constant
        rho_lambda_expected = self.std_universe.rho_crit * self.std_universe.omega_lambda * np.ones_like(a)
        np.testing.assert_allclose(densities['dark_energy'], rho_lambda_expected)


class TestCosmologicalObservables(unittest.TestCase):
    """Test cases for the CosmologicalObservables class."""
    
    def setUp(self):
        """Set up test fixtures."""
        # Create a standard ΛCDM universe
        self.universe = FriedmannUniverse(
            omega_m=0.3, 
            omega_lambda=0.7, 
            omega_r=8.4e-5,
            omega_k=0.0,
            H0=70.0
        )
        
        # Create observables calculator
        self.observables = CosmologicalObservables(self.universe)
    
    def test_hubble_distance(self):
        """Test calculation of Hubble distance."""
        d_H = self.observables.hubble_distance()
        expected = 299792.458 / 70.0  # c/H0 in Mpc
        self.assertAlmostEqual(d_H, expected, places=5)
    
    def test_hubble_time(self):
        """Test calculation of Hubble time."""
        t_H = self.observables.hubble_time()
        # H0 = 70 km/s/Mpc corresponds to approximately 14 Gyr
        # Allow for some numerical precision issues
        self.assertAlmostEqual(t_H, 14.0, delta=0.5)
    
    def test_comoving_distance(self):
        """Test calculation of comoving distance."""
        # For small z, d_C ≈ c*z/H0
        z_small = 0.01
        d_C_small = self.observables.comoving_distance(z_small)
        expected_small = 299792.458 * z_small / 70.0  # c*z/H0 in Mpc
        self.assertAlmostEqual(d_C_small, expected_small, delta=expected_small * 0.01)  # 1% tolerance
        
        # For larger z, just check that the distance is positive and increases with z
        z_large = 1.0
        d_C_large = self.observables.comoving_distance(z_large)
        self.assertGreater(d_C_large, 0)
        self.assertGreater(d_C_large, d_C_small)
    
    def test_luminosity_distance(self):
        """Test calculation of luminosity distance."""
        # d_L = d_M * (1+z)^2 = (1+z) * d_C for flat universe and small z
        z = 0.1
        d_L = self.observables.luminosity_distance(z)
        d_C = self.observables.comoving_distance(z)
        expected = d_C * (1 + z)
        self.assertAlmostEqual(d_L, expected, delta=expected * 0.01)  # 1% tolerance
    
    def test_lookback_time(self):
        """Test calculation of lookback time."""
        # Lookback time should be positive and less than the age of the universe
        z = 1.0
        t_L = self.observables.lookback_time(z)
        age = self.observables.age()
        
        self.assertGreater(t_L, 0)
        self.assertLess(t_L, age)
        
        # For very small z, lookback time should approach 0
        z_small = 0.001
        t_L_small = self.observables.lookback_time(z_small)
        self.assertAlmostEqual(t_L_small, 0, delta=0.1)  # Within 0.1 Gyr of 0
    
    def test_age(self):
        """Test calculation of the age of the universe."""
        age = self.observables.age()
        
        # For standard ΛCDM, age should be around 13.8 Gyr
        # Allow for some numerical precision issues
        self.assertAlmostEqual(age, 13.8, delta=1.0)
        
        # Age at higher redshift should be less than present age
        z = 1.0
        age_z = self.observables.age(z)
        self.assertLess(age_z, age)


if __name__ == "__main__":
    unittest.main()
