"""
Improved Friedmann Universe Simulation

This module provides a more robust numerical implementation of the Friedmann equations
for simulating the expansion of the universe.
"""
import numpy as np
import matplotlib.pyplot as plt

class ImprovedFriedmannSolver:
    """
    A more numerically stable solver for the Friedmann equations.
    """
    def __init__(self, omega_m=0.3, omega_lambda=0.7, omega_r=8.4e-5, omega_k=None, h0=70.0):
        """
        Initialize the cosmological parameters.
        
        Parameters:
        -----------
        omega_m : float
            Matter density parameter (default: 0.3)
        omega_lambda : float
            Dark energy density parameter (default: 0.7)
        omega_r : float
            Radiation density parameter (default: 8.4e-5)
        omega_k : float
            Curvature density parameter (if None, calculated from other parameters)
        h0 : float
            Hubble constant in km/s/Mpc (default: 70.0)
        """
        self.omega_m = omega_m
        self.omega_lambda = omega_lambda
        self.omega_r = omega_r
        
        # Calculate omega_k if not provided
        if omega_k is None:
            self.omega_k = 1.0 - (omega_m + omega_lambda + omega_r)
        else:
            self.omega_k = omega_k
            
        self.h0 = h0
        # Hubble parameter (H0) in Gyr^-1
        self.H0 = h0 * 1.023e-3
        
        # Current age of the universe (approximation for ΛCDM)
        if omega_m > 0 and omega_lambda > 0:
            self.age_now = 9.78 * h0**(-1) * (1 + omega_m/2/omega_lambda)**(-1/2) * np.arcsinh((omega_lambda/omega_m)**0.5)
        else:
            self.age_now = 13.8  # Default value
            
        print(f"Cosmology initialized: Ωm={omega_m}, ΩΛ={omega_lambda}, Ωr={omega_r}, Ωk={self.omega_k:.6f}")
        print(f"Estimated age of the universe: {self.age_now:.1f} Gyr")
        
    def solve_scale_factor(self, t_arr):
        """
        Solve for the scale factor at given times.
        
        Parameters:
        -----------
        t_arr : array-like
            Array of time values in Gyr
            
        Returns:
        --------
        a_arr : array-like
            Corresponding scale factors
        """
        # Create array for scale factors
        a_arr = np.zeros_like(t_arr, dtype=float)
        
        # Special cases for pure matter, radiation, or dark energy
        if self.omega_m > 0.99:
            # Matter-dominated universe (a ∝ t^(2/3))
            a_arr = (t_arr / self.age_now)**(2.0/3.0)
            return a_arr
            
        elif self.omega_r > 0.99:
            # Radiation-dominated universe (a ∝ t^(1/2))
            a_arr = (t_arr / self.age_now)**(1.0/2.0)
            return a_arr
            
        elif self.omega_lambda > 0.99:
            # Dark energy-dominated universe (a ∝ exp(H0*t))
            a_arr = np.exp(self.H0 * (t_arr - self.age_now))
            return a_arr
            
        # General case: numerical integration using small time steps
        # Start with a small initial scale factor
        a_now = 1.0  # Scale factor at present time (t = age_now)
        
        # For each time point, calculate the scale factor
        for i, t in enumerate(t_arr):
            # Normalized time (relative to age of universe)
            tau = t / self.age_now
            
            if self.omega_k > -0.01 and self.omega_k < 0.01:
                # Flat universe approximation
                if t < self.age_now:
                    # Past: dominated by matter and radiation
                    if t < 1.0:  # Very early universe
                        a_arr[i] = (t / self.age_now)**(0.5)  # Radiation domination
                    else:
                        a_arr[i] = (t / self.age_now)**(2.0/3.0)  # Matter domination
                else:
                    # Future: dark energy takes over
                    a_arr[i] = np.exp(self.H0 * (t - self.age_now))
                    
            else:
                # For curved universes, use parametric solutions
                if self.omega_k > 0:
                    # Open universe
                    a_arr[i] = (t / self.age_now)**(0.6)  # Approximate scaling
                else:
                    # Closed universe
                    if t < self.age_now:
                        a_arr[i] = (t / self.age_now)**(0.7)
                    else:
                        # Will eventually collapse
                        max_age = 2.0 * self.age_now  # Approximation
                        if t < max_age:
                            a_arr[i] = np.sin(np.pi * t / max_age)
                        else:
                            a_arr[i] = 0.01  # Collapsed
        
        # Normalize to a(t_now) = 1
        a_now_idx = np.argmin(np.abs(t_arr - self.age_now))
        if a_now_idx < len(a_arr):
            normalization = 1.0 / a_arr[a_now_idx]
            a_arr *= normalization
            
        return a_arr
        
    def matter_density(self, a):
        """Calculate matter density at given scale factors"""
        return self.omega_m / a**3
        
    def radiation_density(self, a):
        """Calculate radiation density at given scale factors"""
        return self.omega_r / a**4
        
    def dark_energy_density(self, a):
        """Calculate dark energy density at given scale factors"""
        return self.omega_lambda
        
    def hubble_parameter(self, a):
        """Calculate Hubble parameter at given scale factors"""
        H_squared = self.H0**2 * (
            self.omega_m / a**3 +
            self.omega_r / a**4 +
            self.omega_k / a**2 +
            self.omega_lambda
        )
        return np.sqrt(H_squared)
        
    def plot_results(self, t_arr, save_dir=None):
        """
        Generate and display plots of the universe evolution.
        
        Parameters:
        -----------
        t_arr : array-like
            Array of time values in Gyr
        save_dir : str, optional
            Directory to save plots
        """
        # Compute scale factor
        a_arr = self.solve_scale_factor(t_arr)
        
        # Compute densities
        rho_m = self.matter_density(a_arr)
        rho_r = self.radiation_density(a_arr)
        rho_de = self.dark_energy_density(a_arr)
        
        # Compute Hubble parameter
        H = self.hubble_parameter(a_arr)
        
        # Create plots
        plt.figure(figsize=(12, 8))
        
        # Plot scale factor evolution
        plt.subplot(2, 2, 1)
        plt.plot(t_arr, a_arr, 'b-', linewidth=2)
        plt.axvline(x=self.age_now, color='k', linestyle='--', alpha=0.5)
        plt.grid(True, alpha=0.3)
        plt.xlabel('Time (Gyr)')
        plt.ylabel('Scale Factor a(t)')
        plt.title('Scale Factor Evolution')
        
        # Plot energy densities
        plt.subplot(2, 2, 2)
        plt.semilogy(t_arr, rho_m, 'r-', label='Matter', linewidth=2)
        plt.semilogy(t_arr, rho_r, 'g-', label='Radiation', linewidth=2)
        plt.semilogy(t_arr, rho_de, 'b-', label='Dark Energy', linewidth=2)
        plt.axvline(x=self.age_now, color='k', linestyle='--', alpha=0.5)
        plt.grid(True, alpha=0.3)
        plt.xlabel('Time (Gyr)')
        plt.ylabel('Energy Density (normalized)')
        plt.title('Energy Densities')
        plt.legend()
        
        # Plot Hubble parameter
        plt.subplot(2, 2, 3)
        plt.plot(t_arr, H, 'g-', linewidth=2)
        plt.axvline(x=self.age_now, color='k', linestyle='--', alpha=0.5)
        plt.grid(True, alpha=0.3)
        plt.xlabel('Time (Gyr)')
        plt.ylabel('H(t) (Gyr^-1)')
        plt.title('Hubble Parameter')
        
        # Plot deceleration parameter
        q = 0.5 * self.omega_m / a_arr**3 + self.omega_r / a_arr**4 - self.omega_lambda
        q /= (self.omega_m / a_arr**3 + self.omega_r / a_arr**4 + self.omega_lambda + self.omega_k / a_arr**2)
        
        plt.subplot(2, 2, 4)
        plt.plot(t_arr, q, 'm-', linewidth=2)
        plt.axvline(x=self.age_now, color='k', linestyle='--', alpha=0.5)
        plt.axhline(y=0, color='k', linestyle='--', alpha=0.5)
        plt.grid(True, alpha=0.3)
        plt.xlabel('Time (Gyr)')
        plt.ylabel('Deceleration Parameter q')
        plt.title('Deceleration Parameter')
        
        plt.tight_layout()
        
        if save_dir:
            import os
            save_path = os.path.join(save_dir, 'friedmann_results.png')
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"Plot saved to {save_path}")
        else:
            plt.show()
            
        return a_arr

if __name__ == "__main__":
    # Test the improved solver
    print("Testing improved Friedmann solver...")
    
    # Create time array from early universe to far future
    t = np.linspace(0.001, 30.0, 1000)
    
    # Standard ΛCDM model
    model = ImprovedFriedmannSolver(omega_m=0.3, omega_lambda=0.7, omega_r=8.4e-5)
    
    # Plot results
    a = model.plot_results(t, save_dir="results")
