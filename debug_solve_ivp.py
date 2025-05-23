"""
Debug script to understand how the solve_ivp function works with our problem
"""
import numpy as np
import scipy
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

print(f"NumPy version: {np.__version__}")
print(f"SciPy version: {scipy.__version__}")
print("Starting debug script...")

def friedmann_eq_simple(t, y):
    """Simplified Friedmann equation for debugging"""
    a, da_dt = y
    # Constants for a standard ΛCDM model
    H0 = 70.0
    omega_m = 0.3
    omega_lambda = 0.7
    
    # Compute H(t)² = H0² * (Ωm/a³ + ΩΛ)
    H_squared = (H0**2) * (omega_m / a**3 + omega_lambda)
    
    # Second derivative (acceleration)
    accel = -H0**2 * (0.5 * omega_m / a**2 - omega_lambda * a)
    
    return [da_dt, accel]

def main():
    """Test the solve_ivp function"""
    # Initial conditions
    a_initial = 0.01
    H0 = 70.0
    y0 = [a_initial, H0 * a_initial]
    
    # Time span in billions of years, converted to seconds
    t_span = np.array([0, 20]) * 3.154e16
    t_points = 100
    t_eval = np.linspace(t_span[0], t_span[1], t_points)
    
    print(f"Time span: {t_span}")
    print(f"Initial conditions: {y0}")
    print(f"Number of evaluation points: {t_points}")
    
    # Solve the equation
    print("\nCalling solve_ivp...")
    sol = solve_ivp(
        friedmann_eq_simple,
        t_span,
        y0,
        method='RK45',
        t_eval=t_eval
    )
    
    # Check the solution
    print(f"\nSuccess: {sol.success}")
    print(f"Status message: {sol.message}")
    print(f"Number of function evaluations: {sol.nfev}")
    
    print(f"\nShape of sol.t: {np.shape(sol.t)}")
    print(f"Type of sol.t: {type(sol.t)}")
    print(f"First few time points: {sol.t[:5] / 3.154e16} Gyr")
    
    print(f"\nShape of sol.y: {np.shape(sol.y)}")
    print(f"Type of sol.y: {type(sol.y)}")
    print(f"sol.y has {len(sol.y)} rows")
    
    if len(sol.y) > 0:
        print(f"First row (scale factor) shape: {np.shape(sol.y[0])}")
        print(f"First few scale factors: {sol.y[0][:5]}")
    
    if len(sol.y) > 1:
        print(f"\nSecond row (da/dt) shape: {np.shape(sol.y[1])}")
        print(f"First few da/dt values: {sol.y[1][:5]}")
    
    # Plot the result if successful
    if sol.success:
        t_gyr = sol.t / 3.154e16  # Convert to billions of years
        a = sol.y[0]
        
        plt.figure(figsize=(10, 6))
        plt.plot(t_gyr, a, 'b-')
        plt.grid(True)
        plt.xlabel('Time (billions of years)')
        plt.ylabel('Scale Factor a(t)')
        plt.title('Scale Factor Evolution')
        plt.savefig('debug_scale_factor.png')
        print("\nDebug plot saved as debug_scale_factor.png")

if __name__ == "__main__":
    main()
