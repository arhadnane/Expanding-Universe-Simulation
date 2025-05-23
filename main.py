"""
Expanding Universe Simulation - Main Script

This script runs the Friedmann-Lemaître model simulation for different
cosmological parameters and generates visualizations.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from src.friedmann_universe import FriedmannUniverse


def main():
    """Main function to run the simulation and generate plots."""
      # Create results directory if it doesn't exist
    results_dir = os.path.join(os.path.dirname(__file__), 'results')
    os.makedirs(results_dir, exist_ok=True)
    print(f"Results will be saved to: {results_dir}")
    
    # Define different universe models to simulate
    models = [
        # Standard ΛCDM model
        {'name': 'Standard ΛCDM', 'params': {'omega_m': 0.3, 'omega_lambda': 0.7, 'omega_r': 8.4e-5}},
        
        # Matter-dominated universe (Einstein-de Sitter)
        {'name': 'Matter-dominated', 'params': {'omega_m': 1.0, 'omega_lambda': 0.0, 'omega_r': 8.4e-5}},
        
        # Dark energy dominated universe
        {'name': 'Dark Energy dominated', 'params': {'omega_m': 0.05, 'omega_lambda': 0.95, 'omega_r': 8.4e-5}},
        
        # Radiation-dominated early universe
        {'name': 'Radiation-dominated', 'params': {'omega_m': 0.1, 'omega_lambda': 0.0, 'omega_r': 0.9}},
        
        # Open universe (negative curvature)
        {'name': 'Open universe', 'params': {'omega_m': 0.3, 'omega_lambda': 0.0, 'omega_r': 8.4e-5, 'omega_k': 0.7}},
    ]
    
    # Compare scale factors for different models
    plt.figure(figsize=(12, 8))
    
    for model in models:
        universe = FriedmannUniverse(**model['params'])
        t, a, _ = universe.solve_evolution(t_span=(0, 15), t_points=500)
        plt.plot(t, a, linewidth=2, label=model['name'])
    
    plt.xlabel('Time (billions of years)', fontsize=12)
    plt.ylabel('Scale Factor a(t)', fontsize=12)
    plt.title('Comparison of Scale Factors for Different Universe Models', fontsize=14)
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.savefig(os.path.join(results_dir, 'scale_factor_comparison.png'), dpi=300, bbox_inches='tight')
    
    # Detailed analysis of the standard ΛCDM model
    std_universe = FriedmannUniverse(omega_m=0.3, omega_lambda=0.7, omega_r=8.4e-5)
    
    # Find transition from deceleration to acceleration
    critical_points = std_universe.find_critical_points()
    
    # Generate plots for the standard model
    t, a, da_dt = std_universe.solve_evolution(t_span=(0, 20), t_points=1000)
    
    # Plot scale factor
    std_universe.plot_scale_factor(t, a, save_path=os.path.join(results_dir, 'standard_scale_factor.png'))
    
    # Plot energy density evolution
    std_universe.plot_energy_density(t, a, save_path=os.path.join(results_dir, 'standard_energy_density.png'))
      # Skip animation for now to focus on running the simulation
    # create_expansion_animation(std_universe, save_path=os.path.join(results_dir, 'universe_expansion.gif'))
    
    # Print results summary
    print("\nExpanding Universe Simulation Results:")
    print("=====================================")
    print(f"Standard ΛCDM Model: Ωm = {std_universe.omega_m}, ΩΛ = {std_universe.omega_lambda}")
    
    # Calculate approximate age of the universe
    age_approx = 13.8 * (0.7/std_universe.h)  # Simplified approximation based on Hubble parameter
    print(f"Approximate Age of the Universe: {age_approx:.1f} billion years")
    
    if critical_points['a_decel_to_accel']:
        print(f"Transition from deceleration to acceleration:")
        print(f"  - Scale factor: a = {critical_points['a_decel_to_accel']:.3f}")
        print(f"  - Time: t = {critical_points['t_decel_to_accel']:.2f} billion years")
    
    print("\nGenerated plots saved to the 'results' directory")


def create_expansion_animation(universe, t_span=(0, 15), num_frames=100, save_path=None):
    """
    Create an animation of the expanding universe.
    
    Parameters:
    -----------
    universe : FriedmannUniverse
        Universe model to animate
    t_span : tuple
        Time span in billions of years
    num_frames : int
        Number of frames in the animation
    save_path : str
        Path to save the animation
    """
    # Solve for the scale factor
    t, a, _ = universe.solve_evolution(t_span=t_span, t_points=num_frames)
    
    # Create figure and axis
    fig, ax = plt.subplots(figsize=(8, 8))
    
    # Create a grid of points representing galaxies
    n = 20
    x = np.linspace(-1, 1, n)
    y = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(x, y)
    
    # Function to update the plot for each frame
    def update(frame):
        ax.clear()
        
        # Scale the coordinates by the scale factor
        scale = a[frame]
        X_scaled = X * scale
        Y_scaled = Y * scale
        
        # Plot the galaxies
        ax.scatter(X_scaled, Y_scaled, c='yellow', s=5)
        
        # Set limits and labels
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.set_title(f'Universe Expansion\nTime: {t[frame]:.2f} billion years, Scale factor: {scale:.2f}')
        ax.set_xlabel('Distance (arbitrary units)')
        ax.set_ylabel('Distance (arbitrary units)')
        
        # Draw a circle representing the observable universe
        circle = plt.Circle((0, 0), 1, fill=False, color='blue', linestyle='--')
        ax.add_patch(circle)
        
        return ax
    
    # Create the animation
    anim = FuncAnimation(fig, update, frames=num_frames, interval=100)
    
    if save_path:
        anim.save(save_path, writer='pillow', fps=10)
    else:
        plt.show()


if __name__ == "__main__":
    main()
