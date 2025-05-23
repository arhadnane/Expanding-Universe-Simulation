"""
Universe Expansion Animation Generator

This script generates static frames for an animation of the expanding universe
based on the Friedmann-Lemaître model.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from src.friedmann_universe import FriedmannUniverse

def create_universe_animation_frames(num_frames=10):
    """
    Create a series of frames showing the expanding universe
    based on the standard ΛCDM model
    
    Parameters:
    -----------
    num_frames : int
        Number of frames to generate (default: 10)
    """# Create results directory if it doesn't exist
    script_dir = os.path.dirname(__file__)
    print(f"Script directory: {script_dir}")
    results_dir = os.path.join(script_dir, 'results', 'animation_frames')
    print(f"Creating animation frames directory: {results_dir}")
    os.makedirs(results_dir, exist_ok=True)
    
    # Create standard ΛCDM model
    universe = FriedmannUniverse(omega_m=0.3, omega_lambda=0.7, omega_r=8.4e-5)
    
    # Solve for the scale factor from early universe to future
    t, a, _ = universe.solve_evolution(t_span=(0.001, 30), t_points=num_frames)
    
    # Create a grid of points representing galaxies
    n = 20
    x = np.linspace(-1, 1, n)
    y = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(x, y)
    
    print(f"Generating {num_frames} animation frames...")
    
    # Generate a frame for each time point
    for i in range(len(t)):
        # Create figure for this frame
        fig, ax = plt.subplots(figsize=(10, 10))
        
        # Scale the coordinates by the scale factor
        scale = a[i]
        X_scaled = X * scale
        Y_scaled = Y * scale
        
        # Plot the galaxies
        ax.scatter(X_scaled, Y_scaled, c='yellow', s=10, edgecolors='orange')
        
        # Set limits and labels
        max_scale = max(1.5, scale * 1.2)
        ax.set_xlim(-max_scale, max_scale)
        ax.set_ylim(-max_scale, max_scale)
        
        # Add title with time and scale information
        ax.set_title(f'Universe Expansion\nTime: {t[i]:.2f} billion years, Scale factor: {scale:.3f}', fontsize=16)
        
        # Add labels
        ax.set_xlabel('Distance (arbitrary units)', fontsize=14)
        ax.set_ylabel('Distance (arbitrary units)', fontsize=14)
        
        # Draw a circle representing the observable universe at present day
        circle = plt.Circle((0, 0), 1, fill=False, color='blue', linestyle='--', linewidth=2)
        ax.add_patch(circle)
        
        # Add a grid for reference
        ax.grid(True, linestyle='--', alpha=0.3)
        
        # Save the figure
        filename = f'universe_expansion_{i:03d}.png'
        filepath = os.path.join(results_dir, filename)
        fig.savefig(filepath, dpi=150, bbox_inches='tight')
        plt.close(fig)
        
        print(f"  Frame {i+1}/{num_frames} saved: {filename}")
    
    print(f"Animation frames saved to: {results_dir}")
    print("You can use these frames to create an animated GIF or video.")

if __name__ == "__main__":
    create_universe_animation_frames(20)
