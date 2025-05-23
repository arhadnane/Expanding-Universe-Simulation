import os

def create_animation_script():
    """Create the animation generator script"""
    script_content = '''"""
Universe Animation Generator

This script generates frames showing the evolution of the universe
using our improved Friedmann solver.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from src.improved_friedmann import ImprovedFriedmannSolver

def create_universe_animation(num_frames=10, save_dir="results/animation"):
    """
    Create animation frames showing the expanding universe.
    
    Parameters:
    -----------
    num_frames : int
        Number of frames to generate
    save_dir : str
        Directory to save the frames
    """
    # Create directories if they don't exist
    os.makedirs(save_dir, exist_ok=True)
    
    # Create a standard ΛCDM model
    model = ImprovedFriedmannSolver(
        omega_m=0.3, 
        omega_lambda=0.7, 
        omega_r=8.4e-5
    )
    
    # Generate time points from early universe to future
    t_min = 0.1  # Gyr (early universe)
    t_max = 20.0  # Gyr (future)
    t_values = np.linspace(t_min, t_max, num_frames)
    
    # Calculate scale factors
    a_values = model.solve_scale_factor(t_values)
    
    # Set up galaxy grid
    n = 20  # number of points in each dimension
    x = np.linspace(-1, 1, n)
    y = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(x, y)
    
    print(f"Generating {num_frames} animation frames...")
    
    # Generate frames
    for i, (t, a) in enumerate(zip(t_values, a_values)):
        # Create figure
        fig, ax = plt.subplots(figsize=(10, 10))
        
        # Scale coordinates by scale factor
        X_scaled = X * a
        Y_scaled = Y * a
        
        # Plot galaxies
        ax.scatter(X_scaled, Y_scaled, c="yellow", s=10, edgecolor="orange")
        
        # Set limits and labels
        max_lim = max(1.5, a * 1.2)
        ax.set_xlim(-max_lim, max_lim)
        ax.set_ylim(-max_lim, max_lim)
        
        # Draw a circle representing the current horizon
        circle = plt.Circle((0, 0), 1, fill=False, color="blue", linestyle="--", linewidth=2)
        ax.add_patch(circle)
        
        # Add grid for reference
        ax.grid(True, linestyle="--", alpha=0.3)
        
        # Add title with time and scale information
        time_now = model.age_now
        time_label = "Past" if t < time_now else "Future"
        time_diff = abs(t - time_now)
        ax.set_title(f"Universe Expansion: {time_label}, {time_diff:.2f} Gyr {'ago' if t < time_now else 'from now'}\\n"
                     f"Time: {t:.2f} Gyr, Scale Factor: {a:.3f}", fontsize=16)
        
        # Add axis labels
        ax.set_xlabel("Distance (relative units)", fontsize=14)
        ax.set_ylabel("Distance (relative units)", fontsize=14)
        
        # Save the figure
        filename = f"universe_frame_{i:03d}.png"
        filepath = os.path.join(save_dir, filename)
        fig.savefig(filepath, dpi=150, bbox_inches="tight")
        plt.close(fig)
        
        print(f"  Frame {i+1}/{num_frames} saved: {filename}")
    
    print(f"\\nAnimation frames saved to: {save_dir}")

if __name__ == "__main__":
    print("Generating universe expansion animation frames...")
    create_universe_animation(num_frames=15)
    print("Done!")
'''
    
    # Write to file
    with open('create_animation_improved.py', 'w') as f:
        f.write(script_content)
    
    print("Animation script created successfully!")

if __name__ == "__main__":
    create_animation_script()
