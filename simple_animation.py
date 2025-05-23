"""
Simple Animation Generator for Universe Expansion
"""
from src.improved_friedmann import ImprovedFriedmannSolver
import os
import numpy as np
import matplotlib.pyplot as plt

def main():
    print("Starting animation generator...")
    
    # Create results/animation directory
    save_dir = "results/animation"
    print(f"Creating directory: {save_dir}")
    os.makedirs(save_dir, exist_ok=True)
    
    # Create the model
    print("Initializing the Friedmann model...")
    model = ImprovedFriedmannSolver(
        omega_m=0.3,
        omega_lambda=0.7,
        omega_r=8.4e-5
    )
    
    # Time points
    num_frames = 10
    t_values = np.linspace(0.1, 20.0, num_frames)
    
    # Calculate scale factors
    a_values = model.solve_scale_factor(t_values)
    
    # Generate frames
    print(f"Generating {num_frames} animation frames...")
    
    # Set up galaxy grid
    n = 20
    x = np.linspace(-1, 1, n)
    y = np.linspace(-1, 1, n)
    X, Y = np.meshgrid(x, y)
    
    for i, (t, a) in enumerate(zip(t_values, a_values)):
        # Create figure
        fig, ax = plt.subplots(figsize=(10, 10))
        
        # Scale coordinates by scale factor
        X_scaled = X * a
        Y_scaled = Y * a
        
        # Plot galaxies
        ax.scatter(X_scaled, Y_scaled, c='yellow', s=10, edgecolor='orange')
        
        # Set limits and labels
        max_lim = max(1.5, a * 1.2)
        ax.set_xlim(-max_lim, max_lim)
        ax.set_ylim(-max_lim, max_lim)
        
        # Add title 
        ax.set_title(f'Universe at t = {t:.2f} Gyr, Scale Factor = {a:.3f}', fontsize=16)
        
        # Save frame
        filename = f"universe_frame_{i:03d}.png"
        filepath = os.path.join(save_dir, filename)
        plt.savefig(filepath, dpi=150)
        plt.close(fig)
        
        print(f"  Frame {i+1}/{num_frames} saved: {filename}")
    
    print(f"Animation frames saved to: {save_dir}")

if __name__ == "__main__":
    main()
