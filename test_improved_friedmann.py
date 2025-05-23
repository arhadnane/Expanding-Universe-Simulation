"""
Test script to verify the ImprovedFriedmannSolver functionality
"""
from src.improved_friedmann import ImprovedFriedmannSolver
import matplotlib.pyplot as plt
import numpy as np

def test_improved_friedmann():
    # Create the model with different parameters
    models = [
        {"name": "Standard ΛCDM", "params": {"omega_m": 0.3, "omega_lambda": 0.7, "omega_r": 8.4e-5}},
        {"name": "Einstein-de Sitter", "params": {"omega_m": 1.0, "omega_lambda": 0.0, "omega_r": 8.4e-5}},
        {"name": "Dark Energy Dominated", "params": {"omega_m": 0.1, "omega_lambda": 0.9, "omega_r": 8.4e-5}},
    ]
    
    # Create time array
    t = np.linspace(0.1, 20.0, 200)
    
    # Plot results
    plt.figure(figsize=(12, 8))
    
    for model_info in models:
        name = model_info["name"]
        params = model_info["params"]
        
        # Initialize model
        model = ImprovedFriedmannSolver(**params)
        
        # Calculate scale factor
        a = model.solve_scale_factor(t)
        
        # Plot
        plt.plot(t, a, linewidth=2, label=name)
    
    # Add labels and legend
    plt.xlabel("Time (Gyr)", fontsize=14)
    plt.ylabel("Scale Factor a(t)", fontsize=14)
    plt.title("Scale Factor Evolution for Different Cosmological Models", fontsize=16)
    plt.grid(True)
    plt.legend(fontsize=12)
    
    # Save figure
    plt.savefig("results/model_comparison.png", dpi=300, bbox_inches="tight")
    plt.close()
    
    print("Test completed successfully!")
    print("Results saved to results/model_comparison.png")

if __name__ == "__main__":
    print("Starting improved Friedmann solver test...")
    try:
        test_improved_friedmann()
        print("Test completed successfully!")
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
