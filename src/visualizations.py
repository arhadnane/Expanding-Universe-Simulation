"""
Advanced Visualizations for Cosmological Models

This module provides more sophisticated visualizations for cosmological models
based on the Friedmann-Lemaître equations.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.gridspec as gridspec


def plot_hubble_diagram(universe, z_max=2.0, num_points=100):
    """
    Plot a Hubble diagram: distance vs. redshift.
    
    Parameters:
    -----------
    universe : FriedmannUniverse
        The universe model to use
    z_max : float
        Maximum redshift to plot
    num_points : int
        Number of points to sample
    
    Returns:
    --------
    fig : matplotlib Figure
        The created figure
    """
    # Generate redshift values
    z = np.linspace(0.001, z_max, num_points)
    
    # Calculate luminosity distance
    d_L = np.zeros_like(z)
    
    # For comparison, calculate distances in empty universe
    d_L_empty = np.zeros_like(z)
    
    # For comparison, calculate distances in matter-only universe
    d_L_matter = np.zeros_like(z)
    
    # Convert redshift to scale factor: a = 1/(1+z)
    a = 1 / (1 + z)
    
    # Integrate to get comoving distance
    # For each z, need to integrate from a to 1
    for i, a_val in enumerate(a):
        # Comoving distance integration
        a_range = np.linspace(a_val, 1.0, 100)
        
        # Integrand for current universe: 1/[H(a)/H0]
        integrand = 1.0 / np.sqrt(
            universe.omega_m / a_range**3 + 
            universe.omega_r / a_range**4 + 
            universe.omega_k / a_range**2 + 
            universe.omega_lambda
        )
        
        # Integrand for empty universe
        integrand_empty = a_range
        
        # Integrand for matter-only universe
        integrand_matter = 1.0 / np.sqrt(1.0 / a_range**3)
        
        # Trapezoidal integration
        dc = np.trapz(integrand, a_range)
        dc_empty = np.trapz(integrand_empty, a_range)
        dc_matter = np.trapz(integrand_matter, a_range)
        
        # Convert to luminosity distance: d_L = (1+z) * d_C
        d_L[i] = (1 + z[i]) * dc
        d_L_empty[i] = (1 + z[i]) * dc_empty
        d_L_matter[i] = (1 + z[i]) * dc_matter
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, 7))
    
    # Plot the Hubble diagrams
    ax.plot(z, d_L, 'b-', linewidth=2, label=f'ΛCDM (Ωm={universe.omega_m}, ΩΛ={universe.omega_lambda})')
    ax.plot(z, d_L_empty, 'k--', linewidth=1.5, label='Empty Universe')
    ax.plot(z, d_L_matter, 'r-.', linewidth=1.5, label='Matter-only Universe')
    
    # Add labels and legend
    ax.set_xlabel('Redshift (z)', fontsize=12)
    ax.set_ylabel('Relative Luminosity Distance', fontsize=12)
    ax.set_title('Hubble Diagram', fontsize=14)
    ax.grid(True, alpha=0.3)
    ax.legend()
    
    return fig


def plot_expansion_history(universe, t_max=20, num_points=500):
    """
    Create a comprehensive plot of the universe's expansion history.
    
    Parameters:
    -----------
    universe : FriedmannUniverse
        The universe model to use
    t_max : float
        Maximum time in billions of years
    num_points : int
        Number of time points to sample
    
    Returns:
    --------
    fig : matplotlib Figure
        The created figure
    """
    # Solve for the scale factor, its derivative, and second derivative
    t, a, da_dt = universe.solve_evolution(t_span=(0.001, t_max), t_points=num_points)
    
    # Calculate second derivative (acceleration)
    d2a_dt2 = np.zeros_like(a)
    for i in range(len(t)):
        d2a_dt2[i] = universe.friedmann_eq(t[i], [a[i], da_dt[i]])[1]
    
    # Calculate densities
    densities = universe.calculate_densities(a)
    
    # Calculate Hubble parameter: H(t) = (da/dt)/a
    H = da_dt / a
    
    # Calculate deceleration parameter: q = -a * (d²a/dt²) / (da/dt)²
    q = -a * d2a_dt2 / da_dt**2
    
    # Create a figure with subplots
    fig = plt.figure(figsize=(15, 12))
    gs = gridspec.GridSpec(3, 2)
    
    # Subplot 1: Scale factor
    ax1 = plt.subplot(gs[0, 0])
    ax1.plot(t, a, 'b-', linewidth=2)
    ax1.set_xlabel('Time (Gyr)')
    ax1.set_ylabel('Scale Factor a(t)')
    ax1.set_title('Scale Factor Evolution')
    ax1.grid(True, alpha=0.3)
    
    # Subplot 2: Expansion rate
    ax2 = plt.subplot(gs[0, 1])
    ax2.plot(t, da_dt, 'g-', linewidth=2)
    ax2.set_xlabel('Time (Gyr)')
    ax2.set_ylabel('da/dt')
    ax2.set_title('Expansion Rate')
    ax2.grid(True, alpha=0.3)
    
    # Subplot 3: Acceleration
    ax3 = plt.subplot(gs[1, 0])
    ax3.plot(t, d2a_dt2, 'r-', linewidth=2)
    ax3.axhline(y=0, color='k', linestyle='--', alpha=0.5)
    ax3.set_xlabel('Time (Gyr)')
    ax3.set_ylabel('d²a/dt²')
    ax3.set_title('Acceleration of Expansion')
    ax3.grid(True, alpha=0.3)
    
    # Find transition point and mark it
    if np.any(d2a_dt2 > 0):
        transition_idx = np.where(d2a_dt2 > 0)[0][0]
        t_transition = t[transition_idx]
        ax3.axvline(x=t_transition, color='m', linestyle='--', alpha=0.7)
        ax3.text(t_transition + 0.5, 0, f'Transition at {t_transition:.2f} Gyr', 
                 fontsize=9, verticalalignment='center')
    
    # Subplot 4: Energy densities
    ax4 = plt.subplot(gs[1, 1])
    ax4.loglog(t, densities['matter'], 'r-', label='Matter')
    ax4.loglog(t, densities['radiation'], 'b-', label='Radiation')
    ax4.loglog(t, densities['dark_energy'], 'g-', label='Dark Energy')
    ax4.set_xlabel('Time (Gyr)')
    ax4.set_ylabel('Energy Density')
    ax4.set_title('Energy Density Evolution')
    ax4.grid(True, alpha=0.3, which="both")
    ax4.legend()
    
    # Subplot 5: Hubble parameter
    ax5 = plt.subplot(gs[2, 0])
    ax5.plot(t, H, 'c-', linewidth=2)
    ax5.set_xlabel('Time (Gyr)')
    ax5.set_ylabel('H(t)')
    ax5.set_title('Hubble Parameter')
    ax5.grid(True, alpha=0.3)
    
    # Subplot 6: Deceleration parameter
    ax6 = plt.subplot(gs[2, 1])
    ax6.plot(t, q, 'm-', linewidth=2)
    ax6.axhline(y=0, color='k', linestyle='--', alpha=0.5)
    ax6.set_xlabel('Time (Gyr)')
    ax6.set_ylabel('Deceleration Parameter q(t)')
    ax6.set_title('Deceleration Parameter')
    ax6.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    return fig


def plot_density_evolution_3d(universe, a_min=0.01, a_max=2.0, num_points=50):
    """
    Create a 3D plot showing the evolution of densities in parameter space.
    
    Parameters:
    -----------
    universe : FriedmannUniverse
        The universe model to use
    a_min : float
        Minimum scale factor
    a_max : float
        Maximum scale factor
    num_points : int
        Number of points to sample
    
    Returns:
    --------
    fig : matplotlib Figure
        The created figure
    """
    from mpl_toolkits.mplot3d import Axes3D
    
    # Create scale factor values
    a_values = np.linspace(a_min, a_max, num_points)
    
    # Calculate normalized densities
    omega_m_values = universe.omega_m / (a_values**3)
    omega_r_values = universe.omega_r / (a_values**4)
    omega_lambda_values = universe.omega_lambda * np.ones_like(a_values)
    
    # Normalize to total density at each point
    total = omega_m_values + omega_r_values + omega_lambda_values
    omega_m_norm = omega_m_values / total
    omega_r_norm = omega_r_values / total
    omega_lambda_norm = omega_lambda_values / total
    
    # Create figure
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')
    
    # Create a colormap based on scale factor
    cmap = plt.cm.viridis
    colors = cmap(np.linspace(0, 1, num_points))
    
    # Plot 3D curve
    ax.plot(omega_m_norm, omega_r_norm, omega_lambda_norm, 
            linewidth=2, alpha=0.7)
    
    # Add scattered points with color indicating scale factor
    scatter = ax.scatter(omega_m_norm, omega_r_norm, omega_lambda_norm, 
                         c=a_values, cmap=cmap, s=30)
    
    # Add a color bar
    cbar = fig.colorbar(scatter, ax=ax, pad=0.1)
    cbar.set_label('Scale Factor a(t)')
    
    # Mark important epochs
    # Early universe (radiation dominated)
    idx_early = np.argmin(np.abs(a_values - 0.001))
    ax.scatter([omega_m_norm[idx_early]], [omega_r_norm[idx_early]], [omega_lambda_norm[idx_early]], 
               color='red', s=100, marker='*', label='Early Universe')
    
    # Matter-dark energy equality
    if universe.omega_m > 0 and universe.omega_lambda > 0:
        # Find where matter and dark energy densities are equal
        equality_idx = np.argmin(np.abs(omega_m_values - omega_lambda_values))
        ax.scatter([omega_m_norm[equality_idx]], [omega_r_norm[equality_idx]], [omega_lambda_norm[equality_idx]],
                   color='green', s=100, marker='o', label='Matter-Dark Energy Equality')
    
    # Current time (a = 1)
    idx_now = np.argmin(np.abs(a_values - 1.0))
    ax.scatter([omega_m_norm[idx_now]], [omega_r_norm[idx_now]], [omega_lambda_norm[idx_now]], 
               color='blue', s=100, marker='s', label='Present Day')
    
    # Labels and title
    ax.set_xlabel('Ω_m / Ω_total')
    ax.set_ylabel('Ω_r / Ω_total')
    ax.set_zlabel('Ω_Λ / Ω_total')
    ax.set_title('Evolution of Density Parameters')
    ax.legend()
    
    return fig


def create_phase_space_diagram(omega_m_range=(0, 2), omega_lambda_range=(-1, 2), resolution=20):
    """
    Create a phase space diagram for different cosmological parameters.
    
    Parameters:
    -----------
    omega_m_range : tuple
        (min, max) for matter density parameter
    omega_lambda_range : tuple
        (min, max) for dark energy density parameter
    resolution : int
        Grid resolution for each axis
    
    Returns:
    --------
    fig : matplotlib Figure
        The created figure
    """
    # Create parameter grid
    omega_m = np.linspace(omega_m_range[0], omega_m_range[1], resolution)
    omega_lambda = np.linspace(omega_lambda_range[0], omega_lambda_range[1], resolution)
    
    OM, OL = np.meshgrid(omega_m, omega_lambda)
    
    # Calculate total curvature: omega_k = 1 - omega_m - omega_lambda
    OK = 1 - OM - OL
    
    # Boundary line for flat universe: omega_m + omega_lambda = 1
    flat_line_x = np.linspace(0, 2, 100)
    flat_line_y = 1 - flat_line_x
    
    # Boundary between eternal expansion and recollapse
    # For ΩΛ > 0, this is approximately: omega_m / 2 > omega_lambda
    recollapse_line_x = np.linspace(0, 2, 100)
    recollapse_line_y = recollapse_line_x / 2
    
    # Boundary between accelerating and decelerating expansion
    # This is: omega_lambda > omega_m / 2
    accel_line_x = np.linspace(0, 2, 100)
    accel_line_y = accel_line_x / 2
    
    # Create figure
    fig, ax = plt.subplots(figsize=(10, 8))
    
    # Fill regions based on curvature
    levels = [-np.inf, 0, np.inf]  # Negative, zero, positive curvature
    contour = ax.contourf(OM, OL, OK, levels=levels, alpha=0.3, 
                          colors=['lightblue', 'lightyellow', 'lightgreen'])
    
    # Create custom colormap for expansion fate
    colors = [(0.8, 0.3, 0.3), (0.8, 0.8, 0.3), (0.3, 0.7, 0.3)]  # Red, yellow, green
    cmap = LinearSegmentedColormap.from_list('expansion_fate', colors, N=3)
    
    # Plot the boundaries
    ax.plot(flat_line_x, flat_line_y, 'k--', linewidth=1.5, label='Flat Universe (Ωk=0)')
    ax.plot(recollapse_line_x, recollapse_line_y, 'r--', linewidth=1.5, label='Recollapse Boundary')
    ax.plot(accel_line_x, accel_line_y, 'g--', linewidth=1.5, label='Acceleration Boundary')
    
    # Add labels for the regions
    ax.text(0.3, -0.5, 'Open\nDecelerating', ha='center')
    ax.text(0.3, 0.3, 'Flat\nDecelerating', ha='center')
    ax.text(1.5, 0.3, 'Closed\nDecelerating', ha='center')
    ax.text(0.3, 1.0, 'Open\nAccelerating', ha='center')
    ax.text(0.75, 0.75, 'Flat\nAccelerating', ha='center')
    ax.text(1.2, 1.0, 'Closed\nAccelerating', ha='center')
    ax.text(1.5, 0.6, 'Closed\nRecollapsing', ha='center')
    
    # Mark "our universe" based on current observations
    ax.plot(0.3, 0.7, 'bo', markersize=8, label='Our Universe')
    
    # Set labels and title
    ax.set_xlabel('Matter Density (Ωm)', fontsize=12)
    ax.set_ylabel('Dark Energy Density (ΩΛ)', fontsize=12)
    ax.set_title('Cosmological Phase Space Diagram', fontsize=14)
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)
    
    # Set plot limits
    ax.set_xlim(omega_m_range)
    ax.set_ylim(omega_lambda_range)
    
    return fig
