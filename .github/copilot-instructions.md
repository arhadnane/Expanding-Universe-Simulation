<!-- Use this file to provide workspace-specific custom instructions to Copilot. For more details, visit https://code.visualstudio.com/docs/copilot/copilot-customization#_use-a-githubcopilotinstructionsmd-file -->

# Expanding Universe Simulation Project

This project implements numerical solutions to the Friedmann-Lemaître equations for simulating an expanding universe with different cosmological parameters.

## Project Context
- The main simulation code is in `src/friedmann_universe.py`
- We use SciPy for numerical integration of differential equations
- We use Matplotlib for visualization
- We use SymPy for symbolic calculations in special cases

## Technical Decisions
- Numerical integration is performed using SciPy's `solve_ivp` with the RK45 method
- Energy densities are normalized to the critical density
- Time units are in billions of years unless specified otherwise
- Distance units are in Mpc (megaparsecs) unless specified otherwise

## Code Style Guidelines
- Use PEP 8 style guidelines
- Use NumPy docstring style for function documentation
- Include mathematical equations in docstrings where relevant
- Prefer descriptive variable names that match cosmological conventions

## Mathematical Background
The Friedmann equations describe how the universe expands over time:

First equation:
H(t)² = (ȧ/a)² = (8πG/3)ρ - kc²/a² + Λc²/3

Second equation:
ä/a = -(4πG/3)(ρ + 3p/c²) + Λc²/3

Where:
- a(t) is the scale factor
- H(t) is the Hubble parameter
- ρ is the energy density
- p is pressure
- k is spatial curvature
- Λ is the cosmological constant
- G is the gravitational constant
- c is the speed of light

For different components:
- Matter: p = 0
- Radiation: p = ρc²/3
- Dark energy (cosmological constant): p = -ρc²
