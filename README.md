# 1D-Advection-Diffusion-Equation-using-Finite-Volume-Method
# 1D Advection–Diffusion Equation using Finite Volume Method (FVM)

This repository presents a MATLAB implementation of the **1-D steady advection–diffusion equation** solved using the **Finite Volume Method (FVM)**.

Two convection discretization schemes are implemented and compared:
- **Central Differencing Scheme (Second-order accurate)**
- **Upwind Scheme (First-order accurate, stable)**


##  Numerical Method

- Finite Volume Method (cell-centered grid)
- User-defined **cell Peclet number**
- Diffusion treated using second-order central differencing
- Convection treated using:
  - Central Differencing
  - Upwind Scheme
- Exact analytical solution used for validation

---

## Features

- User-defined grid size and Peclet number
- Comparison of numerical schemes with exact solution
- Clear visualization of numerical diffusion and oscillations
- Clean, modular MATLAB implementation

---

##  Results

- Central Differencing performs well for low Peclet numbers
- Becomes unstable for convection-dominated cases
- Upwind scheme remains stable but introduces numerical diffusion

---

##  Tools & Concepts

- MATLAB
- Finite Volume Method (FVM)
- Computational Fluid Dynamics (CFD)
- Numerical Heat Transfer
- Advection–Diffusion Equation

---

##  How to Run

1. Open MATLAB
2. Run the script
3. Enter number of nodes and Peclet number when prompted

---

##  Author

**Maninder Raju Singh Ghatode**  
(Feel free to connect on LinkedIn)
