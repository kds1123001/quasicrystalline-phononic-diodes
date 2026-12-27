# Quasicrystalline Phononic Diodes

![C11](https://img.shields.io/badge/language-C11-blue.svg)
![Dependencies](https://img.shields.io/badge/dependencies-none%20(-lm%20only)-brightgreen.svg)
![Build](https://img.shields.io/badge/build-gcc%20%7C%20Makefile-orange.svg)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
![GitHub stars](https://img.shields.io/github/stars/kds1123001/quasicrystalline-phononic-diodes?style=social)

A standalone, zero-dependency ANSI C11 simulation engine investigating **passive elastic wave non-reciprocity** in 2D **Ammann–Beenker (8-fold) quasicrystals** coupled with odd-elastic micropolar hinges and localized phason-flip defects. Real-space topological invariants are evaluated via the **Spectral Localizer** $L_\kappa(x_0, y_0, \omega)$.

---

## Repository Structure

```text
quasicrystalline-phononic-diodes/
├── paper.pdf      # Research paper LaTeX source and documentation
├── include/       # C11 header files (tiling, dynamics, localizer)
├── src/           # C11 source files (tiling.c, dynamics.c, localizer.c, main.c)
├── LICENSE        # MIT License
├── Makefile       # Build configuration
└── README.md      #tiki tiki tun magic piggy comes something in the darkkk magic piggy comes
├── plot_results.py # Python script to run the solver and plot results with matplotlib
```

---

## How to Build & Run

### Prerequisites
- A C11-compatible compiler (`gcc` / MinGW on Windows)
- Standard math library (`-lm`)
- python for the matplotlib file do 'pip install matplotlib' for the plotting graph thing<img 

### Option 1: Compile with `gcc` (Windows / CMD)
```bat
mkdir build 2>nul
gcc -std=c11 -O2 -Wall -Wextra -Iinclude src\tiling.c src\dynamics.c src\localizer.c src\main.c -o build\qpd_solver.exe -lm
build\qpd_solver.exe
```

### Option 2: Compile with `gcc` (Linux / macOS)
```bash
mkdir -p build
gcc -std=c11 -O2 -Wall -Wextra -Iinclude src/tiling.c src/dynamics.c src/localizer.c src/main.c -o build/qpd_solver -lm
./build/qpd_solver
```

### Option 3: Using `Makefile`
```bash
make
./build/qpd_solver
```

---

## Sample Output

```text
Ammann-Beenker Patch: 111 nodes, 212 edges
Port A node: 0 (-4.121, 1.707) | Port B node: 110 (4.121, -1.707)

--- Baseline Non-Reciprocal Frequency Sweep ---
omega=0.80 | T_AB=7.337506e+002 | T_BA=7.337506e+002 | Ratio=1.0000
omega=1.20 | T_AB=2.293253e+003 | T_BA=2.293253e+003 | Ratio=1.0000
omega=1.60 | T_AB=8.481205e+003 | T_BA=8.481205e+003 | Ratio=1.0000
omega=2.00 | T_AB=1.356648e+004 | T_BA=1.356648e+004 | Ratio=1.0000

--- Post-Phason Flip (Node 55) Frequency Sweep ---
omega=0.80 | T_AB=5.773827e+003 | T_BA=8.153060e+003 | Ratio=0.7082
omega=1.20 | T_AB=2.009899e+004 | T_BA=2.868254e+004 | Ratio=0.7007
omega=1.60 | T_AB=7.237320e+004 | T_BA=1.009986e+005 | Ratio=0.7166
omega=2.00 | T_AB=2.245603e+005 | T_BA=2.926499e+005 | Ratio=0.7673

--- Spectral Localizer Signature Map (omega=1.40) ---
Bulk Center (0.00, 0.00) | Sig=0 | Localizer Gap=0.399125
Edge Port A (-4.12, 1.71) | Sig=0 | Localizer Gap=0.724546
```
<img width="959" height="520" alt="Screenshot 2026-12-27 184054" src="https://github.com/user-attachments/assets/003bb378-a5c5-4b9d-8f8c-e88a0faab2ce" />

---

## Understanding the Math

This project models vibrations moving through a flat, non-repeating web of springs and rotating joints. Here is what the math in `src/` actually computes:

### 1. Building the Pattern (Cut-and-Project)
We start with a regular 4D grid of whole numbers $\mathbf{n} = (n_0, n_1, n_2, n_3)$ and project each point onto two flat 2D planes:
- **Physical space $(x_\parallel, y_\parallel)$:** where the node sits in our simulated material.
- **Internal space $(x_\perp, y_\perp)$:** used only as a filter. If the internal point lands inside an octagon of radius $r$, we keep the node; otherwise we drop it.

Any two kept nodes at distance $\approx 1$ are connected by a spring hinge.

### 2. How the Nodes Move (Equations of Motion)
Each node can shift left-right ($u_x$), up-down ($u_y$), and twist ($\theta$). Newton's second law for all nodes at once is:

$$M\ddot{\mathbf{x}} + C\dot{\mathbf{x}} + (K_{\text{even}} + K_{\text{odd}})\mathbf{x} = \mathbf{f}(t)$$

- $M$ is mass and rotational inertia.
- $C$ is damping (friction that slowly absorbs energy).
- $K_{\text{even}}$ is normal spring stiffness (pushing node $i$ pushes node $j$ back equally).
- $K_{\text{odd}}$ is one-way / asymmetric spring coupling ($K_{ij} \neq K_{ji}$), which lets the web break symmetry between forward and backward vibrations.
- $\mathbf{f}(t)$ is a smooth shaking pulse applied to either Port A or Port B.

The solver steps this equation forward in time using the classic fourth-order Runge–Kutta (RK4) method and compares the total energy arriving at the opposite port ($T_{A \to B}$ vs. $T_{B \to A}$).

### 3. Checking Robustness in Real Space (Spectral Localizer)
Because this pattern never repeats, standard wave-space shortcuts don't work. Instead, we build a matrix centered on any spot $(x_0, y_0)$ and frequency $\omega$:

$$L_\kappa(x_0, y_0, \omega) = \begin{pmatrix} H(\omega) & \kappa(X - x_0 + i(Y - y_0)) \\ \kappa(X - x_0 - i(Y - y_0)) & -H(\omega) \end{pmatrix}$$

- **Signature (`Sig`):** positive eigenvalue count minus negative eigenvalue count ($n_+ - n_-$). It changes when the wave behavior changes type.
- **Localizer Gap:** the smallest absolute eigenvalue $\min|\lambda(L_\kappa)|$. A larger gap means the local state is further from flipping or breaking under small bumps.

---

## Honesty & Scope

To be completely clear about what this project is and is not:

- **Simulation only:** This is a math and computer model written in C11. Nothing here has been 3D-printed, built in a lab, or tested with real speakers and sensors yet.
- **Small patch size:** The current code uses dense matrices, so it works comfortably on small patches (like the 111-node example above). It is not yet built to simulate tens of thousands of nodes quickly.
- **Simplified defect:** A real phason flip rearranges physical connections between tiles. In this solver, the defect at Node 55 is approximated by tweaking the local spring lengths and odd coupling around that node.
- **Not a perpetual motion machine:** Even though the asymmetric spring terms don't conserve energy in the usual way, they are just a simplified model of how specially engineered chiral hinges behave inside a material.
- **Numbers are dimensionless:** Units for mass, stiffness, frequency, and energy in the output are scaled model numbers, not real-world grams, meters, or hertz.
- **Paper plots vs. raw output:** The baseline run gives a perfect `1.0000` ratio because the uncut patch is symmetric. Turning on the central defect breaks that balance and produces a real difference (`~0.70–0.77` in the current run).

---

## Author & License
- **Author:** [kds1123001](https://github.com/kds1123001) (`kds112301@gmail.com`)
- **License:** Distributed under the [MIT License](LICENSE).
