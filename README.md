# Transmission Line Analysis: Frequency and Time Domain Methods

## A Computational Physics Study of Coupled LC Circuit Networks

---

## Overview

This project presents a comprehensive numerical investigation of a **one-dimensional transmission line** modeled as a coupled LC circuit network. The system is analyzed through two complementary computational approaches — **frequency-domain methods** employing Fourier transforms and banded matrix solvers, and **time-domain integration** via fourth-order Runge-Kutta (RK4) schemes — providing a complete characterization of wave propagation, resonance, dispersion, and dissipation phenomena.

![Transmission Line Circuit Scheme](figures/TPC2_Scheme.png)

*Figure: Schematic of the coupled LC transmission line with $N$ nodes, inductors ($L$), capacitors ($C$), series resistances ($R$), and terminal load resistance ($R_L$).*

## Project Structure

```
├── Transmission Line Analysis Frequency and Time Domain Methods.ipynb                 # Main Jupyter notebook (all analysis)
├── figures/                   # Generated figures (20 figures)
│   ├── TPC2_Scheme.png
│   ├── fig01_natural_frequencies.png
│   ├── fig02_frequency_response.png
│   ├── fig03_resonance_overlay.png
│   ├── fig04_gaussian_pulse.png
│   ├── fig04b_test_calc_vt.png
│   ├── fig05_signal_propagation.png
│   ├── fig06_pulse_width_effect.png
│   ├── fig07_dissipated_power.png
│   ├── fig08_rk4_convergence.png
│   ├── fig09_multinode_rk4.png
│   ├── fig10_fft_comparison.png      (×3 plots)
│   ├── fig11_fft_comparison.png      (×3 plots)
└── README.md                  # This file
```

---

## Theoretical Framework

### Physical System

The transmission line consists of $N$ coupled nodes, each containing an inductor $L$, a capacitor $C$, a series resistance $R$, and a load resistance $R_L$ at the terminal node. An external driving voltage $V_0 f(t)$ is applied at the first node.

### Governing Equations

**Node 1 (driven):**
$$LC \frac{d^2 V_1}{dt^2} + RC \frac{dV_1}{dt} - V_2 + 2V_1 = V_0 f(t)$$

**Interior nodes ($1 < n < N$):**
$$LC \frac{d^2 V_n}{dt^2} + RC \frac{dV_n}{dt} - V_{n+1} - V_{n-1} + 2V_n = 0$$

**Terminal node ($n=N$):**
$$LC \frac{d^2 V_N}{dt^2} + \left(RC + \frac{L}{R_L}\right) \frac{dV_N}{dt} - V_{N-1} + \left(1 + \frac{R}{R_L}\right) V_N = 0$$

### Non-Dimensionalization

Introducing characteristic scales $\tau_0 = \sqrt{LC}$ (time), $R_L$ (resistance), and $V_0$ (voltage), the system reduces to dimensionless form:

- **$\gamma = R\sqrt{C/L}$** — normalized series dissipation
- **$r = R/R_L$** — normalized load ratio
- **$v_n = V_n/V_0$** — normalized voltage

### Frequency Domain

Applying the Fourier transform converts the ODE system into an algebraic linear system $M(\omega) \cdot \mathbf{v}^\omega = \mathbf{F}^\omega$, where $M(\omega)$ is a tridiagonal banded matrix solved with $O(N)$ complexity.

### Time Domain

The second-order system is recast as a first-order ODE $\frac{d}{d\tau}\mathbf{y} = \mathbf{C}\mathbf{y} + \mathbf{b}(\tau)$ integrated via the classical RK4 scheme with global error $O(h^4)$.

---

## Results

### Part I — Frequency Domain Analysis

#### 1. Non-Dimensionalization

The system is non-dimensionalized with $\tau_0 = \sqrt{LC}$, yielding the dimensionless equations shown in the notebook (Cell 3).

#### 2. Matrix Construction

The banded matrix $M(\omega)$ is constructed in 3×N format for `scipy.linalg.solve_banded()`. A dense N×N version is also available for visualization.

#### 3. Natural Frequencies (Eigenvalue Problem)

In the lossless limit ($\gamma, r \to 0$), the system reduces to $M\mathbf{v} = \omega^2\mathbf{v}$, solved via the QR algorithm with Householder reflections.

![Natural Frequencies](figures/fig01_natural_frequencies.png)

**Results:** The natural frequencies are bounded by $\omega_{\text{max}} = 2$ and $\omega_{\text{min}} = 0$. Increasing $N$ increases spectral density without changing the overall shape. For large $N$, all frequencies collapse onto the universal dispersion curve.

#### 4. Frequency Response

The transfer function $|h_N^\omega|$ is computed for $N=64$ over $\omega \in [-1.5, 1.5]$ with $10^5$ points.

![Frequency Response](figures/fig02_frequency_response.png)

Low dissipation produces sharp resonances at the natural frequencies. Increasing $\gamma$ broadens the resonances (Lorentzian profiles).

![Resonance Overlay](figures/fig03_resonance_overlay.png)

The vertical lines at all natural frequencies of the lossless system confirm resonance alignment. For cases with non-negligible $r$, a slight shift in resonance positions occurs due to the modified boundary condition.

#### 5. Gaussian Pulse and Time-Domain Reconstruction

A Gaussian pulse $f(\tau) = e^{-(\tau-\tau_0)^2/(2\Delta^2)}/\sqrt{2\pi\Delta^2}$ is used as input, with $F^\omega = e^{-\Delta^2\omega^2/2}e^{-i\tau_0\omega}$.

![Gaussian Pulse](figures/fig04_gaussian_pulse.png)

##### 5c. Signal Propagation

![Signal Propagation](figures/fig05_signal_propagation.png)

Four parameter regimes show $f(\tau)$, $v_{16}(\tau)$, $v_{32}(\tau)$, $v_{64}(\tau)$. In the first plot (low dissipation), non-zero voltage appears before the pulse peak — an apparent **causality violation** arising from DFT periodic extension ($T \approx 2000$), not genuine physics.

##### 5d. Pulse Width Effect

![Pulse Width Effect](figures/fig06_pulse_width_effect.png)

- **$\Delta = 1$:** Broad spectrum → strong dispersion, oscillatory distortion
- **$\Delta = 10$:** Moderate dispersion
- **$\Delta = 40$:** Narrow spectrum → minimal distortion, pulse shape preserved

#### 6. Dissipated Power

![Dissipated Power](figures/fig07_dissipated_power.png)

Power $P(\tau) = v_{64}^2(\tau)$ shows a sharp peak followed by oscillatory decay. Total energy: $E = \frac{V_0^2}{R_L}\tau_0 \int v_{64}^2(\tau)\,d\tau$.

---

### Part II — Time Domain Analysis

#### 2.1 First-Order System Formulation

The system is recast with $\mathbf{y} = [\mu_1, v_1, \ldots, \mu_N, v_N]$ where $\mu_n = dv_n/d\tau$.

#### 2.2 RK4 Integration

![RK4 Convergence](figures/fig08_rk4_convergence.png)

Convergence verified at $N_T \geq 12000$ steps. The difference between 12000 and 24000 points is negligible.

![Multi-Node RK4](figures/fig09_multinode_rk4.png)

Signal propagation delay, amplitude attenuation, and dispersive broadening are visible across nodes $n=1,8,16,32,64$.

#### 2.2c. FFT Cross-Validation ($\gamma=0.01, r=0.1$)

![FFT Comparison Low Dissipation](figures/fig10_fft_comparison.png)

Excellent agreement between frequency-domain and FFT(RK4) methods. The time-domain curves also overlap perfectly.

#### 2.2d. FFT Cross-Validation ($\gamma=0.003, r=0.5$)

![FFT Comparison High Load](figures/fig11_fft_comparison.png)

Larger discrepancies appear in the frequency domain. With $r \gg \gamma$, the system becomes stiff, requiring $N_T = N_W \times 40$ points for adequate RK4 resolution. The frequency-domain method exhibits periodic extension artifacts absent in the causal time-domain integration.

---

## Conclusions

1. **Natural frequencies** bounded by $[0, 2]$, collapsing onto universal curve as $N \to \infty$
2. **Resonances** align with natural frequencies for low dissipation; load ratio shifts boundary conditions
3. **Dispersion** causes frequency-dependent propagation, broadening pulses during transmission
4. **RK4** converged at $N_T \geq 12000$ steps
5. **FFT cross-validation** confirms frequency/time-domain equivalence for matched grids
6. **High load ratio** ($r \gg \gamma$) introduces numerical stiffness challenging explicit RK4

---

