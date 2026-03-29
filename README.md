# Black Hole Light Ray Simulation (Schwarzschild)

<img width="1366" height="768" alt="Image" src="https://github.com/user-attachments/assets/6abbbab9-21fd-43b4-8582-d63a369d970a" />

Numerical simulation of parallel light rays passing near a non-rotating Schwarzschild black hole using 4th-order Runge-Kutta (RK4) integration.

> This repository is a **Computational Physics course assignment**.
> Feel free to modify, explore, and adapt the code as needed.

This project estimates the **critical impact parameter** `b_c` numerically and compares it with the analytic value:

$$
b_c = 3\sqrt{3}M
$$

---

## Features

- Simulates null geodesic-like ray trajectories in geometrized units (`G = c = 1`)
- Classifies each ray as:
  - `capture` (falls into event horizon), or
  - `escape` (bends and escapes)
- Computes critical impact parameter with bisection method
- Produces visualization of:
  - event horizon,
  - photon sphere,
  - upper/lower parallel rays,
  - critical rays (`±b_c`)

---

## Governing Equation

The orbit equation used is:

$$
\frac{d^2u}{d\phi^2} + u = 3Mu^2, \quad u = \frac{1}{r}
$$

It is converted into a first-order system and integrated with RK4.

---

## Project Structure

- `main_blackhole_simulation.m`  
  Main script: sets parameters, finds `b_c`, and generates plot.

- `rk4_ray.m`  
  RK4 integrator for one ray trajectory and status classification.

- `classify_ray.m`  
  Wrapper function returning sign-based class for bisection.

- `bisection_critical.m`  
  Bisection solver used to estimate critical impact parameter.

---

## Requirements

- GNU Octave (recommended) or MATLAB

Tested with Octave-style plotting/toolbox usage.

---

## How to Run

1. Open terminal in this project folder.
2. Run Octave:

```bash
octave --silent main_blackhole_simulation.m
```

Or open Octave GUI and execute:

```octave
main_blackhole_simulation
```

---

## Expected Console Output

You should see a bracket check and final comparison, for example:

- numerical `b_crit`
- theoretical `b_crit = 3*sqrt(3)*M`
- relative error

---

## Notes

- Default parameters use `M = 1`.
- The script draws a dark-background plot with rays and critical marker.
- If Qt toolkit is unavailable on your system, adjust the plotting toolkit line in `main_blackhole_simulation.m`.
