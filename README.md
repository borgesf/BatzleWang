# Seismic Properties of Pore Fluids (MATLAB)

## Table of Contents
- [Seismic Properties of Pore Fluids (MATLAB)](#seismic-properties-of-pore-fluids-matlab)
  - [Contents](#contents)
    - [Functions](#functions)
    - [Demo scripts](#demo-scripts)
  - [Requirements](#requirements)
  - [Quick start](#quick-start)
  - [Input domain and validation](#input-domain-and-validation)
  - [Regression tests](#regression-tests)
  - [Correction notice](#correction-notice)
  - [Reference](#reference)
  - [Maintainer](#maintainer)

This repository contains **MATLAB** implementations of the Batzle & Wang (1992) correlations for **brine**, **dead oil**, and **hydrocarbon gas**.  
Each fluid has a function that computes **density (kg/m³)**, **acoustic velocity (m/s)**, and **bulk modulus (GPa)** and a companion **demo script** that sweeps one variable while keeping the others fixed and plots **velocity and density**.

All functions accept **arrays (1D/2D)** for the input variables (matching sizes) and include **explicit sanity checks** and `arguments` blocks for validation.

---

## Contents

### Functions
| File | Purpose | Inputs (units) | Outputs (units) | Notes |
|---|---|---|---|---|
| `Brine/brineBatzleWang.m` | Brine properties from Batzle–Wang | `T` (°C), `P` (MPa), `Salinity` (ppm) | `Rho_Brine` (kg/m³), `V_Brine` (m/s), `K_Brine` (GPa) | Equations **(27a)**, **(27b)**, **(28)**, **(29)** |
| `Oil/deadOilBatzleWang.m` | Dead oil (black oil) properties | `T` (°C), `P` (MPa), `API` (°API) | `Rho_Oil` (kg/m³), `V_Oil` (m/s), `K_Oil` (GPa) | Equations **(14)**, **(18)**, **(19)**, **(20b)** |
| `Gas/gasBatzleWang.m` | Hydrocarbon gas properties | `T` (°C), `P` (MPa), `G` (gas gravity) | `Rho_Gas` (kg/m³), `V_Gas` (m/s), `K_Gas` (GPa) | Equations **(9a–9b)**, **(10a–10c)**, **(11a–11b)** |

### Demo scripts
| Script | What it plots (dual y-axes) | Fixed inputs (defaults in script) |
|---|---|---|
| `Brine/brine_demo_script.m` | Velocity & density vs **salinity**, **temperature**, **pressure** | Holds the other two variables constant in each sweep |
| `Oil/oil_demo_script.m` | Velocity & density vs **API**, **temperature**, **pressure** | Same pattern as above |
| `Gas/gas_demo_script.m` | Velocity & density vs **gas gravity G**, **temperature**, **pressure** | Same pattern as above |

> Run each demo separately to regenerate its figures. Each demo closes existing figures.

---

## Requirements

- MATLAB **R2022b or newer** (uses input and output `arguments` blocks; output validation was introduced in R2022b).
- No toolboxes required.

---

## Quick start

### 1) Open the repository or extracted package root in MATLAB
If using GitHub:
```bash
git clone https://github.com/borgesf/BatzleWang.git
cd BatzleWang
```
Open that root directory as the current folder in MATLAB.

### 2) Add the function folders and choose a demo
```matlab
addpath('Brine','Oil','Gas')
brine_demo_script  % or oil_demo_script or gas_demo_script
```
Run one demo at a time. The directories are named `Brine`, `Oil` and `Gas`.

### 3) Call functions directly (arrays allowed)
```matlab
% Brine
T = [40 80]'; P = [20 20]'; S = [35000 60000]';
[rho_b, v_b, K_b] = brineBatzleWang(T, P, S);

% Dead oil
API = 35*ones(2,1);
[rho_o, v_o, K_o] = deadOilBatzleWang(T, P, API);

% Gas
G = 0.7*ones(2,1);
[rho_g, v_g, K_g] = gasBatzleWang(T, P, G);
```

---

## Input domain and validation

The equations are empirical correlations, not equations of state valid at arbitrary conditions. Use finite, real inputs of matching size, in physically appropriate single-phase conditions and within the applicable range of the underlying correlations. The validation blocks check some basic constraints, not full thermodynamic validity.

- Hydrocarbon gas: supply positive absolute pressure (MPa), temperature above absolute zero (°C entered), and physically representative positive gas gravity. Zero pressure makes the current velocity calculation undefined; negative pressure, extreme gravity or an invalid compressibility state can yield complex or non-finite results.
- Dead oil: use physically meaningful non-negative absolute pressure, positive finite API gravity and applicable temperatures. The density expression uses a fractional power of T + 17.78; do not extrapolate below −17.78°C. API, temperature and pressure ranges still depend on the empirical model.
- Brine: use physically appropriate finite temperature, absolute pressure and non-negative finite salinity in ppm. The brine implementation is unchanged and is not validated by these gas/oil regression tests.

Do not treat non-finite, complex or otherwise nonphysical outputs as valid. Explicit domain guards, other formula revisions and laboratory-data validation are separate work, not included in these two transcription corrections.

## Regression tests

From the package root in MATLAB R2022b or newer, run:
```matlab
verifyBatzleWang
```

The regression test checks 454 gas and six dead-oil reference cases, including scalar, row-vector and matrix inputs. It restores the MATLAB path after execution. All checks passed in MATLAB Online R2026b Update 2. This tests numerical implementation, not empirical accuracy or the brine model.

## Correction notice

The following corrections were identified and implemented with AI (OpenAI ChatGPT/Codex). The AI-assisted review and numerical validation included OpenAI GPT-6.3 Astra (persistent reasoning), and the regression suite was executed in MATLAB Online R2026b Update 2. I have validated these corrections using AI-assisted checks, but I have not independently validated them manually. Treat the results with that limitation in mind.

Two transcription errors in the original implementation have been corrected:

- Gas, equation (11b): the adiabatic index uses coefficients 5.6 and 8.7 and pseudoreduced pressure in the quadratic denominator. The coefficients in equation (10c) are unchanged.
- Dead oil, equation (20b): the temperature coefficient is −3.7 rather than −3.77.

These changes affect velocities and adiabatic bulk moduli. Densities, units, function interfaces, the brine function and demo scripts are unchanged. Recalculate previous gas/oil velocity and bulk modulus estimates, and downstream fluid-substitution or seismic results that depend on them.

## Reference

Batzle, M., & Wang, Z. (1992). Seismic properties of pore fluids. Geophysics, 57(11), 1396–1408. https://doi.org/10.1190/1.1443207

---

## Maintainer

Filipe Borges

