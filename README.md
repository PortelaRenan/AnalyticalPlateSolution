<div align="center">

# 📐 Analytical Plate Solutions in MATLAB

**Navier and Lévy solutions for rectangular isotropic, orthotropic and laminated plates**

![MATLAB](https://img.shields.io/badge/MATLAB-0076A8?logo=mathworks&logoColor=white)
![Topic](https://img.shields.io/badge/topic-plate%20theory-blueviolet)
![License](https://img.shields.io/badge/license-MIT-green)
![Status](https://img.shields.io/badge/status-archive-lightgrey)

[About](#-about) · [Contents](#-contents) · [Naming convention](#-naming-convention) · [Methods](#-methods) · [Validation](#-validation) · [How to run](#-how-to-run) · [Contact](#-contact)

</div>

---

## 📌 About

This repository contains MATLAB codes with **analytical solutions for the bending of rectangular plates**, using the **Navier** and **Lévy** methods. The codes cover:

- **Single-layer plates**, isotropic and orthotropic
- **Laminated plates** with orthotropic layers
- **Sinusoidal** and **uniform** transverse loads

They can be used as **reference solutions**, for example to verify finite element models, and as **study material** on plate theory.

All the solutions use **classical (Kirchhoff) plate theory**, so transverse shear deformation is neglected and the results are thickness-independent once normalised. The analytical values pair with [AnalysisOfMindlinPlate](https://github.com/PortelaRenan/AnalysisOfMindlinPlate), where they serve as references for a finite element convergence study.

## 📂 Contents

| File | Method | Plate | Load |
|---|---|---|---|
| [`Navier_solution.m`](Navier_solution.m) | Navier | General Navier solution routine | |
| [`Navier_single_iso_sin.m`](Navier_single_iso_sin.m) | Navier | Single layer, isotropic | Sinusoidal |
| [`Navier_single_iso_uni.m`](Navier_single_iso_uni.m) | Navier | Single layer, isotropic | Uniform |
| [`Navier_single_ort_sin.m`](Navier_single_ort_sin.m) | Navier | Single layer, orthotropic | Sinusoidal |
| [`Navier_single_ort_uni.m`](Navier_single_ort_uni.m) | Navier | Single layer, orthotropic | Uniform |
| [`Navier_laminado_ort_sin.m`](Navier_laminado_ort_sin.m) | Navier | Laminated, orthotropic layers | Sinusoidal |
| [`Navier_laminado_ort_uni.m`](Navier_laminado_ort_uni.m) | Navier | Laminated, orthotropic layers | Uniform |
| [`Levy_single_ort_uni.m`](Levy_single_ort_uni.m) | Lévy | Single layer, orthotropic | Uniform |

## 🏷️ Naming convention

File names follow the pattern `Method_plate_material_load.m`:

| Part | Meaning |
|---|---|
| `Navier` / `Levy` | Analytical method |
| `single` / `laminado` | Single-layer plate / laminated plate (*laminado* is Portuguese for laminated) |
| `iso` / `ort` | Isotropic / orthotropic material |
| `sin` / `uni` | Sinusoidal / uniform load |

For example, `Navier_laminado_ort_uni.m` is the Navier solution for a laminated orthotropic plate under uniform load.

## 🧠 Methods

- **Navier solution**: for rectangular plates **simply supported on all four edges**. The load and the displacements are expanded in double Fourier series, which turns the governing equations into algebraic equations for each term of the series.
- **Lévy solution**: for rectangular plates with **two opposite edges simply supported**, while the other two edges can have different boundary conditions (free, clamped or simply supported). The solution uses a single Fourier series, and the remaining ordinary differential equation is solved analytically.

## ✅ Validation

Centre deflection of a square plate (a = b), simply supported on all edges, from the Navier scripts with 19 × 19 odd series terms (the sinusoidal cases are exact with one term):

| Script | Case | Normalised centre deflection | Reference |
|---|---|---|---|
| `Navier_single_iso_uni.m` | Isotropic, ν = 0.3, uniform load | w D / (q₀ a⁴) = **0.004062** | 0.00406 (Timoshenko and Woinowsky-Krieger, 1959) |
| `Navier_single_iso_sin.m` | Isotropic, sinusoidal load | w D / (q₀ a⁴) = **0.002566** | 1 / (4π⁴) = 0.002566 (exact) |
| `Navier_single_ort_sin.m` | Single 0° orthotropic layer, sinusoidal load | w̄ = **0.4312** | Closed form, one term |
| `Navier_single_ort_uni.m` | Single 0° orthotropic layer, uniform load | w̄ = **0.6497** | |
| `Navier_laminado_ort_sin.m` | [0/90/0] laminate, equal plies, sinusoidal load | w̄ = **0.4312** | 0.4312, CLPT (Reddy, 2004) |
| `Navier_laminado_ort_uni.m` | [0/90/0] laminate, equal plies, uniform load | w̄ = **0.6660** | |

Orthotropic and laminated cases use E₁/E₂ = 25, G₁₂/E₂ = 0.5, ν₁₂ = 0.25, and w̄ = 100 w E₂ h³ / (q₀ a⁴). Values were computed with GNU Octave 8.4; the energy-norm sections need the Symbolic toolbox and were not part of this check.

## 🚀 How to run

**Requirements:** MATLAB.

```matlab
% 1. Clone or download this repository and open the folder in MATLAB
% 2. Run any script by typing its name in the Command Window:
Navier_single_iso_uni
```

You can also open a script in the MATLAB editor and click **Run**.

The inputs (material properties, ply angles and thicknesses, plate dimensions, load and number of series terms `APX`) are set at the top of each script. The scripts print the centre deflection, and the laminated and orthotropic ones also compute the normalised deflection `w_hat` and the bending moments.

## 📚 Further reading

- Reddy, J. N. (2004). *Mechanics of Laminated Composite Plates and Shells: Theory and Analysis*, 2nd ed. CRC Press.
- Timoshenko, S. and Woinowsky-Krieger, S. (1959). *Theory of Plates and Shells*, 2nd ed. McGraw-Hill.

## 🤝 How to contribute

Suggestions and fixes are welcome. Open an [issue](../../issues) or send a **Pull Request**.

## 🔗 Related projects

- [fem-python-lab](https://github.com/RenanMP12/fem-python-lab): FEM and numerical methods scripts in Python
- [AE-245](https://github.com/RenanMP12/AE-245): Finite Element Method coursework at ITA, in Python

## 📜 License

Distributed under the **MIT** license. See the [`LICENSE`](LICENSE) file for details.

## 📬 Contact

**Renan Portela**, PhD in Mechanical Engineering (University of Waterloo, Canada) · Master's in Mechanical Engineering (UNICAMP)

[![LinkedIn](https://img.shields.io/badge/LinkedIn-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/renan-miranda-portela)

---

<div align="center">

⭐ If this repository helped you, leave a star!

</div>
