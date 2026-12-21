```@meta
CurrentModule = Clapeyron
```

## Index

```@index
Pages = ["ideal.md"]
```

# Ideal Models

All `Clapeyron.jl` models can be separated between an ideal and a residual contribution.
The ideal contribution can be obtained via integration of the ideal isobaric heat capacity:

``\frac{A_{\mathrm{ideal}}}{Nk_\mathrm{B}T} = \sum_{i=1}^{N_{\mathrm{Component}}} x_i\left[\ln{\frac{\rho_i}{\rho_0}}
    + \frac{1}{Nk_\mathrm{B}T} \int_{T_0}^T \!\!C_{p,i}^0 dT + \frac{H_{0,i}}{Nk_\mathrm{B}T}- \frac{1}{Nk_{B}}\!\!\int_{T_0}^T \frac{C_{p,i}^0}{T} dT -\ln{\frac{T}{T_0}}-\frac{S_{0,i}}{Nk_\mathrm{B}} - 1\right]``

Normally, EoS models contain an ideal model.
This model can be accessed by using `Clapeyron.idealmodel`.

```@docs
Clapeyron.BasicIdeal
Clapeyron.ReidIdeal
Clapeyron.JobackIdeal
Clapeyron.MonomerIdeal
Clapeyron.WalkerIdeal
Clapeyron.AlyLeeIdeal
Clapeyron.PPDSIdeal
Clapeyron.ShomateIdeal
Clapeyron.CPLNGEstIdeal
Clapeyron.GlennJL
```

## Joback GC Utilities

```@docs
Clapeyron.JobackGC
```

## Ideal Properties from Quantum-Mechanical Properties

Based on statistical thermodynamics, ideal gas properties can be calculated from quantum-mechanical (QM) descriptors like frequencies or moments of inertia.
These QM descriptors can be extracted from QM calculations.
The package [`QMThermoProperties.jl`](https://github.com/se-schmitt/QMThermoProperties.jl) provides such ideal models based on the CHAOS database, which provides QM descriptors.
The ideal gas properties are calculated through the rigid-rotor harmonic oscillator assumptions, which in general is in very good agreement with experimental data (and often used as quasi-experimental data).

```@docs
QMThermoProperties.QMIdeal
```