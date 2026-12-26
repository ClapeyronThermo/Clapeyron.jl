```@meta
CurrentModule = Clapeyron
```

## Contents

```@contents
Pages = ["multi.md"]
```

## Index

```@index
Pages = ["multi.md"]
```

## Bubble/Dew Points

```@docs
Clapeyron.bubble_pressure
Clapeyron.bubble_temperature
Clapeyron.dew_pressure
Clapeyron.dew_temperature
Clapeyron.gibbs_solvation
```

## Azeotropes, LLE and VLLE equilibria

```@docs
Clapeyron.azeotrope_pressure
Clapeyron.azeotrope_temperature
Clapeyron.LLE_pressure
Clapeyron.LLE_temperature
Clapeyron.LLE
Clapeyron.VLLE_pressure
Clapeyron.VLLE_temperature
```

## Critical points, spinodals and stability limits

```@docs
Clapeyron.crit_mix
Clapeyron.mechanical_critical_point
Clapeyron.spinodal_pressure
Clapeyron.spinodal_temperature
Clapeyron.spinodal_maximum
Clapeyron.edge_pressure
Clapeyron.edge_temperature
Clapeyron.UCEP_mix
Clapeyron.UCST_pressure
Clapeyron.UCST_temperature
Clapeyron.UCST_mix
Clapeyron.krichevskii_parameter
```

## SLE Equilibria

```@docs
Clapeyron.sle_solubility
Clapeyron.sle_solubility_T
Clapeyron.slle_solubility
Clapeyron.eutectic_point
```

## Phase diagrams

```@docs
Clapeyron.phase_diagram
Clapeyron.CEMPhaseDiagram
```

### Bubble/Dew methods

```@docs
Clapeyron.ChemPotBubblePressure
Clapeyron.FugBubblePressure
Clapeyron.DonnanBubblePressure
Clapeyron.ActivityBubblePressure
Clapeyron.ChemPotBubbleTemperature
Clapeyron.FugBubbleTemperature
Clapeyron.ChemPotDewPressure
Clapeyron.FugDewPressure
Clapeyron.ActivityDewPressure
Clapeyron.ChemPotDewTemperature
Clapeyron.FugDewTemperature
```

## Consistency and Stability

```@docs
Clapeyron.gibbs_duhem
Clapeyron.isstable
Clapeyron.VT_mechanical_stability
Clapeyron.VT_diffusive_stability
Clapeyron.VT_chemical_stability
Clapeyron.diffusive_stability
Clapeyron.chemical_stability
Clapeyron.tpd
Clapeyron.TPDOptions
```
