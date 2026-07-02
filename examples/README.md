# Examples

Runnable scripts demonstrating PVTtool.jl. From the repository root:

```bash
julia --project=. examples/01_vle_flash.jl
```

| Script | What it shows |
|---|---|
| `01_vle_flash.jl` | Isothermal VLE flash of methanol/water; saturation pressures bracket the two-phase feed |
| `02_phase_envelope.jl` | P-x-y envelope (bubble & dew curves) for methane/n-decane at fixed T |
| `03_stability_and_flash.jl` | Pressure sweep where the stability test and the flash agree across the bubble point |
| `04_residual_properties.jl` | Liquid residual enthalpy/entropy/Cp vs temperature (derivatives via ForwardDiff) |
| `05_natural_gas.jl` | Six-component natural-gas flash with binary interaction parameters `kij` |
