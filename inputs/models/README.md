# Property Models

Place subsurface property model files in this directory.

## Supported formats

| File extension | Description |
|---|---|
| `.bin` | Raw binary (32-bit float, row-major, X fast) |
| `.dat` | ASCII grid (header-less or with comment lines) |

## Expected models

| Filename | Property | Units |
|---|---|---|
| `vp_model.bin` | P-wave velocity | m/s |
| `vs_model.bin` | S-wave velocity (elastic) | m/s |
| `rho_model.bin` | Density (elastic) | kg/m³ |

## Memory layout convention

All binary models must follow the same layout as the solver:

```
idx = x + z * Nx      (X is the fast/innermost dimension)
```

where `x ∈ [0, Nx)` and `z ∈ [0, Nz)` match the values set in
`inputs/parameters/modeling_params.dat`.

## Generating synthetic models

Use the utility scripts in `miscellaneous/` to create synthetic velocity models:

```bash
# Layered velocity model
python3 miscellaneous/createvelocitymodel.py

# Model from geological horizons
python3 miscellaneous/createvelocitymodelfromhorizons.py

# Smooth gradient model
python3 miscellaneous/createvelocitymodelfromsmoothmodel.py
```
