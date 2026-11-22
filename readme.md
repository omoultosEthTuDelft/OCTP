# OCTP: On-the-Fly Calculation of Transport Properties in LAMMPS

On-the-fly calculation of transport properties of pure fluids and mixtures using the Einstein relations and the order-n algorithm in Equilibrium Molecular Dynamics (EMD). If this package is used, please cite:

> Jamali SH, Wolff L, Becker TM, de Groen M, Ramdin M, Hartkamp R, Bardow A, Vlugt TJH, Moultos OA. OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with the Order-n Algorithm in LAMMPS. *J. Chem. Inf. Model.* 2019, 59 (4), 1290–1294 (DOI: 10.1021/acs.jcim.8b00939).

## Overview

`fix ordern` uses the modified order-n algorithm of Dubbeldam et al. (*Mol. Simul.* 2009, 35, 1084–1097) to sample mean-squared displacements (MSDs) across logarithmic timescales on the fly, supporting four transport property modes:

- `diffusivity`: self-diffusion MSDs from molecule centers of mass via `compute chunk/atom`, sharded across MPI ranks.
- `onsager`: multicomponent Onsager MSDs (all self-species and cross-species pairs) from species centers of mass via `compute chunk/atom`.
- `viscosity`: shear and bulk viscosity MSDs from the system pressure tensor (`compute pressure`), integrated via Simpson's rule.
- `thermalconductivity`: thermal conductivity MSDs from the system heat flux (`compute heat/flux`), integrated via Simpson's rule.

*(Note: `RDF-EXT/` and `RDF-FORCE/` contain archived RDF extensions that are excluded from active builds; `compute_position.*` is retained only for legacy reference.)*

## Syntax

```lammps
fix ID group-ID ordern mode Nevery Nfreq c_ID1 [c_ID2 ...] [keyword value ...]
```

- `mode` = `diffusivity` | `onsager` | `viscosity` | `thermalconductivity`
- `Nevery` = sampling interval in timesteps (for `viscosity` and `thermalconductivity`, Simpson's rule evaluates MSD every `2 * Nevery` steps, so `Nfreq` must be a multiple of `2 * Nevery`; for `diffusivity` and `onsager`, `Nfreq` must be a multiple of `Nevery`).
- `Nfreq` = output file write interval in timesteps.
- `c_ID1 [c_ID2 ...]`:
  - For `diffusivity` and `onsager`: one `compute chunk/atom` ID per chemical species (disjoint species; for `onsager`, all molecules within a species chunk must have equal mass). Using `molecule compress yes nchunk once ids once` is recommended.
  - For `viscosity`: one `compute pressure` ID.
  - For `thermalconductivity`: one `compute heat/flux` ID.

### Optional Keywords

| Keyword | Values | Default | Description |
| --- | --- | --- | --- |
| `file` | `filename` | mode-dependent (`selfdiffusivity.dat`, `onsagercoefficient.dat`, `viscosity.dat`, `thermconductivity.dat`) | Output filename |
| `nb` | integer $\ge 1$ | `10` | Number of order-n blocks |
| `nbe` | integer $\ge 2$ | `10` | Number of elements per block |
| `start` | timestep $\ge 0$ | `0` | Timestep to begin sampling (multiple of `Nevery`) |
| `format` | C printf format | `%g` | Numeric output format |
| `title` | string | none | Custom first header line |
| `Dxyz` | `yes` \| `no` | `no` | Also write `x`, `y`, `z` MSD components (`diffusivity` and `onsager` only) |
| `TCconvective` | `yes` \| `no` | `no` | Also write convective heat-flux MSD components (`thermalconductivity` only) |

## Example Input Snippet

```lammps
# Ensure contiguous molecule IDs (and single yes if monoatomic ions/atoms are present)
reset_atoms mol all single yes

group wat type 3 5
group met type 1 2 4

compute cw wat chunk/atom molecule compress yes nchunk once ids once
compute cm met chunk/atom molecule compress yes nchunk once ids once

fix f_self all ordern diffusivity 1000 100000 c_cw c_cm nb 10 nbe 20 file diffself.dat
fix f_ons  all ordern onsager     1000 100000 c_cw c_cm nb 10 nbe 20 file diffonsag.dat

compute T all temp
compute P all pressure T
fix f_visc all ordern viscosity 5 100000 c_P nb 10 nbe 20 file viscosity.dat

compute KE all ke/atom
compute PE all pe/atom
compute ST all stress/atom NULL virial
compute heatflux all heat/flux KE PE ST
fix f_cond all ordern thermalconductivity 5 100000 c_heatflux nb 10 nbe 20 file tconductivity.dat
```

## Output Normalization

Each output file documents the remaining postprocessing divisor in its `#NOTE:` header:
- `diffusivity`: divide slope by $N_i$ (number of molecules of species $i$; factor $6$, or $2$ per axis, is already applied).
- `onsager`: divide slope by $N$ (total number of tracked molecules across all species; factor $6$, or $2$ per axis, is already applied).
- `viscosity`: divide slope by $T$ (factors $2$ / $10$ and $V / k_{\mathrm{B}}$ are already applied).
- `thermalconductivity`: divide slope by $T^2$ (factor $1 / (2 V k_{\mathrm{B}})$ is already applied).
