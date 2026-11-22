# OCTP: On-the-Fly Calculation of Transport Properties in LAMMPS

On-the-fly calculation of transport properties of pure fluids, mixtures, and electrolytes using the Einstein–Helfand relations and the order-n algorithm in Equilibrium Molecular Dynamics (EMD). If this package is used, please cite:

> Jamali SH, Wolff L, Becker TM, de Groen M, Ramdin M, Hartkamp R, Bardow A, Vlugt TJH, Moultos OA. OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with the Order-n Algorithm in LAMMPS. *J. Chem. Inf. Model.* 2019, 59 (4), 1290–1294 (DOI: 10.1021/acs.jcim.8b00939).

## Overview

The `ordern/*` fix family shares a common 64-bit order-n multi-block correlator (`FixOrderN`, based on Dubbeldam et al., *Mol. Simul.* 2009, 35, 1084–1097) using 15 logarithmic blocks of 20 lag elements ($20^{15} > 2^{63} - 1$, spanning the full 64-bit LAMMPS timestep range automatically, with duplicate block-boundary lag times omitted on output so `Time` is strictly increasing) to sample mean-squared displacements (MSDs) on the fly:

- `ordern/diffusivity`: self-diffusion MSDs from molecule centers of mass via `compute chunk/atom`, sharded across MPI ranks.
- `ordern/onsager`: multicomponent Onsager MSDs (all self-species and cross-species pairs) from species centers of mass via `compute chunk/atom`.
- `ordern/viscosity`: shear and bulk viscosity MSDs from the system pressure tensor (`compute pressure`), integrated via Simpson's rule.
- `ordern/thermal/conductivity`: thermal conductivity MSDs from the system heat flux (`compute heat/flux`), integrated via Simpson's rule.
- `ordern/electrical/conductivity`: electrical conductivity MSDs from the unwrapped translational/point dipole moment vector (`compute dipole/charge`, `compute dipole`, or `compute dipole/tip4p`).

For electrical conductivity, OCTP also provides `compute dipole/charge`, which evaluates the unwrapped 3-component dipole vector while optionally overriding fixed charges per atom type (without modifying simulation charges or forces), skipping zero-charge atoms before coordinate unwrapping, and toggling dynamic polarizability/fluctuating-charge support.

*(Note: `RDF-EXT/` and `RDF-FORCE/` contain archived RDF extensions excluded from active builds; `compute_position.*` is retained only for legacy reference.)*

## Syntax

```lammps
fix ID group-ID ordern/diffusivity             Nevery Nfreq c_chunk1 [c_chunk2 ...] [keyword value ...]
fix ID group-ID ordern/onsager                 Nevery Nfreq c_chunk1 [c_chunk2 ...] [keyword value ...]
fix ID group-ID ordern/viscosity               Nevery Nfreq c_pres                  [keyword value ...]
fix ID group-ID ordern/thermal/conductivity    Nevery Nfreq c_flux                  [keyword value ...]
fix ID group-ID ordern/electrical/conductivity Nevery Nfreq c_dipole                [keyword value ...]

compute ID group-ID dipole/charge [charges q1 q2 ... qN] [dynamic yes|no]
```

- `Nevery` = sampling interval in timesteps. For `ordern/viscosity` and `ordern/thermal/conductivity`, Simpson's rule evaluates MSD every `2 * Nevery` steps, so `Nfreq` must be a multiple of `2 * Nevery`; for the remaining three styles, `Nfreq` must be a multiple of `Nevery`.
- `Nfreq` = output file write interval in timesteps.
- Compute inputs:
  - `ordern/diffusivity` and `ordern/onsager`: one `compute chunk/atom` ID per chemical species (disjoint species; `ordern/onsager` requires equal-mass molecules within each species chunk). Using `molecule compress yes nchunk once ids once` is recommended.
  - `ordern/viscosity`: one 6-component `compute pressure` ID.
  - `ordern/thermal/conductivity`: one 6-component `compute heat/flux` ID.
  - `ordern/electrical/conductivity`: one 3-component dipole vector compute ID (`compute dipole/charge`, `compute dipole`, or `compute dipole/tip4p`).
- `compute dipole/charge` options:
  - `charges q1 q2 ... qN`: specify custom charges for all `N` atom types (`1..N`) used *only* by this compute (leaving MD forces, energies, and `atom->q` untouched). Atom types set to `0` (e.g., neutral solvent `Ow` and `Hw` sites) are skipped before coordinate unwrapping. Defaults `dynamic` to `no` unless explicitly overridden.
  - `dynamic yes|no`: when `yes` (default if `charges` is omitted), evaluates live per-atom `atom->q`, point dipoles (`atom->mu`), and per-step net-charge checks for polarizable or fluctuating-charge models. When `no` (default if `charges` is specified), uses fixed charges only, checks net charge once at initialization, and skips `0`-charge atoms in a minimal inner loop.

### Optional Keywords for `fix ordern/*`

| Keyword | Values | Default | Description |
| --- | --- | --- | --- |
| `file` | `filename` | style-dependent (`selfdiffusivity.dat`, `onsagercoefficient.dat`, `viscosity.dat`, `thermconductivity.dat`, `electricalconductivity.dat`) | Output filename |
| `start` | timestep $\ge 0$ | `0` | Timestep to begin sampling (multiple of `Nevery`) |
| `format` | C printf format | `%g` | Numeric output format |
| `title` | string | none | Custom first header line |
| `Dxyz` | `yes` \| `no` | `no` | Also write `x`, `y`, `z` MSD components (`ordern/diffusivity` and `ordern/onsager` only) |
| `TCconvective` | `yes` \| `no` | `no` | Also write convective heat-flux MSD components (`ordern/thermal/conductivity` only) |

## Example Input Snippet

```lammps
# Ensure contiguous molecule IDs (use single yes when monoatomic ions/atoms are present)
reset_atoms mol all single yes

group wat type 3 5
group met type 1 2 4

compute cw wat chunk/atom molecule compress yes nchunk once ids once
compute cm met chunk/atom molecule compress yes nchunk once ids once

fix f_self all ordern/diffusivity 1000 100000 c_cw c_cm file diffself.dat
fix f_ons  all ordern/onsager     1000 100000 c_cw c_cm file diffonsag.dat

compute T all temp
compute P all pressure T
fix f_visc all ordern/viscosity 5 100000 c_P file viscosity.dat

compute KE all ke/atom
compute PE all pe/atom
compute ST all stress/atom NULL virial
compute heatflux all heat/flux KE PE ST
fix f_cond all ordern/thermal/conductivity 5 100000 c_heatflux file tconductivity.dat

compute dip all dipole/charge
# Optional for scaled-charge electrolytes (e.g., types: 1=Ow, 2=Hw, 3=Na+, 4=Cl-):
# ignore water (0.0) and assign full formal ion charges (+1.0, -1.0) without altering MD forces:
# compute dip all dipole/charge charges 0.0 0.0 1.0 -1.0 dynamic no
fix f_elec all ordern/electrical/conductivity 100 100000 c_dip file econductivity.dat
```

## Output Normalization

Each output file documents the remaining postprocessing divisor in its `#NOTE:` header:
- `ordern/diffusivity`: divide slope by $N_i$ (number of molecules of species $i$; factor $6$, or $2$ per axis, is already applied).
- `ordern/onsager`: divide slope by $N$ (total number of tracked molecules across all species; factor $6$, or $2$ per axis, is already applied).
- `ordern/viscosity`: divide slope by $T$ (factors $2$ / $10$ and $V / k_{\mathrm{B}}$ are already applied).
- `ordern/thermal/conductivity`: divide slope by $T^2$ (factor $1 / (2 V k_{\mathrm{B}})$ is already applied).
- `ordern/electrical/conductivity`: divide slope by $V k_{\mathrm{B}} T$ and convert `(charge * length)^2 / (time * V * k_B * T)` to S/m (factor $6$, or $2$ per axis, is already applied).

## Building LAMMPS Documentation with OCTP

Sphinx reStructuredText pages matching LAMMPS manual conventions are provided in `doc/` (`fix_ordern.rst`, `compute_dipole_charge.rst`, and `compute_position.rst`). Running `python3 src/OCTP_viscosity2/doc/sync_lammps_docs.py /path/to/lammps` (invoked automatically by `octp_sync.sh` in the host build scripts) copies these pages into `doc/src/` and registers all OCTP styles in the LAMMPS command tables so `make -C doc html`, `make -C doc pdf`, and CMake `-D BUILD_DOC=on` include OCTP in the generated HTML and PDF manuals.
