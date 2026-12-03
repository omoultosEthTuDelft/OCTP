.. index:: fix ordern/diffusivity
.. index:: fix ordern/onsager
.. index:: fix ordern/viscosity
.. index:: fix ordern/thermal/conductivity
.. index:: fix ordern/electrical/conductivity

fix ordern/diffusivity command
==============================

fix ordern/onsager command
==========================

fix ordern/viscosity command
============================

fix ordern/thermal/conductivity command
=======================================

fix ordern/electrical/conductivity command
==========================================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID style Nevery Nfreq c_ID1 [c_ID2 ...] keyword value ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* style = *ordern/diffusivity* or *ordern/onsager* or *ordern/viscosity* or *ordern/thermal/conductivity* or *ordern/electrical/conductivity*
* Nevery = sample input quantities every this many timesteps
* Nfreq = write mean-squared displacement (MSD) output file every this many timesteps
* one or more compute references ``c_ID`` must be listed depending on *style*:

  .. parsed-literal::

       *ordern/diffusivity*             : one or more :doc:`compute chunk/atom <compute_chunk_atom>` IDs (one per species)
       *ordern/onsager*                 : one or more :doc:`compute chunk/atom <compute_chunk_atom>` IDs (one per species)
       *ordern/viscosity*               : one :doc:`compute pressure <compute_pressure>` ID
       *ordern/thermal/conductivity*    : one :doc:`compute heat/flux <compute_heat_flux>` ID
       *ordern/electrical/conductivity* : one 3-component dipole compute ID (e.g., :doc:`compute dipole/charge <compute_dipole_charge>`, :doc:`compute dipole <compute_dipole>`, or :doc:`compute dipole/tip4p <compute_dipole>`)

* zero or more keyword/value pairs may be appended
* keyword = *file* or *start* or *format* or *title* or *Dxyz* or *TCconvective*

  .. parsed-literal::

       *file* value = filename
         filename = name of output file for Order-n MSD data
       *start* value = Nstart
         Nstart = start accumulating Order-n correlations on this timestep (must be a multiple of *Nevery*)
       *format* value = string
         string = C-style printf format for floating-point values (e.g., %.10g)
       *title* value = string
         string = custom text written as the first line of the output file
       *Dxyz* value = *yes* or *no* (*ordern/diffusivity* and *ordern/onsager* only)
         include directional x, y, and z MSD columns in addition to the isotropic average
       *TCconvective* value = *yes* or *no* (*ordern/thermal/conductivity* only)
         include convective heat-flux MSD columns in addition to total heat-flux MSD columns

Examples
""""""""

.. code-block:: LAMMPS

   reset_atoms mol all single yes
   group wat type 1 2
   group nacl_na type 3
   group nacl_cl type 4

   compute cwat wat     chunk/atom molecule compress yes nchunk once ids once
   compute cna  nacl_na chunk/atom molecule compress yes nchunk once ids once
   compute ccl  nacl_cl chunk/atom molecule compress yes nchunk once ids once

   fix f_self all ordern/diffusivity 100 100000 c_cwat c_cna c_ccl file diffself.dat
   fix f_ons  all ordern/onsager     100 100000 c_cwat c_cna c_ccl Dxyz yes file diffonsag.dat

   compute T all temp
   compute P all pressure T
   fix f_visc all ordern/viscosity 5 100000 c_P file viscosity.dat

   compute KE all ke/atom
   compute PE all pe/atom
   compute ST all stress/atom NULL virial
   compute HF all heat/flux KE PE ST
   fix f_tcond all ordern/thermal/conductivity 5 100000 c_HF TCconvective yes file tconductivity.dat

   compute dip all dipole/charge charges 0.0 0.0 1.0 -1.0 dynamic no
   fix f_econd all ordern/electrical/conductivity 10 100000 c_dip file econductivity.dat

Description
"""""""""""

.. versionadded:: TBD

The *ordern/\** family of fixes (OCTP: On-the-Fly Calculation of Transport
Properties) computes equilibrium molecular dynamics (EMD) transport-property
mean-squared displacements (MSDs) on the fly using the Einstein--Helfand
relations :ref:`(Jamali2019) <Jamali2019_octp>` combined with the logarithmic
multi-block Order-:math:`n` algorithm of :ref:`(Dubbeldam2009) <Dubbeldam2009_octp>`.

The Order-:math:`n` correlator maintains 15 hierarchical blocks of 20 lag
elements each, where block :math:`b \in \{0, 1, \dots, 14\}` samples at stride
:math:`20^b \Delta t_{\text{sample}}`. Because :math:`20^{15} > 2^{63} - 1`,
the correlator automatically spans the entire 64-bit LAMMPS timestep range
without user block tuning. Internally, all 20 lag elements per block are
retained for the shift register, while on file output the first lag element of
each higher block (:math:`b \ge 1`, lag :math:`1 \times 20^b \Delta t_{\text{sample}}`)
is omitted because the identical lag time is already output as the 20th element
of block :math:`b - 1` with 20 times more statistical samples. The resulting
``Time`` column is strictly increasing.

----------

**Self-diffusivity** (*ordern/diffusivity*)

Each ``c_ID`` argument must reference a :doc:`compute chunk/atom
<compute_chunk_atom>` that groups atoms into molecules for one chemical
species. Unwrapped molecule center-of-mass (COM) positions
:math:`\mathbf{r}_{k,i}(t)` are reduced and sharded evenly across MPI ranks
via ``MPI_Reduce_scatter``, so Order-:math:`n` history memory and correlation
work scale inversely with the number of MPI processes.

For each species :math:`i` containing :math:`N_i` populated molecule chunks,
the isotropic output column ``MSD__<species>`` stores

.. math::

   \mathrm{MSD}^{\text{self}}_i(t) = \frac{1}{6} \left\langle \sum_{k=1}^{N_i}
   \left[ \mathbf{r}_{k,i}(t_0 + t) - \mathbf{r}_{k,i}(t_0) \right]^2 \right\rangle

so the self-diffusion coefficient is obtained from the long-time linear slope
after dividing by :math:`N_i`:

.. math::

   D_i = \lim_{t \to \infty} \frac{1}{N_i} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{self}}_i(t)

When *Dxyz* is *yes*, directional columns (``_x``, ``_y``, ``_z``) divided by
2 instead of 6 are written prior to the isotropic column for each species.

----------

**Onsager transport coefficients** (*ordern/onsager*)

Using the identity :math:`\sum_{k=1}^{N_i} \Delta \mathbf{r}_{k,i}(t) = N_i \Delta \mathbf{R}_{\text{COM},i}(t)`
for equal-mass molecules within species :math:`i`, *ordern/onsager* reduces the
unwrapped species COM vectors (``3 * Nspecies`` doubles) to rank 0 and evaluates
all :math:`S(S+1)/2` self and cross species pairs :math:`(i, j)` with
:math:`i \le j`:

.. math::

   \mathrm{MSD}^{\text{Ons}}_{ij}(t) = \frac{1}{6} \left\langle
   \left[ \sum_{k=1}^{N_i} \Delta \mathbf{r}_{k,i}(t) \right] \cdot
   \left[ \sum_{l=1}^{N_j} \Delta \mathbf{r}_{l,j}(t) \right] \right\rangle

Dividing the long-time slope by the total number of tracked molecules
:math:`N = \sum_i N_i` yields the Onsager coefficients :math:`\Lambda_{ij}`:

.. math::

   \Lambda_{ij} = \lim_{t \to \infty} \frac{1}{N} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}^{\text{Ons}}_{ij}(t)

All molecules belonging to a given ``chunk/atom`` compute in *ordern/onsager*
must have equal mass, and no atom may belong to more than one input chunk
compute.

----------

**Shear and bulk viscosity** (*ordern/viscosity*)

Style *ordern/viscosity* takes one :doc:`compute pressure <compute_pressure>`
ID and integrates the traceless symmetric stress components and scalar pressure
over intervals of :math:`2 \times Nevery` timesteps via Simpson's rule
(:math:`\Delta t_{\text{sample}} = 2 \, Nevery \, \Delta t`). At each output
interval *Nfreq* (which must be a multiple of :math:`2 \, Nevery`), it writes
``Time``, the six stress-integral MSDs (``MSD_xx``, ``MSD_yy``, ``MSD_zz``,
``MSD_xy``, ``MSD_xz``, ``MSD_yz``), the off-diagonal average ``MSD_off``, the
ten-weight isotropic shear average ``MSD_all``, the pure-traceless Method 2
isotropic shear average ``MSD_all2``, and the bulk-viscosity MSD
``MSD_bulkvisc``. The prefactor :math:`V / (2 k_{\mathrm{B}})` (with pressure-to-energy
unit conversion ``1 / nktv2p`` and invariant weighting) is already applied, so
dividing the long-time slope of ``MSD_all`` (or ``MSD_all2``) or
``MSD_bulkvisc`` by temperature :math:`T` yields the shear viscosity
:math:`\eta` or bulk viscosity :math:`\kappa`:

.. math::

   \eta = \lim_{t \to \infty} \frac{1}{T} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}_{\text{all}}(t), \qquad
   \kappa = \lim_{t \to \infty} \frac{1}{T} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}_{\text{bulkvisc}}(t)

----------

**Thermal conductivity** (*ordern/thermal/conductivity*)

Style *ordern/thermal/conductivity* takes one :doc:`compute heat/flux
<compute_heat_flux>` ID and integrates the heat-flux vector via Simpson's rule
(:math:`\Delta t_{\text{sample}} = 2 \, Nevery \, \Delta t`, requiring *Nfreq*
to be a multiple of :math:`2 \, Nevery`). It writes ``Time``, ``MSD_x``,
``MSD_y``, ``MSD_z``, and ``MSD_all`` (plus ``MSDconvect_x``, ``MSDconvect_y``,
``MSDconvect_z``, and ``MSDconvect_all`` when *TCconvective* is *yes*). The
prefactor :math:`1 / (2 V k_{\mathrm{B}})` is already applied, so dividing the
long-time slope by :math:`T^2` yields the thermal conductivity :math:`\lambda`:

.. math::

   \lambda = \lim_{t \to \infty} \frac{1}{T^2} \frac{\mathrm{d}}{\mathrm{d}t}
   \mathrm{MSD}_{\text{all}}(t)

----------

**Electrical conductivity** (*ordern/electrical/conductivity*)

Style *ordern/electrical/conductivity* takes a 3-component unwrapped dipole
vector compute (such as :doc:`compute dipole/charge <compute_dipole_charge>`,
:doc:`compute dipole <compute_dipole>`, or :doc:`compute dipole/tip4p
<compute_dipole>`) calculating :math:`\mathbf{M}(t) = \sum_i q_i \mathbf{r}_i^{\text{unwrap}}(t) + \sum_i \boldsymbol{\mu}_i(t)`
:ref:`(Blazquez2023) <Blazquez2023_octp>`. Because an electroneutral fluid has
zero net charge (:math:`\sum_i q_i = 0`), :math:`\mathbf{M}(t)` is independent
of coordinate origin and accommodates monoatomic and polyatomic ions, polar
solvents, Drude oscillators, point dipoles, and intramolecular fluctuating
charges.

The output file writes ``Time``, ``MSD_x``, ``MSD_y``, ``MSD_z`` (each divided
by 2), and ``MSD_all`` (divided by 6):

.. math::

   \mathrm{MSD}^{\text{elec}}_{\text{all}}(t) = \frac{1}{6} \left\langle
   \left[ \mathbf{M}(t_0 + t) - \mathbf{M}(t_0) \right]^2 \right\rangle

Dividing the long-time slope of ``MSD_all`` by :math:`V k_{\mathrm{B}} T`
(with unit conversion from ``(charge * length)^2 / (time * energy)`` to S/m)
yields the electrical conductivity :math:`\sigma`:

.. math::

   \sigma = \lim_{t \to \infty} \frac{1}{V k_{\mathrm{B}} T}
   \frac{\mathrm{d}}{\mathrm{d}t} \mathrm{MSD}^{\text{elec}}_{\text{all}}(t)

For scaled-charge electrolyte force fields (e.g., Madrid-2019 or
Madrid-Transport), :doc:`compute dipole/charge <compute_dipole_charge>` allows
evaluating :math:`\mathbf{M}(t)` directly with formal unscaled ion charges and
zeroed solvent charges without altering MD forces.

Restart, fix_modify, output, run start/stop, minimize info
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

All five *ordern/\** fixes write their complete Order-:math:`n` correlator and
accumulator state to :doc:`binary restart files <restart>`, allowing long
transport-property runs to be continued seamlessly across restarts. Style
*ordern/diffusivity* gathers and re-shards per-chunk histories on restart, so a
restarted simulation may use a different number of MPI processes than the prior
run, provided the species chunk definitions and counts remain unchanged.

Note that each restart or new ``run`` command rewrites the output file from the
accumulated state at the next *Nfreq* step; specify a new *file* name after
:doc:`read_restart <read_restart>` if you wish to preserve an earlier output
file separately.

None of the :doc:`fix_modify <fix_modify>` options are relevant to these fixes.
Each fix computes a global scalar equal to the last timestep on which it
sampled input data. No per-atom quantities are stored. No parameter of these
fixes can be used with the *start/stop* keywords of the :doc:`run <run>`
command. These fixes are not invoked during :doc:`energy minimization
<minimize>`.

Restrictions
""""""""""""

Dynamic groups are not supported. For *ordern/diffusivity* and
*ordern/onsager*, chunk counts must remain static throughout the simulation
(using ``nchunk once ids once compress yes`` in :doc:`compute chunk/atom
<compute_chunk_atom>` is recommended), and no atom in the fix group may belong
to multiple input chunk computes simultaneously.

In *ordern/electrical/conductivity*, unwrapped translational dipoles assume no
discontinuous intermolecular charge hopping across periodic boundaries (e.g.,
reactive Grotthuss proton transfer). When nonzero charges are retained on
4-site TIP4P water molecules, use :doc:`compute dipole/tip4p <compute_dipole>`
so massless M-site coordinates are reconstructed; alternatively, set water atom
types to ``0.0`` via :doc:`compute dipole/charge <compute_dipole_charge>`.

Related commands
""""""""""""""""

:doc:`compute dipole/charge <compute_dipole_charge>`,
:doc:`compute dipole <compute_dipole>`,
:doc:`compute chunk/atom <compute_chunk_atom>`,
:doc:`compute msd/chunk <compute_msd_chunk>`,
:doc:`compute pressure <compute_pressure>`,
:doc:`compute heat/flux <compute_heat_flux>`,
:doc:`fix ave/correlate/long <fix_ave_correlate_long>`

Default
"""""""

The option defaults are *start* = 0, *format* = ``%g``, *title* = none,
*Dxyz* = ``no``, and *TCconvective* = ``no``. Default *file* names are
``selfdiffusivity.dat``, ``onsagercoefficient.dat``, ``viscosity.dat``,
``thermconductivity.dat``, and ``electricalconductivity.dat``, respectively.

----------

.. _Jamali2019_octp:

**(Jamali2019)** S. H. Jamali, L. Wolff, T. M. Becker, M. de Groen, M. Ramdin,
R. Hartkamp, A. Bardow, T. J. H. Vlugt, and O. A. Moultos, J. Chem. Inf.
Model., 59, 1290-1294 (2019).

.. _Dubbeldam2009_octp:

**(Dubbeldam2009)** D. Dubbeldam, D. C. Ford, D. E. Ellis, and R. Q. Snurr,
Mol. Simul., 35, 1084-1097 (2009).

.. _Blazquez2023_octp:

**(Blazquez2023)** S. Blazquez, J. L. F. Abascal, J. Lagerweij, P. Habibi,
P. Dey, T. J. H. Vlugt, O. A. Moultos, and C. Vega, J. Chem. Theory Comput.,
19, 5380-5393 (2023).
