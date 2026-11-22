.. index:: compute position

compute position command
========================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID position

* ID, group-ID are documented in :doc:`compute <compute>` command
* position = style name of this compute command

Examples
""""""""

.. code-block:: LAMMPS

   compute pos all position

Description
"""""""""""

.. versionadded:: TBD

Define a legacy OCTP computation that gathers the unwrapped coordinates, atom
tags, and group bitmasks of atoms in the specified group across all MPI
processes into a single global vector of length ``5 * natoms``.

.. note::

   This compute gathers ``5 * natoms`` floating-point values onto every MPI
   rank via ``MPI_Allgatherv`` and is retained only for legacy compatibility.
   For self-diffusivity and Onsager transport coefficients, use
   :doc:`compute chunk/atom <compute_chunk_atom>` together with
   :doc:`fix ordern/diffusivity <fix_ordern>` and
   :doc:`fix ordern/onsager <fix_ordern>` instead.

Output info
"""""""""""

This compute calculates a global vector of length ``5 * natoms`` containing
blocks of ``(xu, yu, zu, tag - 1, mask)`` for atoms in the group. The values
are "intensive"; coordinate entries are in distance :doc:`units <units>`.

Restrictions
""""""""""""

The total vector length ``5 * natoms`` must not exceed ``MAXSMALLINT``
(:math:`2^{31} - 1`).

Related commands
""""""""""""""""

:doc:`compute chunk/atom <compute_chunk_atom>`,
:doc:`fix ordern/diffusivity <fix_ordern>`,
:doc:`fix ordern/onsager <fix_ordern>`

Default
"""""""

none
