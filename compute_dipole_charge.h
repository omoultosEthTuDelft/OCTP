/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.

   Contributing authors:
     V. Jelle Lagerweij, Othonas A. Moultos, Thijs J. H. Vlugt
     (Delft University of Technology)
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(dipole/charge,ComputeDipoleCharge);
// clang-format on
#else

#ifndef LMP_COMPUTE_DIPOLE_CHARGE_H
#define LMP_COMPUTE_DIPOLE_CHARGE_H

#include "compute.h"

namespace LAMMPS_NS {

class ComputeDipoleCharge : public Compute {
 public:
  ComputeDipoleCharge(class LAMMPS *, int, char **);
  ~ComputeDipoleCharge() override;
  void init() override;
  void compute_vector() override;
  double compute_scalar() override;

 private:
  bool use_custom_charges;
  int dynamic_flag;
  int ntypes_allocated;
  double *qtype;

  bool need_com_fixed;
  double chrgtotal_fixed;
  double masstotal_fixed;
};

}    // namespace LAMMPS_NS

#endif
#endif
