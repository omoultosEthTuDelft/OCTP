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
     Seyed Hossein Jamali, Othonas A. Moultos, Thijs J. H. Vlugt,
     V. Jelle Lagerweij (Delft University of Technology)
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(position,ComputePosition);
// clang-format on
#else

#ifndef LMP_COMPUTE_POSITION_H
#define LMP_COMPUTE_POSITION_H

#include "compute.h"

namespace LAMMPS_NS {

class ComputePosition : public Compute {
 public:
  ComputePosition(class LAMMPS *, int, char **);
  ~ComputePosition() override;
  void init() override;
  void compute_vector() override;

 protected:
  int me;
  int nprocs;
  int *tmprecvcnts;
  int *recvcnts;
  int *displs;
  double *sendbuff;
};

}    // namespace LAMMPS_NS

#endif
#endif
