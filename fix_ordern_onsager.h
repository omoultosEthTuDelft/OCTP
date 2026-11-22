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

#ifdef FIX_CLASS
// clang-format off
FixStyle(ordern/onsager,FixOrderNOnsager);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_ONSAGER_H
#define LMP_FIX_ORDERN_ONSAGER_H

#include "fix_ordern.h"

namespace LAMMPS_NS {

class ComputeChunkAtom;

class FixOrderNOnsager : public FixOrderN {
 public:
  FixOrderNOnsager(class LAMMPS *, int, char **);
  ~FixOrderNOnsager() override;
  void init() override;
  void setup(int) override;
  void write_restart(FILE *) override;

 protected:
  void sample_step() override;
  void reset_zero_buffers() override;
  void accumulate_correlation(int, int) override;
  void write_output() override;

  bigint child_restart_size() const override;
  void pack_child_restart(double *, bigint &) override;
  void unpack_child_restart(double *, bigint &) override;
  double child_memory_usage() const override;

 private:
  int flag_Dxyz;
  int nspecies;
  char **species_names;
  ComputeChunkAtom **cchunks;
  int chunks_initialized;
  int restarted_state;
  int *nchunk_species;
  bigint *nmol_species;
  bigint ntotal_molecules;

  double *species_masstotal;
  double *species_wpos_local;
  double *species_wpos_global;
  double ****PosC_ij, ****PosC_ijx, ****PosC_ijy, ****PosC_ijz;

  void setup_chunks_once();
};

}    // namespace LAMMPS_NS

#endif
#endif
