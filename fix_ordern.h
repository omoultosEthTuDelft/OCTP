/* ----------------------------------------------------------------------
   fix ordern is a child class of "fix", developed based on two classes
   of "fix ave/time" and "fix ave/correlate/long", provided by LAMMPS.
   This command is distributed under the GNU General Public License.
------------------------------------------------------------------------- */

/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(ordern,FixOrderN);
// clang-format on
#else

#ifndef LMP_FIX_ORDERN_H
#define LMP_FIX_ORDERN_H

#include "fix.h"

#include <cstdio>

namespace LAMMPS_NS {

class FixOrderN : public Fix {
 public:
  FixOrderN(class LAMMPS *, int, char **);
  ~FixOrderN() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void end_of_step() override;
  double compute_scalar() override;

  void write_restart(FILE *) override;
  void restart(char *) override;
  double memory_usage() override;

 private:
  int me, nprocs;
  int mode;
  int nvalues;
  bigint nfreq;
  bigint startstep;
  int tnb;
  int tnbe;
  int vecsize;
  int sampsize;
  int flag_Dxyz;
  int flag_TCconv;
  int restart_continue;

  bigint nvalid;
  bigint nvalid_last;

  double deltat;
  double boltz;
  double nktv2p;

  bigint filepos1;

  char *filename1;
  char *format;
  char *format_user;
  char *title;
  FILE *fp1;

  // Order-n algorithm state (64-bit counters for smallbig/bigbig safety)
  bigint count;
  bigint icount;
  bigint *nbe;
  bigint *block_stride;
  int cnb;
  double **nsamp;
  double ***oldint;
  double *rint;

  // Viscosity / thermal conductivity state (single global vector compute)
  char *idcompute;
  class Compute *vcompute;
  int nrows;
  double *recdata;
  double *data;
  double *simpf0, *simpf1;
  double ***samp;
  double sumP, numP;

  // Diffusivity / Onsager chunk species metadata
  int nspecies;
  char **id_chunks;
  char **species_names;
  class ComputeChunkAtom **cchunks;
  int chunks_initialized;
  int restarted_state;
  int *nchunk_species;
  bigint *nmol_species;
  bigint ntotal_molecules;

  // Self-diffusivity state (chunk-sharded across MPI ranks)
  int max_nchunk;
  int **recvcounts3;
  int *my_nchunk;
  int *my_chunk_start;
  int *my_species_offset;
  int my_total_chunks;
  double **my_masstotal;
  double *wpos_proc;
  double ***PosC_ii_local, ***PosC_iix_local, ***PosC_iiy_local, ***PosC_iiz_local;
  double ***PosC_ii_global, ***PosC_iix_global, ***PosC_iiy_global, ***PosC_iiz_global;

  // Onsager state (species COM reduced to rank 0)
  double *species_masstotal;
  double *species_wpos_local;
  double *species_wpos_global;
  double ****PosC_ij, ****PosC_ijx, ****PosC_ijy, ****PosC_ijz;

  bigint nextvalid();
  void partition_chunks();
  void setup_chunks_once();
  void invoke_sample(bigint);
  void integrate();
  void write_diffusivity();
  void write_onsager();
  void write_viscosity();
  void write_thermcond();
};

}    // namespace LAMMPS_NS

#endif
#endif
