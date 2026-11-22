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

#ifndef LMP_FIX_ORDERN_H
#define LMP_FIX_ORDERN_H

#include "fix.h"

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

 protected:
  static constexpr int ORDERN_NB = 15;
  static constexpr int ORDERN_NBE = 20;

  int me, nprocs;
  int style_tag;
  bool use_simpson;
  bool all_ranks_ordern;

  int nvalues;
  char **id_inputs;
  int iarg_options;

  bigint nfreq;
  bigint startstep;
  int tnb;
  int tnbe;
  int vecsize;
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

  // 64-bit Order-n multi-block correlator state
  bigint count;
  bigint icount;
  bigint *nbe;
  bigint *block_stride;
  int cnb;
  double **nsamp;
  double ***oldint;
  double *rint;

  // Simpson's rule integration buffers (allocated only when use_simpson is true)
  double *data;
  double *simpf0;
  double *simpf1;

  bool parse_common_keyword(int, char **, int &);
  void init_ordern_base(const char *, const char *);
  void allocate_ordern_vectors(int);
  bigint nextvalid() const;
  void advance_nvalid();
  int active_block_elements(int) const;
  void begin_file_rewrite();
  void finish_file_rewrite();

  virtual int tracked_vecsize() const { return vecsize; }
  virtual void sample_step() = 0;
  virtual void prepare_simpson_data() {}
  virtual void reset_zero_buffers() = 0;
  virtual void accumulate_correlation(int, int) = 0;
  virtual void write_output() = 0;

  virtual bigint child_restart_size() const { return 0; }
  virtual void pack_child_restart(double *, bigint &) {}
  virtual void unpack_child_restart(double *, bigint &) {}
  virtual double child_memory_usage() const { return 0.0; }

 private:
  void invoke_sample(bigint);
  void integrate();
};

}    // namespace LAMMPS_NS

#endif
