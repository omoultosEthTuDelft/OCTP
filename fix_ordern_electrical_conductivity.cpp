/* ----------------------------------------------------------------------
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

#include "fix_ordern_electrical_conductivity.h"

#include "citeme.h"
#include "compute.h"
#include "error.h"
#include "memory.h"
#include "modify.h"

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_ELECCOND = 5;

static const char cite_octp_eleccond[] =
    "fix ordern/electrical/conductivity and compute dipole/charge commands: "
    "https://doi.org/10.1021/acs.jctc.3c00562\n\n"
    "@Article{Blazquez2023,\n"
    " author = {Blazquez, Samuel and Abascal, Jose L. F. and Lagerweij, Jelle and Habibi, Parsa "
    "and Dey, Poulumi and Vlugt, Thijs J. H. and Moultos, Othonas A. and Vega, Carlos},\n"
    " title = {Computation of Electrical Conductivities of Aqueous Electrolyte Solutions: Two "
    "Surfaces, One Property},\n"
    " journal = {J. Chem. Theory Comput.},\n"
    " year = {2023},\n"
    " volume = {19},\n"
    " number = {16},\n"
    " pages = {5380--5393},\n"
    " doi = {10.1021/acs.jctc.3c00562}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

FixOrderNElectricalConductivity::FixOrderNElectricalConductivity(LAMMPS *lmp, int narg,
                                                                 char **arg) :
    FixOrderN(lmp, narg, arg), dcompute(nullptr), samp(nullptr)
{
  if (lmp->citeme) lmp->citeme->add(cite_octp_eleccond);
  style_tag = STYLE_TAG_ELECCOND;
  use_simpson = false;
  all_ranks_ordern = false;
  sampsize = 3;

  if (nvalues != 1)
    error->all(FLERR,
               "Fix ordern/electrical/conductivity requires exactly one 3-component dipole "
               "compute ID");

  dcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!dcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/electrical/conductivity does not exist",
               id_inputs[0]);
  if (dcompute->vector_flag == 0 || dcompute->size_vector_variable || dcompute->size_vector != 3)
    error->all(FLERR,
               "Compute {} for fix ordern/electrical/conductivity must provide a fixed 3-component "
               "dipole vector",
               id_inputs[0]);

  int iarg = iarg_options;
  while (iarg < narg) {
    if (!parse_common_keyword(narg, arg, iarg))
      error->all(FLERR, "Unknown fix ordern/electrical/conductivity keyword: {}", arg[iarg]);
  }

  const char *hdr =
      "#NOTE: MSDs should be divided by (volume * boltzmann_constant * temperature).\n"
      "#NOTE: MSDs have been divided by the factor 6 (or 2, i.e., MSD_x, MSD_y, and MSD_z).\n"
      "#Time\tMSD_x\tMSD_y\tMSD_z\tMSD_all\n";

  init_ordern_base("electricalconductivity.dat", hdr);
  allocate_ordern_vectors(3);

  memory->create(samp, tnb, tnbe, sampsize, "ordern/electrical/conductivity:samp");
  reset_zero_buffers();

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

FixOrderNElectricalConductivity::~FixOrderNElectricalConductivity()
{ memory->destroy(samp); }

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::init()
{
  FixOrderN::init();
  dcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!dcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/electrical/conductivity does not exist",
               id_inputs[0]);
  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::sample_step()
{
  modify->clearstep_compute();
  bool already_invoked = (dcompute->invoked_flag & Compute::INVOKED_VECTOR) != 0;
  if (!already_invoked) {
    dcompute->compute_vector();
    dcompute->invoked_flag |= Compute::INVOKED_VECTOR;
  }
  const double *const dvec = dcompute->vector;
  rint[0] = dvec[0];
  rint[1] = dvec[1];
  rint[2] = dvec[2];

  advance_nvalid();
  if (already_invoked)
    modify->addstep_compute_all(nvalid);
  else
    modify->addstep_compute(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = 0.0;
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::accumulate_correlation(int iblock, int ielem)
{
  for (int k = 0; k < 3; k++) {
    double dist = oldint[iblock][ielem][k] - rint[k];
    samp[iblock][ielem][k] += dist * dist;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      // TODO: Dividing by (volume * boltz) with unit conversion can also be applied directly here once postprocessing is updated.
      double msd_x = samp[i][idx][0] / nsamp[i][idx] / 2.0;
      double msd_y = samp[i][idx][1] / nsamp[i][idx] / 2.0;
      double msd_z = samp[i][idx][2] / nsamp[i][idx] / 2.0;
      double msd_all = (msd_x + msd_y + msd_z) / 3.0;

      fprintf(fp1, format, msd_x);
      fprintf(fp1, format, msd_y);
      fprintf(fp1, format, msd_z);
      fprintf(fp1, format, msd_all);
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNElectricalConductivity::child_restart_size() const
{ return static_cast<bigint>(tnb) * tnbe * sampsize; }

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) list[n++] = samp[i][j][k];
}

/* ---------------------------------------------------------------------- */

void FixOrderNElectricalConductivity::unpack_child_restart(double *list, bigint &n)
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = list[n++];
}

/* ---------------------------------------------------------------------- */

double FixOrderNElectricalConductivity::child_memory_usage() const
{ return static_cast<double>(tnb * tnbe * sampsize) * sizeof(double); }
