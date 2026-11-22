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
     Seyed Hossein Jamali, Othonas A. Moultos, Thijs J. H. Vlugt,
     V. Jelle Lagerweij (Delft University of Technology)
------------------------------------------------------------------------- */

#include "fix_ordern_thermal_conductivity.h"

#include "compute.h"
#include "domain.h"
#include "error.h"
#include "memory.h"
#include "modify.h"

#include <cstring>

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_THERMCOND = 2;

/* ---------------------------------------------------------------------- */

FixOrderNThermalConductivity::FixOrderNThermalConductivity(LAMMPS *lmp, int narg, char **arg) :
    FixOrderN(lmp, narg, arg), vcompute(nullptr), recdata(nullptr), samp(nullptr)
{
  style_tag = STYLE_TAG_THERMCOND;
  use_simpson = true;
  all_ranks_ordern = false;
  sampsize = 6;
  flag_TCconv = 0;

  if (nvalues != 1)
    error->all(FLERR, "Fix ordern/thermal/conductivity requires exactly one compute heat/flux ID");

  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/thermal/conductivity does not exist",
               id_inputs[0]);
  if (vcompute->vector_flag == 0 || vcompute->size_vector_variable || vcompute->size_vector < 6)
    error->all(FLERR,
               "Compute {} for fix ordern/thermal/conductivity must provide a fixed 6-component "
               "vector",
               id_inputs[0]);
  nrows = vcompute->size_vector;

  int iarg = iarg_options;
  while (iarg < narg) {
    if (parse_common_keyword(narg, arg, iarg)) continue;
    if (strcmp(arg[iarg], "TCconvective") == 0) {
      if (iarg + 2 > narg)
        utils::missing_cmd_args(FLERR, "fix ordern/thermal/conductivity TCconvective", error);
      flag_TCconv = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix ordern/thermal/conductivity keyword: {}", arg[iarg]);
    }
  }

  std::string hdr = "#NOTE: MSDs should be divided by (temperature^2).\n"
                    "#NOTE: MSDs have been divided by 2.\n"
                    "#Time\tMSD_x\tMSD_y\tMSD_z\tMSD_all";
  if (flag_TCconv) hdr += "\tMSDconvect_x\tMSDconvect_y\tMSDconvect_z\tMSDconvect_all";
  hdr += "\n";

  init_ordern_base("thermconductivity.dat", hdr.c_str());
  allocate_ordern_vectors(6);

  memory->create(recdata, nrows, "ordern/thermal/conductivity:recdata");
  memory->create(samp, tnb, tnbe, sampsize, "ordern/thermal/conductivity:samp");
  reset_zero_buffers();

  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

FixOrderNThermalConductivity::~FixOrderNThermalConductivity()
{
  memory->destroy(recdata);
  memory->destroy(samp);
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::init()
{
  FixOrderN::init();
  vcompute = modify->get_compute_by_id(id_inputs[0]);
  if (!vcompute)
    error->all(FLERR, "Compute ID {} for fix ordern/thermal/conductivity does not exist",
               id_inputs[0]);
  modify->addstep_compute_all(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::sample_step()
{
  modify->clearstep_compute();
  bool already_invoked = (vcompute->invoked_flag & Compute::INVOKED_VECTOR) != 0;
  if (!already_invoked) {
    vcompute->compute_vector();
    vcompute->invoked_flag |= Compute::INVOKED_VECTOR;
  }
  const double *const cvector = vcompute->vector;
  for (int i = 0; i < nrows; i++) recdata[i] = cvector[i];

  advance_nvalid();
  if (already_invoked)
    modify->addstep_compute_all(nvalid);
  else
    modify->addstep_compute(nvalid);
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::prepare_simpson_data()
{
  for (int i = 0; i < vecsize; i++) data[i] = recdata[i];
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = 0.0;
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::accumulate_correlation(int iblock, int ielem)
{
  for (int k = 0; k < vecsize; k++) {
    double dist = rint[k] - oldint[iblock][ielem][k];
    samp[iblock][ielem][k] += dist * dist;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  double volume = domain->xprd * domain->yprd * domain->zprd;
  double coef = 1.0 / volume / 2.0 / boltz;

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      double totalcond = 0.0;
      for (int k = 0; k < 3; k++) {
        double fluxcomp = coef * samp[i][idx][k] / nsamp[i][idx];
        fprintf(fp1, format, fluxcomp);
        totalcond += fluxcomp / 3.0;
      }
      fprintf(fp1, format, totalcond);

      if (flag_TCconv) {
        double totalconvcond = 0.0;
        for (int k = 3; k < 6; k++) {
          double fluxcomp = coef * samp[i][idx][k] / nsamp[i][idx];
          fprintf(fp1, format, fluxcomp);
          totalconvcond += fluxcomp / 3.0;
        }
        fprintf(fp1, format, totalconvcond);
      }
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNThermalConductivity::child_restart_size() const
{ return static_cast<bigint>(tnb) * tnbe * sampsize; }

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) list[n++] = samp[i][j][k];
}

/* ---------------------------------------------------------------------- */

void FixOrderNThermalConductivity::unpack_child_restart(double *list, bigint &n)
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < sampsize; k++) samp[i][j][k] = list[n++];
}

/* ---------------------------------------------------------------------- */

double FixOrderNThermalConductivity::child_memory_usage() const
{ return static_cast<double>(nrows + tnb * tnbe * sampsize) * sizeof(double); }
