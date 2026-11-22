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

#include "compute_dipole_charge.h"

#include "atom.h"
#include "citeme.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "memory.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr double CHARGE_TOL = 1.0e-8;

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

ComputeDipoleCharge::ComputeDipoleCharge(LAMMPS *lmp, int narg, char **arg) :
    Compute(lmp, narg, arg), qtype(nullptr)
{
  if (narg < 3) utils::missing_cmd_args(FLERR, "compute dipole/charge", error);

  scalar_flag = 1;
  vector_flag = 1;
  size_vector = 3;
  extscalar = 0;
  extvector = 0;

  use_custom_charges = false;
  dynamic_flag = 1;
  ntypes_allocated = 0;
  need_com_fixed = false;
  chrgtotal_fixed = 0.0;
  masstotal_fixed = 0.0;

  bool dynamic_set = false;
  int iarg = 3;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "charges") == 0) {
      const int ntypes = atom->ntypes;
      if (iarg + 1 + ntypes > narg)
        utils::missing_cmd_args(FLERR, "compute dipole/charge charges", error);
      memory->destroy(qtype);
      memory->create(qtype, ntypes + 1, "dipole/charge:qtype");
      qtype[0] = 0.0;
      for (int t = 1; t <= ntypes; t++) qtype[t] = utils::numeric(FLERR, arg[iarg + t], false, lmp);
      ntypes_allocated = ntypes;
      use_custom_charges = true;
      if (lmp->citeme) lmp->citeme->add(cite_octp_eleccond);
      if (!dynamic_set) dynamic_flag = 0;
      iarg += 1 + ntypes;
    } else if (strcmp(arg[iarg], "dynamic") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "compute dipole/charge dynamic", error);
      dynamic_flag = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      dynamic_set = true;
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown compute dipole/charge keyword: {}", arg[iarg]);
    }
  }

  vector = new double[size_vector];
  vector[0] = vector[1] = vector[2] = 0.0;
}

/* ---------------------------------------------------------------------- */

ComputeDipoleCharge::~ComputeDipoleCharge()
{
  memory->destroy(qtype);
  delete[] vector;
}

/* ---------------------------------------------------------------------- */

void ComputeDipoleCharge::init()
{
  if (use_custom_charges && atom->ntypes != ntypes_allocated)
    error->all(FLERR, "Atom type count changed after compute dipole/charge definition");

  if (!use_custom_charges && !atom->q_flag && (!dynamic_flag || !atom->mu_flag))
    error->all(FLERR, "Compute dipole/charge requires atom charges or custom per-type charges");

  if (!dynamic_flag) {
    double local_buf[2] = {0.0, 0.0};
    double global_buf[2] = {0.0, 0.0};
    const int *const mask = atom->mask;
    const int *const type = atom->type;
    const double *const q = atom->q;
    const double *const mass = atom->mass;
    const double *const rmass = atom->rmass;
    const int nlocal = atom->nlocal;

    for (int i = 0; i < nlocal; i++) {
      if (!(mask[i] & groupbit)) continue;
      const double massone = rmass ? rmass[i] : mass[type[i]];
      const double qi = use_custom_charges ? qtype[type[i]] : (atom->q_flag ? q[i] : 0.0);
      local_buf[0] += qi;
      local_buf[1] += massone;
    }
    MPI_Allreduce(local_buf, global_buf, 2, MPI_DOUBLE, MPI_SUM, world);

    chrgtotal_fixed = global_buf[0];
    masstotal_fixed = global_buf[1];
    need_com_fixed = (fabs(chrgtotal_fixed) > CHARGE_TOL);
    if (need_com_fixed && comm->me == 0)
      error->warning(FLERR,
                     "Compute dipole/charge group has nonzero net charge ({:.6g}); applying "
                     "center-of-mass origin correction",
                     chrgtotal_fixed);
  }
}

/* ---------------------------------------------------------------------- */

void ComputeDipoleCharge::compute_vector()
{
  invoked_vector = update->ntimestep;

  double **x = atom->x;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const imageint *const image = atom->image;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;
  const double *const q = atom->q;
  double **mu = atom->mu;
  const int nlocal = atom->nlocal;
  double unwrap[3];

  if (!dynamic_flag) {
    if (!need_com_fixed) {
      double dipole[3] = {0.0, 0.0, 0.0};
      if (use_custom_charges) {
        for (int i = 0; i < nlocal; i++) {
          if (!(mask[i] & groupbit)) continue;
          const double qi = qtype[type[i]];
          if (qi == 0.0) continue;
          domain->unmap(x[i], image[i], unwrap);
          dipole[0] += qi * unwrap[0];
          dipole[1] += qi * unwrap[1];
          dipole[2] += qi * unwrap[2];
        }
      } else if (atom->q_flag) {
        for (int i = 0; i < nlocal; i++) {
          if (!(mask[i] & groupbit)) continue;
          const double qi = q[i];
          if (qi == 0.0) continue;
          domain->unmap(x[i], image[i], unwrap);
          dipole[0] += qi * unwrap[0];
          dipole[1] += qi * unwrap[1];
          dipole[2] += qi * unwrap[2];
        }
      }
      MPI_Allreduce(dipole, vector, 3, MPI_DOUBLE, MPI_SUM, world);
      return;
    }

    // Fixed-charge group with nonzero net charge: accumulate dipole and mass-weighted position together
    double local_buf[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double global_buf[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < nlocal; i++) {
      if (!(mask[i] & groupbit)) continue;
      const double massone = rmass ? rmass[i] : mass[type[i]];
      const double qi = use_custom_charges ? qtype[type[i]] : (atom->q_flag ? q[i] : 0.0);
      domain->unmap(x[i], image[i], unwrap);
      if (qi != 0.0) {
        local_buf[0] += qi * unwrap[0];
        local_buf[1] += qi * unwrap[1];
        local_buf[2] += qi * unwrap[2];
      }
      local_buf[3] += massone * unwrap[0];
      local_buf[4] += massone * unwrap[1];
      local_buf[5] += massone * unwrap[2];
    }
    MPI_Allreduce(local_buf, global_buf, 6, MPI_DOUBLE, MPI_SUM, world);

    vector[0] = global_buf[0];
    vector[1] = global_buf[1];
    vector[2] = global_buf[2];
    if (masstotal_fixed > 0.0) {
      const double scale = chrgtotal_fixed / masstotal_fixed;
      vector[0] -= scale * global_buf[3];
      vector[1] -= scale * global_buf[4];
      vector[2] -= scale * global_buf[5];
    }
    return;
  }

  // Dynamic mode: include live charges and point dipoles, skipping unmap on zero-charge atoms
  double local_buf[4] = {0.0, 0.0, 0.0, 0.0};
  double global_buf[4] = {0.0, 0.0, 0.0, 0.0};
  const bool has_q = use_custom_charges || (atom->q_flag != 0);
  const bool has_mu = (atom->mu_flag != 0);

  for (int i = 0; i < nlocal; i++) {
    if (!(mask[i] & groupbit)) continue;
    const double qi = use_custom_charges ? qtype[type[i]] : (has_q ? q[i] : 0.0);
    if (qi != 0.0) {
      domain->unmap(x[i], image[i], unwrap);
      local_buf[0] += qi * unwrap[0];
      local_buf[1] += qi * unwrap[1];
      local_buf[2] += qi * unwrap[2];
      local_buf[3] += qi;
    }
    if (has_mu) {
      local_buf[0] += mu[i][0];
      local_buf[1] += mu[i][1];
      local_buf[2] += mu[i][2];
    }
  }
  MPI_Allreduce(local_buf, global_buf, 4, MPI_DOUBLE, MPI_SUM, world);

  vector[0] = global_buf[0];
  vector[1] = global_buf[1];
  vector[2] = global_buf[2];

  if (fabs(global_buf[3]) > CHARGE_TOL) {
    double com_local[4] = {0.0, 0.0, 0.0, 0.0};
    double com_global[4] = {0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < nlocal; i++) {
      if (!(mask[i] & groupbit)) continue;
      const double massone = rmass ? rmass[i] : mass[type[i]];
      domain->unmap(x[i], image[i], unwrap);
      com_local[0] += massone * unwrap[0];
      com_local[1] += massone * unwrap[1];
      com_local[2] += massone * unwrap[2];
      com_local[3] += massone;
    }
    MPI_Allreduce(com_local, com_global, 4, MPI_DOUBLE, MPI_SUM, world);
    if (com_global[3] > 0.0) {
      const double scale = global_buf[3] / com_global[3];
      vector[0] -= scale * com_global[0];
      vector[1] -= scale * com_global[1];
      vector[2] -= scale * com_global[2];
    }
  }
}

/* ---------------------------------------------------------------------- */

double ComputeDipoleCharge::compute_scalar()
{
  if (invoked_vector != update->ntimestep) compute_vector();

  invoked_scalar = update->ntimestep;
  scalar = sqrt(vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2]);
  return scalar;
}
