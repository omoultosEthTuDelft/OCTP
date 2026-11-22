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

#include "fix_ordern_onsager.h"

#include "atom.h"
#include "compute.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "group.h"
#include "memory.h"
#include "modify.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_ONSAGER = 4;

/* ---------------------------------------------------------------------- */

FixOrderNOnsager::FixOrderNOnsager(LAMMPS *lmp, int narg, char **arg) :
    FixOrderN(lmp, narg, arg), species_names(nullptr), cchunks(nullptr), nchunk_species(nullptr),
    nmol_species(nullptr), species_masstotal(nullptr), species_wpos_local(nullptr),
    species_wpos_global(nullptr), PosC_ij(nullptr), PosC_ijx(nullptr), PosC_ijy(nullptr),
    PosC_ijz(nullptr)
{
  style_tag = STYLE_TAG_ONSAGER;
  use_simpson = false;
  all_ranks_ordern = false;

  flag_Dxyz = 0;
  nspecies = nvalues;
  chunks_initialized = 0;
  restarted_state = 0;
  ntotal_molecules = 0;

  if (static_cast<bigint>(nspecies) * 3 > MAXSMALLINT)
    error->all(FLERR, "Too many species in fix ordern/onsager");

  species_names = new char *[nspecies];
  cchunks = new ComputeChunkAtom *[nspecies];
  for (int s = 0; s < nspecies; s++) {
    Compute *c = modify->get_compute_by_id(id_inputs[s]);
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(c);
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/onsager does not exist or is not chunk/atom",
                 id_inputs[s]);
  }

  for (int s = 0; s < nspecies; s++) {
    int ig = cchunks[s]->igroup;
    bool unique_group = (ig != 0);
    for (int t = 0; t < nspecies && unique_group; t++) {
      if (t != s && cchunks[t]->igroup == ig) unique_group = false;
    }
    if (unique_group)
      species_names[s] = utils::strdup(group->names[ig]);
    else
      species_names[s] = utils::strdup(id_inputs[s]);
  }

  int iarg = iarg_options;
  while (iarg < narg) {
    if (parse_common_keyword(narg, arg, iarg)) continue;
    if (strcmp(arg[iarg], "Dxyz") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix ordern/onsager Dxyz", error);
      flag_Dxyz = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix ordern/onsager keyword: {}", arg[iarg]);
    }
  }

  const char *hdr =
      "#NOTE: MSDs should be divided by the total number of molecules (N).\n"
      "#NOTE: MSDs have been divided by the factor 6 (or 2, i.e., MSD_x, MSD_y, and MSD_z).\n";

  init_ordern_base("onsagercoefficient.dat", hdr);
  allocate_ordern_vectors(3 * nspecies);

  memory->create(nchunk_species, nspecies, "ordern/onsager:nchunk_species");
  memory->create(nmol_species, nspecies, "ordern/onsager:nmol_species");
  memory->create(species_masstotal, nspecies, "ordern/onsager:species_masstotal");
  memory->create(species_wpos_local, vecsize, "ordern/onsager:species_wpos_local");
  memory->create(species_wpos_global, vecsize, "ordern/onsager:species_wpos_global");
  memory->create(PosC_ij, tnb, tnbe, nspecies, nspecies, "ordern/onsager:PosC_ij");
  memory->create(PosC_ijx, tnb, tnbe, nspecies, nspecies, "ordern/onsager:PosC_ijx");
  memory->create(PosC_ijy, tnb, tnbe, nspecies, nspecies, "ordern/onsager:PosC_ijy");
  memory->create(PosC_ijz, tnb, tnbe, nspecies, nspecies, "ordern/onsager:PosC_ijz");
  reset_zero_buffers();
}

/* ---------------------------------------------------------------------- */

FixOrderNOnsager::~FixOrderNOnsager()
{
  if (species_names) {
    for (int s = 0; s < nspecies; s++) delete[] species_names[s];
    delete[] species_names;
  }
  delete[] cchunks;

  memory->destroy(nchunk_species);
  memory->destroy(nmol_species);
  memory->destroy(species_masstotal);
  memory->destroy(species_wpos_local);
  memory->destroy(species_wpos_global);
  memory->destroy(PosC_ij);
  memory->destroy(PosC_ijx);
  memory->destroy(PosC_ijy);
  memory->destroy(PosC_ijz);
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::init()
{
  FixOrderN::init();
  for (int s = 0; s < nspecies; s++) {
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(modify->get_compute_by_id(id_inputs[s]));
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/onsager does not exist or is not chunk/atom",
                 id_inputs[s]);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::setup(int vflag)
{
  if (!chunks_initialized) {
    setup_chunks_once();
  } else {
    for (int s = 0; s < nspecies; s++) {
      if (cchunks[s]->setup_chunks() != nchunk_species[s])
        error->all(FLERR, "Fix ordern/onsager chunk count for {} is not static", id_inputs[s]);
    }
  }
  FixOrderN::setup(vflag);
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::write_restart(FILE *fp)
{
  if (!chunks_initialized) setup_chunks_once();
  FixOrderN::write_restart(fp);
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::setup_chunks_once()
{
  for (int s = 0; s < nspecies; s++) {
    int nc = cchunks[s]->setup_chunks();
    cchunks[s]->compute_ichunk();
    if (nc <= 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/onsager has zero chunks", id_inputs[s]);
    if (restarted_state && nc != nchunk_species[s])
      error->all(FLERR, "Fix ordern/onsager restart error: change in chunk count for {}",
                 id_inputs[s]);
    nchunk_species[s] = nc;
  }

  const int nlocal = atom->nlocal;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;

  if (nspecies > 1) {
    int local_overlap = 0;
    for (int a = 0; a < nlocal; a++) {
      if (!(mask[a] & groupbit)) continue;
      int assigned = 0;
      for (int s = 0; s < nspecies; s++) {
        if (cchunks[s]->ichunk[a] > 0) assigned++;
      }
      if (assigned > 1) {
        local_overlap = 1;
        break;
      }
    }
    int global_overlap = 0;
    MPI_Allreduce(&local_overlap, &global_overlap, 1, MPI_INT, MPI_MAX, world);
    if (global_overlap)
      error->all(FLERR, "Atoms must not belong to multiple chunk computes in fix ordern/onsager");
  }

  ntotal_molecules = 0;
  for (int s = 0; s < nspecies; s++) {
    int nc = nchunk_species[s];
    double *massproc = nullptr;
    double *masstotal_all = nullptr;
    memory->create(massproc, nc, "ordern/onsager:massproc");
    memory->create(masstotal_all, nc, "ordern/onsager:masstotal_all");
    for (int m = 0; m < nc; m++) massproc[m] = 0.0;

    const int *const ichunk = cchunks[s]->ichunk;
    for (int a = 0; a < nlocal; a++) {
      if (!(mask[a] & groupbit)) continue;
      int idx = ichunk[a] - 1;
      if (idx < 0 || idx >= nc) continue;
      double massone = rmass ? rmass[a] : mass[type[a]];
      massproc[idx] += massone;
    }
    MPI_Allreduce(massproc, masstotal_all, nc, MPI_DOUBLE, MPI_SUM, world);

    bigint populated = 0;
    double sum_mass = 0.0;
    double ref_mass = -1.0;
    int unequal_mass = 0;
    for (int m = 0; m < nc; m++) {
      if (masstotal_all[m] > 0.0) {
        populated++;
        sum_mass += masstotal_all[m];
        if (ref_mass < 0.0)
          ref_mass = masstotal_all[m];
        else if (fabs(masstotal_all[m] - ref_mass) > 1e-5 * ref_mass)
          unequal_mass = 1;
      }
    }

    if (populated == 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/onsager has zero populated chunks",
                 id_inputs[s]);
    if (restarted_state && populated != nmol_species[s])
      error->all(FLERR, "Fix ordern/onsager restart error: change in populated molecules for {}",
                 id_inputs[s]);
    if (populated < nc && me == 0)
      error->warning(FLERR,
                     "Chunk compute {} has {} empty chunks; adding 'compress yes' to compute "
                     "chunk/atom is recommended",
                     id_inputs[s], static_cast<bigint>(nc) - populated);
    if (unequal_mass)
      error->all(FLERR,
                 "Fix ordern/onsager requires all molecules in chunk compute {} to have equal mass",
                 id_inputs[s]);

    nmol_species[s] = populated;
    ntotal_molecules += populated;
    species_masstotal[s] = sum_mass;

    memory->destroy(massproc);
    memory->destroy(masstotal_all);
  }

  chunks_initialized = 1;
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::sample_step()
{
  if (!chunks_initialized) setup_chunks_once();
  advance_nvalid();
  if (restart_continue) return;

  double **x = atom->x;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const imageint *const image = atom->image;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;
  const int nlocal = atom->nlocal;
  double unwrap[3];

  for (int s = 0; s < nspecies; s++) {
    if (cchunks[s]->setup_chunks() != nchunk_species[s])
      error->all(FLERR, "Fix ordern/onsager chunk count for {} is not static", id_inputs[s]);
    cchunks[s]->compute_ichunk();
  }

  memset(species_wpos_local, 0, sizeof(double) * vecsize);
  for (int a = 0; a < nlocal; a++) {
    if (!(mask[a] & groupbit)) continue;
    for (int s = 0; s < nspecies; s++) {
      int idx = cchunks[s]->ichunk[a] - 1;
      if (idx >= 0 && idx < nchunk_species[s]) {
        double massone = rmass ? rmass[a] : mass[type[a]];
        domain->unmap(x[a], image[a], unwrap);
        species_wpos_local[3 * s] += unwrap[0] * massone;
        species_wpos_local[3 * s + 1] += unwrap[1] * massone;
        species_wpos_local[3 * s + 2] += unwrap[2] * massone;
        break;
      }
    }
  }

  MPI_Reduce(species_wpos_local, species_wpos_global, vecsize, MPI_DOUBLE, MPI_SUM, 0, world);
  if (me == 0) {
    for (int s = 0; s < nspecies; s++) {
      // N_s * R_COM,s equals sum_{k=1}^{N_s} r_{k,s} when molecules in species s share equal mass
      double scale = static_cast<double>(nmol_species[s]) / species_masstotal[s];
      rint[3 * s] = species_wpos_global[3 * s] * scale;
      rint[3 * s + 1] = species_wpos_global[3 * s + 1] * scale;
      rint[3 * s + 2] = species_wpos_global[3 * s + 2] * scale;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s1 = 0; s1 < nspecies; s1++)
        for (int s2 = 0; s2 < nspecies; s2++) {
          PosC_ij[i][j][s1][s2] = 0.0;
          PosC_ijx[i][j][s1][s2] = 0.0;
          PosC_ijy[i][j][s1][s2] = 0.0;
          PosC_ijz[i][j][s1][s2] = 0.0;
        }
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::accumulate_correlation(int iblock, int ielem)
{
  for (int s1 = 0; s1 < nspecies; s1++) {
    double dx1 = oldint[iblock][ielem][3 * s1] - rint[3 * s1];
    double dy1 = oldint[iblock][ielem][3 * s1 + 1] - rint[3 * s1 + 1];
    double dz1 = oldint[iblock][ielem][3 * s1 + 2] - rint[3 * s1 + 2];
    for (int s2 = s1; s2 < nspecies; s2++) {
      double dx2 = dx1 * (oldint[iblock][ielem][3 * s2] - rint[3 * s2]);
      double dy2 = dy1 * (oldint[iblock][ielem][3 * s2 + 1] - rint[3 * s2 + 1]);
      double dz2 = dz1 * (oldint[iblock][ielem][3 * s2 + 2] - rint[3 * s2 + 2]);
      PosC_ijx[iblock][ielem][s1][s2] += dx2;
      PosC_ijy[iblock][ielem][s1][s2] += dy2;
      PosC_ijz[iblock][ielem][s1][s2] += dz2;
      PosC_ij[iblock][ielem][s1][s2] += dx2 + dy2 + dz2;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::write_output()
{
  if (me != 0) return;

  begin_file_rewrite();

  fprintf(fp1, "#Time\t");
  for (int s1 = 0; s1 < nspecies; s1++) {
    for (int s2 = s1; s2 < nspecies; s2++) {
      if (flag_Dxyz) {
        fprintf(fp1, "MSD__%s_%s_x\t", species_names[s1], species_names[s2]);
        fprintf(fp1, "MSD__%s_%s_y\t", species_names[s1], species_names[s2]);
        fprintf(fp1, "MSD__%s_%s_z\t", species_names[s1], species_names[s2]);
      }
      fprintf(fp1, "MSD__%s_%s\t", species_names[s1], species_names[s2]);
    }
  }
  fprintf(fp1, "\n");

  const int max_block = MIN(tnb, cnb);
  for (int i = 0; i < max_block; i++) {
    const int cnbe = active_block_elements(i);
    const int j_start = (i == 0) ? 1 : 2;
    for (int j = j_start; j <= cnbe; j++) {
      const int idx = tnbe - j;
      if (nsamp[i][idx] <= 0.0) continue;
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);
      for (int s1 = 0; s1 < nspecies; s1++) {
        for (int s2 = s1; s2 < nspecies; s2++) {
          // TODO: Dividing by ntotal_molecules here would apply the 1/N_tot prefactor directly in C++ once postprocessing is updated.
          if (flag_Dxyz) {
            fprintf(fp1, format, PosC_ijx[i][idx][s1][s2] / nsamp[i][idx] / 2.0);
            fprintf(fp1, format, PosC_ijy[i][idx][s1][s2] / nsamp[i][idx] / 2.0);
            fprintf(fp1, format, PosC_ijz[i][idx][s1][s2] / nsamp[i][idx] / 2.0);
          }
          fprintf(fp1, format, PosC_ij[i][idx][s1][s2] / nsamp[i][idx] / 6.0);
        }
      }
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNOnsager::child_restart_size() const
{
  bigint nsize = 1 + static_cast<bigint>(2) * nspecies;
  nsize += static_cast<bigint>(4) * tnb * tnbe * nspecies * nspecies;
  return nsize;
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::pack_child_restart(double *list, bigint &n)
{
  if (me != 0) return;
  list[n++] = ubuf(nspecies).d;
  for (int s = 0; s < nspecies; s++) {
    list[n++] = ubuf(nchunk_species[s]).d;
    list[n++] = ubuf(nmol_species[s]).d;
  }
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s1 = 0; s1 < nspecies; s1++)
        for (int s2 = 0; s2 < nspecies; s2++) {
          list[n++] = PosC_ij[i][j][s1][s2];
          list[n++] = PosC_ijx[i][j][s1][s2];
          list[n++] = PosC_ijy[i][j][s1][s2];
          list[n++] = PosC_ijz[i][j][s1][s2];
        }
}

/* ---------------------------------------------------------------------- */

void FixOrderNOnsager::unpack_child_restart(double *list, bigint &n)
{
  int re_nspecies = static_cast<int>(ubuf(list[n++]).i);
  if (re_nspecies != nspecies)
    error->all(FLERR, "Fix ordern/onsager: restart error: change in the number of species");
  ntotal_molecules = 0;
  for (int s = 0; s < nspecies; s++) {
    nchunk_species[s] = static_cast<int>(ubuf(list[n++]).i);
    nmol_species[s] = static_cast<bigint>(ubuf(list[n++]).i);
    ntotal_molecules += nmol_species[s];
  }
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s1 = 0; s1 < nspecies; s1++)
        for (int s2 = 0; s2 < nspecies; s2++) {
          PosC_ij[i][j][s1][s2] = list[n++];
          PosC_ijx[i][j][s1][s2] = list[n++];
          PosC_ijy[i][j][s1][s2] = list[n++];
          PosC_ijz[i][j][s1][s2] = list[n++];
        }
  restarted_state = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderNOnsager::child_memory_usage() const
{
  double bytes = 0.0;
  bytes += static_cast<double>(nspecies + 2 * vecsize) * sizeof(double);
  bytes += static_cast<double>(4) * tnb * tnbe * nspecies * nspecies * sizeof(double);
  return bytes;
}
