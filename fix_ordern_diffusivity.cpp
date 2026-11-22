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

#include "fix_ordern_diffusivity.h"

#include "atom.h"
#include "compute.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "group.h"
#include "memory.h"
#include "modify.h"

#include <cstring>

using namespace LAMMPS_NS;

static constexpr int STYLE_TAG_DIFFUSIVITY = 3;
static constexpr int CHUNK_WARN_THRESHOLD = 100000;

/* ---------------------------------------------------------------------- */

FixOrderNDiffusivity::FixOrderNDiffusivity(LAMMPS *lmp, int narg, char **arg) :
    FixOrderN(lmp, narg, arg), species_names(nullptr), cchunks(nullptr), nchunk_species(nullptr),
    nmol_species(nullptr), recvcounts3(nullptr), my_nchunk(nullptr), my_chunk_start(nullptr),
    my_species_offset(nullptr), my_masstotal(nullptr), wpos_proc(nullptr), PosC_ii_local(nullptr),
    PosC_iix_local(nullptr), PosC_iiy_local(nullptr), PosC_iiz_local(nullptr),
    PosC_ii_global(nullptr), PosC_iix_global(nullptr), PosC_iiy_global(nullptr),
    PosC_iiz_global(nullptr)
{
  style_tag = STYLE_TAG_DIFFUSIVITY;
  use_simpson = false;
  all_ranks_ordern = true;

  flag_Dxyz = 0;
  nspecies = nvalues;
  chunks_initialized = 0;
  restarted_state = 0;
  max_nchunk = 0;
  my_total_chunks = 0;

  species_names = new char *[nspecies];
  cchunks = new ComputeChunkAtom *[nspecies];
  for (int s = 0; s < nspecies; s++) {
    Compute *c = modify->get_compute_by_id(id_inputs[s]);
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(c);
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/diffusivity does not exist or is not chunk/atom",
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
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix ordern/diffusivity Dxyz", error);
      flag_Dxyz = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix ordern/diffusivity keyword: {}", arg[iarg]);
    }
  }

  const char *hdr =
      "#NOTE: MSDs should be divided by the number of molecules of species i (N_i).\n"
      "#NOTE: MSDs have been divided by the factor 6 (or 2, i.e., MSD_x, MSD_y, and MSD_z).\n";

  init_ordern_base("selfdiffusivity.dat", hdr);

  memory->create(nchunk_species, nspecies, "ordern/diffusivity:nchunk_species");
  memory->create(nmol_species, nspecies, "ordern/diffusivity:nmol_species");
  memory->create(recvcounts3, nspecies, nprocs, "ordern/diffusivity:recvcounts3");
  memory->create(my_nchunk, nspecies, "ordern/diffusivity:my_nchunk");
  memory->create(my_chunk_start, nspecies, "ordern/diffusivity:my_chunk_start");
  memory->create(my_species_offset, nspecies, "ordern/diffusivity:my_species_offset");
  my_masstotal = new double *[nspecies];
  for (int s = 0; s < nspecies; s++) my_masstotal[s] = nullptr;

  memory->create(PosC_ii_local, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_ii_local");
  memory->create(PosC_iix_local, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iix_local");
  memory->create(PosC_iiy_local, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iiy_local");
  memory->create(PosC_iiz_local, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iiz_local");
  if (me == 0) {
    memory->create(PosC_ii_global, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_ii_global");
    memory->create(PosC_iix_global, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iix_global");
    memory->create(PosC_iiy_global, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iiy_global");
    memory->create(PosC_iiz_global, tnb, tnbe, nspecies, "ordern/diffusivity:PosC_iiz_global");
  }
  reset_zero_buffers();
}

/* ---------------------------------------------------------------------- */

FixOrderNDiffusivity::~FixOrderNDiffusivity()
{
  if (species_names) {
    for (int s = 0; s < nspecies; s++) delete[] species_names[s];
    delete[] species_names;
  }
  delete[] cchunks;

  if (my_masstotal) {
    for (int s = 0; s < nspecies; s++) memory->destroy(my_masstotal[s]);
    delete[] my_masstotal;
  }

  memory->destroy(nchunk_species);
  memory->destroy(nmol_species);
  memory->destroy(recvcounts3);
  memory->destroy(my_nchunk);
  memory->destroy(my_chunk_start);
  memory->destroy(my_species_offset);
  memory->destroy(wpos_proc);
  memory->destroy(PosC_ii_local);
  memory->destroy(PosC_iix_local);
  memory->destroy(PosC_iiy_local);
  memory->destroy(PosC_iiz_local);
  memory->destroy(PosC_ii_global);
  memory->destroy(PosC_iix_global);
  memory->destroy(PosC_iiy_global);
  memory->destroy(PosC_iiz_global);
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::init()
{
  FixOrderN::init();
  for (int s = 0; s < nspecies; s++) {
    cchunks[s] = dynamic_cast<ComputeChunkAtom *>(modify->get_compute_by_id(id_inputs[s]));
    if (!cchunks[s])
      error->all(FLERR, "Compute {} for fix ordern/diffusivity does not exist or is not chunk/atom",
                 id_inputs[s]);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::setup(int vflag)
{
  if (!chunks_initialized) {
    setup_chunks_once();
  } else {
    for (int s = 0; s < nspecies; s++) {
      if (cchunks[s]->setup_chunks() != nchunk_species[s])
        error->all(FLERR, "Fix ordern/diffusivity chunk count for {} is not static", id_inputs[s]);
    }
  }
  FixOrderN::setup(vflag);
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::write_restart(FILE *fp)
{
  if (!chunks_initialized) setup_chunks_once();
  FixOrderN::write_restart(fp);
}

/* ---------------------------------------------------------------------- */

int FixOrderNDiffusivity::tracked_vecsize() const
{ return 3 * my_total_chunks; }

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::partition_chunks()
{
  max_nchunk = 0;
  my_total_chunks = 0;

  for (int s = 0; s < nspecies; s++) {
    int nc = nchunk_species[s];
    if (nc > max_nchunk) max_nchunk = nc;
    int base = nc / nprocs;
    int rem = nc % nprocs;
    for (int p = 0; p < nprocs; p++) {
      int cnt = base + (p < rem ? 1 : 0);
      recvcounts3[s][p] = 3 * cnt;
    }
    my_nchunk[s] = base + (me < rem ? 1 : 0);
    my_chunk_start[s] = me * base + MIN(me, rem);
    my_species_offset[s] = my_total_chunks;
    if (static_cast<bigint>(my_total_chunks) + my_nchunk[s] > MAXSMALLINT / 3)
      error->one(FLERR, "Local chunk count overflow in fix ordern/diffusivity");
    my_total_chunks += my_nchunk[s];
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::setup_chunks_once()
{
  for (int s = 0; s < nspecies; s++) {
    int nc = cchunks[s]->setup_chunks();
    cchunks[s]->compute_ichunk();
    if (nc <= 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/diffusivity has zero chunks", id_inputs[s]);
    if (static_cast<bigint>(nc) * 3 > MAXSMALLINT)
      error->all(FLERR, "Chunk compute {} has too many chunks ({}) for MPI buffer indexing",
                 id_inputs[s], nc);
    if (restarted_state && nc != nchunk_species[s])
      error->all(FLERR, "Fix ordern/diffusivity restart error: change in chunk count for {}",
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
      error->all(FLERR,
                 "Atoms must not belong to multiple chunk computes in fix ordern/diffusivity");
  }

  if (!restarted_state) {
    partition_chunks();
    allocate_ordern_vectors(3 * MAX(1, my_total_chunks));
  }

  for (int s = 0; s < nspecies; s++) {
    int nc = nchunk_species[s];
    double *massproc = nullptr;
    double *masstotal_all = nullptr;
    memory->create(massproc, nc, "ordern/diffusivity:massproc");
    memory->create(masstotal_all, nc, "ordern/diffusivity:masstotal_all");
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
    for (int m = 0; m < nc; m++) {
      if (masstotal_all[m] > 0.0) populated++;
    }

    if (populated == 0)
      error->all(FLERR, "Chunk compute {} in fix ordern/diffusivity has zero populated chunks",
                 id_inputs[s]);
    if (restarted_state && populated != nmol_species[s])
      error->all(FLERR,
                 "Fix ordern/diffusivity restart error: change in populated molecules for {}",
                 id_inputs[s]);
    if (populated < nc && me == 0)
      error->warning(FLERR,
                     "Chunk compute {} has {} empty chunks; adding 'compress yes' to compute "
                     "chunk/atom is recommended",
                     id_inputs[s], static_cast<bigint>(nc) - populated);

    nmol_species[s] = populated;

    memory->destroy(my_masstotal[s]);
    memory->create(my_masstotal[s], MAX(1, my_nchunk[s]), "ordern/diffusivity:my_masstotal");
    my_masstotal[s][0] = 0.0;
    for (int m = 0; m < my_nchunk[s]; m++)
      my_masstotal[s][m] = masstotal_all[my_chunk_start[s] + m];

    memory->destroy(massproc);
    memory->destroy(masstotal_all);
  }

  int max_local = 0;
  MPI_Allreduce(&my_total_chunks, &max_local, 1, MPI_INT, MPI_MAX, world);
  if (max_local > CHUNK_WARN_THRESHOLD && me == 0)
    error->warning(FLERR,
                   "Fix ordern/diffusivity is tracking up to {} chunks per MPI rank; memory "
                   "usage may be high",
                   max_local);

  memory->destroy(wpos_proc);
  memory->create(wpos_proc, 3 * MAX(1, max_nchunk), "ordern/diffusivity:wpos_proc");

  chunks_initialized = 1;
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::sample_step()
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
    int nc = nchunk_species[s];
    if (cchunks[s]->setup_chunks() != nc)
      error->all(FLERR, "Fix ordern/diffusivity chunk count for {} is not static", id_inputs[s]);
    cchunks[s]->compute_ichunk();
    const int *const ichunk = cchunks[s]->ichunk;

    memset(wpos_proc, 0, sizeof(double) * 3 * nc);
    for (int a = 0; a < nlocal; a++) {
      if (!(mask[a] & groupbit)) continue;
      int idx = ichunk[a] - 1;
      if (idx < 0 || idx >= nc) continue;
      double massone = rmass ? rmass[a] : mass[type[a]];
      domain->unmap(x[a], image[a], unwrap);
      wpos_proc[3 * idx] += unwrap[0] * massone;
      wpos_proc[3 * idx + 1] += unwrap[1] * massone;
      wpos_proc[3 * idx + 2] += unwrap[2] * massone;
    }

    double *recv_ptr = &rint[3 * my_species_offset[s]];
    MPI_Reduce_scatter(wpos_proc, recv_ptr, recvcounts3[s], MPI_DOUBLE, MPI_SUM, world);

    for (int m = 0; m < my_nchunk[s]; m++) {
      double mtot = my_masstotal[s][m];
      if (mtot > 0.0) {
        recv_ptr[3 * m] /= mtot;
        recv_ptr[3 * m + 1] /= mtot;
        recv_ptr[3 * m + 2] /= mtot;
      } else {
        recv_ptr[3 * m] = 0.0;
        recv_ptr[3 * m + 1] = 0.0;
        recv_ptr[3 * m + 2] = 0.0;
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::reset_zero_buffers()
{
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s = 0; s < nspecies; s++) {
        PosC_ii_local[i][j][s] = 0.0;
        PosC_iix_local[i][j][s] = 0.0;
        PosC_iiy_local[i][j][s] = 0.0;
        PosC_iiz_local[i][j][s] = 0.0;
      }
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::accumulate_correlation(int iblock, int ielem)
{
  for (int s = 0; s < nspecies; s++) {
    int offset = 3 * my_species_offset[s];
    double sx2 = 0.0, sy2 = 0.0, sz2 = 0.0;
    for (int m = 0; m < my_nchunk[s]; m++) {
      if (my_masstotal[s][m] <= 0.0) continue;
      int base = offset + 3 * m;
      double dx = oldint[iblock][ielem][base] - rint[base];
      double dy = oldint[iblock][ielem][base + 1] - rint[base + 1];
      double dz = oldint[iblock][ielem][base + 2] - rint[base + 2];
      sx2 += dx * dx;
      sy2 += dy * dy;
      sz2 += dz * dz;
    }
    PosC_iix_local[iblock][ielem][s] += sx2;
    PosC_iiy_local[iblock][ielem][s] += sy2;
    PosC_iiz_local[iblock][ielem][s] += sz2;
    PosC_ii_local[iblock][ielem][s] += sx2 + sy2 + sz2;
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::write_output()
{
  int nreduce = tnb * tnbe * nspecies;
  double *recv_ii = (me == 0) ? &PosC_ii_global[0][0][0] : nullptr;
  double *recv_x = (me == 0) ? &PosC_iix_global[0][0][0] : nullptr;
  double *recv_y = (me == 0) ? &PosC_iiy_global[0][0][0] : nullptr;
  double *recv_z = (me == 0) ? &PosC_iiz_global[0][0][0] : nullptr;

  MPI_Reduce(&PosC_ii_local[0][0][0], recv_ii, nreduce, MPI_DOUBLE, MPI_SUM, 0, world);
  if (flag_Dxyz) {
    MPI_Reduce(&PosC_iix_local[0][0][0], recv_x, nreduce, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(&PosC_iiy_local[0][0][0], recv_y, nreduce, MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(&PosC_iiz_local[0][0][0], recv_z, nreduce, MPI_DOUBLE, MPI_SUM, 0, world);
  }

  if (me != 0) return;

  begin_file_rewrite();

  fprintf(fp1, "#Time\t");
  for (int s = 0; s < nspecies; s++) {
    if (flag_Dxyz) {
      fprintf(fp1, "MSD__%s_x\t", species_names[s]);
      fprintf(fp1, "MSD__%s_y\t", species_names[s]);
      fprintf(fp1, "MSD__%s_z\t", species_names[s]);
    }
    fprintf(fp1, "MSD__%s\t", species_names[s]);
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
      for (int s = 0; s < nspecies; s++) {
        // TODO: Dividing by nmol_species[s] here would apply the 1/N_i prefactor directly in C++ once postprocessing is updated.
        if (flag_Dxyz) {
          fprintf(fp1, format, PosC_iix_global[i][idx][s] / nsamp[i][idx] / 2.0);
          fprintf(fp1, format, PosC_iiy_global[i][idx][s] / nsamp[i][idx] / 2.0);
          fprintf(fp1, format, PosC_iiz_global[i][idx][s] / nsamp[i][idx] / 2.0);
        }
        fprintf(fp1, format, PosC_ii_global[i][idx][s] / nsamp[i][idx] / 6.0);
      }
      fprintf(fp1, "\n");
    }
  }
  finish_file_rewrite();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderNDiffusivity::child_restart_size() const
{
  bigint total_nchunks = 0;
  for (int s = 0; s < nspecies; s++) total_nchunks += nchunk_species[s];
  bigint nsize = 1 + static_cast<bigint>(2) * nspecies;
  nsize += static_cast<bigint>(4) * tnb * tnbe * nspecies;
  nsize += static_cast<bigint>(3) * tnb * tnbe * total_nchunks;
  return nsize;
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::pack_child_restart(double *list, bigint &n)
{
  int nreduce = tnb * tnbe * nspecies;
  MPI_Reduce(&PosC_ii_local[0][0][0], me == 0 ? &PosC_ii_global[0][0][0] : nullptr, nreduce,
             MPI_DOUBLE, MPI_SUM, 0, world);
  MPI_Reduce(&PosC_iix_local[0][0][0], me == 0 ? &PosC_iix_global[0][0][0] : nullptr, nreduce,
             MPI_DOUBLE, MPI_SUM, 0, world);
  MPI_Reduce(&PosC_iiy_local[0][0][0], me == 0 ? &PosC_iiy_global[0][0][0] : nullptr, nreduce,
             MPI_DOUBLE, MPI_SUM, 0, world);
  MPI_Reduce(&PosC_iiz_local[0][0][0], me == 0 ? &PosC_iiz_global[0][0][0] : nullptr, nreduce,
             MPI_DOUBLE, MPI_SUM, 0, world);

  if (me == 0) {
    list[n++] = ubuf(nspecies).d;
    for (int s = 0; s < nspecies; s++) {
      list[n++] = ubuf(nchunk_species[s]).d;
      list[n++] = ubuf(nmol_species[s]).d;
    }
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int s = 0; s < nspecies; s++) {
          list[n++] = PosC_ii_global[i][j][s];
          list[n++] = PosC_iix_global[i][j][s];
          list[n++] = PosC_iiy_global[i][j][s];
          list[n++] = PosC_iiz_global[i][j][s];
        }
  }

  int *gcounts = nullptr;
  int *gdispls = nullptr;
  if (me == 0) {
    memory->create(gcounts, nprocs, "ordern/diffusivity:gcounts");
    memory->create(gdispls, nprocs, "ordern/diffusivity:gdispls");
  }
  int stride_chunk = tnb * tnbe * 3;
  for (int s = 0; s < nspecies; s++) {
    int sendcnt = my_nchunk[s] * stride_chunk;
    double *sendbuf = nullptr;
    memory->create(sendbuf, MAX(1, sendcnt), "ordern/diffusivity:sendbuf");
    int p_idx = 0;
    int offset = 3 * my_species_offset[s];
    for (int m = 0; m < my_nchunk[s]; m++)
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          sendbuf[p_idx++] = oldint[i][j][offset + 3 * m];
          sendbuf[p_idx++] = oldint[i][j][offset + 3 * m + 1];
          sendbuf[p_idx++] = oldint[i][j][offset + 3 * m + 2];
        }

    if (me == 0) {
      int disp = 0;
      for (int p = 0; p < nprocs; p++) {
        gcounts[p] = (recvcounts3[s][p] / 3) * stride_chunk;
        gdispls[p] = disp;
        disp += gcounts[p];
      }
    }

    MPI_Gatherv(sendbuf, sendcnt, MPI_DOUBLE, me == 0 ? &list[n] : nullptr, gcounts, gdispls,
                MPI_DOUBLE, 0, world);
    if (me == 0) n += static_cast<bigint>(nchunk_species[s]) * stride_chunk;
    memory->destroy(sendbuf);
  }
  memory->destroy(gcounts);
  memory->destroy(gdispls);
}

/* ---------------------------------------------------------------------- */

void FixOrderNDiffusivity::unpack_child_restart(double *list, bigint &n)
{
  int re_nspecies = static_cast<int>(ubuf(list[n++]).i);
  if (re_nspecies != nspecies)
    error->all(FLERR, "Fix ordern/diffusivity: restart error: change in the number of species");
  for (int s = 0; s < nspecies; s++) {
    nchunk_species[s] = static_cast<int>(ubuf(list[n++]).i);
    nmol_species[s] = static_cast<bigint>(ubuf(list[n++]).i);
  }

  partition_chunks();
  allocate_ordern_vectors(3 * MAX(1, my_total_chunks));

  // Keep accumulated PosC_ii on rank 0 and 0.0 on nonzero ranks so MPI_Reduce sums without duplication
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int s = 0; s < nspecies; s++) {
        double v_ii = list[n++];
        double v_x = list[n++];
        double v_y = list[n++];
        double v_z = list[n++];
        PosC_ii_local[i][j][s] = (me == 0) ? v_ii : 0.0;
        PosC_iix_local[i][j][s] = (me == 0) ? v_x : 0.0;
        PosC_iiy_local[i][j][s] = (me == 0) ? v_y : 0.0;
        PosC_iiz_local[i][j][s] = (me == 0) ? v_z : 0.0;
      }

  int stride_chunk = tnb * tnbe * 3;
  for (int s = 0; s < nspecies; s++) {
    bigint base_s = n + static_cast<bigint>(my_chunk_start[s]) * stride_chunk;
    int offset = 3 * my_species_offset[s];
    bigint p_idx = base_s;
    for (int m = 0; m < my_nchunk[s]; m++)
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          oldint[i][j][offset + 3 * m] = list[p_idx++];
          oldint[i][j][offset + 3 * m + 1] = list[p_idx++];
          oldint[i][j][offset + 3 * m + 2] = list[p_idx++];
        }
    n += static_cast<bigint>(nchunk_species[s]) * stride_chunk;
  }
  restarted_state = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderNDiffusivity::child_memory_usage() const
{
  double bytes = 0.0;
  bytes += static_cast<double>(3 * MAX(1, max_nchunk)) * sizeof(double);
  bytes += static_cast<double>(my_total_chunks) * sizeof(double);
  bytes += static_cast<double>(4) * tnb * tnbe * nspecies * sizeof(double);
  if (me == 0) bytes += static_cast<double>(4) * tnb * tnbe * nspecies * sizeof(double);
  return bytes;
}
