/* ----------------------------------------------------------------------
   fix ordern is a child class of "fix", developed based on two classes
   of "fix ave/time" and "fix ave/correlate/long", provided by LAMMPS.
   This command is distributed under the GNU General Public License.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#include "fix_ordern.h"

#include "atom.h"
#include "citeme.h"
#include "compute.h"
#include "compute_chunk_atom.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "group.h"
#include "memory.h"
#include "modify.h"
#include "platform.h"
#include "update.h"

#include <cmath>
#include <cstdio>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

enum { VISCOSITY, THERMCOND, DIFFUSIVITY, ONSAGER };

static constexpr int CHUNK_WARN_THRESHOLD = 100000;
static constexpr bigint RESTART_BYTE_LIMIT = (static_cast<bigint>(1) << 30);

static const char cite_fix_ordern[] =
    "fix ordern command:\n\n"
    "@Article{Jamali2019,\n"
    " author = {Jamali, Seyed Hossein and Wolff, Ludger and Becker, Tim M. and de Groen, "
    "Mariëtte and Ramdin, Mahinder and Hartkamp, Remco and Bardow, André and Vlugt, Thijs J. H. "
    "and Moultos, Othonas A.},\n"
    " title = {OCTP: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with "
    "the Order-n Algorithm in LAMMPS},\n"
    " doi = {10.1021/acs.jcim.8b00939},\n"
    " journal = {J. Chem. Inf. Model.},\n"
    " year = {2019},\n"
    " volume = {59},\n"
    " pages = {1290-1294}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

FixOrderN::FixOrderN(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), filename1(nullptr), format(nullptr), format_user(nullptr), title(nullptr),
    fp1(nullptr), nbe(nullptr), block_stride(nullptr), nsamp(nullptr), oldint(nullptr),
    rint(nullptr), idcompute(nullptr), vcompute(nullptr), recdata(nullptr), data(nullptr),
    simpf0(nullptr), simpf1(nullptr), samp(nullptr), id_chunks(nullptr), species_names(nullptr),
    cchunks(nullptr), nchunk_species(nullptr), nmol_species(nullptr), recvcounts3(nullptr),
    my_nchunk(nullptr), my_chunk_start(nullptr), my_species_offset(nullptr), my_masstotal(nullptr),
    wpos_proc(nullptr), PosC_ii_local(nullptr), PosC_iix_local(nullptr), PosC_iiy_local(nullptr),
    PosC_iiz_local(nullptr), PosC_ii_global(nullptr), PosC_iix_global(nullptr),
    PosC_iiy_global(nullptr), PosC_iiz_global(nullptr), species_masstotal(nullptr),
    species_wpos_local(nullptr), species_wpos_global(nullptr), PosC_ij(nullptr), PosC_ijx(nullptr),
    PosC_ijy(nullptr), PosC_ijz(nullptr)
{
  if (lmp->citeme) lmp->citeme->add(cite_fix_ordern);
  if (narg < 7) error->all(FLERR, "Illegal fix ordern command");

  MPI_Comm_rank(world, &me);
  MPI_Comm_size(world, &nprocs);
  restart_global = 1;
  dynamic_group_allow = 0;

  restart_continue = 0;
  startstep = 0;
  flag_Dxyz = 0;
  flag_TCconv = 0;
  tnb = 10;
  tnbe = 10;
  format = (char *) " %g";
  filepos1 = 0;
  nrows = 0;
  vecsize = 0;
  sampsize = 0;
  sumP = 0.0;
  numP = 0.0;
  nspecies = 0;
  chunks_initialized = 0;
  restarted_state = 0;
  ntotal_molecules = 0;
  max_nchunk = 0;
  my_total_chunks = 0;

  if (strcmp(arg[3], "diffusivity") == 0) {
    mode = DIFFUSIVITY;
    filename1 = utils::strdup("selfdiffusivity.dat");
  } else if (strcmp(arg[3], "onsager") == 0) {
    mode = ONSAGER;
    filename1 = utils::strdup("onsagercoefficient.dat");
  } else if (strcmp(arg[3], "viscosity") == 0) {
    mode = VISCOSITY;
    filename1 = utils::strdup("viscosity.dat");
  } else if (strcmp(arg[3], "thermalconductivity") == 0) {
    mode = THERMCOND;
    filename1 = utils::strdup("thermconductivity.dat");
  } else {
    error->all(FLERR, "Illegal fix ordern command");
  }

  nevery = utils::inumeric(FLERR, arg[4], false, lmp);
  nfreq = utils::bnumeric(FLERR, arg[5], false, lmp);
  global_freq = nevery;

  // Collect c_ID compute arguments starting at arg[6]
  nvalues = 0;
  int iarg = 6;
  while (iarg < narg && strncmp(arg[iarg], "c_", 2) == 0) {
    if (strchr(arg[iarg], '['))
      error->all(FLERR, "All components of the vector are required for fix ordern command");
    nvalues++;
    iarg++;
  }
  if (nvalues == 0) error->all(FLERR, "Incorrect number of inputs for fix ordern command");

  if (mode == VISCOSITY || mode == THERMCOND) {
    if (nvalues != 1) error->all(FLERR, "Incorrect number of inputs for fix ordern command");
    idcompute = utils::strdup(&arg[6][2]);
    vcompute = modify->get_compute_by_id(idcompute);
    if (!vcompute) error->all(FLERR, "No compute ID for fix ordern command");
    if (vcompute->vector_flag == 0)
      error->all(FLERR, "No global compute vector is computed for fix ordern command");
    if (vcompute->size_vector_variable)
      error->all(FLERR, "Input vector for fix ordern command has variable size");
    nrows = vcompute->size_vector;
    if (nrows < 6)
      error->all(FLERR, "Input vector for fix ordern command has fewer than 6 components");
  } else {
    nspecies = nvalues;
    id_chunks = new char *[nspecies];
    species_names = new char *[nspecies];
    cchunks = new ComputeChunkAtom *[nspecies];
    for (int s = 0; s < nspecies; s++) {
      id_chunks[s] = utils::strdup(&arg[6 + s][2]);
      Compute *c = modify->get_compute_by_id(id_chunks[s]);
      cchunks[s] = dynamic_cast<ComputeChunkAtom *>(c);
      if (!cchunks[s])
        error->all(FLERR, "Compute {} for fix ordern {} does not exist or is not chunk/atom",
                   id_chunks[s], arg[3]);
    }
    // Use the chunk compute's group name for column headers unless shared or "all"
    for (int s = 0; s < nspecies; s++) {
      int ig = cchunks[s]->igroup;
      bool unique_group = (ig != 0);
      for (int t = 0; t < nspecies && unique_group; t++) {
        if (t != s && cchunks[t]->igroup == ig) unique_group = false;
      }
      if (unique_group)
        species_names[s] = utils::strdup(group->names[ig]);
      else
        species_names[s] = utils::strdup(id_chunks[s]);
    }
  }

  // Parse optional keyword arguments
  while (iarg < narg) {
    if (strcmp(arg[iarg], "file") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      delete[] filename1;
      filename1 = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "start") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      startstep = utils::bnumeric(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "nb") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      tnb = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "nbe") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      tnbe = utils::inumeric(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "format") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      delete[] format_user;
      format_user = utils::strdup(std::string(" ") + arg[iarg + 1]);
      format = format_user;
      iarg += 2;
    } else if (strcmp(arg[iarg], "title") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      delete[] title;
      title = utils::strdup(arg[iarg + 1]);
      iarg += 2;
    } else if (strcmp(arg[iarg], "Dxyz") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      if (mode != DIFFUSIVITY && mode != ONSAGER)
        error->all(FLERR, "Illegal fix ordern command: Dxyz only valid for diffusivity or onsager");
      flag_Dxyz = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg], "TCconvective") == 0) {
      if (iarg + 2 > narg) error->all(FLERR, "Illegal fix ordern command");
      if (mode != THERMCOND)
        error->all(FLERR,
                   "Illegal fix ordern command: TCconvective only valid for thermalconductivity");
      flag_TCconv = utils::logical(FLERR, arg[iarg + 1], false, lmp);
      iarg += 2;
    } else {
      error->all(FLERR, "Illegal fix ordern command");
    }
  }

  if (nevery <= 0 || nfreq <= 0 || startstep < 0 || tnb < 1 || tnbe < 2)
    error->all(FLERR, "Illegal fix ordern command: illegal numbers for fix ordern command");
  if ((mode == VISCOSITY || mode == THERMCOND) && (nfreq % (static_cast<bigint>(2) * nevery) != 0))
    error->all(FLERR, "Illegal fix ordern command: nevery is not a factor of nfreq");
  if ((mode == DIFFUSIVITY || mode == ONSAGER) && (nfreq % nevery != 0))
    error->all(FLERR, "Illegal fix ordern command: nevery is not a factor of nfreq");
  if (startstep % nevery != 0)
    error->all(FLERR, "Illegal fix ordern command: nevery is not a factor of start");

  count = -1;
  icount = 0;
  cnb = 1;
  boltz = force->boltz;
  nktv2p = force->nktv2p;

  // Precompute exact 64-bit integer strides tnbe^i (0 marks strides exceeding MAXBIGINT)
  memory->create(block_stride, tnb, "fix/ordern:block_stride");
  block_stride[0] = 1;
  for (int i = 1; i < tnb; i++) {
    if (block_stride[i - 1] > 0 && block_stride[i - 1] <= MAXBIGINT / tnbe)
      block_stride[i] = block_stride[i - 1] * tnbe;
    else
      block_stride[i] = 0;
  }

  memory->create(nsamp, tnb, tnbe, "fix/ordern:nsamp");
  memory->create(nbe, tnb, "fix/ordern:nbe");
  for (int i = 0; i < tnb; i++) {
    nbe[i] = 1;
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = 0.0;
  }

  if (mode == VISCOSITY) {
    deltat = 2.0 * nevery * update->dt;
    vecsize = 7;
    sampsize = 8;
  } else if (mode == THERMCOND) {
    deltat = 2.0 * nevery * update->dt;
    vecsize = 6;
    sampsize = 6;
  } else if (mode == DIFFUSIVITY) {
    deltat = static_cast<double>(nevery) * update->dt;
  } else if (mode == ONSAGER) {
    deltat = static_cast<double>(nevery) * update->dt;
    if (static_cast<bigint>(nspecies) * 3 > MAXSMALLINT)
      error->all(FLERR, "Too many species in fix ordern onsager");
    vecsize = 3 * nspecies;
  }

  if (mode == VISCOSITY || mode == THERMCOND) {
    memory->create(recdata, nrows, "fix/ordern:recdata");
    memory->create(data, vecsize, "fix/ordern:data");
    memory->create(simpf0, vecsize, "fix/ordern:simpf0");
    memory->create(simpf1, vecsize, "fix/ordern:simpf1");
    memory->create(samp, tnb, tnbe, sampsize, "fix/ordern:samp");
    memory->create(oldint, tnb, tnbe, vecsize, "fix/ordern:oldint");
    memory->create(rint, vecsize, "fix/ordern:rint");
  } else if (mode == DIFFUSIVITY) {
    memory->create(nchunk_species, nspecies, "fix/ordern:nchunk_species");
    memory->create(nmol_species, nspecies, "fix/ordern:nmol_species");
    memory->create(recvcounts3, nspecies, nprocs, "fix/ordern:recvcounts3");
    memory->create(my_nchunk, nspecies, "fix/ordern:my_nchunk");
    memory->create(my_chunk_start, nspecies, "fix/ordern:my_chunk_start");
    memory->create(my_species_offset, nspecies, "fix/ordern:my_species_offset");
    my_masstotal = new double *[nspecies];
    for (int s = 0; s < nspecies; s++) my_masstotal[s] = nullptr;

    memory->create(PosC_ii_local, tnb, tnbe, nspecies, "fix/ordern:PosC_ii_local");
    memory->create(PosC_iix_local, tnb, tnbe, nspecies, "fix/ordern:PosC_iix_local");
    memory->create(PosC_iiy_local, tnb, tnbe, nspecies, "fix/ordern:PosC_iiy_local");
    memory->create(PosC_iiz_local, tnb, tnbe, nspecies, "fix/ordern:PosC_iiz_local");
    if (me == 0) {
      memory->create(PosC_ii_global, tnb, tnbe, nspecies, "fix/ordern:PosC_ii_global");
      memory->create(PosC_iix_global, tnb, tnbe, nspecies, "fix/ordern:PosC_iix_global");
      memory->create(PosC_iiy_global, tnb, tnbe, nspecies, "fix/ordern:PosC_iiy_global");
      memory->create(PosC_iiz_global, tnb, tnbe, nspecies, "fix/ordern:PosC_iiz_global");
    }
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int s = 0; s < nspecies; s++) {
          PosC_ii_local[i][j][s] = 0.0;
          PosC_iix_local[i][j][s] = 0.0;
          PosC_iiy_local[i][j][s] = 0.0;
          PosC_iiz_local[i][j][s] = 0.0;
        }
  } else if (mode == ONSAGER) {
    memory->create(nchunk_species, nspecies, "fix/ordern:nchunk_species");
    memory->create(nmol_species, nspecies, "fix/ordern:nmol_species");
    memory->create(species_masstotal, nspecies, "fix/ordern:species_masstotal");
    memory->create(species_wpos_local, vecsize, "fix/ordern:species_wpos_local");
    memory->create(species_wpos_global, vecsize, "fix/ordern:species_wpos_global");
    memory->create(oldint, tnb, tnbe, vecsize, "fix/ordern:oldint");
    memory->create(rint, vecsize, "fix/ordern:rint");
    memory->create(PosC_ij, tnb, tnbe, nspecies, nspecies, "fix/ordern:PosC_ij");
    memory->create(PosC_ijx, tnb, tnbe, nspecies, nspecies, "fix/ordern:PosC_ijx");
    memory->create(PosC_ijy, tnb, tnbe, nspecies, nspecies, "fix/ordern:PosC_ijy");
    memory->create(PosC_ijz, tnb, tnbe, nspecies, nspecies, "fix/ordern:PosC_ijz");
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

  scalar_flag = 1;
  vector_flag = 0;
  extscalar = 0;

  nvalid_last = -1;
  nvalid = nextvalid();
  if (mode == VISCOSITY || mode == THERMCOND) modify->addstep_compute_all(nvalid);

  if (me == 0) {
    fp1 = fopen(filename1, "w");
    if (fp1 == nullptr)
      error->one(FLERR, "Cannot open fix ordern file {}: {}", filename1, utils::getsyserror());

    clearerr(fp1);
    if (title) fprintf(fp1, "%s\n", title);
    if (mode == DIFFUSIVITY) {
      fprintf(fp1, "#NOTE: MSDs should be divided by the number of molecules of species i (N_i).\n");
      fprintf(fp1,
              "#NOTE: MSDs have been divided by the factor 6 (or 2, i.e., MSD_x, MSD_y, and MSD_z).\n");
    } else if (mode == ONSAGER) {
      fprintf(fp1, "#NOTE: MSDs should be divided by the total number of molecules (N).\n");
      fprintf(fp1,
              "#NOTE: MSDs have been divided by the factor 6 (or 2, i.e., MSD_x, MSD_y, and MSD_z).\n");
    } else if (mode == VISCOSITY) {
      fprintf(fp1, "#NOTE: MSDs should be divided by the temperature.\n");
      fprintf(fp1,
              "#NOTE: MSDs have been divided by 2 or 10 (i.e., the viscosity computed from all "
              "components).\n");
      fprintf(fp1,
              "#Time\tMSD_xx\tMSD_yy\tMSD_zz\tMSD_xy\tMSD_xz\tMSD_yz\tMSD_off\tMSD_all\t"
              "MSD_bulkvisc\n");
    } else if (mode == THERMCOND) {
      fprintf(fp1, "#NOTE: MSDs should be divided by (temperature^2).\n");
      fprintf(fp1, "#NOTE: MSDs have been divided by 2.\n");
      fprintf(fp1, "#Time\tMSD_x\tMSD_y\tMSD_z\tMSD_all");
      if (flag_TCconv)
        fprintf(fp1, "\tMSDconvect_x\tMSDconvect_y\tMSDconvect_z\tMSDconvect_all");
      fprintf(fp1, "\n");
    }
    if (ferror(fp1)) error->one(FLERR, "Error in writing file header for fix ordern command");
    fflush(fp1);
    filepos1 = platform::ftell(fp1);
  }
  delete[] title;
  title = nullptr;
}

/* ---------------------------------------------------------------------- */

FixOrderN::~FixOrderN()
{
  if (fp1 && me == 0) fclose(fp1);
  delete[] filename1;
  delete[] format_user;
  delete[] title;
  delete[] idcompute;

  if (id_chunks) {
    for (int s = 0; s < nspecies; s++) delete[] id_chunks[s];
    delete[] id_chunks;
  }
  if (species_names) {
    for (int s = 0; s < nspecies; s++) delete[] species_names[s];
    delete[] species_names;
  }
  delete[] cchunks;

  if (my_masstotal) {
    for (int s = 0; s < nspecies; s++) memory->destroy(my_masstotal[s]);
    delete[] my_masstotal;
  }

  memory->destroy(recdata);
  memory->destroy(data);
  memory->destroy(simpf0);
  memory->destroy(simpf1);
  memory->destroy(samp);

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

  memory->destroy(species_masstotal);
  memory->destroy(species_wpos_local);
  memory->destroy(species_wpos_global);
  memory->destroy(PosC_ij);
  memory->destroy(PosC_ijx);
  memory->destroy(PosC_ijy);
  memory->destroy(PosC_ijz);

  memory->destroy(nsamp);
  memory->destroy(oldint);
  memory->destroy(rint);
  memory->destroy(nbe);
  memory->destroy(block_stride);
}

/* ---------------------------------------------------------------------- */

int FixOrderN::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

double FixOrderN::compute_scalar()
{
  return static_cast<double>(nvalid_last >= 0 ? nvalid_last : update->ntimestep);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::init()
{
  deltat = (mode == VISCOSITY || mode == THERMCOND) ? (2.0 * nevery * update->dt)
                                                    : (static_cast<double>(nevery) * update->dt);

  if (mode == VISCOSITY || mode == THERMCOND) {
    vcompute = modify->get_compute_by_id(idcompute);
    if (!vcompute) error->all(FLERR, "No compute ID for fix ordern command");
  } else {
    for (int s = 0; s < nspecies; s++) {
      cchunks[s] = dynamic_cast<ComputeChunkAtom *>(modify->get_compute_by_id(id_chunks[s]));
      if (!cchunks[s])
        error->all(FLERR, "Compute {} for fix ordern does not exist or is not chunk/atom",
                   id_chunks[s]);
    }
  }

  if (nvalid < update->ntimestep) nvalid = nextvalid();
  if (mode == VISCOSITY || mode == THERMCOND) modify->addstep_compute_all(nvalid);
}

/* ----------------------------------------------------------------------
   Partition each species' nchunk_species[s] chunks evenly across nprocs
------------------------------------------------------------------------- */

void FixOrderN::partition_chunks()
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
      error->one(FLERR, "Local chunk count overflow in fix ordern diffusivity");
    my_total_chunks += my_nchunk[s];
  }
  vecsize = 3 * MAX(1, my_total_chunks);
}

/* ----------------------------------------------------------------------
   Initialize static chunk counts, masses, and per-rank buffers once
------------------------------------------------------------------------- */

void FixOrderN::setup_chunks_once()
{
  for (int s = 0; s < nspecies; s++) {
    int nc = cchunks[s]->setup_chunks();
    cchunks[s]->compute_ichunk();
    if (nc <= 0)
      error->all(FLERR, "Chunk compute {} in fix ordern has zero chunks", id_chunks[s]);
    if (static_cast<bigint>(nc) * 3 > MAXSMALLINT)
      error->all(FLERR, "Chunk compute {} has too many chunks ({}) for MPI buffer indexing",
                 id_chunks[s], nc);
    if (restarted_state && nc != nchunk_species[s])
      error->all(FLERR, "Fix ordern restart error: change in chunk count for {}", id_chunks[s]);
    nchunk_species[s] = nc;
  }

  const int nlocal = atom->nlocal;
  const int *const mask = atom->mask;
  const int *const type = atom->type;
  const double *const mass = atom->mass;
  const double *const rmass = atom->rmass;

  // Verify that no atom is assigned to multiple species chunks simultaneously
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
      error->all(FLERR, "Atoms must not belong to multiple chunk computes in fix ordern");
  }

  if (mode == DIFFUSIVITY && !restarted_state) partition_chunks();

  ntotal_molecules = 0;
  for (int s = 0; s < nspecies; s++) {
    int nc = nchunk_species[s];
    double *massproc = nullptr;
    double *masstotal_all = nullptr;
    memory->create(massproc, nc, "fix/ordern:massproc");
    memory->create(masstotal_all, nc, "fix/ordern:masstotal_all");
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
      error->all(FLERR, "Chunk compute {} in fix ordern has zero populated chunks", id_chunks[s]);
    if (restarted_state && populated != nmol_species[s])
      error->all(FLERR, "Fix ordern restart error: change in populated molecules for {}",
                 id_chunks[s]);
    if (populated < nc && me == 0)
      error->warning(FLERR,
                     "Chunk compute {} has {} empty chunks; adding 'compress yes' to compute "
                     "chunk/atom is recommended",
                     id_chunks[s], static_cast<bigint>(nc) - populated);

    nmol_species[s] = populated;
    ntotal_molecules += populated;

    if (mode == ONSAGER) {
      if (unequal_mass)
        error->all(FLERR,
                   "Fix ordern onsager requires all molecules in chunk compute {} to have equal "
                   "mass",
                   id_chunks[s]);
      species_masstotal[s] = sum_mass;
    } else if (mode == DIFFUSIVITY) {
      memory->destroy(my_masstotal[s]);
      memory->create(my_masstotal[s], MAX(1, my_nchunk[s]), "fix/ordern:my_masstotal");
      my_masstotal[s][0] = 0.0;
      for (int m = 0; m < my_nchunk[s]; m++)
        my_masstotal[s][m] = masstotal_all[my_chunk_start[s] + m];
    }

    memory->destroy(massproc);
    memory->destroy(masstotal_all);
  }

  if (mode == DIFFUSIVITY) {
    int max_local = 0;
    MPI_Allreduce(&my_total_chunks, &max_local, 1, MPI_INT, MPI_MAX, world);
    if (max_local > CHUNK_WARN_THRESHOLD && me == 0)
      error->warning(FLERR,
                     "Fix ordern diffusivity is tracking up to {} chunks per MPI rank; memory "
                     "usage may be high",
                     max_local);

    memory->destroy(wpos_proc);
    memory->create(wpos_proc, 3 * MAX(1, max_nchunk), "fix/ordern:wpos_proc");

    if (!restarted_state) {
      memory->create(oldint, tnb, tnbe, vecsize, "fix/ordern:oldint");
      memory->create(rint, vecsize, "fix/ordern:rint");
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
      for (int k = 0; k < vecsize; k++) rint[k] = 0.0;
    }
  }

  chunks_initialized = 1;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::setup(int /*vflag*/)
{
  if (mode == DIFFUSIVITY || mode == ONSAGER) {
    if (!chunks_initialized) {
      setup_chunks_once();
    } else {
      for (int s = 0; s < nspecies; s++) {
        if (cchunks[s]->setup_chunks() != nchunk_species[s])
          error->all(FLERR, "Fix ordern chunk count for {} is not static", id_chunks[s]);
      }
    }
  }
  end_of_step();
}

/* ---------------------------------------------------------------------- */

void FixOrderN::end_of_step()
{
  bigint ntimestep = update->ntimestep;
  if (ntimestep < nvalid_last || ntimestep > nvalid)
    error->all(FLERR, "Invalid timestep reset for fix ordern");
  if (ntimestep != nvalid) return;
  nvalid_last = nvalid;
  invoke_sample(ntimestep);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::invoke_sample(bigint ntimestep)
{
  if ((mode == DIFFUSIVITY || mode == ONSAGER) && !chunks_initialized) setup_chunks_once();

  // Sample dynamical variables on all ranks before scheduling next step
  if (mode == VISCOSITY || mode == THERMCOND) {
    modify->clearstep_compute();
    bool already_invoked = (vcompute->invoked_flag & Compute::INVOKED_VECTOR) != 0;
    if (!already_invoked) {
      vcompute->compute_vector();
      vcompute->invoked_flag |= Compute::INVOKED_VECTOR;
    }
    const double *const cvector = vcompute->vector;
    for (int i = 0; i < nrows; i++) recdata[i] = cvector[i];

    nvalid += nevery;
    if (already_invoked)
      modify->addstep_compute_all(nvalid);
    else
      modify->addstep_compute(nvalid);
  } else {
    nvalid += nevery;
  }

  if (restart_continue) {
    restart_continue = 0;
    return;
  }

  // Collect per-species chunk COMs (diffusivity) or species COMs (onsager) across MPI ranks
  if (mode == DIFFUSIVITY) {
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
        error->all(FLERR, "Fix ordern chunk count for {} is not static", id_chunks[s]);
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
  } else if (mode == ONSAGER) {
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
        error->all(FLERR, "Fix ordern chunk count for {} is not static", id_chunks[s]);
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
        // N_s * R_COM,s = sum_{k=1}^{N_s} r_{k,s} for equal-mass molecules in species s
        double scale = static_cast<double>(nmol_species[s]) / species_masstotal[s];
        rint[3 * s] = species_wpos_global[3 * s] * scale;
        rint[3 * s + 1] = species_wpos_global[3 * s + 1] * scale;
        rint[3 * s + 2] = species_wpos_global[3 * s + 2] * scale;
      }
    }
  }

  if (count < 0) {
    count = 0;
    icount = 0;
  } else {
    icount++;
    if (mode == DIFFUSIVITY || mode == ONSAGER || (icount % 2 == 0)) count++;
  }

  // Self-diffusivity runs Order-N across all ranks; all other modes run on rank 0 only
  if (mode != DIFFUSIVITY && me != 0) return;

  if (mode == DIFFUSIVITY) {
    if (count == 0) {
      for (int i = 0; i < tnb; i++) {
        for (int k = 0; k < 3 * my_total_chunks; k++) oldint[i][tnbe - 1][k] = rint[k];
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int s = 0; s < nspecies; s++) {
            PosC_ii_local[i][j][s] = 0.0;
            PosC_iix_local[i][j][s] = 0.0;
            PosC_iiy_local[i][j][s] = 0.0;
            PosC_iiz_local[i][j][s] = 0.0;
          }
        }
      }
      return;
    }
  } else if (mode == ONSAGER) {
    if (count == 0) {
      for (int i = 0; i < tnb; i++) {
        for (int k = 0; k < vecsize; k++) oldint[i][tnbe - 1][k] = rint[k];
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int s1 = 0; s1 < nspecies; s1++)
            for (int s2 = 0; s2 < nspecies; s2++) {
              PosC_ij[i][j][s1][s2] = 0.0;
              PosC_ijx[i][j][s1][s2] = 0.0;
              PosC_ijy[i][j][s1][s2] = 0.0;
              PosC_ijz[i][j][s1][s2] = 0.0;
            }
        }
      }
      return;
    }
  } else if (mode == VISCOSITY) {
    if (count == 0 && icount == 0) {
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int k = 0; k < vecsize; k++) {
            oldint[i][j][k] = 0.0;
            samp[i][j][k] = 0.0;
          }
          samp[i][j][vecsize] = 0.0;
        }
    }
    data[6] = (recdata[0] + recdata[1] + recdata[2]) / 3.0;
    for (int i = 0; i < 3; i++) data[i] = recdata[i] - data[6];
    for (int i = 3; i < 6; i++) data[i] = recdata[i];
    sumP += data[6];
    numP += 1.0;
  } else if (mode == THERMCOND) {
    if (count == 0 && icount == 0) {
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int k = 0; k < vecsize; k++) {
            oldint[i][j][k] = 0.0;
            samp[i][j][k] = 0.0;
          }
        }
    }
    for (int i = 0; i < vecsize; i++) data[i] = recdata[i];
  }

  if (mode == VISCOSITY || mode == THERMCOND) {
    integrate();
    if ((icount % 2) == 1) return;
    if (count == 0) {
      for (int i = 0; i < tnb; i++)
        for (int k = 0; k < vecsize; k++) oldint[i][tnbe - 1][k] = rint[k];
      return;
    }
  }

  // Order-N multi-block update
  while (cnb < tnb && block_stride[cnb] > 0 && count >= block_stride[cnb]) cnb++;

  for (int i = 0; i < cnb; i++) {
    if (block_stride[i] > 0 && (count % block_stride[i]) == 0) {
      int cnbe = static_cast<int>(MIN(nbe[i], static_cast<bigint>(tnbe)));
      for (int j = tnbe - 1; j >= tnbe - cnbe; j--) {
        nsamp[i][j] += 1.0;
        if (mode == VISCOSITY || mode == THERMCOND) {
          for (int k = 0; k < vecsize; k++) {
            double dist = rint[k] - oldint[i][j][k];
            samp[i][j][k] += dist * dist;
            if (mode == VISCOSITY && k == vecsize - 1) samp[i][j][vecsize] += dist;
          }
        } else if (mode == DIFFUSIVITY) {
          for (int s = 0; s < nspecies; s++) {
            int offset = 3 * my_species_offset[s];
            double sx2 = 0.0, sy2 = 0.0, sz2 = 0.0;
            for (int m = 0; m < my_nchunk[s]; m++) {
              if (my_masstotal[s][m] <= 0.0) continue;
              int base = offset + 3 * m;
              double dx = oldint[i][j][base] - rint[base];
              double dy = oldint[i][j][base + 1] - rint[base + 1];
              double dz = oldint[i][j][base + 2] - rint[base + 2];
              sx2 += dx * dx;
              sy2 += dy * dy;
              sz2 += dz * dz;
            }
            PosC_iix_local[i][j][s] += sx2;
            PosC_iiy_local[i][j][s] += sy2;
            PosC_iiz_local[i][j][s] += sz2;
            PosC_ii_local[i][j][s] += sx2 + sy2 + sz2;
          }
        } else if (mode == ONSAGER) {
          for (int s1 = 0; s1 < nspecies; s1++) {
            double dx1 = oldint[i][j][3 * s1] - rint[3 * s1];
            double dy1 = oldint[i][j][3 * s1 + 1] - rint[3 * s1 + 1];
            double dz1 = oldint[i][j][3 * s1 + 2] - rint[3 * s1 + 2];
            for (int s2 = s1; s2 < nspecies; s2++) {
              double dx2 = dx1 * (oldint[i][j][3 * s2] - rint[3 * s2]);
              double dy2 = dy1 * (oldint[i][j][3 * s2 + 1] - rint[3 * s2 + 1]);
              double dz2 = dz1 * (oldint[i][j][3 * s2 + 2] - rint[3 * s2 + 2]);
              PosC_ijx[i][j][s1][s2] += dx2;
              PosC_ijy[i][j][s1][s2] += dy2;
              PosC_ijz[i][j][s1][s2] += dz2;
              PosC_ij[i][j][s1][s2] += dx2 + dy2 + dz2;
            }
          }
        }
      }

      nbe[i]++;

      int ntracked = (mode == DIFFUSIVITY) ? (3 * my_total_chunks) : vecsize;
      for (int j = 1; j < tnbe; j++) {
        for (int k = 0; k < ntracked; k++) oldint[i][j - 1][k] = oldint[i][j][k];
      }
      for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
    }
  }

  if (ntimestep % nfreq != 0) return;

  if (mode == DIFFUSIVITY)
    write_diffusivity();
  else if (mode == ONSAGER)
    write_onsager();
  else if (mode == VISCOSITY)
    write_viscosity();
  else if (mode == THERMCOND)
    write_thermcond();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderN::nextvalid()
{
  bigint nv = update->ntimestep;
  if (startstep > nv) nv = startstep;
  if (nv % nevery) nv = (nv / nevery) * nevery + nevery;
  return nv;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::integrate()
{
  if (icount == 0) {
    for (int i = 0; i < vecsize; i++) {
      rint[i] = 0.0;
      simpf0[i] = data[i];
    }
  } else if ((icount % 2) == 1) {
    for (int i = 0; i < vecsize; i++) simpf1[i] = data[i];
  } else {
    for (int i = 0; i < vecsize; i++) {
      rint[i] += deltat * (simpf0[i] + 4.0 * simpf1[i] + data[i]) / 6.0;
      simpf0[i] = data[i];
      simpf1[i] = 0.0;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_diffusivity()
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

  clearerr(fp1);
  (void) platform::fseek(fp1, filepos1);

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

  for (int i = 0; i < MIN(tnb, cnb); i++) {
    int cnbe = static_cast<int>(MIN(nbe[i] - 1, static_cast<bigint>(tnbe)));
    for (int j = 1; j <= cnbe; j++) {
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);
      for (int s = 0; s < nspecies; s++) {
        // TODO: Dividing by nmol_species[s] here would apply the 1/N_i prefactor directly in C++ once postprocessing is updated.
        if (flag_Dxyz) {
          fprintf(fp1, format, PosC_iix_global[i][tnbe - j][s] / nsamp[i][tnbe - j] / 2.0);
          fprintf(fp1, format, PosC_iiy_global[i][tnbe - j][s] / nsamp[i][tnbe - j] / 2.0);
          fprintf(fp1, format, PosC_iiz_global[i][tnbe - j][s] / nsamp[i][tnbe - j] / 2.0);
        }
        fprintf(fp1, format, PosC_ii_global[i][tnbe - j][s] / nsamp[i][tnbe - j] / 6.0);
      }
      fprintf(fp1, "\n");
    }
  }
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_onsager()
{
  if (me != 0) return;

  clearerr(fp1);
  (void) platform::fseek(fp1, filepos1);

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

  for (int i = 0; i < MIN(tnb, cnb); i++) {
    int cnbe = static_cast<int>(MIN(nbe[i] - 1, static_cast<bigint>(tnbe)));
    for (int j = 1; j <= cnbe; j++) {
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);
      for (int s1 = 0; s1 < nspecies; s1++) {
        for (int s2 = s1; s2 < nspecies; s2++) {
          // TODO: Dividing by ntotal_molecules here would apply the 1/N_tot prefactor directly in C++ once postprocessing is updated.
          if (flag_Dxyz) {
            fprintf(fp1, format, PosC_ijx[i][tnbe - j][s1][s2] / nsamp[i][tnbe - j] / 2.0);
            fprintf(fp1, format, PosC_ijy[i][tnbe - j][s1][s2] / nsamp[i][tnbe - j] / 2.0);
            fprintf(fp1, format, PosC_ijz[i][tnbe - j][s1][s2] / nsamp[i][tnbe - j] / 2.0);
          }
          fprintf(fp1, format, PosC_ij[i][tnbe - j][s1][s2] / nsamp[i][tnbe - j] / 6.0);
        }
      }
      fprintf(fp1, "\n");
    }
  }
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_viscosity()
{
  if (me != 0) return;

  clearerr(fp1);
  (void) platform::fseek(fp1, filepos1);

  double volume = domain->xprd * domain->yprd * domain->zprd;
  double coef = (volume / 2.0 / boltz) * (1.0 / nktv2p);
  double avgP = sumP / numP;

  for (int i = 0; i < MIN(tnb, cnb); i++) {
    int cnbe = static_cast<int>(MIN(nbe[i] - 1, static_cast<bigint>(tnbe)));
    for (int j = 1; j <= cnbe; j++) {
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      double totalall = 0.0;
      double totaloff = 0.0;
      for (int k = 0; k < 6; k++) {
        double stresscomp = coef * samp[i][tnbe - j][k] / nsamp[i][tnbe - j];
        if (k < 3) {
          fprintf(fp1, format, stresscomp * 3.0 / 4.0);
          totalall += stresscomp / 10.0;
        } else {
          fprintf(fp1, format, stresscomp);
          totalall += 2.0 * stresscomp / 10.0;
          totaloff += stresscomp / 3.0;
        }
      }
      fprintf(fp1, format, totaloff);
      fprintf(fp1, format, totalall);

      double intp2 = samp[i][tnbe - j][vecsize - 1] / nsamp[i][tnbe - j];
      double intp = samp[i][tnbe - j][vecsize] / nsamp[i][tnbe - j];
      double avgPt = avgP * time;
      double bulkvis = coef * (intp2 - 2.0 * intp * avgPt + avgPt * avgPt);
      fprintf(fp1, format, bulkvis);
      fprintf(fp1, "\n");
    }
  }
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_thermcond()
{
  if (me != 0) return;

  clearerr(fp1);
  (void) platform::fseek(fp1, filepos1);

  double volume = domain->xprd * domain->yprd * domain->zprd;
  double coef = 1.0 / volume / 2.0 / boltz;

  for (int i = 0; i < MIN(tnb, cnb); i++) {
    int cnbe = static_cast<int>(MIN(nbe[i] - 1, static_cast<bigint>(tnbe)));
    for (int j = 1; j <= cnbe; j++) {
      double time = static_cast<double>(j) * deltat * static_cast<double>(block_stride[i]);
      fprintf(fp1, format, time);

      double totalcond = 0.0;
      for (int k = 0; k < 3; k++) {
        double fluxcomp = coef * samp[i][tnbe - j][k] / nsamp[i][tnbe - j];
        fprintf(fp1, format, fluxcomp);
        totalcond += fluxcomp / 3.0;
      }
      fprintf(fp1, format, totalcond);

      if (flag_TCconv) {
        double totalconvcond = 0.0;
        for (int k = 3; k < 6; k++) {
          double fluxcomp = coef * samp[i][tnbe - j][k] / nsamp[i][tnbe - j];
          fprintf(fp1, format, fluxcomp);
          totalconvcond += fluxcomp / 3.0;
        }
        fprintf(fp1, format, totalconvcond);
      }
      fprintf(fp1, "\n");
    }
  }
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_restart(FILE *fp)
{
  if ((mode == DIFFUSIVITY || mode == ONSAGER) && !chunks_initialized) setup_chunks_once();

  bigint nsize = 6;    // mode, tnb, tnbe, count, icount, cnb
  nsize += static_cast<bigint>(tnb) + static_cast<bigint>(tnb) * tnbe;    // nbe, nsamp

  bigint total_nchunks = 0;
  if (mode == VISCOSITY || mode == THERMCOND) {
    nsize += 4;    // vecsize, sampsize, sumP, numP
    nsize += static_cast<bigint>(tnb) * tnbe * vecsize + vecsize;
    nsize += static_cast<bigint>(tnb) * tnbe * sampsize + static_cast<bigint>(3) * vecsize;
  } else if (mode == DIFFUSIVITY) {
    for (int s = 0; s < nspecies; s++) total_nchunks += nchunk_species[s];
    nsize += 1 + static_cast<bigint>(2) * nspecies;    // nspecies, nchunk_species, nmol_species
    nsize += static_cast<bigint>(4) * tnb * tnbe * nspecies;
    nsize += static_cast<bigint>(3) * tnb * tnbe * total_nchunks;
  } else if (mode == ONSAGER) {
    nsize += 1 + static_cast<bigint>(2) * nspecies;
    nsize += static_cast<bigint>(tnb) * tnbe * vecsize + vecsize;
    nsize += static_cast<bigint>(4) * tnb * tnbe * nspecies * nspecies;
  }

  bigint byte_size = nsize * static_cast<bigint>(sizeof(double));
  if (byte_size > RESTART_BYTE_LIMIT)
    error->all(FLERR, "Fix ordern restart state exceeds LAMMPS 1 GB global fix restart limit");

  // For sharded self-diffusivity, reduce PosC_ii and gather canonical oldint onto rank 0
  if (mode == DIFFUSIVITY) {
    int nreduce = tnb * tnbe * nspecies;
    MPI_Reduce(&PosC_ii_local[0][0][0], me == 0 ? &PosC_ii_global[0][0][0] : nullptr, nreduce,
               MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(&PosC_iix_local[0][0][0], me == 0 ? &PosC_iix_global[0][0][0] : nullptr, nreduce,
               MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(&PosC_iiy_local[0][0][0], me == 0 ? &PosC_iiy_global[0][0][0] : nullptr, nreduce,
               MPI_DOUBLE, MPI_SUM, 0, world);
    MPI_Reduce(&PosC_iiz_local[0][0][0], me == 0 ? &PosC_iiz_global[0][0][0] : nullptr, nreduce,
               MPI_DOUBLE, MPI_SUM, 0, world);
  }

  double *list = nullptr;
  if (me == 0) memory->create(list, static_cast<int>(nsize), "fix/ordern:restart_list");

  bigint n = 0;
  if (me == 0) {
    list[n++] = ubuf(mode).d;
    list[n++] = ubuf(tnb).d;
    list[n++] = ubuf(tnbe).d;
    list[n++] = ubuf(count).d;
    list[n++] = ubuf(icount).d;
    list[n++] = ubuf(cnb).d;
    for (int i = 0; i < tnb; i++) {
      list[n++] = ubuf(nbe[i]).d;
      for (int j = 0; j < tnbe; j++) list[n++] = nsamp[i][j];
    }
  }

  if (mode == VISCOSITY || mode == THERMCOND) {
    if (me == 0) {
      list[n++] = ubuf(vecsize).d;
      list[n++] = ubuf(sampsize).d;
      list[n++] = sumP;
      list[n++] = numP;
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < vecsize; k++) list[n++] = oldint[i][j][k];
      for (int k = 0; k < vecsize; k++) list[n++] = rint[k];
      for (int k = 0; k < vecsize; k++) {
        list[n++] = data[k];
        list[n++] = simpf0[k];
        list[n++] = simpf1[k];
      }
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < sampsize; k++) list[n++] = samp[i][j][k];
    }
  } else if (mode == DIFFUSIVITY) {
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

    // Gather each species' oldint in chunk-major order [chunk][tnb][tnbe][3]
    int *gcounts = nullptr;
    int *gdispls = nullptr;
    if (me == 0) {
      memory->create(gcounts, nprocs, "fix/ordern:gcounts");
      memory->create(gdispls, nprocs, "fix/ordern:gdispls");
    }
    int stride_chunk = tnb * tnbe * 3;
    for (int s = 0; s < nspecies; s++) {
      int sendcnt = my_nchunk[s] * stride_chunk;
      double *sendbuf = nullptr;
      memory->create(sendbuf, MAX(1, sendcnt), "fix/ordern:sendbuf");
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
  } else if (mode == ONSAGER) {
    if (me == 0) {
      list[n++] = ubuf(nspecies).d;
      for (int s = 0; s < nspecies; s++) {
        list[n++] = ubuf(nchunk_species[s]).d;
        list[n++] = ubuf(nmol_species[s]).d;
      }
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < vecsize; k++) list[n++] = oldint[i][j][k];
      for (int k = 0; k < vecsize; k++) list[n++] = rint[k];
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
  }

  if (me == 0) {
    int size = static_cast<int>(n * sizeof(double));
    fwrite(&size, sizeof(int), 1, fp);
    fwrite(list, sizeof(double), static_cast<size_t>(n), fp);
    memory->destroy(list);
  }
}

/* ---------------------------------------------------------------------- */

void FixOrderN::restart(char *buf)
{
  bigint n = 0;
  auto *list = reinterpret_cast<double *>(buf);

  int re_mode = static_cast<int>(ubuf(list[n++]).i);
  int re_tnb = static_cast<int>(ubuf(list[n++]).i);
  int re_tnbe = static_cast<int>(ubuf(list[n++]).i);
  if (re_mode != mode || re_tnb != tnb || re_tnbe != tnbe)
    error->all(FLERR, "Fix ordern: restart is not possible with different parameters");

  count = static_cast<bigint>(ubuf(list[n++]).i);
  icount = static_cast<bigint>(ubuf(list[n++]).i);
  cnb = static_cast<int>(ubuf(list[n++]).i);

  for (int i = 0; i < tnb; i++) {
    nbe[i] = static_cast<bigint>(ubuf(list[n++]).i);
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = list[n++];
  }

  if (mode == VISCOSITY || mode == THERMCOND) {
    vecsize = static_cast<int>(ubuf(list[n++]).i);
    sampsize = static_cast<int>(ubuf(list[n++]).i);
    sumP = list[n++];
    numP = list[n++];
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < vecsize; k++) oldint[i][j][k] = list[n++];
    for (int k = 0; k < vecsize; k++) rint[k] = list[n++];
    for (int k = 0; k < vecsize; k++) {
      data[k] = list[n++];
      simpf0[k] = list[n++];
      simpf1[k] = list[n++];
    }
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < sampsize; k++) samp[i][j][k] = list[n++];
  } else if (mode == DIFFUSIVITY) {
    int re_nspecies = static_cast<int>(ubuf(list[n++]).i);
    if (re_nspecies != nspecies)
      error->all(FLERR, "Fix ordern: restart error: change in the number of species");
    ntotal_molecules = 0;
    for (int s = 0; s < nspecies; s++) {
      nchunk_species[s] = static_cast<int>(ubuf(list[n++]).i);
      nmol_species[s] = static_cast<bigint>(ubuf(list[n++]).i);
      ntotal_molecules += nmol_species[s];
    }

    partition_chunks();
    memory->destroy(oldint);
    memory->destroy(rint);
    memory->create(oldint, tnb, tnbe, vecsize, "fix/ordern:oldint");
    memory->create(rint, vecsize, "fix/ordern:rint");
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
    for (int k = 0; k < vecsize; k++) rint[k] = 0.0;

    // Store accumulated global PosC_ii on rank 0 and 0.0 on other ranks so MPI_Reduce sums cleanly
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
  } else if (mode == ONSAGER) {
    int re_nspecies = static_cast<int>(ubuf(list[n++]).i);
    if (re_nspecies != nspecies)
      error->all(FLERR, "Fix ordern: restart error: change in the number of species");
    ntotal_molecules = 0;
    for (int s = 0; s < nspecies; s++) {
      nchunk_species[s] = static_cast<int>(ubuf(list[n++]).i);
      nmol_species[s] = static_cast<bigint>(ubuf(list[n++]).i);
      ntotal_molecules += nmol_species[s];
    }
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < vecsize; k++) oldint[i][j][k] = list[n++];
    for (int k = 0; k < vecsize; k++) rint[k] = list[n++];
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

  bigint ntimestep = update->ntimestep;
  if ((ntimestep % nevery) == 0) restart_continue = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderN::memory_usage()
{
  double bytes = 0.0;
  bytes += static_cast<double>(tnb) * 2.0 * sizeof(bigint);
  bytes += static_cast<double>(tnb) * tnbe * sizeof(double);
  if (oldint) bytes += static_cast<double>(tnb) * tnbe * vecsize * sizeof(double);
  if (rint) bytes += static_cast<double>(vecsize) * sizeof(double);

  if (mode == VISCOSITY || mode == THERMCOND) {
    bytes += static_cast<double>(nrows + 3 * vecsize) * sizeof(double);
    bytes += static_cast<double>(tnb) * tnbe * sampsize * sizeof(double);
  } else if (mode == DIFFUSIVITY) {
    bytes += static_cast<double>(3 * MAX(1, max_nchunk)) * sizeof(double);
    bytes += static_cast<double>(my_total_chunks) * sizeof(double);
    bytes += static_cast<double>(4) * tnb * tnbe * nspecies * sizeof(double);
    if (me == 0) bytes += static_cast<double>(4) * tnb * tnbe * nspecies * sizeof(double);
  } else if (mode == ONSAGER) {
    bytes += static_cast<double>(nspecies + 2 * vecsize) * sizeof(double);
    bytes += static_cast<double>(4) * tnb * tnbe * nspecies * nspecies * sizeof(double);
  }
  return bytes;
}
