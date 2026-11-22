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

#include "fix_ordern.h"

#include "citeme.h"
#include "error.h"
#include "force.h"
#include "memory.h"
#include "modify.h"
#include "platform.h"
#include "update.h"

#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

static constexpr bigint RESTART_BYTE_LIMIT = (static_cast<bigint>(1) << 30);

static const char cite_fix_ordern[] =
    "fix ordern/* commands: https://doi.org/10.1021/acs.jcim.8b00939\n\n"
    "@Article{Jamali2019,\n"
    " author = {Jamali, Seyed Hossein and Wolff, Ludger and Becker, Tim M. and de Groen, "
    "Mari{\\\"e}tte and Ramdin, Mahinder and Hartkamp, Remco and Bardow, Andr{\\'e} and "
    "Vlugt, Thijs J. H. and Moultos, Othonas A.},\n"
    " title = {{OCTP}: A Tool for On-the-Fly Calculation of Transport Properties of Fluids with "
    "the Order-$n$ Algorithm in {LAMMPS}},\n"
    " journal = {J. Chem. Inf. Model.},\n"
    " year = {2019},\n"
    " volume = {59},\n"
    " number = {4},\n"
    " pages = {1290--1294},\n"
    " doi = {10.1021/acs.jcim.8b00939}\n"
    "}\n\n";

/* ---------------------------------------------------------------------- */

FixOrderN::FixOrderN(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), id_inputs(nullptr), filename1(nullptr), format(nullptr),
    format_user(nullptr), title(nullptr), fp1(nullptr), nbe(nullptr), block_stride(nullptr),
    nsamp(nullptr), oldint(nullptr), rint(nullptr), data(nullptr), simpf0(nullptr), simpf1(nullptr)
{
  if (lmp->citeme) lmp->citeme->add(cite_fix_ordern);
  if (narg < 6) utils::missing_cmd_args(FLERR, std::string("fix ") + style, error);

  MPI_Comm_rank(world, &me);
  MPI_Comm_size(world, &nprocs);

  restart_global = 1;
  dynamic_group_allow = 0;
  scalar_flag = 1;
  vector_flag = 0;
  extscalar = 0;

  style_tag = 0;
  use_simpson = false;
  all_ranks_ordern = false;
  startstep = 0;
  tnb = ORDERN_NB;
  tnbe = ORDERN_NBE;
  vecsize = 0;
  restart_continue = 0;
  nvalid = 0;
  nvalid_last = -1;
  deltat = 0.0;
  boltz = force->boltz;
  nktv2p = force->nktv2p;
  filepos1 = 0;
  format = (char *) " %g";
  count = -1;
  icount = 0;
  cnb = 1;

  nevery = utils::inumeric(FLERR, arg[3], false, lmp);
  nfreq = utils::bnumeric(FLERR, arg[4], false, lmp);
  global_freq = nevery;

  // Collect leading c_ID compute inputs starting at arg[5]
  nvalues = 0;
  int iarg = 5;
  while (iarg < narg && strncmp(arg[iarg], "c_", 2) == 0) {
    if (strchr(arg[iarg], '['))
      error->all(FLERR, "All components of compute {} are required for fix {}", arg[iarg], style);
    nvalues++;
    iarg++;
  }
  if (nvalues == 0) error->all(FLERR, "Incorrect number of compute inputs for fix {}", style);

  id_inputs = new char *[nvalues];
  for (int i = 0; i < nvalues; i++) id_inputs[i] = utils::strdup(&arg[5 + i][2]);
  iarg_options = iarg;
}

/* ---------------------------------------------------------------------- */

FixOrderN::~FixOrderN()
{
  if (fp1 && me == 0) fclose(fp1);

  if (id_inputs) {
    for (int i = 0; i < nvalues; i++) delete[] id_inputs[i];
    delete[] id_inputs;
  }

  delete[] filename1;
  delete[] format_user;
  delete[] title;

  memory->destroy(data);
  memory->destroy(simpf0);
  memory->destroy(simpf1);
  memory->destroy(nsamp);
  memory->destroy(oldint);
  memory->destroy(rint);
  memory->destroy(nbe);
  memory->destroy(block_stride);
}

/* ---------------------------------------------------------------------- */

bool FixOrderN::parse_common_keyword(int narg, char **arg, int &iarg)
{
  if (strcmp(arg[iarg], "file") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} file", style), error);
    delete[] filename1;
    filename1 = utils::strdup(arg[iarg + 1]);
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "start") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} start", style), error);
    startstep = utils::bnumeric(FLERR, arg[iarg + 1], false, lmp);
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "format") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} format", style), error);
    delete[] format_user;
    format_user = utils::strdup(std::string(" ") + arg[iarg + 1]);
    format = format_user;
    iarg += 2;
    return true;
  }
  if (strcmp(arg[iarg], "title") == 0) {
    if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, fmt::format("fix {} title", style), error);
    delete[] title;
    title = utils::strdup(arg[iarg + 1]);
    iarg += 2;
    return true;
  }
  return false;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::init_ordern_base(const char *default_file, const char *static_header)
{
  if (!filename1) filename1 = utils::strdup(default_file);

  if (nevery <= 0 || nfreq <= 0 || startstep < 0 || tnb < 1 || tnbe < 2)
    error->all(FLERR, "Illegal numeric parameter in fix {}", style);

  bigint sample_period = use_simpson ? (static_cast<bigint>(2) * nevery) : nevery;
  if (nfreq % sample_period != 0)
    error->all(FLERR, "Fix {} requires {} to be a factor of nfreq", style,
               use_simpson ? "2*nevery" : "nevery");
  if (startstep % nevery != 0)
    error->all(FLERR, "Fix {} requires nevery to be a factor of start", style);

  deltat = static_cast<double>(sample_period) * update->dt;
  boltz = force->boltz;
  nktv2p = force->nktv2p;

  // Precompute exact 64-bit integer block strides tnbe^i (0 marks strides above MAXBIGINT)
  memory->create(block_stride, tnb, "ordern:block_stride");
  block_stride[0] = 1;
  for (int i = 1; i < tnb; i++) {
    if (block_stride[i - 1] > 0 && block_stride[i - 1] <= MAXBIGINT / tnbe)
      block_stride[i] = block_stride[i - 1] * tnbe;
    else
      block_stride[i] = 0;
  }

  memory->create(nsamp, tnb, tnbe, "ordern:nsamp");
  memory->create(nbe, tnb, "ordern:nbe");
  for (int i = 0; i < tnb; i++) {
    nbe[i] = 1;
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = 0.0;
  }

  nvalid_last = -1;
  nvalid = nextvalid();

  if (me == 0) {
    fp1 = fopen(filename1, "w");
    if (fp1 == nullptr)
      error->one(FLERR, "Cannot open fix {} file {}: {}", style, filename1, utils::getsyserror());

    clearerr(fp1);
    if (title) fprintf(fp1, "%s\n", title);
    if (static_header && static_header[0] != '\0') fprintf(fp1, "%s", static_header);
    if (ferror(fp1))
      error->one(FLERR, "Error writing file header for fix {}: {}", style, utils::getsyserror());
    fflush(fp1);
    filepos1 = platform::ftell(fp1);
  }
  delete[] title;
  title = nullptr;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::allocate_ordern_vectors(int vsize)
{
  vecsize = vsize;
  memory->destroy(oldint);
  memory->destroy(rint);
  memory->create(oldint, tnb, tnbe, vecsize, "ordern:oldint");
  memory->create(rint, vecsize, "ordern:rint");
  for (int i = 0; i < tnb; i++)
    for (int j = 0; j < tnbe; j++)
      for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
  for (int k = 0; k < vecsize; k++) rint[k] = 0.0;

  if (use_simpson) {
    memory->destroy(data);
    memory->destroy(simpf0);
    memory->destroy(simpf1);
    memory->create(data, vecsize, "ordern:data");
    memory->create(simpf0, vecsize, "ordern:simpf0");
    memory->create(simpf1, vecsize, "ordern:simpf1");
    for (int k = 0; k < vecsize; k++) {
      data[k] = 0.0;
      simpf0[k] = 0.0;
      simpf1[k] = 0.0;
    }
  }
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
{ return static_cast<double>(nvalid_last >= 0 ? nvalid_last : update->ntimestep); }

/* ---------------------------------------------------------------------- */

void FixOrderN::init()
{
  bigint sample_period = use_simpson ? (static_cast<bigint>(2) * nevery) : nevery;
  deltat = static_cast<double>(sample_period) * update->dt;
  boltz = force->boltz;
  nktv2p = force->nktv2p;
  if (nvalid < update->ntimestep) nvalid = nextvalid();
}

/* ---------------------------------------------------------------------- */

void FixOrderN::setup(int /*vflag*/)
{ end_of_step(); }

/* ---------------------------------------------------------------------- */

void FixOrderN::end_of_step()
{
  bigint ntimestep = update->ntimestep;
  if (ntimestep < nvalid_last || ntimestep > nvalid)
    error->all(FLERR, "Invalid timestep reset for fix {}", style);
  if (ntimestep != nvalid) return;
  nvalid_last = nvalid;
  invoke_sample(ntimestep);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::invoke_sample(bigint ntimestep)
{
  sample_step();

  if (restart_continue) {
    restart_continue = 0;
    return;
  }

  if (count < 0) {
    count = 0;
    icount = 0;
  } else {
    if (icount == MAXBIGINT || count == MAXBIGINT) return;
    icount++;
    if (!use_simpson || (icount % 2 == 0)) count++;
  }

  if (!all_ranks_ordern && me != 0) return;

  if (use_simpson) {
    if (count == 0 && icount == 0) {
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++) {
          nsamp[i][j] = 0.0;
          for (int k = 0; k < vecsize; k++) oldint[i][j][k] = 0.0;
        }
      reset_zero_buffers();
    }
    prepare_simpson_data();
    integrate();
    if ((icount % 2) == 1) return;
    if (count == 0) {
      for (int i = 0; i < tnb; i++)
        for (int k = 0; k < vecsize; k++) oldint[i][tnbe - 1][k] = rint[k];
      return;
    }
  } else {
    if (count == 0) {
      const int ntracked = MIN(MAX(tracked_vecsize(), 0), vecsize);
      for (int i = 0; i < tnb; i++) {
        for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
        for (int j = 0; j < tnbe; j++) nsamp[i][j] = 0.0;
      }
      reset_zero_buffers();
      return;
    }
  }

  while (cnb < tnb && block_stride[cnb] > 0 && count >= block_stride[cnb]) cnb++;

  const int max_block = MIN(cnb, tnb);
  const int ntracked = MIN(MAX(tracked_vecsize(), 0), vecsize);
  for (int i = 0; i < max_block; i++) {
    if (block_stride[i] > 0 && (count % block_stride[i]) == 0) {
      const int cnbe =
          static_cast<int>(MIN(MAX(nbe[i], static_cast<bigint>(0)), static_cast<bigint>(tnbe)));
      for (int j = tnbe - 1; j >= tnbe - cnbe; j--) {
        nsamp[i][j] += 1.0;
        accumulate_correlation(i, j);
      }
      if (nbe[i] <= tnbe) nbe[i]++;
      for (int j = 1; j < tnbe; j++)
        for (int k = 0; k < ntracked; k++) oldint[i][j - 1][k] = oldint[i][j][k];
      for (int k = 0; k < ntracked; k++) oldint[i][tnbe - 1][k] = rint[k];
    }
  }

  if (ntimestep % nfreq == 0) write_output();
}

/* ---------------------------------------------------------------------- */

bigint FixOrderN::nextvalid() const
{
  bigint nv = update->ntimestep;
  if (startstep > nv) nv = startstep;
  bigint rem = nv % nevery;
  if (rem != 0) {
    bigint delta = nevery - rem;
    if (nv > MAXBIGINT - delta) return MAXBIGINT;
    nv += delta;
  }
  return nv;
}

/* ---------------------------------------------------------------------- */

void FixOrderN::advance_nvalid()
{ nvalid = (nvalid <= MAXBIGINT - nevery) ? (nvalid + nevery) : MAXBIGINT; }

/* ---------------------------------------------------------------------- */

int FixOrderN::active_block_elements(int iblock) const
{
  if (iblock < 0 || iblock >= tnb || block_stride[iblock] <= 0) return 0;
  bigint active = nbe[iblock] - 1;
  if (active <= 0) return 0;
  return static_cast<int>(MIN(active, static_cast<bigint>(tnbe)));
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

void FixOrderN::begin_file_rewrite()
{
  clearerr(fp1);
  (void) platform::fseek(fp1, filepos1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::finish_file_rewrite()
{
  fflush(fp1);
  bigint fileend1 = platform::ftell(fp1);
  if (fileend1 > 0) (void) platform::ftruncate(fp1, fileend1);
}

/* ---------------------------------------------------------------------- */

void FixOrderN::write_restart(FILE *fp)
{
  bigint nsize = 6 + static_cast<bigint>(tnb) + static_cast<bigint>(tnb) * tnbe;
  if (!all_ranks_ordern) {
    nsize += 1 + static_cast<bigint>(tnb) * tnbe * vecsize + vecsize;
    if (use_simpson) nsize += static_cast<bigint>(3) * vecsize;
  }
  nsize += child_restart_size();

  bigint byte_size = nsize * static_cast<bigint>(sizeof(double));
  if (byte_size > RESTART_BYTE_LIMIT)
    error->all(FLERR, "Fix {} restart state exceeds LAMMPS 1 GB global fix restart limit", style);

  double *list = nullptr;
  if (me == 0) memory->create(list, static_cast<int>(nsize), "ordern:restart_list");

  bigint n = 0;
  if (me == 0) {
    list[n++] = ubuf(style_tag).d;
    list[n++] = ubuf(tnb).d;
    list[n++] = ubuf(tnbe).d;
    list[n++] = ubuf(count).d;
    list[n++] = ubuf(icount).d;
    list[n++] = ubuf(cnb).d;
    for (int i = 0; i < tnb; i++) {
      list[n++] = ubuf(nbe[i]).d;
      for (int j = 0; j < tnbe; j++) list[n++] = nsamp[i][j];
    }
    if (!all_ranks_ordern) {
      list[n++] = ubuf(vecsize).d;
      for (int i = 0; i < tnb; i++)
        for (int j = 0; j < tnbe; j++)
          for (int k = 0; k < vecsize; k++) list[n++] = oldint[i][j][k];
      for (int k = 0; k < vecsize; k++) list[n++] = rint[k];
      if (use_simpson) {
        for (int k = 0; k < vecsize; k++) {
          list[n++] = data[k];
          list[n++] = simpf0[k];
          list[n++] = simpf1[k];
        }
      }
    }
  }

  pack_child_restart(list, n);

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

  int re_tag = static_cast<int>(ubuf(list[n++]).i);
  int re_tnb = static_cast<int>(ubuf(list[n++]).i);
  int re_tnbe = static_cast<int>(ubuf(list[n++]).i);
  if (re_tag != style_tag || re_tnb != tnb || re_tnbe != tnbe)
    error->all(FLERR, "Fix {}: restart is not possible with different parameters", style);

  count = static_cast<bigint>(ubuf(list[n++]).i);
  icount = static_cast<bigint>(ubuf(list[n++]).i);
  cnb = static_cast<int>(ubuf(list[n++]).i);
  if (count < -1 || icount < 0 || cnb < 1 || cnb > tnb)
    error->all(FLERR, "Fix {}: corrupted Order-n counter in restart file", style);

  for (int i = 0; i < tnb; i++) {
    nbe[i] = static_cast<bigint>(ubuf(list[n++]).i);
    if (nbe[i] < 1) error->all(FLERR, "Fix {}: corrupted block element count in restart", style);
    if (nbe[i] > tnbe + 1) nbe[i] = tnbe + 1;
    for (int j = 0; j < tnbe; j++) nsamp[i][j] = list[n++];
  }

  if (!all_ranks_ordern) {
    int re_vecsize = static_cast<int>(ubuf(list[n++]).i);
    if (re_vecsize != vecsize) error->all(FLERR, "Fix {}: restart vector size mismatch", style);
    for (int i = 0; i < tnb; i++)
      for (int j = 0; j < tnbe; j++)
        for (int k = 0; k < vecsize; k++) oldint[i][j][k] = list[n++];
    for (int k = 0; k < vecsize; k++) rint[k] = list[n++];
    if (use_simpson) {
      for (int k = 0; k < vecsize; k++) {
        data[k] = list[n++];
        simpf0[k] = list[n++];
        simpf1[k] = list[n++];
      }
    }
  }

  unpack_child_restart(list, n);

  if ((update->ntimestep % nevery) == 0) restart_continue = 1;
}

/* ---------------------------------------------------------------------- */

double FixOrderN::memory_usage()
{
  double bytes = 0.0;
  bytes += static_cast<double>(tnb) * 2.0 * sizeof(bigint);
  bytes += static_cast<double>(tnb) * tnbe * sizeof(double);
  if (oldint) bytes += static_cast<double>(tnb) * tnbe * vecsize * sizeof(double);
  if (rint) bytes += static_cast<double>(vecsize) * sizeof(double);
  if (use_simpson && data) bytes += static_cast<double>(3 * vecsize) * sizeof(double);
  bytes += child_memory_usage();
  return bytes;
}
