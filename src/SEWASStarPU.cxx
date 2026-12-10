/*
  SeWaS
  Copyright (C) 2018  ANEO

  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU Affero General Public License as published
  by the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU Affero General Public License for more details.

  You should have received a copy of the GNU Affero General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.
==============================================================================*/

#include "SEWASStarPU.hxx"

#ifdef SEWAS_WITH_STARPU

#include <algorithm>
#include <cstring>

#include "ExecutionContext.hxx"
#include "HaloManager.hxx"
#include "LinearSeismicWaveModel.hxx"
#include "LogManager.hxx"
#include "Mesh3DPartitioning.hxx"

namespace {
struct starpu_codelet
makeCodelet(void (*func)(void*[], void*), const char* name)
{
  struct starpu_codelet cl;
  memset(&cl, 0, sizeof(cl));
  cl.cpu_funcs[0] = func;
  cl.cpu_funcs_name[0] = name;
  cl.nbuffers = 0;
  return cl;
}

/* Clamp into StarPU's currently valid priority range: the active scheduling
 * policy may support only a single priority level (or a narrower range than
 * MinimumCommunicationPriorityEvaluator's raw output), and starpu_task_insert
 * gives no other feedback for an out-of-range value. */
int
clampPriority(const int priority) noexcept
{
  const int minPrio = starpu_sched_get_min_priority();
  const int maxPrio = starpu_sched_get_max_priority();
  return (std::max)(minPrio, (std::min)(maxPrio, priority));
}
}

SEWASStarPU* SEWASStarPU::pInstance_ = nullptr;

SEWASStarPU*
SEWASStarPU::getInstance(const int nt,
                         const int nxx,
                         const int nyy,
                         const int nzz,
                         const bool aggregateFields,
                         const int patchSize)
{
  if (nullptr == pInstance_) {
    pInstance_ = new SEWASStarPU(nt, nxx, nyy, nzz, aggregateFields, patchSize);
  }
  return pInstance_;
}

void
SEWASStarPU::releaseInstance()
{
  if (pInstance_) {
    delete pInstance_;
    pInstance_ = nullptr;
  }
}

void
SEWASStarPU::init(SEWASParameterManager& pm)
{
  struct starpu_conf conf;
  starpu_conf_init(&conf);
  conf.ncpus = pm.nthreads();

  int status = starpu_init(&conf);
  if (status != 0) {
    LOG(SWS::LOG_CRITICAL, "starpu_init failed with status {}", status);
    exit(SWS::OBJECT_CREATION_FAILURE);
  }

  /* MPI is already initialized by ExecutionContext::init(); StarPU-MPI must not
   * re-initialize it -- same ownership model SEWASPaRSEC::init() follows for PaRSEC. */
  status = starpu_mpi_init_comm(&pm.argc(), &pm.argv(), 0, MPI_COMM_WORLD);
  if (status != 0) {
    LOG(SWS::LOG_CRITICAL, "starpu_mpi_init_comm failed with status {}", status);
    exit(SWS::OBJECT_CREATION_FAILURE);
  }
}

void
SEWASStarPU::finalize()
{
  starpu_mpi_shutdown();
  starpu_shutdown();
}

starpu_mpi_tag_t
SEWASStarPU::makeTag(const bool isStress,
                     const int comp,
                     const int ts,
                     const int ii,
                     const int jj,
                     const int kk,
                     const SWS::Locations l) const noexcept
{
  int64_t t = isStress ? 1 : 0;
  t = t * 8 + comp;
  t = t * SWS::NB_LOCATIONS + l;
  t = t * nxx_ + ii;
  t = t * nyy_ + jj;
  t = t * nzz_ + kk;
  t = t * (nt_ + 1) + ts;
  return (starpu_mpi_tag_t)t;
}

bool
SEWASStarPU::neighborCoords(const int ii,
                            const int jj,
                            const int kk,
                            const SWS::Locations l,
                            int& nii,
                            int& njj,
                            int& nkk) const noexcept
{
  nii = ii;
  njj = jj;
  nkk = kk;

  switch (l) {
    case SWS::LEFT:
      if (ii <= 0) return false;
      nii = ii - 1;
      break;
    case SWS::RIGHT:
      if (ii >= nxx_ - 1) return false;
      nii = ii + 1;
      break;
    case SWS::BACKWARD:
      if (jj <= 0) return false;
      njj = jj - 1;
      break;
    case SWS::FORWARD:
      if (jj >= nyy_ - 1) return false;
      njj = jj + 1;
      break;
    case SWS::BOTTOM:
      if (kk <= 0) return false;
      nkk = kk - 1;
      break;
    case SWS::TOP:
      if (kk >= nzz_ - 1) return false;
      nkk = kk + 1;
      break;
    default:
      LOG(SWS::LOG_ERROR,
          "Unknown location {} requested within SEWASStarPU::neighborCoords()",
          static_cast<int>(l));
      return false;
  }

  return true;
}

template<typename H>
void
SEWASStarPU::buildSendTargets(H& target, const H& send, const H& receive, const int ncomp) const noexcept
{
  target = send;
  for (int c = 0; c < ncomp; c++) {
    for (int ii = 0; ii < nxx_; ii++) {
      for (int jj = 0; jj < nyy_; jj++) {
        for (int kk = 0; kk < nzz_; kk++) {
          if (Mesh3DPartitioning::rank_of(ii, jj, kk) != rank_)
            continue;

          for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
            int nii, njj, nkk;
            if (!neighborCoords(ii, jj, kk, l, nii, njj, nkk) ||
                Mesh3DPartitioning::rank_of(nii, njj, nkk) != rank_) {
              continue;
            }
            target(c)(ii % lnxx_, jj % lnyy_, kk % lnzz_)(l) =
              receive(c)(nii % lnxx_, njj % lnyy_, nkk % lnzz_)(opposite(l));
          }
        }
      }
    }
  }
}

SWS::Locations
SEWASStarPU::opposite(const SWS::Locations l) noexcept
{
  switch (l) {
    case SWS::LEFT:
      return SWS::RIGHT;
    case SWS::RIGHT:
      return SWS::LEFT;
    case SWS::BACKWARD:
      return SWS::FORWARD;
    case SWS::FORWARD:
      return SWS::BACKWARD;
    case SWS::BOTTOM:
      return SWS::TOP;
    case SWS::TOP:
      return SWS::BOTTOM;
    default:
      LOG(SWS::LOG_ERROR, "Unknown location {} requested within SEWASStarPU::opposite()", static_cast<int>(l));
      return SWS::NB_LOCATIONS;
  }
}

template<typename H>
void
SEWASStarPU::buildArenas(H (&halo)[2], const int ncomp, std::vector<HaloMessage>& messages)
{
  auto* pHaloManager = HaloManager::getInstance();
  const bool isStress = (ncomp == SWS::NB_STRESS_FIELD_COMPONENTS);

  for (int c = 0; c < ncomp; c++) {
    for (auto u : { SEND, RECEIVE }) {
      halo[u](c).resize(lnxx_, lnyy_, lnzz_);
    }
  }

  auto allocate = [this](const size_t n) {
    auto* p = new SWS::RealType[n](); // zero-initialized: boundary faces are never written
    allocations_.push_back(p);
    return p;
  };

  auto registerVector = [](SWS::RealType* p, const size_t n) {
    starpu_data_handle_t h;
    starpu_vector_data_register(&h, STARPU_MAIN_RAM, (uintptr_t)p, n, sizeof(SWS::RealType));
    return h;
  };

  for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
    /* Local tiles whose l-face borders another rank, in (ii, jj, kk) loop order. The rank
     * on the other side lists its own opposite faces in the same in-face order, so the t-th
     * tile here and there are neighbors and both sides cut identical patches. With the block
     * distribution all of them face one neighbor rank. */
    struct FaceTile
    {
      int ii, jj, kk, nrank;
    };
    std::vector<FaceTile> crossRank;

    for (int ii = 0; ii < nxx_; ii++) {
      for (int jj = 0; jj < nyy_; jj++) {
        for (int kk = 0; kk < nzz_; kk++) {
          if (Mesh3DPartitioning::rank_of(ii, jj, kk) != rank_)
            continue;

          const int lii = ii % lnxx_, ljj = jj % lnyy_, lkk = kk % lnzz_;
          const auto hsize = pHaloManager->getHaloSize(l, lii, ljj, lkk);

          int nii, njj, nkk;
          const bool hasNeighbor = neighborCoords(ii, jj, kk, l, nii, njj, nkk);
          const int nrank = hasNeighbor ? Mesh3DPartitioning::rank_of(nii, njj, nkk) : rank_;
          if (nrank != rank_) {
            crossRank.push_back({ ii, jj, kk, nrank });
            continue;
          }

          for (auto u : { SEND, RECEIVE }) {
            auto* base = allocate(ncomp * hsize);
            for (int c = 0; c < ncomp; c++) {
              halo[u](c)(lii, ljj, lkk)(l) = base + c * hsize;
            }
          }
        }
      }
    }

    for (size_t first = 0; first < crossRank.size(); first += patchSize_) {
      const size_t K = (std::min)((size_t)patchSize_, crossRank.size() - first);
      const auto& t0 = crossRank[first];
      // Tiles are uniform, so every tile of the patch has the same face size.
      const auto hsize = pHaloManager->getHaloSize(l, t0.ii % lnxx_, t0.jj % lnyy_, t0.kk % lnzz_);

      SWS::RealType* base[2];
      for (auto u : { SEND, RECEIVE }) {
        base[u] = allocate(ncomp * K * hsize);
        for (size_t t = 0; t < K; t++) {
          const auto& ft = crossRank[first + t];
          for (int c = 0; c < ncomp; c++) {
            halo[u](c)(ft.ii % lnxx_, ft.jj % lnyy_, ft.kk % lnzz_)(l) = base[u] + (c * K + t) * hsize;
          }
        }
      }

      const int nmsg = aggregateFields_ ? 1 : ncomp;
      const size_t count = (ncomp / nmsg) * K * hsize;
      for (int m = 0; m < nmsg; m++) {
        HaloMessage msg;
        msg.nrank = t0.nrank;
        msg.ii = t0.ii;
        msg.jj = t0.jj;
        msg.kk = t0.kk;
        msg.l = l;
        msg.comp = m;
        msg.count = count;
        msg.send = registerVector(base[SEND] + m * count, count);
        msg.recv = registerVector(base[RECEIVE] + m * count, count);
        messages.push_back(msg);
      }
    }
  }

  size_t bytes = 0;
  for (const auto& m : messages)
    bytes += m.count * sizeof(SWS::RealType);
  LOG(SWS::LOG_INFO,
      "{} halo: {} cross-rank messages per exchange, {} bytes each on average (fields: {}, K: {})",
      isStress ? "Stress" : "Velocity",
      messages.size(),
      messages.empty() ? 0 : bytes / messages.size(),
      aggregateFields_,
      patchSize_);
}

void
SEWASStarPU::destroyArenas()
{
  for (auto* messages : { &vMessages_, &sMessages_ }) {
    for (auto& m : *messages) {
      starpu_data_unregister(m.send);
      starpu_data_unregister(m.recv);
    }
    messages->clear();
  }

  for (auto* p : allocations_)
    delete[] p;
  allocations_.clear();
}

void
SEWASStarPU::exchangeHalo(const bool isStress, const std::vector<HaloMessage>& messages, const int ts) const
{
  for (const auto& m : messages) {
    int nii, njj, nkk;
    neighborCoords(m.ii, m.jj, m.kk, m.l, nii, njj, nkk);

    const auto outTag = makeTag(isStress, m.comp, ts, m.ii, m.jj, m.kk, m.l);
    starpu_mpi_isend_detached(m.send, m.nrank, outTag, MPI_COMM_WORLD, nullptr, nullptr);

    const auto inTag = makeTag(isStress, m.comp, ts, nii, njj, nkk, opposite(m.l));
    starpu_mpi_irecv_detached(m.recv, m.nrank, inTag, MPI_COMM_WORLD, nullptr, nullptr);
  }
}

template<typename H>
void
SEWASStarPU::copySameRankHalo(H (&halo)[2], const int ncomp) const
{
  auto* pHaloManager = HaloManager::getInstance();

  for (int ii = 0; ii < nxx_; ii++) {
    for (int jj = 0; jj < nyy_; jj++) {
      for (int kk = 0; kk < nzz_; kk++) {
        if (Mesh3DPartitioning::rank_of(ii, jj, kk) != rank_) continue;

        const int lii = ii % lnxx_, ljj = jj % lnyy_, lkk = kk % lnzz_;

        for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
          int nii, njj, nkk;
          if (!neighborCoords(ii, jj, kk, l, nii, njj, nkk) ||
              Mesh3DPartitioning::rank_of(nii, njj, nkk) != rank_)
            continue;

          const auto hsize = pHaloManager->getHaloSize(l, lii, ljj, lkk);
          const int nlii = nii % lnxx_, nljj = njj % lnyy_, nlkk = nkk % lnzz_;
          for (int c = 0; c < ncomp; c++) {
            memcpy(halo[RECEIVE](c)(nlii, nljj, nlkk)(opposite(l)),
                   halo[SEND](c)(lii, ljj, lkk)(l),
                   hsize * sizeof(SWS::RealType));
          }
        }
      }
    }
  }
}

void
SEWASStarPU::initializeFieldsCodelet(void* /*buffers*/[], void* cl_arg)
{
  int ii, jj, kk;
  starpu_codelet_unpack_args(cl_arg, &ii, &jj, &kk);
  LinearSeismicWaveModel::initializeFieldsWrapper(ii, jj, kk);
}

void
SEWASStarPU::phaseAVelocityCodelet(void* /*buffers*/[], void* cl_arg)
{
  int ts, ii, jj, kk, lii, ljj, lkk;
  starpu_codelet_unpack_args(cl_arg, &ts, &ii, &jj, &kk, &lii, &ljj, &lkk);

  auto& sigmaH_R = pInstance_->sigmaH_[RECEIVE];
  auto& vH_S = pInstance_->vH_[SEND];

  // With the `raw` kernels, the compute sweep unpacks the receive halos and writes the send
  // halos itself.
  if (LinearSeismicWaveModel::exchangesHaloInKernel()) {
    LinearSeismicWaveModel::computeVelocityTileWrapper(ts, ii, jj, kk, &pInstance_->vHTarget_, &sigmaH_R);
    return;
  }

  for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
    for (auto sc : { SWS::XX, SWS::YY, SWS::ZZ, SWS::XY, SWS::XZ, SWS::YZ }) {
      HaloManager::updateStressWrapper(l, sc, ts - 1, ii, jj, kk, sigmaH_R(sc)(lii, ljj, lkk)(l));
    }
  }

  LinearSeismicWaveModel::computeVelocityTileWrapper(ts, ii, jj, kk);

  for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
    for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
      HaloManager::extractVelocityHaloWrapper(l, d, ts, ii, jj, kk, vH_S(d)(lii, ljj, lkk)(l));
    }
  }
}

void
SEWASStarPU::phaseBStressCodelet(void* /*buffers*/[], void* cl_arg)
{
  int ts, ii, jj, kk, lii, ljj, lkk;
  starpu_codelet_unpack_args(cl_arg, &ts, &ii, &jj, &kk, &lii, &ljj, &lkk);

  auto& vH_R = pInstance_->vH_[RECEIVE];
  auto& sigmaH_S = pInstance_->sigmaH_[SEND];

  if (LinearSeismicWaveModel::exchangesHaloInKernel()) {
    LinearSeismicWaveModel::computeStressTileWrapper(ts + 1, ii, jj, kk, &pInstance_->sigmaHTarget_, &vH_R);
    return;
  }

  for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
    for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
      HaloManager::updateVelocityWrapper(l, d, ts, ii, jj, kk, vH_R(d)(lii, ljj, lkk)(l));
    }
  }

  LinearSeismicWaveModel::computeStressTileWrapper(ts + 1, ii, jj, kk);

  for (auto sc : { SWS::XX, SWS::YY, SWS::ZZ, SWS::XY, SWS::XZ, SWS::YZ }) {
    for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
      HaloManager::extractStressHaloWrapper(l, sc, ts + 1, ii, jj, kk, sigmaH_S(sc)(lii, ljj, lkk)(l));
    }
  }
}

int
SEWASStarPU::run()
{
  int status = 0;

  static struct starpu_codelet initCl = makeCodelet(initializeFieldsCodelet, "initializeFieldsCodelet");
  static struct starpu_codelet phaseACl = makeCodelet(phaseAVelocityCodelet, "phaseAVelocityCodelet");
  static struct starpu_codelet phaseBCl = makeCodelet(phaseBStressCodelet, "phaseBStressCodelet");

  auto* pPriorityManager = Mesh3DPartitioning::getInstance()->getTaskPriorityManager();

  inKernelExchange_ = LinearSeismicWaveModel::exchangesHaloInKernel();
  if (inKernelExchange_) {
    buildSendTargets(vHTarget_, vH_[SEND], vH_[RECEIVE], SWS::DIM);
    buildSendTargets(sigmaHTarget_, sigmaH_[SEND], sigmaH_[RECEIVE], SWS::NB_STRESS_FIELD_COMPONENTS);
  }

  auto forEachLocalTile = [this](auto&& fn) {
    for (int ii = 0; ii < nxx_; ii++) {
      for (int jj = 0; jj < nyy_; jj++) {
        for (int kk = 0; kk < nzz_; kk++) {
          if (Mesh3DPartitioning::rank_of(ii, jj, kk) != rank_) continue;
          fn(ii, jj, kk, ii % lnxx_, jj % lnyy_, kk % lnzz_);
        }
      }
    }
  };

  forEachLocalTile([&](int ii, int jj, int kk, int /*lii*/, int /*ljj*/, int /*lkk*/) {
    const auto prio = clampPriority(pPriorityManager->getPriority(INITIALIZE_FIELDS, 0, ii, jj, kk));
    starpu_task_insert(&initCl,
                       STARPU_VALUE, &ii, sizeof(ii),
                       STARPU_VALUE, &jj, sizeof(jj),
                       STARPU_VALUE, &kk, sizeof(kk),
                       STARPU_PRIORITY, (unsigned long long)prio,
                       0);
  });
  starpu_task_wait_for_all();

  for (int ts = 2; ts <= nt_ - 2; ts += 2) {
    LOG(SWS::LOG_TRACE, "[start] Processing time-step {}", ts);

    forEachLocalTile([&](int ii, int jj, int kk, int lii, int ljj, int lkk) {
      /* Bundles UPDATE_STRESS + COMPUTE_VELOCITY + EXTRACT_VELOCITY_HALO into one
       * task; take the most urgent of the three sub-steps' priorities. */
      const auto prio = clampPriority((std::max)({
        pPriorityManager->getPriority(UPDATE_STRESS, ts, ii, jj, kk),
        pPriorityManager->getPriority(COMPUTE_VELOCITY, ts, ii, jj, kk),
        pPriorityManager->getPriority(EXTRACT_VELOCITY_HALO, ts, ii, jj, kk),
      }));
      starpu_task_insert(&phaseACl,
                         STARPU_VALUE, &ts, sizeof(ts),
                         STARPU_VALUE, &ii, sizeof(ii),
                         STARPU_VALUE, &jj, sizeof(jj),
                         STARPU_VALUE, &kk, sizeof(kk),
                         STARPU_VALUE, &lii, sizeof(lii),
                         STARPU_VALUE, &ljj, sizeof(ljj),
                         STARPU_VALUE, &lkk, sizeof(lkk),
                         STARPU_PRIORITY, (unsigned long long)prio,
                         0);
    });
    starpu_task_wait_for_all();

    if (!inKernelExchange_) {
      copySameRankHalo(vH_, SWS::DIM);
    }
    exchangeHalo(false, vMessages_, ts);
    starpu_mpi_wait_for_all(MPI_COMM_WORLD);

    forEachLocalTile([&](int ii, int jj, int kk, int lii, int ljj, int lkk) {
      /* Bundles UPDATE_VELOCITY + COMPUTE_STRESS + EXTRACT_STRESS_HALO into one
       * task; take the most urgent of the three sub-steps' priorities. */
      const auto prio = clampPriority((std::max)({
        pPriorityManager->getPriority(UPDATE_VELOCITY, ts, ii, jj, kk),
        pPriorityManager->getPriority(COMPUTE_STRESS, ts, ii, jj, kk),
        pPriorityManager->getPriority(EXTRACT_STRESS_HALO, ts, ii, jj, kk),
      }));
      starpu_task_insert(&phaseBCl,
                         STARPU_VALUE, &ts, sizeof(ts),
                         STARPU_VALUE, &ii, sizeof(ii),
                         STARPU_VALUE, &jj, sizeof(jj),
                         STARPU_VALUE, &kk, sizeof(kk),
                         STARPU_VALUE, &lii, sizeof(lii),
                         STARPU_VALUE, &ljj, sizeof(ljj),
                         STARPU_VALUE, &lkk, sizeof(lkk),
                         STARPU_PRIORITY, (unsigned long long)prio,
                         0);
    });
    starpu_task_wait_for_all();

    if (!inKernelExchange_) {
      copySameRankHalo(sigmaH_, SWS::NB_STRESS_FIELD_COMPONENTS);
    }
    exchangeHalo(true, sMessages_, ts);
    starpu_mpi_wait_for_all(MPI_COMM_WORLD);

    LOG(SWS::LOG_TRACE, "[stop] Processing time-step {}", ts);
  }

  return status;
}

SEWASStarPU::SEWASStarPU(const int nt,
                         const int nxx,
                         const int nyy,
                         const int nzz,
                         const bool aggregateFields,
                         const int patchSize)
  : nt_(nt)
  , nxx_(nxx)
  , nyy_(nyy)
  , nzz_(nzz)
  , aggregateFields_(aggregateFields)
  , patchSize_((std::max)(1, patchSize))
{
  world_ = ExecutionContext::world();
  rank_ = ExecutionContext::rank();

  auto* pMesh = Mesh3DPartitioning::getInstance();
  lnxx_ = pMesh->lnxx();
  lnyy_ = pMesh->lnyy();
  lnzz_ = pMesh->lnzz();

  /* Evaluate task priorities: currently unused by this phase-barrier design (there is
   * no cross-phase overlap left to schedule around), kept for parity with SEWASPaRSEC
   * and as a hook for future, finer-grained pipelining. */
  pMesh->getTaskPriorityManager()->evaluate();

  buildArenas(vH_, SWS::DIM, vMessages_);
  buildArenas(sigmaH_, SWS::NB_STRESS_FIELD_COMPONENTS, sMessages_);
}

SEWASStarPU::~SEWASStarPU()
{
  destroyArenas();
}

#endif // SEWAS_WITH_STARPU
