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

#pragma once

#ifdef SEWAS_WITH_STARPU
#include <vector>

#include <starpu.h>
#include <starpu_mpi.h>

#include "Config.hxx"
#include "SEWASParameterManager.hxx"

/* SEWASStarPU drives the same two-phase-per-timestep algorithm as
 * SEWASSequential (see SEWASSequential.hxx), but submits one StarPU task per
 * local tile per phase (parallel across tiles within a node, via
 * --nthreads), and performs cross-rank halo exchange with the explicit
 * starpu_mpi_isend_detached/irecv_detached API, which -- unlike PaRSEC and
 * StarPU's own starpu_mpi_task_insert API -- does not exhibit a cross-rank
 * deadlock under this access pattern. Same-rank neighbor tiles are handled
 * with a plain memcpy, exactly like SEWASSequential::sendreceive(), or written
 * directly by the raw kernels. Cross-rank faces can be aggregated over fields
 * and over patches of tiles (see aggregateFields_ / patchSize_). */
class SEWASStarPU
{
public:
  static SEWASStarPU* getInstance(const int nt = 1,
                                  const int nxx = 1,
                                  const int nyy = 1,
                                  const int nzz = 1,
                                  const bool aggregateFields = false,
                                  const int patchSize = 1);
  static void releaseInstance();

  static void init(SEWASParameterManager& pm);
  static void finalize();

  int run();

private:
  enum DataTransferStages
  {
    SEND,
    RECEIVE
  };

  SEWASStarPU(const int nt,
              const int nxx,
              const int nyy,
              const int nzz,
              const bool aggregateFields,
              const int patchSize);
  ~SEWASStarPU();

  /* One cross-rank halo message: a contiguous range of a patch's send (resp. receive)
   * allocation, exchanged with a single isend/irecv pair. (ii, jj, kk) is the global
   * coordinate of the patch's first tile and comp the first component it carries; both
   * only feed the MPI tag. */
  struct HaloMessage
  {
    int nrank;
    int ii, jj, kk;
    SWS::Locations l;
    int comp;
    starpu_data_handle_t send;
    starpu_data_handle_t recv;
    size_t count;
  };

  template<typename H>
  void buildArenas(H (&halo)[2], const int ncomp, std::vector<HaloMessage>& messages);
  void destroyArenas();

  void exchangeHalo(const bool isStress, const std::vector<HaloMessage>& messages, const int ts) const;
  template<typename H>
  void copySameRankHalo(H (&halo)[2], const int ncomp) const;

  starpu_mpi_tag_t makeTag(const bool isStress,
                           const int comp,
                           const int ts,
                           const int ii,
                           const int jj,
                           const int kk,
                           const SWS::Locations l) const noexcept;

  bool neighborCoords(const int ii,
                      const int jj,
                      const int kk,
                      const SWS::Locations l,
                      int& nii,
                      int& njj,
                      int& nkk) const noexcept;

  static SWS::Locations opposite(const SWS::Locations l) noexcept;

  template<typename H>
  void buildSendTargets(H& target, const H& send, const H& receive, const int ncomp) const noexcept;

  static void initializeFieldsCodelet(void* buffers[], void* cl_arg);
  static void phaseAVelocityCodelet(void* buffers[], void* cl_arg);
  static void phaseBStressCodelet(void* buffers[], void* cl_arg);

  static SEWASStarPU* pInstance_;

  int world_;
  int rank_;

  int nt_;
  int nxx_;
  int nyy_;
  int nzz_;

  int lnxx_;
  int lnyy_;
  int lnzz_;

  /* Persistent send/receive halo buffers, sized to the local tile grid
   * (mirrors SEWASSequential's own arenas, and HaloManager's own sigmaH_/vH_
   * sizing): sigmaH_[u](sc)(lii,ljj,lkk)(l), vH_[u](d)(lii,ljj,lkk)(l). */
  SWS::StressFieldHalo sigmaH_[2];
  SWS::VelocityHalo vH_[2];

  /* Send targets for kernels that exchange halos themselves (see
   * LinearSeismicWaveModel::exchangesHaloInKernel()): the SEND pointer table with every face whose
   * neighbor lives on this rank redirected to that neighbor's RECEIVE slot, so the same-rank
   * memcpy of exchange*Halo() disappears. Safe because each phase ends with
   * starpu_task_wait_for_all(), RECEIVE buffers of a field are only read in the other phase, and
   * each slot has a single writer (the opposite neighbor). Cross-rank faces keep their SEND
   * buffer and go through MPI as before. */
  SWS::StressFieldHalo sigmaHTarget_;
  SWS::VelocityHalo vHTarget_;
  bool inKernelExchange_ = false;

  /* Halo aggregation (Phase 2, --halo-aggregation-fields / --halo-patch-size). The halo
   * pointer tables above are views into larger allocations: the faces of K consecutive local
   * tiles that face the same neighbor rank share one send and one receive allocation, laid
   * out component-major (component c of the t-th tile of the patch at offset
   * (c * K + t) * hsize). A message then carries either one component of the patch, or the
   * whole patch when fields are aggregated. Faces with no cross-rank neighbor get their own
   * (tile, face) allocation and no message. Packing changes nothing numerically. */
  bool aggregateFields_ = false;
  int patchSize_ = 1;

  std::vector<SWS::RealType*> allocations_;
  std::vector<HaloMessage> vMessages_;
  std::vector<HaloMessage> sMessages_;
};
#endif
