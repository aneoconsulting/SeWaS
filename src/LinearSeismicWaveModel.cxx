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

#include <iostream>
#define _USE_MATH_DEFINES // for C++
#include <cassert>
#include <cmath>
#include <cstring>

#include "ExecutionContext.hxx"

#ifdef SEWAS_WITH_PARSEC
#include <parsec/data_distribution.h>
#include <parsec/parsec_config.h>

#include "sewas.h"
#endif

#include "CartesianMesh3D.hxx"
#include "CentralFDOperator.hxx"
#include "Config.hxx"
#include "DataSet.hxx"
#include "ExternalSource.hxx"
#include "HaloManager.hxx"
#include "IOManager.hxx"
#include "LinearSeismicWaveModel.hxx"
#include "LogManager.hxx"
#include "Mesh3DPartitioning.hxx"
#include "MetricsManager.hxx"
#include "SEWASPaRSEC.hxx"
#include "SEWASSequential.hxx"
#include "SEWASStarPU.hxx"

LinearSeismicWaveModel* LinearSeismicWaveModel::pInstance_ = nullptr;

LinearSeismicWaveModel*
LinearSeismicWaveModel::getInstance(const CentralFDOperator& fdo,
                                    const SEWASParameterManager& pm)
{
  if (nullptr == pInstance_) {
    pInstance_ = new LinearSeismicWaveModel(fdo, pm);
    return pInstance_;
  } else {
    return pInstance_;
  }
}

LinearSeismicWaveModel*
LinearSeismicWaveModel::getInstance()
{
  assert(nullptr != pInstance_);
  return pInstance_;
}

void
LinearSeismicWaveModel::releaseInstance()
{
  if (pInstance_) {
    delete pInstance_;
    pInstance_ = nullptr;
  }
}

int
LinearSeismicWaveModel::propagate() noexcept
{
#if defined(SEWAS_WITH_PARSEC)
  LOG(SWS::LOG_INFO, "Starting the PaRSEC-based runner");

  SEWASPaRSEC* sewasPaRSEC = SEWASPaRSEC::getInstance(nt_, pm_.nxx(), pm_.nyy(), pm_.nzz());
  LOG(SWS::LOG_INFO, "PaRSEC-based runner started");

  LOG(SWS::LOG_INFO, "Starting execution of the core seismic simulation");
  sewasPaRSEC->run();
  LOG(SWS::LOG_INFO, "Seismic simulation completed");

  SEWASPaRSEC::releaseInstance();
#elif defined(SEWAS_WITH_STARPU)
  LOG(SWS::LOG_INFO, "Starting the StarPU-based runner");

  SEWASStarPU* sewasStarPU = SEWASStarPU::getInstance(
    nt_, pm_.nxx(), pm_.nyy(), pm_.nzz(), pm_.haloAggregationFields(), pm_.haloPatchSize());
  LOG(SWS::LOG_INFO, "StarPU-based runner started");

  LOG(SWS::LOG_INFO, "Starting execution of the core seismic simulation");
  sewasStarPU->run();
  LOG(SWS::LOG_INFO, "Seismic simulation completed");

  SEWASStarPU::releaseInstance();
#else
  LOG(SWS::LOG_INFO, "Starting the sequential runner");
  SEWASSequential* sewasSequential = SEWASSequential::getInstance(nt_, pm_.nxx(), pm_.nyy(), pm_.nzz());
  LOG(SWS::LOG_INFO, "Sequential runner started");

  LOG(SWS::LOG_INFO, "Starting execution of the core seismic simulation");
  sewasSequential->run();
  LOG(SWS::LOG_INFO, "Seismic simulation completed");

  SEWASSequential::releaseInstance();
#endif

  return 0;
}

int
LinearSeismicWaveModel::initializeFieldsWrapper(const int ii, const int jj, const int kk)
{
  LogManager::getInstance()->log<SWS::LOG_TRACE>("Initializing data on tile ({}, {}, {})", ii, jj, kk);

  /* Initialize rho, mu and lambda */
  DataSet::getInstance()->initialize(ii, jj, kk);

  /* Initialize velocity and stress fields */
  pInstance_->initialize(ii, jj, kk);

  LogManager::getInstance()->log<SWS::LOG_TRACE>(
    "Completed initializing data on tile ({}, {}, {})", ii, jj, kk);

  return 0;
}

int
LinearSeismicWaveModel::computeVelocityWrapper(const int d,
                                               const int ts,
                                               const int ii,
                                               const int jj,
                                               const int kk)
{
  auto* pMesh = Mesh3DPartitioning::getInstance();

  const int lii = pMesh->lii(ii);
  const int ljj = pMesh->ljj(jj);
  const int lkk = pMesh->lkk(kk);

  if (pInstance_->pm_.kernelVariant() == SWS::KernelVariant::Raw) {
    LOG(SWS::LOG_CRITICAL,
        "--kernel-variant raw needs a tile-level engine (sequential or StarPU), not the "
        "per-component PaRSEC tasks. Exiting...");
    exit(SWS::INVALID_KERNEL_VARIANT);
  }
  if (pInstance_->pm_.kernelVariant() == SWS::KernelVariant::Legacy) {
    return pInstance_->computeVelocity<SWS::KernelVariant::Legacy>((SWS::Directions)d, ts, lii, ljj, lkk);
  }
  return pInstance_->computeVelocity<SWS::KernelVariant::Unaligned>((SWS::Directions)d, ts, lii, ljj, lkk);
}

template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeVelocity(const SWS::Directions& d,
                                        const int& ts,
                                        const int& ii,
                                        const int& jj,
                                        const int& kk)
{

  MetricsManager::getInstance()->start("ComputeVelocity");

  IOManager::getInstance().start<COMPUTE_VELOCITY>(ts, ii, jj, kk);

  const auto& bx = DataSet::getInstance()->b(SWS::X)(ii, jj, kk);
  const auto& by = DataSet::getInstance()->b(SWS::Y)(ii, jj, kk);
  const auto& bz = DataSet::getInstance()->b(SWS::Z)(ii, jj, kk);

  auto& vX = v_(SWS::X)(ii, jj, kk);
  auto& vY = v_(SWS::Y)(ii, jj, kk);
  auto& vZ = v_(SWS::Z)(ii, jj, kk);

  const auto& sigmaXX = sigma_(SWS::XX)(ii, jj, kk);
  const auto& sigmaYY = sigma_(SWS::YY)(ii, jj, kk);
  const auto& sigmaZZ = sigma_(SWS::ZZ)(ii, jj, kk);
  const auto& sigmaXY = sigma_(SWS::XY)(ii, jj, kk);
  const auto& sigmaXZ = sigma_(SWS::XZ)(ii, jj, kk);
  const auto& sigmaYZ = sigma_(SWS::YZ)(ii, jj, kk);

  const auto iStart = vX.iStart();
  const auto iEnd = vX.iEnd();

  const auto jStart = vX.jStart();
  const auto jEnd = vX.jEnd();

  const auto kStart = vX.kStart();
  const auto kEnd = vX.kEnd();

  const auto ds = CartesianMesh3D::getInstance()->ds();
  const auto dt = 2 * dt_;

  constexpr SWS::RealType c2 = 1. / 24;
  constexpr SWS::RealType c3 = 9. / 8;

  switch (d) {
    case SWS::X: {

      LOG(SWS::LOG_TRACE, "[start] Computing Vx at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          vX(i, j) +=
            (fdo_.apply<SWS::X>(sigmaXX, i, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaXY, i, j, SWS::DK) +
             fdo_.applyZ<Variant>(sigmaXZ, i, j, SWS::DK)) *
            dt * bx(i, j);
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType vx = 0.0;

            vx += (c3 * (sigmaXX(i, j, k) - sigmaXX(i - 1, j, k)) -
                   c2 * (sigmaXX(i + 1, j, k) - sigmaXX(i - 2, j, k))) /
                  ds; // Dx(sigmaXX)
            vx += (c3 * (sigmaXY(i, j, k) - sigmaXY(i, j - 1, k)) -
                   c2 * (sigmaXY(i, j + 1, k) - sigmaXY(i, j - 2, k))) /
                  ds; // Dy(sigmaXY)
            vx += (c3 * (sigmaXZ(i, j, k) - sigmaXZ(i, j, k - 1)) -
                   c2 * (sigmaXZ(i, j, k + 1) - sigmaXZ(i, j, k - 2))) /
                  ds; // Dz(sigmaXZ)
            vx *= dt * bx(i, j, k);

            vX(i, j, k) += vx;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Vx at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      addVelocitySource(SWS::X, ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||Vx({},{},{},{})||^2 = {}", ts, ii, jj, kk, vX.norm2());

      break;
    }
    case SWS::Y: {

      LOG(SWS::LOG_TRACE, "[start] Computing Vy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          vY(i, j) +=
            (fdo_.apply<SWS::X>(sigmaXY, i + 1, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaYY, i, j + 1, SWS::DK) +
             fdo_.applyZ<Variant>(sigmaYZ, i, j, SWS::DK)) *
            dt * by(i, j);
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType vy = 0.0;

            vy += (c3 * (sigmaXY(i + 1, j, k) - sigmaXY(i, j, k)) -
                   c2 * (sigmaXY(i + 2, j, k) - sigmaXY(i - 1, j, k))) /
                  ds; // Dx(sigmaXY)
            vy += (c3 * (sigmaYY(i, j + 1, k) - sigmaYY(i, j, k)) -
                   c2 * (sigmaYY(i, j + 2, k) - sigmaYY(i, j - 1, k))) /
                  ds; // Dy(sigmaYY)
            vy += (c3 * (sigmaYZ(i, j, k) - sigmaYZ(i, j, k - 1)) -
                   c2 * (sigmaYZ(i, j, k + 1) - sigmaYZ(i, j, k - 2))) /
                  ds; // Dz(sigmaYZ)
            vy *= dt * by(i, j, k);

            vY(i, j, k) += vy;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Vy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      addVelocitySource(SWS::Y, ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||Vy({},{},{},{})||^2 = {}", ts, ii, jj, kk, vY.norm2());

      break;
    }
    case SWS::Z: {

      LOG(SWS::LOG_TRACE, "[start] Computing Vz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          vZ(i, j) +=
            (fdo_.apply<SWS::X>(sigmaXZ, i + 1, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaYZ, i, j, SWS::DK) +
             fdo_.applyZ<Variant>(sigmaZZ, i, j, SWS::DK + 1)) *
            dt * bz(i, j);
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType vz = 0.0;

            vz += (c3 * (sigmaXZ(i + 1, j, k) - sigmaXZ(i, j, k)) -
                   c2 * (sigmaXZ(i + 2, j, k) - sigmaXZ(i - 1, j, k))) /
                  ds; // Dx(sigmaXZ)
            vz += (c3 * (sigmaYZ(i, j, k) - sigmaYZ(i, j - 1, k)) -
                   c2 * (sigmaYZ(i, j + 1, k) - sigmaYZ(i, j - 2, k))) /
                  ds; // Dy(sigmaYZ)
            vz += (c3 * (sigmaZZ(i, j, k + 1) - sigmaZZ(i, j, k)) -
                   c2 * (sigmaZZ(i, j, k + 2) - sigmaZZ(i, j, k - 1))) /
                  ds; // Dz(sigmaZZ)
            vz *= dt * bz(i, j, k);

            vZ(i, j, k) += vz;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Vz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||Vz({},{},{},{})||^2 = {}", ts, ii, jj, kk, vZ.norm2());

      break;
    }
    default:
      LOG(SWS::LOG_ERROR,
          "Unknown spatial direction {} requested within LinearSeismicWaveModel::computeVelocity()",
          static_cast<int>(d));
      break;
  }

  IOManager::getInstance().stop<COMPUTE_VELOCITY>(ts, ii, jj, kk);

  MetricsManager::getInstance()->stop("ComputeVelocity");

  return 0;
}

int
LinearSeismicWaveModel::computeStressWrapper(const int sc,
                                             const int ts,
                                             const int ii,
                                             const int jj,
                                             const int kk)
{
  auto* pMesh = Mesh3DPartitioning::getInstance();

  const int lii = pMesh->lii(ii);
  const int ljj = pMesh->ljj(jj);
  const int lkk = pMesh->lkk(kk);

  if (pInstance_->pm_.kernelVariant() == SWS::KernelVariant::Raw) {
    LOG(SWS::LOG_CRITICAL,
        "--kernel-variant raw needs a tile-level engine (sequential or StarPU), not the "
        "per-component PaRSEC tasks. Exiting...");
    exit(SWS::INVALID_KERNEL_VARIANT);
  }
  if (pInstance_->pm_.kernelVariant() == SWS::KernelVariant::Legacy) {
    return pInstance_->computeStress<SWS::KernelVariant::Legacy>((SWS::StressFieldComponents)sc, ts, lii, ljj, lkk);
  }
  return pInstance_->computeStress<SWS::KernelVariant::Unaligned>((SWS::StressFieldComponents)sc, ts, lii, ljj, lkk);
}

template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeStress(const SWS::StressFieldComponents& sc,
                                      const int& ts,
                                      const int& ii,
                                      const int& jj,
                                      const int& kk)
{

  MetricsManager::getInstance()->start("ComputeStress");

  IOManager::getInstance().start<COMPUTE_STRESS>(ts, ii, jj, kk);

  const auto& lambda = DataSet::getInstance()->lambda(sc)(ii, jj, kk);
  const auto& mu = DataSet::getInstance()->mu(sc)(ii, jj, kk);

  const auto& vX = v_(SWS::X)(ii, jj, kk);
  const auto& vY = v_(SWS::Y)(ii, jj, kk);
  const auto& vZ = v_(SWS::Z)(ii, jj, kk);

  auto& sigmaXX = sigma_(SWS::XX)(ii, jj, kk);
  auto& sigmaYY = sigma_(SWS::YY)(ii, jj, kk);
  auto& sigmaZZ = sigma_(SWS::ZZ)(ii, jj, kk);
  auto& sigmaXY = sigma_(SWS::XY)(ii, jj, kk);
  auto& sigmaXZ = sigma_(SWS::XZ)(ii, jj, kk);
  auto& sigmaYZ = sigma_(SWS::YZ)(ii, jj, kk);

  const auto iStart = vX.iStart();
  const auto iEnd = vX.iEnd();

  const auto jStart = vX.jStart();
  const auto jEnd = vX.jEnd();

  const auto kStart = vX.kStart();
  const auto kEnd = vX.kEnd();

  const auto ds = CartesianMesh3D::getInstance()->ds();
  const auto dt = 2 * dt_;

  constexpr SWS::RealType c3 = 9. / 8;
  constexpr SWS::RealType c2 = 1. / 24;

  switch (sc) {
    case SWS::XX:

      LOG(SWS::LOG_TRACE, "[start] Computing Sxx at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaXX(i, j) +=
            ((fdo_.apply<SWS::Y>(vY, i, j, SWS::DK) + fdo_.applyZ<Variant>(vZ, i, j, SWS::DK)) * lambda(i, j) +
             (lambda(i, j) + 2.0 * mu(i, j)) * fdo_.apply<SWS::X>(vX, i + 1, j, SWS::DK)) *
            dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType sxx = 0.0;

            sxx += (c3 * (vY(i, j, k) - vY(i, j - 1, k)) - c2 * (vY(i, j + 1, k) - vY(i, j - 2, k))) /
                   ds; // Dy(vY)
            sxx += (c3 * (vZ(i, j, k) - vZ(i, j, k - 1)) - c2 * (vZ(i, j, k + 1) - vZ(i, j, k - 2))) /
                   ds; // Dz(vZ)
            sxx *= lambda(i, j, k);
            sxx += (lambda(i, j, k) + 2.0 * mu(i, j, k)) *
                   (c3 * (vX(i + 1, j, k) - vX(i, j, k)) - c2 * (vX(i + 2, j, k) - vX(i - 1, j, k))) / ds;
            sxx *= dt;

            sigmaXX(i, j, k) += sxx;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Sxx at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaXX({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaXX.norm2());

      break;
    case SWS::YY:

      LOG(SWS::LOG_TRACE, "[start] Computing Syy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaYY(i, j) +=
            ((fdo_.apply<SWS::X>(vX, i + 1, j, SWS::DK) + fdo_.applyZ<Variant>(vZ, i, j, SWS::DK)) *
               lambda(i, j) +
             (lambda(i, j) + 2.0 * mu(i, j)) * fdo_.apply<SWS::Y>(vY, i, j, SWS::DK)) *
            dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType syy = 0.0;

            syy += (c3 * (vX(i + 1, j, k) - vX(i, j, k)) - c2 * (vX(i + 2, j, k) - vX(i - 1, j, k))) /
                   ds; // Dx(vX)
            syy += (c3 * (vZ(i, j, k) - vZ(i, j, k - 1)) - c2 * (vZ(i, j, k + 1) - vZ(i, j, k - 2))) /
                   ds; // Dz(vZ)
            syy *= lambda(i, j, k);
            syy += (lambda(i, j, k) + 2.0 * mu(i, j, k)) *
                   (c3 * (vY(i, j, k) - vY(i, j - 1, k)) - c2 * (vY(i, j + 1, k) - vY(i, j - 2, k))) / ds;
            syy *= dt;

            sigmaYY(i, j, k) += syy;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Syy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaYY({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaYY.norm2());

      break;
    case SWS::ZZ:

      LOG(SWS::LOG_TRACE, "[start] Computing Szz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaZZ(i, j) +=
            ((fdo_.apply<SWS::X>(vX, i + 1, j, SWS::DK) + fdo_.apply<SWS::Y>(vY, i, j, SWS::DK)) *
               lambda(i, j) +
             (lambda(i, j) + 2.0 * mu(i, j)) * fdo_.applyZ<Variant>(vZ, i, j, SWS::DK)) *
            dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType szz = 0.0;

            szz += (c3 * (vX(i + 1, j, k) - vX(i, j, k)) - c2 * (vX(i + 2, j, k) - vX(i - 1, j, k))) /
                   ds; // Dx(vX)
            szz += (c3 * (vY(i, j, k) - vY(i, j - 1, k)) - c2 * (vY(i, j + 1, k) - vY(i, j - 2, k))) /
                   ds; // Dy(vY)
            szz *= lambda(i, j, k);
            szz += (lambda(i, j, k) + 2.0 * mu(i, j, k)) *
                   (c3 * (vZ(i, j, k) - vZ(i, j, k - 1)) - c2 * (vZ(i, j, k + 1) - vZ(i, j, k - 2))) / ds;
            szz *= dt;

            sigmaZZ(i, j, k) += szz;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Szz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaZZ({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaZZ.norm2());

      break;
    case SWS::XY:

      LOG(SWS::LOG_TRACE, "[start] Computing Sxy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaXY(i, j) +=
            (fdo_.apply<SWS::Y>(vX, i, j + 1, SWS::DK) + fdo_.apply<SWS::X>(vY, i, j, SWS::DK)) * mu(i, j) *
            dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType sxy = 0.0;

            sxy += (c3 * (vX(i, j + 1, k) - vX(i, j, k)) - c2 * (vX(i, j + 2, k) - vX(i, j - 1, k))) /
                   ds; // Dy(vX)
            sxy += (c3 * (vY(i, j, k) - vY(i - 1, j, k)) - c2 * (vY(i + 1, j, k) - vY(i - 2, j, k))) /
                   ds; // Dx(vY)
            sxy *= mu(i, j, k) * dt;

            sigmaXY(i, j, k) += sxy;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Sxy at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaXY({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaXY.norm2());

      break;
    case SWS::XZ:

      LOG(SWS::LOG_TRACE, "[start] Computing Sxz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaXZ(i, j) +=
            (fdo_.applyZ<Variant>(vX, i, j, SWS::DK + 1) + fdo_.apply<SWS::X>(vZ, i, j, SWS::DK)) * mu(i, j) *
            dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType sxz = 0.0;

            sxz += (c3 * (vX(i, j, k + 1) - vX(i, j, k)) - c2 * (vX(i, j, k + 2) - vX(i, j, k - 1))) /
                   ds; // Dz(vX)
            sxz += (c3 * (vZ(i, j, k) - vZ(i - 1, j, k)) - c2 * (vZ(i + 1, j, k) - vZ(i - 2, j, k))) /
                   ds; // Dx(vZ)
            sxz *= mu(i, j, k) * dt;

            sigmaXZ(i, j, k) += sxz;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Sxz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaXZ({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaXZ.norm2());

      break;
    case SWS::YZ:

      LOG(SWS::LOG_TRACE, "[start] Computing Syz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

#ifdef BLOCKWISE_FDO
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          sigmaYZ(i, j) +=
            (fdo_.applyZ<Variant>(vY, i, j, SWS::DK + 1) + fdo_.apply<SWS::Y>(vZ, i, j + 1, SWS::DK)) *
            mu(i, j) * dt;
        }
      }
#else
      for (int i = iStart; i < iEnd; i++) {
        for (int j = jStart; j < jEnd; j++) {
          for (int k = kStart; k < kEnd; k++) {

            SWS::RealType syz = 0.0;

            syz += (c3 * (vY(i, j, k + 1) - vY(i, j, k)) - c2 * (vY(i, j, k + 2) - vY(i, j, k - 1))) /
                   ds; // Dz(vY)
            syz += (c3 * (vZ(i, j + 1, k) - vZ(i, j, k)) - c2 * (vZ(i, j + 2, k) - vZ(i, j - 1, k))) /
                   ds; // Dy(vZ)
            syz *= mu(i, j, k) * dt;

            sigmaYZ(i, j, k) += syz;
          }
        }
      }
#endif

      LOG(SWS::LOG_TRACE, "[stop] Computing Syz at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

      LOG(SWS::LOG_TRACE, "||sigmaYZ({},{},{},{})||^2 = {}", ts, ii, jj, kk, sigmaYZ.norm2());

      break;
    default:
      LOG(SWS::LOG_ERROR,
          "Unknown stress component {} requested within LinearSeismicWaveModel::computeStress()",
          static_cast<int>(sc));
      break;
  }

  IOManager::getInstance().stop<COMPUTE_STRESS>(ts, ii, jj, kk);

  MetricsManager::getInstance()->stop("ComputeStress");

  return 0;
}

#ifdef BLOCKWISE_FDO
/* Same per-component expressions as computeVelocity(), evaluated in one (i, j) sweep so that
 * each sigma column is reused across the components that read it while still in cache,
 * instead of reloading it in three separate full-tile sweeps. The three components only
 * read sigma, so updating them together (and adding the sources afterwards) is
 * value-identical to the per-component order. */
template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeVelocityFused(const int ts, const int ii, const int jj, const int kk)
{
  MetricsManager::getInstance()->start("ComputeVelocity");

  IOManager::getInstance().start<COMPUTE_VELOCITY>(ts, ii, jj, kk);

  const auto& bx = DataSet::getInstance()->b(SWS::X)(ii, jj, kk);
  const auto& by = DataSet::getInstance()->b(SWS::Y)(ii, jj, kk);
  const auto& bz = DataSet::getInstance()->b(SWS::Z)(ii, jj, kk);

  auto& vX = v_(SWS::X)(ii, jj, kk);
  auto& vY = v_(SWS::Y)(ii, jj, kk);
  auto& vZ = v_(SWS::Z)(ii, jj, kk);

  const auto& sigmaXX = sigma_(SWS::XX)(ii, jj, kk);
  const auto& sigmaYY = sigma_(SWS::YY)(ii, jj, kk);
  const auto& sigmaZZ = sigma_(SWS::ZZ)(ii, jj, kk);
  const auto& sigmaXY = sigma_(SWS::XY)(ii, jj, kk);
  const auto& sigmaXZ = sigma_(SWS::XZ)(ii, jj, kk);
  const auto& sigmaYZ = sigma_(SWS::YZ)(ii, jj, kk);

  const auto iStart = vX.iStart();
  const auto iEnd = vX.iEnd();

  const auto jStart = vX.jStart();
  const auto jEnd = vX.jEnd();

  const auto dt = 2 * dt_;

  LOG(SWS::LOG_TRACE, "[start] Computing fused velocity at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  for (int i = iStart; i < iEnd; i++) {
    for (int j = jStart; j < jEnd; j++) {
      vX(i, j) +=
        (fdo_.apply<SWS::X>(sigmaXX, i, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaXY, i, j, SWS::DK) +
         fdo_.applyZ<Variant>(sigmaXZ, i, j, SWS::DK)) *
        dt * bx(i, j);

      vY(i, j) +=
        (fdo_.apply<SWS::X>(sigmaXY, i + 1, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaYY, i, j + 1, SWS::DK) +
         fdo_.applyZ<Variant>(sigmaYZ, i, j, SWS::DK)) *
        dt * by(i, j);

      vZ(i, j) +=
        (fdo_.apply<SWS::X>(sigmaXZ, i + 1, j, SWS::DK) + fdo_.apply<SWS::Y>(sigmaYZ, i, j, SWS::DK) +
         fdo_.applyZ<Variant>(sigmaZZ, i, j, SWS::DK + 1)) *
        dt * bz(i, j);
    }
  }

  LOG(SWS::LOG_TRACE, "[stop] Computing fused velocity at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  addVelocitySource(SWS::X, ts, ii, jj, kk);
  addVelocitySource(SWS::Y, ts, ii, jj, kk);

  IOManager::getInstance().stop<COMPUTE_VELOCITY>(ts, ii, jj, kk, SWS::DIM);

  MetricsManager::getInstance()->stop("ComputeVelocity");

  return 0;
}

/* Same per-component expressions as computeStress(), evaluated in one (i, j) sweep. The
 * diagonal stresses use the same three derivatives Dx(vX), Dy(vY), Dz(vZ) at the same
 * offsets, so each is evaluated once per column into a reusable buffer (9 evaluations -> 3).
 * They also share one lambda/mu pair: DataSet::initialize() fills lambda(sc) and mu(sc)
 * with identical values for every sc (co-located, isotropic model), so reading the XX
 * arrays for YY and ZZ is value-identical (DataSet::initialize() checks this when fusion is on). The off-diagonals keep their own mu(sc) and
 * cross-derivatives (nothing to share there). */
template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeStressFused(const int ts, const int ii, const int jj, const int kk)
{
  MetricsManager::getInstance()->start("ComputeStress");

  IOManager::getInstance().start<COMPUTE_STRESS>(ts, ii, jj, kk);

  const auto& lambda = DataSet::getInstance()->lambda(SWS::XX)(ii, jj, kk);
  const auto& mu = DataSet::getInstance()->mu(SWS::XX)(ii, jj, kk);
  const auto& muXY = DataSet::getInstance()->mu(SWS::XY)(ii, jj, kk);
  const auto& muXZ = DataSet::getInstance()->mu(SWS::XZ)(ii, jj, kk);
  const auto& muYZ = DataSet::getInstance()->mu(SWS::YZ)(ii, jj, kk);

  const auto& vX = v_(SWS::X)(ii, jj, kk);
  const auto& vY = v_(SWS::Y)(ii, jj, kk);
  const auto& vZ = v_(SWS::Z)(ii, jj, kk);

  auto& sigmaXX = sigma_(SWS::XX)(ii, jj, kk);
  auto& sigmaYY = sigma_(SWS::YY)(ii, jj, kk);
  auto& sigmaZZ = sigma_(SWS::ZZ)(ii, jj, kk);
  auto& sigmaXY = sigma_(SWS::XY)(ii, jj, kk);
  auto& sigmaXZ = sigma_(SWS::XZ)(ii, jj, kk);
  auto& sigmaYZ = sigma_(SWS::YZ)(ii, jj, kk);

  const auto iStart = vX.iStart();
  const auto iEnd = vX.iEnd();

  const auto jStart = vX.jStart();
  const auto jEnd = vX.jEnd();

  const auto kStart = vX.kStart();
  const auto kEnd = vX.kEnd();

  const auto dt = 2 * dt_;

  SWS::SpatialBlockField1D dxvx(1, kEnd - kStart);
  SWS::SpatialBlockField1D dyvy(1, kEnd - kStart);
  SWS::SpatialBlockField1D dzvz(1, kEnd - kStart);

  LOG(SWS::LOG_TRACE, "[start] Computing fused stress at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  for (int i = iStart; i < iEnd; i++) {
    for (int j = jStart; j < jEnd; j++) {
      dxvx = fdo_.apply<SWS::X>(vX, i + 1, j, SWS::DK);
      dyvy = fdo_.apply<SWS::Y>(vY, i, j, SWS::DK);
      dzvz = fdo_.applyZ<Variant>(vZ, i, j, SWS::DK);

      sigmaXX(i, j) += ((dyvy + dzvz) * lambda(i, j) + (lambda(i, j) + 2.0 * mu(i, j)) * dxvx) * dt;

      sigmaYY(i, j) += ((dxvx + dzvz) * lambda(i, j) + (lambda(i, j) + 2.0 * mu(i, j)) * dyvy) * dt;

      sigmaZZ(i, j) += ((dxvx + dyvy) * lambda(i, j) + (lambda(i, j) + 2.0 * mu(i, j)) * dzvz) * dt;

      sigmaXY(i, j) +=
        (fdo_.apply<SWS::Y>(vX, i, j + 1, SWS::DK) + fdo_.apply<SWS::X>(vY, i, j, SWS::DK)) * muXY(i, j) * dt;

      sigmaXZ(i, j) +=
        (fdo_.applyZ<Variant>(vX, i, j, SWS::DK + 1) + fdo_.apply<SWS::X>(vZ, i, j, SWS::DK)) * muXZ(i, j) * dt;

      sigmaYZ(i, j) +=
        (fdo_.applyZ<Variant>(vY, i, j, SWS::DK + 1) + fdo_.apply<SWS::Y>(vZ, i, j + 1, SWS::DK)) * muYZ(i, j) *
        dt;
    }
  }

  LOG(SWS::LOG_TRACE, "[stop] Computing fused stress at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  IOManager::getInstance().stop<COMPUTE_STRESS>(ts, ii, jj, kk, SWS::NB_STRESS_FIELD_COMPONENTS);

  MetricsManager::getInstance()->stop("ComputeStress");

  return 0;
}
#endif // BLOCKWISE_FDO

namespace {
/* Tap strides (in elements) of a tile along X, Y, Z, derived from its indexer so the raw
 * kernels stay layout-agnostic. */
struct Strides
{
  long x, y, z;
};

template<typename Tile>
Strides
stridesOf(const Tile& f)
{
  const long o = f.index(0, 0, 0);
  return { long(f.index(1, 0, 0)) - o, long(f.index(0, 1, 0)) - o, long(f.index(0, 0, 1)) - o };
}

template<typename Tile>
bool
sameShape(const Tile& a, const Tile& b)
{
  return a.dimension(SWS::X) == b.dimension(SWS::X) && a.dimension(SWS::Y) == b.dimension(SWS::Y) &&
         a.dimension(SWS::Z) == b.dimension(SWS::Z);
}

/* Geometry of the six halo faces of a tile, in the buffer layouts of HaloManager (dense
 * Y_MAJOR boxes, see setExtractOffsets/setUpdateOffsets). Send faces: LEFT/RIGHT hold planes
 * i in [hx, 2hx) / [iEnd - hx, iEnd) over the full (j, k) storage extent, BACKWARD/FORWARD
 * planes j in [hy, 2hy) / [jEnd - hy, jEnd) over the full (i, k) extent, BOTTOM/TOP planes k in
 * [hz, 2hz) / [kEnd - hz, kEnd) over the full (i, j) extent. Receive faces: the same boxes
 * landing on the tile's halo margin, i in [0, hx) / [iEnd, iEnd + hx), and so on. Tile cell
 * (i, j, k) is at offset (i * ny + j) * nz + k. */
struct HaloFaces
{
  int ny, nz, hx, hy, hz, iEnd, jEnd, kEnd;

  template<typename Tile>
  explicit HaloFaces(const Tile& t)
    : ny(t.ny())
    , nz(t.nz())
    , hx(t.hnx())
    , hy(t.hny())
    , hz(t.hnz())
    , iEnd(t.iEnd())
    , jEnd(t.jEnd())
    , kEnd(t.kEnd())
  {
  }

  /* Copies the interior cells [kStart, kEnd) of the freshly computed column (i, j), plus its two
   * Z-face runs, into the faces that contain it. `col` points at the tile cell (i, j, 0). */
  inline void extractColumn(const SWS::RealType* __restrict col,
                            SWS::RealType* const* buf,
                            const int i,
                            const int j) const noexcept
  {
    const int kStart = hz;
    const long ij = long(i) * ny + j;
    for (int t = 0; t < hz; t++) {
      buf[SWS::BOTTOM][ij * hz + t] = col[hz + t];
      buf[SWS::TOP][ij * hz + t] = col[kEnd - hz + t];
    }
    const auto run = [&](SWS::RealType* __restrict dst) {
      for (int k = kStart; k < kEnd; k++) {
        dst[k] = col[k];
      }
    };
    if (i < 2 * hx) {
      run(buf[SWS::LEFT] + (long(i - hx) * ny + j) * nz);
    }
    if (i >= iEnd - hx) {
      run(buf[SWS::RIGHT] + (long(i - (iEnd - hx)) * ny + j) * nz);
    }
    if (j < 2 * hy) {
      run(buf[SWS::BACKWARD] + (long(i) * hy + (j - hy)) * nz);
    }
    if (j >= jEnd - hy) {
      run(buf[SWS::FORWARD] + (long(i) * hy + (j - (jEnd - hy))) * nz);
    }
  }

  /* Unpacks the received LEFT/RIGHT faces (whole planes, one contiguous copy each). */
  inline void unpackX(SWS::RealType* const tile, SWS::RealType* const* buf) const noexcept
  {
    const size_t n = size_t(hx) * ny * nz;
    std::memcpy(tile, buf[SWS::LEFT], n * sizeof(SWS::RealType));
    std::memcpy(tile + long(iEnd) * ny * nz, buf[SWS::RIGHT], n * sizeof(SWS::RealType));
  }

  /* Unpacks the received BACKWARD/FORWARD faces of plane i (one contiguous run each). */
  inline void unpackY(SWS::RealType* const tile, SWS::RealType* const* buf, const int i) const noexcept
  {
    const size_t n = size_t(hy) * nz;
    std::memcpy(tile + long(i) * ny * nz, buf[SWS::BACKWARD] + long(i) * n, n * sizeof(SWS::RealType));
    std::memcpy(
      tile + (long(i) * ny + jEnd) * nz, buf[SWS::FORWARD] + long(i) * n, n * sizeof(SWS::RealType));
  }

  /* Unpacks the received BOTTOM/TOP cells of column (i, j); `col` points at tile cell (i, j, 0). */
  inline void unpackZ(SWS::RealType* __restrict col,
                      SWS::RealType* const* buf,
                      const int i,
                      const int j) const noexcept
  {
    const long ij = long(i) * ny + j;
    for (int t = 0; t < hz; t++) {
      col[t] = buf[SWS::BOTTOM][ij * hz + t];
      col[kEnd + t] = buf[SWS::TOP][ij * hz + t];
    }
  }

  /* Writes the single tile cell (i, j, k) into every face that contains it; used after a
   * point update (source injection) that follows the sweep. */
  inline void extractCell(const SWS::RealType v,
                          SWS::RealType* const* buf,
                          const int i,
                          const int j,
                          const int k) const noexcept
  {
    if (i >= hx && i < 2 * hx)
      buf[SWS::LEFT][(long(i - hx) * ny + j) * nz + k] = v;
    if (i >= iEnd - hx && i < iEnd)
      buf[SWS::RIGHT][(long(i - (iEnd - hx)) * ny + j) * nz + k] = v;
    if (j >= hy && j < 2 * hy)
      buf[SWS::BACKWARD][(long(i) * hy + (j - hy)) * nz + k] = v;
    if (j >= jEnd - hy && j < jEnd)
      buf[SWS::FORWARD][(long(i) * hy + (j - (jEnd - hy))) * nz + k] = v;
    if (k >= hz && k < 2 * hz)
      buf[SWS::BOTTOM][(long(i) * ny + j) * hz + (k - hz)] = v;
    if (k >= kEnd - hz && k < kEnd)
      buf[SWS::TOP][(long(i) * ny + j) * hz + (k - (kEnd - hz))] = v;
  }
};

/* Halo-buffer pointers of one tile, [component][location]. */
template<typename HaloField, int N>
void
haloPointers(const HaloField& h, const int ii, const int jj, const int kk, SWS::RealType* (&buf)[N][6])
{
  for (int c = 0; c < N; c++) {
    for (auto l : { SWS::LEFT, SWS::RIGHT, SWS::BACKWARD, SWS::FORWARD, SWS::BOTTOM, SWS::TOP }) {
      buf[c][l] = h(c)(ii, jj, kk)(l);
    }
  }
}
} // namespace

/* `raw` kernel variant (Phase 1.1b of sewas_transformation_plan_en.md): the fused velocity
 * update as one (i, j, k) sweep over raw pointers, with CentralFDOperator::tap<d>() for all
 * three directions, instead of per-(i, j)-column Eigen expressions. Same expressions, shifts
 * and summation order as computeVelocityFused(); not bit-identical (the compiler may contract
 * differently), validated against the oracle like the other variants. */
int
LinearSeismicWaveModel::computeVelocityRaw(const int ts,
                                           const int ii,
                                           const int jj,
                                           const int kk,
                                           const SWS::VelocityHalo* vH,
                                           const SWS::StressFieldHalo* sigmaHR)
{
  MetricsManager::getInstance()->start("ComputeVelocity");

  IOManager::getInstance().start<COMPUTE_VELOCITY>(ts, ii, jj, kk);

  auto* pData = DataSet::getInstance();

  auto& vX = v_(SWS::X)(ii, jj, kk);
  auto& vY = v_(SWS::Y)(ii, jj, kk);
  auto& vZ = v_(SWS::Z)(ii, jj, kk);

  const auto& tBx = pData->b(SWS::X)(ii, jj, kk);
  const auto& tBy = pData->b(SWS::Y)(ii, jj, kk);
  const auto& tBz = pData->b(SWS::Z)(ii, jj, kk);

  const auto& tSxx = sigma_(SWS::XX)(ii, jj, kk);
  const auto& tSyy = sigma_(SWS::YY)(ii, jj, kk);
  const auto& tSzz = sigma_(SWS::ZZ)(ii, jj, kk);
  const auto& tSxy = sigma_(SWS::XY)(ii, jj, kk);
  const auto& tSxz = sigma_(SWS::XZ)(ii, jj, kk);
  const auto& tSyz = sigma_(SWS::YZ)(ii, jj, kk);

  assert(sameShape(vX, vY) && sameShape(vX, vZ) && sameShape(vX, tBx) && sameShape(vX, tBy) &&
         sameShape(vX, tBz) && sameShape(vX, tSxx) && sameShape(vX, tSyy) && sameShape(vX, tSzz) &&
         sameShape(vX, tSxy) && sameShape(vX, tSxz) && sameShape(vX, tSyz));

  const auto s = stridesOf(vX);
  // z is the contiguous axis (Y_MAJOR): the k loop below relies on a compile-time unit stride
  // to vectorize with plain vector loads.
  assert(s.z == 1);

  SWS::RealType* __restrict pvx = vX.data().data();
  SWS::RealType* __restrict pvy = vY.data().data();
  SWS::RealType* __restrict pvz = vZ.data().data();
  const SWS::RealType* __restrict bx = tBx.data().data();
  const SWS::RealType* __restrict by = tBy.data().data();
  const SWS::RealType* __restrict bz = tBz.data().data();
  const SWS::RealType* __restrict sxx = tSxx.data().data();
  const SWS::RealType* __restrict syy = tSyy.data().data();
  const SWS::RealType* __restrict szz = tSzz.data().data();
  const SWS::RealType* __restrict sxy = tSxy.data().data();
  const SWS::RealType* __restrict sxz = tSxz.data().data();
  const SWS::RealType* __restrict syz = tSyz.data().data();

  const int iStart = vX.iStart(), iEnd = vX.iEnd();
  const int jStart = vX.jStart(), jEnd = vX.jEnd();
  const int kStart = vX.kStart(), kEnd = vX.kEnd();

  const SWS::RealType dt = 2 * dt_;

  const HaloFaces faces(vX);
  assert(s.x == long(faces.ny) * faces.nz && s.y == faces.nz && vX.index(0, 0, 0) == 0);
  SWS::RealType* hbuf[3][6];
  if (vH) {
    haloPointers(*vH, ii, jj, kk, hbuf);
  }
  // Received stress faces, unpacked right before the taps that read them: X faces of
  // sxx/sxy/sxz, Y faces of syy/sxy/syz, Z faces of szz/sxz/syz. The writes go through pointers
  // derived from the (restrict) read pointers.
  SWS::RealType* rbuf[6][6];
  if (sigmaHR) {
    haloPointers(*sigmaHR, ii, jj, kk, rbuf);
    faces.unpackX(const_cast<SWS::RealType*>(sxx), rbuf[SWS::XX]);
    faces.unpackX(const_cast<SWS::RealType*>(sxy), rbuf[SWS::XY]);
    faces.unpackX(const_cast<SWS::RealType*>(sxz), rbuf[SWS::XZ]);
  }

  LOG(SWS::LOG_TRACE, "[start] Computing raw velocity at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  for (int i = iStart; i < iEnd; i++) {
    if (sigmaHR) {
      faces.unpackY(const_cast<SWS::RealType*>(syy), rbuf[SWS::YY], i);
      faces.unpackY(const_cast<SWS::RealType*>(sxy), rbuf[SWS::XY], i);
      faces.unpackY(const_cast<SWS::RealType*>(syz), rbuf[SWS::YZ], i);
    }
    for (int j = jStart; j < jEnd; j++) {
      const long o = vX.index(i, j, 0);
      if (sigmaHR) {
        faces.unpackZ(const_cast<SWS::RealType*>(szz) + o, rbuf[SWS::ZZ], i, j);
        faces.unpackZ(const_cast<SWS::RealType*>(sxz) + o, rbuf[SWS::XZ], i, j);
        faces.unpackZ(const_cast<SWS::RealType*>(syz) + o, rbuf[SWS::YZ], i, j);
      }
      // The tile arrays never alias, but GCC ignores __restrict on local pointers and gives up
      // on runtime alias checks for this many streams: assert independence explicitly.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#elif defined(__clang__)
#pragma clang loop vectorize(assume_safety)
#endif
      for (int k = kStart; k < kEnd; k++) {
        const long c = o + k;

        pvx[c] +=
          (fdo_.tap<SWS::X>(sxx + c, s.x) + fdo_.tap<SWS::Y>(sxy + c, s.y) + fdo_.tap<SWS::Z>(sxz + c, 1L)) *
          dt * bx[c];

        pvy[c] += (fdo_.tap<SWS::X>(sxy + c, s.x, 1) + fdo_.tap<SWS::Y>(syy + c, s.y, 1) +
                   fdo_.tap<SWS::Z>(syz + c, 1L)) *
                  dt * by[c];

        pvz[c] += (fdo_.tap<SWS::X>(sxz + c, s.x, 1) + fdo_.tap<SWS::Y>(syz + c, s.y) +
                   fdo_.tap<SWS::Z>(szz + c, 1L, 1)) *
                  dt * bz[c];
      }

      // The column is still in L1: write its share of the send halos now rather than re-read
      // the tile from memory in a separate extraction pass.
      if (vH) {
        faces.extractColumn(pvx + o, hbuf[SWS::X], i, j);
        faces.extractColumn(pvy + o, hbuf[SWS::Y], i, j);
        faces.extractColumn(pvz + o, hbuf[SWS::Z], i, j);
      }
    }
  }

  LOG(SWS::LOG_TRACE, "[stop] Computing raw velocity at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  addVelocitySource(SWS::X, ts, ii, jj, kk);
  addVelocitySource(SWS::Y, ts, ii, jj, kk);

  // Sources are injected after the sweep: refresh the halo copies of the source cells.
  if (vH) {
    for (auto d : { SWS::X, SWS::Y }) {
      const auto& t = v_(d)(ii, jj, kk);
      if (t.hasSource()) {
        for (size_t n = 0; n < t.is().size(); n++) {
          const int i = t.is()[n], j = t.js()[n], k = t.ks()[n];
          faces.extractCell(t(i, j, k), hbuf[d], i, j, k);
        }
      }
    }
  }

  IOManager::getInstance().stop<COMPUTE_VELOCITY>(ts, ii, jj, kk);

  MetricsManager::getInstance()->stop("ComputeVelocity");

  return 0;
}

/* `raw` counterpart of computeStressFused(): one (i, j, k) sweep, the three diagonal
 * derivatives evaluated once per cell, lambda/mu of the XX component shared by the diagonal
 * stresses (see computeStressFused() for why that is value-identical). */
int
LinearSeismicWaveModel::computeStressRaw(const int ts,
                                         const int ii,
                                         const int jj,
                                         const int kk,
                                         const SWS::StressFieldHalo* sigmaH,
                                         const SWS::VelocityHalo* vHR)
{
  MetricsManager::getInstance()->start("ComputeStress");

  IOManager::getInstance().start<COMPUTE_STRESS>(ts, ii, jj, kk);

  auto* pData = DataSet::getInstance();

  const auto& tLambda = pData->lambda(SWS::XX)(ii, jj, kk);
  const auto& tMu = pData->mu(SWS::XX)(ii, jj, kk);
  const auto& tMuXY = pData->mu(SWS::XY)(ii, jj, kk);
  const auto& tMuXZ = pData->mu(SWS::XZ)(ii, jj, kk);
  const auto& tMuYZ = pData->mu(SWS::YZ)(ii, jj, kk);

  const auto& tVx = v_(SWS::X)(ii, jj, kk);
  const auto& tVy = v_(SWS::Y)(ii, jj, kk);
  const auto& tVz = v_(SWS::Z)(ii, jj, kk);

  auto& sigmaXX = sigma_(SWS::XX)(ii, jj, kk);
  auto& sigmaYY = sigma_(SWS::YY)(ii, jj, kk);
  auto& sigmaZZ = sigma_(SWS::ZZ)(ii, jj, kk);
  auto& sigmaXY = sigma_(SWS::XY)(ii, jj, kk);
  auto& sigmaXZ = sigma_(SWS::XZ)(ii, jj, kk);
  auto& sigmaYZ = sigma_(SWS::YZ)(ii, jj, kk);

  assert(sameShape(tVx, tVy) && sameShape(tVx, tVz) && sameShape(tVx, tLambda) && sameShape(tVx, tMu) &&
         sameShape(tVx, tMuXY) && sameShape(tVx, tMuXZ) && sameShape(tVx, tMuYZ) && sameShape(tVx, sigmaXX) &&
         sameShape(tVx, sigmaYY) && sameShape(tVx, sigmaZZ) && sameShape(tVx, sigmaXY) &&
         sameShape(tVx, sigmaXZ) && sameShape(tVx, sigmaYZ));

  const auto s = stridesOf(tVx);
  // z is the contiguous axis (Y_MAJOR): the k loop below relies on a compile-time unit stride
  // to vectorize with plain vector loads.
  assert(s.z == 1);

  const SWS::RealType* __restrict vx = tVx.data().data();
  const SWS::RealType* __restrict vy = tVy.data().data();
  const SWS::RealType* __restrict vz = tVz.data().data();
  const SWS::RealType* __restrict lambda = tLambda.data().data();
  const SWS::RealType* __restrict mu = tMu.data().data();
  const SWS::RealType* __restrict muXY = tMuXY.data().data();
  const SWS::RealType* __restrict muXZ = tMuXZ.data().data();
  const SWS::RealType* __restrict muYZ = tMuYZ.data().data();
  SWS::RealType* __restrict sxx = sigmaXX.data().data();
  SWS::RealType* __restrict syy = sigmaYY.data().data();
  SWS::RealType* __restrict szz = sigmaZZ.data().data();
  SWS::RealType* __restrict sxy = sigmaXY.data().data();
  SWS::RealType* __restrict sxz = sigmaXZ.data().data();
  SWS::RealType* __restrict syz = sigmaYZ.data().data();

  const int iStart = tVx.iStart(), iEnd = tVx.iEnd();
  const int jStart = tVx.jStart(), jEnd = tVx.jEnd();
  const int kStart = tVx.kStart(), kEnd = tVx.kEnd();

  const SWS::RealType dt = 2 * dt_;

  const HaloFaces faces(sigmaXX);
  assert(s.x == long(faces.ny) * faces.nz && s.y == faces.nz && tVx.index(0, 0, 0) == 0);
  SWS::RealType* hbuf[6][6];
  if (sigmaH) {
    haloPointers(*sigmaH, ii, jj, kk, hbuf);
  }
  // Received velocity faces (all three components are tapped along X, Y and Z), unpacked right
  // before the taps that read them; see computeVelocityRaw().
  SWS::RealType* rbuf[3][6];
  SWS::RealType* const pv[3] = { const_cast<SWS::RealType*>(vx),
                                 const_cast<SWS::RealType*>(vy),
                                 const_cast<SWS::RealType*>(vz) };
  if (vHR) {
    haloPointers(*vHR, ii, jj, kk, rbuf);
    for (int d = 0; d < 3; d++) {
      faces.unpackX(pv[d], rbuf[d]);
    }
  }

  LOG(SWS::LOG_TRACE, "[start] Computing raw stress at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  for (int i = iStart; i < iEnd; i++) {
    if (vHR) {
      for (int d = 0; d < 3; d++) {
        faces.unpackY(pv[d], rbuf[d], i);
      }
    }
    for (int j = jStart; j < jEnd; j++) {
      const long o = tVx.index(i, j, 0);
      if (vHR) {
        for (int d = 0; d < 3; d++) {
          faces.unpackZ(pv[d] + o, rbuf[d], i, j);
        }
      }
      // The tile arrays never alias, but GCC ignores __restrict on local pointers and gives up
      // on runtime alias checks for this many streams: assert independence explicitly.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#elif defined(__clang__)
#pragma clang loop vectorize(assume_safety)
#endif
      for (int k = kStart; k < kEnd; k++) {
        const long c = o + k;

        const SWS::RealType dxvx = fdo_.tap<SWS::X>(vx + c, s.x, 1);
        const SWS::RealType dyvy = fdo_.tap<SWS::Y>(vy + c, s.y);
        const SWS::RealType dzvz = fdo_.tap<SWS::Z>(vz + c, 1L);

        const SWS::RealType l = lambda[c];
        const SWS::RealType l2m = l + SWS::RealType(2.0) * mu[c];

        sxx[c] += ((dyvy + dzvz) * l + l2m * dxvx) * dt;
        syy[c] += ((dxvx + dzvz) * l + l2m * dyvy) * dt;
        szz[c] += ((dxvx + dyvy) * l + l2m * dzvz) * dt;

        sxy[c] += (fdo_.tap<SWS::Y>(vx + c, s.y, 1) + fdo_.tap<SWS::X>(vy + c, s.x)) * muXY[c] * dt;
        sxz[c] += (fdo_.tap<SWS::Z>(vx + c, 1L, 1) + fdo_.tap<SWS::X>(vz + c, s.x)) * muXZ[c] * dt;
        syz[c] += (fdo_.tap<SWS::Z>(vy + c, 1L, 1) + fdo_.tap<SWS::Y>(vz + c, s.y, 1)) * muYZ[c] * dt;
      }

      // See computeVelocityRaw(): extract the send halos while the column is hot.
      if (sigmaH) {
        faces.extractColumn(sxx + o, hbuf[SWS::XX], i, j);
        faces.extractColumn(syy + o, hbuf[SWS::YY], i, j);
        faces.extractColumn(szz + o, hbuf[SWS::ZZ], i, j);
        faces.extractColumn(sxy + o, hbuf[SWS::XY], i, j);
        faces.extractColumn(sxz + o, hbuf[SWS::XZ], i, j);
        faces.extractColumn(syz + o, hbuf[SWS::YZ], i, j);
      }
    }
  }

  LOG(SWS::LOG_TRACE, "[stop] Computing raw stress at time-step {} on tile ({}, {}, {})", ts, ii, jj, kk);

  IOManager::getInstance().stop<COMPUTE_STRESS>(ts, ii, jj, kk);

  MetricsManager::getInstance()->stop("ComputeStress");

  return 0;
}

template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeVelocityTile(const int ts, const int ii, const int jj, const int kk)
{
#ifdef BLOCKWISE_FDO
  if (pm_.fuseFields()) {
    return computeVelocityFused<Variant>(ts, ii, jj, kk);
  }
#endif

  for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
    computeVelocity<Variant>(d, ts, ii, jj, kk);
  }

  return 0;
}

template<SWS::KernelVariant Variant>
int
LinearSeismicWaveModel::computeStressTile(const int ts, const int ii, const int jj, const int kk)
{
#ifdef BLOCKWISE_FDO
  if (pm_.fuseFields()) {
    return computeStressFused<Variant>(ts, ii, jj, kk);
  }
#endif

  for (auto sc : { SWS::XX, SWS::YY, SWS::ZZ, SWS::XY, SWS::XZ, SWS::YZ }) {
    computeStress<Variant>(sc, ts, ii, jj, kk);
  }

  return 0;
}

bool
LinearSeismicWaveModel::exchangesHaloInKernel()
{
  return pInstance_->pm_.kernelVariant() == SWS::KernelVariant::Raw;
}

int
LinearSeismicWaveModel::computeVelocityTileWrapper(const int ts,
                                                   const int ii,
                                                   const int jj,
                                                   const int kk,
                                                   const SWS::VelocityHalo* vHSend,
                                                   const SWS::StressFieldHalo* sigmaHRecv)
{
  auto* pMesh = Mesh3DPartitioning::getInstance();

  const int lii = pMesh->lii(ii);
  const int ljj = pMesh->ljj(jj);
  const int lkk = pMesh->lkk(kk);

  const auto variant = pInstance_->pm_.kernelVariant();
  if (variant == SWS::KernelVariant::Raw) {
    return pInstance_->computeVelocityRaw(ts, lii, ljj, lkk, vHSend, sigmaHRecv);
  }
  if (variant == SWS::KernelVariant::Legacy) {
    return pInstance_->computeVelocityTile<SWS::KernelVariant::Legacy>(ts, lii, ljj, lkk);
  }
  return pInstance_->computeVelocityTile<SWS::KernelVariant::Unaligned>(ts, lii, ljj, lkk);
}

int
LinearSeismicWaveModel::computeStressTileWrapper(const int ts,
                                                 const int ii,
                                                 const int jj,
                                                 const int kk,
                                                 const SWS::StressFieldHalo* sigmaHSend,
                                                 const SWS::VelocityHalo* vHRecv)
{
  auto* pMesh = Mesh3DPartitioning::getInstance();

  const int lii = pMesh->lii(ii);
  const int ljj = pMesh->ljj(jj);
  const int lkk = pMesh->lkk(kk);

  const auto variant = pInstance_->pm_.kernelVariant();
  if (variant == SWS::KernelVariant::Raw) {
    return pInstance_->computeStressRaw(ts, lii, ljj, lkk, sigmaHSend, vHRecv);
  }
  if (variant == SWS::KernelVariant::Legacy) {
    return pInstance_->computeStressTile<SWS::KernelVariant::Legacy>(ts, lii, ljj, lkk);
  }
  return pInstance_->computeStressTile<SWS::KernelVariant::Unaligned>(ts, lii, ljj, lkk);
}

template int LinearSeismicWaveModel::computeVelocity<SWS::KernelVariant::Legacy>(
  const SWS::Directions&, const int&, const int&, const int&, const int&);
template int LinearSeismicWaveModel::computeVelocity<SWS::KernelVariant::Unaligned>(
  const SWS::Directions&, const int&, const int&, const int&, const int&);

template int LinearSeismicWaveModel::computeStress<SWS::KernelVariant::Legacy>(
  const SWS::StressFieldComponents&, const int&, const int&, const int&, const int&);
template int LinearSeismicWaveModel::computeStress<SWS::KernelVariant::Unaligned>(
  const SWS::StressFieldComponents&, const int&, const int&, const int&, const int&);

void
LinearSeismicWaveModel::addVelocitySource(const SWS::Directions& d,
                                          const int ts,
                                          const int ii,
                                          const int jj,
                                          const int kk)
{
  if (!v_(d)(ii, jj, kk).hasSource())
    return;

  /* Get the source coordinates */
  const auto& is = v_(d)(ii, jj, kk).is();
  const auto& js = v_(d)(ii, jj, kk).js();
  const auto& ks = v_(d)(ii, jj, kk).ks();

  const auto& rho = DataSet::getInstance()->rho()(ii, jj, kk);

  auto& vX = v_(SWS::X)(ii, jj, kk);
  auto& vY = v_(SWS::Y)(ii, jj, kk);

  const auto nsrc = pm_.sources().size();

  const auto dt = 2 * dt_;
  const auto l = ts / 2;

  switch (d) {
    case SWS::X: {

      LOG(SWS::LOG_TRACE,
          "[start] Updating velocity source for Vx at time-step {} on tile ({}, {}, {})",
          ts,
          ii,
          jj,
          kk);

      static const SWS::RealType a = sin(135. * M_PI / 180.) * 10.e6 * 2.0 * M_PI * M_PI * 7. * 7.;
      for (auto s = 0; s < nsrc; ++s) {
        auto i = is[s];
        auto j = js[s];
        auto k = ks[s];
        vX(i, j, k) -= a * ((l - 1) * dt - 1.2 / 7.) *
                       exp(-M_PI * M_PI * 7. * 7. * ((l - 1) * dt - 1.2 / 7.) * ((l - 1) * dt - 1.2 / 7.)) *
                       dt / rho(i, j, k);
      }

      LOG(SWS::LOG_TRACE,
          "[stop] Updating velocity source for Vx at time-step {} on tile ({}, {}, {})",
          ts,
          ii,
          jj,
          kk);

      break;
    }
    case SWS::Y: {

      LOG(SWS::LOG_TRACE,
          "[start] Updating velocity source for Vy at time-step {} on tile ({}, {}, {})",
          ts,
          ii,
          jj,
          kk);

      static const SWS::RealType b = cos(135. * M_PI / 180.) * 10.e6 * 2.0 * M_PI * M_PI * 7. * 7.;
      for (auto s = 0; s < nsrc; ++s) {
        auto i = is[s];
        auto j = js[s];
        auto k = ks[s];
        vY(i, j, k) -= b * ((l - 1) * dt - 1.2 / 7.) *
                       exp(-M_PI * M_PI * 7. * 7. * ((l - 1) * dt - 1.2 / 7.) * ((l - 1) * dt - 1.2 / 7.)) *
                       dt / rho(i, j, k);
      }

      LOG(SWS::LOG_TRACE,
          "[stop] Updating velocity source for Vy at time-step {} on tile ({}, {}, {})",
          ts,
          ii,
          jj,
          kk);

      break;
    }
    case SWS::Z:
      break;
    default:
      LOG(SWS::LOG_ERROR,
          "Unknown spatial direction {} requested within LinearSeismicWaveModel::addVelocitySource()",
          static_cast<int>(d));
      break;
  }
}

void
LinearSeismicWaveModel::initialize(const int ii, const int jj, const int kk)
{
  auto* pMesh = Mesh3DPartitioning::getInstance();

  const int lii = pMesh->lii(ii);
  const int ljj = pMesh->ljj(jj);
  const int lkk = pMesh->lkk(kk);

  LOG(SWS::LOG_DEBUG, "[start] Initializing velocity and stress fields on tile ({}, {}, {})", ii, jj, kk);

  // Velocity
  for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
    v_(d)(lii, ljj, lkk) = 0.0;
  }

  // Stress field
  for (auto sc : { SWS::XX, SWS::YY, SWS::ZZ, SWS::XY, SWS::XZ, SWS::YZ }) {
    sigma_(sc)(lii, ljj, lkk) = 0.0;
  }

  LOG(SWS::LOG_DEBUG, "[stop] Initializing velocity and stress fields on tile ({}, {}, {})", ii, jj, kk);
}

void
LinearSeismicWaveModel::setVelocitySourceLocations()
{
  auto pMesh = Mesh3DPartitioning::getInstance();

  const auto ds = CartesianMesh3D::getInstance()->ds();

  LOG(SWS::LOG_DEBUG, "[start] Evaluating velocity source locations");

  const auto cx = pm_.cx();
  const auto cy = pm_.cy();
  const auto cz = pm_.cz();

  for (auto& source : pm_.sources()) {
    const auto xs = pm_.xs().at(source);
    const auto ys = pm_.ys().at(source);
    const auto zs = pm_.zs().at(source);

    // Find the coordinates of the spatial cell to which belongs the source s
    const int i = floor(xs / ds) + 1;
    const int j = floor(ys / ds) + 1;
    const int k = floor(zs / ds) + 1;

    // Find the coordinates of the spatial block to which belongs the source s
    const auto ii = i / cx;
    const auto jj = j / cy;
    const auto kk = k / cz;

    // Relocating the source location to take into account the halo
    const auto is = i % cx + v_(0)(ii, jj, kk).iStart();
    const auto js = j % cy + v_(0)(ii, jj, kk).jStart();
    const auto ks = k % cz + v_(0)(ii, jj, kk).kStart();

    auto rank = ExecutionContext::rank();

    if (rank == Mesh3DPartitioning::getInstance()->rank_of(ii, jj, kk)) {
      // The location (is,js,ks) contains a source
      LOG(SWS::LOG_INFO,
          "Found velocity source at cell ({}, {}, {}) within the tile ({}, {}, {})",
          is,
          js,
          ks,
          ii,
          jj,
          kk);
      for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
        v_(d)(ii, jj, kk).addSource(is, js, ks);
      }
    }
  } // sources

  LOG(SWS::LOG_DEBUG, "[stop] Evaluating velocity source locations");
}

LinearSeismicWaveModel::LinearSeismicWaveModel(const CentralFDOperator& fdo,
                                               const SEWASParameterManager& pm)
  : fdo_(fdo)
  , pm_(pm)
{
  nt_ = 2 * pm.nt(); // Using of a staggered-grid
  tmax_ = pm.tmax();

  dt_ = tmax_ / nt_;

  LOG(SWS::LOG_INFO, "Adjusted temporal discretization step: dt = {}", dt_);
  LOG(SWS::LOG_INFO, "Adjusted temporal mesh size: nt={}", nt_);

  auto pMesh = Mesh3DPartitioning::getInstance();

  // Velocity
  for (auto d : { SWS::X, SWS::Y, SWS::Z }) {
    pMesh->buildSpatialField(v_(d));
  }
  setVelocitySourceLocations();

  // Stress field
  for (auto sc : { SWS::XX, SWS::YY, SWS::ZZ, SWS::XY, SWS::XZ, SWS::YZ }) {
    pMesh->buildSpatialField(sigma_(sc));
  }

  if (nullptr == HaloManager::getInstance(sigma_, v_, fdo_.hnx(), fdo_.hny(), fdo_.hnz())) {
    LOG(SWS::LOG_CRITICAL, "Unable to create an instance of HaloManager. Exiting...");
    exit(SWS::OBJECT_CREATION_FAILURE);
  }

  // Build the IO manager
  IOManager::getInstance(nt_, pMesh->lnxx(), pMesh->lnyy(), pMesh->lnzz()).init();
}

LinearSeismicWaveModel::~LinearSeismicWaveModel()
{
  IOManager::getInstance().finalize();

  HaloManager::releaseInstance();
}
