#ifndef PROB_H
#define PROB_H

#include <cmath>

#include <AMReX_Print.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Geometry.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_REAL.H>
#include <AMReX_GpuMemory.H>

#include "mechanism.H"
#include "PeleC.H"
#include "IndexDefines.H"
#include "Constants.H"
#include "PelePhysics.H"
#include "Tagging.H"
#include "ProblemSpecificFunctions.H"
#include "prob_parm.H"

// Argon specific gas constants (CGS)
// R_Ar = RU / MW_Ar = 8.31446261815324e7 / 39.948 erg/(g·K)
AMREX_GPU_DEVICE_MANAGED constexpr amrex::Real Ar_R    = 2.081263e6; // erg/(g·K)
AMREX_GPU_DEVICE_MANAGED constexpr amrex::Real Ar_gm1  = 2.0 / 3.0; // gamma - 1 for gamma=5/3

// Power-law transport coefficients for argon (CGS units).
// mu(T) = sum_k mu_cgs[k] * T^k  [g/(cm·s)]
// mu_cgs = argon_mu_SI * 10  (Pa·s -> Poise)
AMREX_GPU_DEVICE_MANAGED constexpr amrex::Real argon_mu_cgs[5] = {
  2.3566e-05, 7.2985e-07, -1.1049e-10, 1.1027e-14, -4.0440e-19};

// lam(T) = sum_k lam_cgs[k] * T^k  [erg/(cm·s·K)]
// lam_cgs = argon_k_SI * 1e5  (W/(m·K) -> erg/(cm·s·K))
AMREX_GPU_DEVICE_MANAGED constexpr amrex::Real argon_lam_cgs[5] = {
  1.8768e+02, 5.8041e+00, -8.7878e-04, 8.7705e-08, -3.2157e-12};

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
pc_initdata(
  int i,
  int j,
  int k,
  amrex::Array4<amrex::Real> const& state,
  amrex::GeometryData const& geomdata,
  ProbParmDevice const& prob_parm)
{
  const amrex::Real* prob_lo = geomdata.ProbLo();
  const amrex::Real* dx = geomdata.CellSize();
  const amrex::Real x = prob_lo[0] + (i + 0.5) * dx[0];

  // Tanh blending: fac=0 -> left (post-shock), fac=1 -> right (pre-shock)
  const amrex::Real th  = std::tanh((x - prob_parm.x_shock) / prob_parm.delta);
  const amrex::Real fac = 0.5 * (1.0 + th);

  const amrex::Real p_i   = prob_parm.p_l + (prob_parm.p_r - prob_parm.p_l) * fac;
  const amrex::Real T_i   = prob_parm.T_l + (prob_parm.T_r - prob_parm.T_l) * fac;
  const amrex::Real u_i   = prob_parm.u_l + (prob_parm.u_r - prob_parm.u_l) * fac;
  const amrex::Real rho_i = p_i / (Ar_R * T_i);
  const amrex::Real rhoe_i = p_i / Ar_gm1;

  state(i, j, k, URHO)  = rho_i;
  state(i, j, k, UMX)   = rho_i * u_i;
  state(i, j, k, UMY)   = 0.0;
#if AMREX_SPACEDIM == 3
  state(i, j, k, UMZ)   = 0.0;
#endif
  state(i, j, k, UEDEN) = rhoe_i + 0.5 * rho_i * u_i * u_i;
  state(i, j, k, UEINT) = rhoe_i;
  state(i, j, k, UTEMP) = T_i;
  for (int n = 0; n < NUM_SPECIES; n++) {
    state(i, j, k, UFS + n) = 0.0;
  }
  state(i, j, k, UFS) = rho_i; // single argon species
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
bcnormal(
  const amrex::Real* /*x*/,
  const amrex::Real s_int[NVAR],
  amrex::Real s_ext[NVAR],
  const int idir,
  const int sgn,
  const amrex::Real /*time*/,
  amrex::GeometryData const& /*geomdata*/,
  ProbParmDevice const& prob_parm,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& /*turb_fluc*/)
{
  // Left x boundary (idir=0, sgn=1): fixed post-shock inflow state.
  // All other Hard BCs: copy interior (should not be reached with current BC setup).
  if (idir == 0 && sgn == 1) {
    s_ext[URHO]  = prob_parm.rho_l;
    s_ext[UMX]   = prob_parm.rho_l * prob_parm.u_l;
    s_ext[UMY]   = 0.0;
#if AMREX_SPACEDIM == 3
    s_ext[UMZ]   = 0.0;
#endif
    s_ext[UEDEN] = prob_parm.rhoe_l + 0.5 * prob_parm.rho_l *
                   prob_parm.u_l * prob_parm.u_l;
    s_ext[UEINT] = prob_parm.rhoe_l;
    s_ext[UTEMP] = prob_parm.T_l;
    for (int n = 0; n < NUM_SPECIES; n++) {
      s_ext[UFS + n] = 0.0;
    }
    s_ext[UFS] = prob_parm.rho_l;
  } else {
    for (int n = 0; n < NVAR; n++) {
      s_ext[n] = s_int[n];
    }
  }
}

void pc_prob_close();

// Custom ProblemSpecificFunctions to inject power-law transport for argon.
struct ProblemSpecificFunctions : public DefaultProblemSpecificFunctions
{
  AMREX_GPU_HOST_DEVICE
  AMREX_FORCE_INLINE
  static void problem_modify_transport_coeffs(
    const bool get_xi,
    const bool get_mu,
    const bool get_lam,
    const bool /*get_Ddiag*/,
    const bool /*get_chi*/,
    const amrex::Real Tloc,
    const amrex::Real /*rholoc*/,
    amrex::Real* /*Yloc*/,
    amrex::Real* /*Ddiag*/,
    amrex::Real* /*chi_mix*/,
    amrex::Real& mu,
    amrex::Real& xi,
    amrex::Real& lam,
    pele::physics::transport::TransParm<
      pele::physics::PhysicsType::eos_type,
      pele::physics::PhysicsType::transport_type> const* /*tparm*/,
    ProbParmDevice const& /*prob_parm*/,
    const amrex::RealVect& /*x*/)
  {
    const amrex::Real T = Tloc;
    if (get_mu) {
      mu = argon_mu_cgs[0] +
           T * (argon_mu_cgs[1] +
           T * (argon_mu_cgs[2] +
           T * (argon_mu_cgs[3] +
           T *  argon_mu_cgs[4])));
    }
    if (get_lam) {
      lam = argon_lam_cgs[0] +
            T * (argon_lam_cgs[1] +
            T * (argon_lam_cgs[2] +
            T * (argon_lam_cgs[3] +
            T *  argon_lam_cgs[4])));
    }
    if (get_xi) {
      xi = 0.0; // argon: monatomic, bulk viscosity = 0
    }
  }
};

#endif
