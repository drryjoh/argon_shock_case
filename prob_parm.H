#ifndef PROB_PARM_H
#define PROB_PARM_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuMemory.H>

// Argon M=5.03 normal shock problem parameters.
// All values in CGS units (dyne/cm^2, g/cm^3, cm/s, K, erg/cm^3).
// Left state = post-shock (high p, high T, flowing right).
// Right state = pre-shock (ambient, at rest).
struct ProbParmDevice
{
  // Left (post-shock) state
  amrex::Real p_l   = 1.56880625e8;  // dyne/cm^2
  amrex::Real T_l   = 2632.24759509; // K
  amrex::Real u_l   = 116890.0;      // cm/s
  amrex::Real rho_l = 0.028635;      // g/cm^3
  amrex::Real rhoe_l;                // erg/cm^3, set in amrex_probinit

  // Right (pre-shock) state
  amrex::Real p_r   = 5.0e6;    // dyne/cm^2
  amrex::Real T_r   = 300.0;    // K
  amrex::Real u_r   = 0.0;      // cm/s
  amrex::Real rho_r = 0.008008; // g/cm^3
  amrex::Real rhoe_r;           // erg/cm^3, set in amrex_probinit

  // Tanh IC parameters
  amrex::Real x_shock = 3.0e-4; // cm, initial shock centre
  amrex::Real delta   = 5.0e-6; // cm, tanh half-width (50 nm)
};

struct ProbParmHost
{
  ProbParmHost() = default;
};

#endif
