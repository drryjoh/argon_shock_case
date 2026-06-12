#include "prob.H"

void
pc_prob_close()
{
}

extern "C" {
void
amrex_probinit(
  const int* /*init*/,
  const int* /*name*/,
  const int* /*namelen*/,
  const amrex::Real* /*problo*/,
  const amrex::Real* /*probhi*/)
{
  amrex::ParmParse pp("prob");

  // Allow overriding state values from input file.
  pp.query("p_l",   PeleC::h_prob_parm_device->p_l);
  pp.query("T_l",   PeleC::h_prob_parm_device->T_l);
  pp.query("u_l",   PeleC::h_prob_parm_device->u_l);
  pp.query("rho_l", PeleC::h_prob_parm_device->rho_l);
  pp.query("p_r",   PeleC::h_prob_parm_device->p_r);
  pp.query("T_r",   PeleC::h_prob_parm_device->T_r);
  pp.query("u_r",   PeleC::h_prob_parm_device->u_r);
  pp.query("rho_r", PeleC::h_prob_parm_device->rho_r);
  pp.query("x_shock", PeleC::h_prob_parm_device->x_shock);
  pp.query("delta",   PeleC::h_prob_parm_device->delta);

  // Pre-compute rhoe = p / (gamma - 1) for boundary condition ghost cells.
  // gamma = 5/3, gamma-1 = 2/3
  constexpr amrex::Real gm1 = 2.0 / 3.0;
  PeleC::h_prob_parm_device->rhoe_l = PeleC::h_prob_parm_device->p_l / gm1;
  PeleC::h_prob_parm_device->rhoe_r = PeleC::h_prob_parm_device->p_r / gm1;
}
}

void
PeleC::problem_post_timestep()
{
}

void
PeleC::problem_post_init()
{
}

void
PeleC::problem_post_restart()
{
}
