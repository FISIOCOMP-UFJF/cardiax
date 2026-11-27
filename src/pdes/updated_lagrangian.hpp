#ifndef UPDATED_LAGRANGIAN_HPP
#define UPDATED_LAGRANGIAN_HPP

#include "nonlinear_elasticity.hpp"
#ifdef CARDIAX_KOKKOS
#include <memory>
#include "kokkos/mech_kokkos.hpp"
#endif

//#define USE_AL

/** 
 * This class implements the Updated Lagrangian formulation
 * for the solution of nonlinear elasticity problems.
 */
class UpdatedLagrangian : public NonlinearElasticity
{
public:

  //! Constructor
  UpdatedLagrangian() {};

  //! Destructor
  ~UpdatedLagrangian() {};

  //! Assemble load vector associated with an active (initial) stress state
  //! The assembly of the active stress is performed on the reference
  //! configuration since it is easier....therefore we should use the
  //! reference fiber,sheet and normal directions (f0,s0,n0) and
  //! use the second Piola Kirchhoff stress tensor
  void assemble_active(const arma::vec & is,
                       std::vector<arma::mat33*> & vstrs,
                       std::vector<arma::mat33*> & vfib) { return; };

  //! Solve the nonlinear problem using Newton's method
  void solve();

  void pre_solve();
  void solve_old();

protected:

  //! Hand the material the coefficients of the Regazzoni-Quarteroni
  //! stabilisation term at one integration point (CMAME 373 (2021) 113506).
  //!
  //! The plain segregated scheme feeds the mechanics a constant Ta computed
  //! from the PREVIOUS stretch. That hides an implicit-explicit treatment of
  //! lambda and, whenever the active stiffness exceeds the passive one, puts
  //! an eigenvalue of the coupled iteration below -1: a period-2 oscillation
  //! that refining the time step makes worse, not better. Treating the active
  //! tension as an elastic force of stiffness Ka, rather than a constant one,
  //! brings that eigenvalue back inside the unit circle. The added term is
  //! O(dt), so the converged solution is unchanged.
  //!
  //! The term itself lives in IncompressibleMaterial::active_strain_energy,
  //! which is where the finite-difference stress and elasticity tensor are
  //! built -- that is how the stabilisation reaches the tangent and not only
  //! the residual. Ka_e and lamprev_e are the nodal values on the current
  //! element; scale is the same factor applied to Ta. No-op when the
  //! stabilisation fields were not provided.
  void apply_active_stabilization(MaterialData * md, const arma::vec & Ka_e,
                                  const arma::vec & lamprev_e,
                                  const arma::vec & shape,
                                  double scale, int nubf) const;


  //! Define if we use Augmented Lagrangian
  bool use_alg;

  //! Montagem em Kokkos (-mech_kokkos 1 = GPU, 2 = threads na CPU).
  //! So Guccione 3D; fora disso devolvem false e fica o laco OpenMP.
  bool kernel_residual(std::vector<double> & Re_buf) override;
  bool kernel_stiffness(petsc::Matrix & K, std::vector<double> & coo_v,
                        size_t nnz_elem) override;

  //! Traz do espaco do kernel as saidas por ponto/elemento (vecF, stressdb,
  //! straindb, ep, eJ). Chamado no fim de cada Newton; no meio dele essas
  //! saidas so existem no espaco do kernel. Sem Kokkos nao faz nada.
  void kernel_sync_host();

#ifdef CARDIAX_KOKKOS
  //! Le -mech_kokkos na primeira chamada e cria o kernel. false = laco OpenMP.
  bool kernel_ready();

  //! Monta o estado da chamada (coordenadas, fibras, Ta, ...) para o kernel.
  void kernel_state(mechk::State & st);

  //! Copia o F de cada ponto (kk_F, ordem de linha) para vecF.
  void kernel_copy_F();

  std::unique_ptr<mechk::ElasticityKernel> kk;
  int kk_mode = -1;                      //!< -1 = ainda nao leu a flag
  bool kk_check = false;                 //!< -mech_kokkos_check: compara com elem_stiff/elem_resid
  bool kk_static_dirty = true;           //!< reenviar fibras/parametros/ta_scale/vol0 na proxima chamada
  bool kk_out_dirty = false;             //!< saidas do kernel mais novas que vecF/stressdb/ep/eJ

  //! Compara as Ke/Re do kernel (host) com elem_stiff/elem_resid e imprime a
  //! maior diferenca relativa. So para validacao (-mech_kokkos_check 1).
  void kernel_compare(const double * kv, bool stiff);
  std::vector<double> kk_x, kk_fib, kk_prm, kk_tsc, kk_F, kk_stress, kk_strain;
#endif

  //! Store Lambda and (optionally update penalty)
  void al_update(int increment);

  //! Do the augmentation step (update Lagrange multipliers Lambda)
  double al_augment(double tol);

  //! Computes the B operator
  void calc_B_matrix (const arma::mat & gradn, arma::mat & B) const;

  //! Computes H operator
  void calc_H_matrix (const arma::mat & gradn, arma::mat & H) const;  
  
  //! Compute residual at the element
  void elem_resid (const int iel, const MxFE * fe, const Quadrature * qd,
                   arma::vec & Re);

  //! Compute element stiffness matrix
  void elem_stiff (const int iel, const MxFE * fe, const Quadrature * qd,
                   arma::mat & Ke);

  //! Implementation of the mean dilatation method. Ke == nullptr computes
  //! only the pressure (used by the residual, which has no tangent).
  void mean_dilatation(const int iel, const MxFE * fe, const Quadrature * qd,
		       double & p, arma::mat * Ke);

  //! Computes the left Cauchy-Green deformation tensor b = F F^T
  void lcg_tensor (const arma::mat & gradn, const std::vector<arma::vec3> & x0,
                   double * J, arma::mat33 * F, arma::mat & btens);

};

#endif
