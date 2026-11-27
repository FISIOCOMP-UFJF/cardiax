#ifndef MECH_KOKKOS_HPP
#define MECH_KOKKOS_HPP

// Montagem da mecanica (Updated Lagrangian + Guccione incompressivel com mean
// dilatation) em Kokkos. O mesmo kernel roda na GPU (espaco de execucao padrao
// do Kokkos, CUDA) ou em threads na CPU (espaco de host padrao, OpenMP).
//
// Este header nao inclui Kokkos: so mech_kokkos.cpp (biblioteca MechKokkos,
// compilada com nvcc_wrapper) ve o Kokkos. O resto do Cardiax passa e recebe
// arrays planos de double/int na memoria do host.
//
// Convencoes:
//  - dof local k = comp*nen + a (todas as componentes x, depois y, depois z),
//    a mesma ordem de fespace.get_element_dofs_u e das Ke/Re do UL;
//  - tensores 3x3 por ponto de integracao em ordem de linha (i*3 + j);
//  - Ke de cada elemento em ordem de linha, ndof x ndof, no trecho
//    [e*ndof*ndof, (e+1)*ndof*ndof) do vetor de valores do COO.

#include <cstddef>
#include <string>

namespace mechk {

//! Onde o kernel roda.
enum class Space
{
  Device,   //!< Kokkos::DefaultExecutionSpace (CUDA neste build)
  Host      //!< Kokkos::DefaultHostExecutionSpace (OpenMP, ou Serial)
};

//! Dados fixos da malha e do elemento de referencia (copiados no construtor).
struct Setup
{
  int nelem = 0;            //!< numero de elementos
  int nen   = 0;            //!< nos por elemento (4, 8, 10 ou 27)
  int nint  = 0;            //!< pontos de integracao por elemento
  int npts  = 0;            //!< nos da malha
  const int    * conn = nullptr; //!< nelem*nen, indices dos nos
  const double * N    = nullptr; //!< nint*nen, funcoes de forma nos pontos
  const double * dN   = nullptr; //!< nint*nen*3, derivadas no elemento de referencia
  const double * w    = nullptr; //!< nint, pesos
  const double * x0   = nullptr; //!< npts*3, coordenadas de referencia
};

//! Dados de cada chamada (copiados para o espaco do kernel). fib, matprm,
//! ta_scale e vol0 sao "estaticos": nullptr mantem o que ja esta no espaco do
//! kernel (precisam ser passados ao menos na primeira chamada).
struct State
{
  const double * x        = nullptr; //!< npts*3, coordenadas atuais
  const double * fib      = nullptr; //!< nelem*9: fibra, lamina, normal
  const double * matprm   = nullptr; //!< nelem*4: Cg, bf, bt, bfs
  const double * Ta       = nullptr; //!< npts, tensao ativa nodal
  const double * Ka       = nullptr; //!< npts ou nullptr (sem estabilizacao)
  const double * lamprev  = nullptr; //!< npts ou nullptr
  const double * ta_scale = nullptr; //!< nelem, fator ativo da regiao
  const double * vol0     = nullptr; //!< nelem, volume inicial
  const double * eps      = nullptr; //!< nelem, penalidade do AL
  const double * eL       = nullptr; //!< nelem, multiplicador do AL
  double kappa   = 0.0;              //!< modulo volumetrico (mean dilatation)
  double energy_K = 0.0;             //!< penalidade (J-1)^2 dentro da energia do Guccione
  double load    = 1.0;              //!< fator de carga (lc.load())
  bool   use_alg = false;            //!< Lagrangiano aumentado
};

//! Saidas por elemento/ponto, na memoria do host (qualquer uma pode ser nullptr).
struct Output
{
  double * F      = nullptr; //!< nelem*nint*9, gradiente de deformacao
  double * ep     = nullptr; //!< nelem, pressao do mean dilatation
  double * eJ     = nullptr; //!< nelem, Jbar
  double * stress = nullptr; //!< nelem*nint*9, Cauchy (so no residuo)
  double * strain = nullptr; //!< nelem*nint*9, Green-Lagrange (so no residuo)
};

class ElasticityKernel
{
public:
  //! true se a biblioteca foi compilada com esse espaco de execucao.
  static bool available(Space s);

  //! Nome do espaco de execucao do Kokkos (ex.: "Cuda", "OpenMP", "Serial").
  static std::string space_name(Space s);

  ElasticityKernel(Space s, const Setup & setup);
  ~ElasticityKernel();

  ElasticityKernel(const ElasticityKernel &) = delete;
  ElasticityKernel & operator=(const ElasticityKernel &) = delete;

  //! Copia o estado da chamada para o espaco do kernel.
  void set_state(const State & st);

  //! Residuo interno (usa o ultimo set_state).
  void run_residual();

  //! Traz o residuo: Re de cada elemento (host, nelem*ndof), mais as saidas
  //! pedidas em out (F, ep, eJ, tensao, deformacao).
  void get_residual(double * Re, const Output & out);

  //! Rigidez (usa o ultimo set_state): escreve as Ke dos elementos no vetor
  //! de valores do COO, que tem ntot entradas; as entradas [nelem*ndof^2, ntot)
  //! (fronteira) vem de tail, no host. Devolve o numero de pontos com
  //! det(J) <= 0.
  int run_stiffness(std::size_t ntot, const double * tail);

  //! Traz F, ep e eJ da ultima rigidez (stress/strain sao ignorados).
  void get_stiffness_outputs(const Output & out);

  //! Traz as saidas que ficam no espaco do kernel: F, ep e eJ da ultima
  //! chamada (residuo ou rigidez) e tensao/deformacao do ultimo residuo.
  void get_outputs(const Output & out);

  //! Ponteiro para o vetor de valores do COO no espaco do kernel (memoria da
  //! GPU em Space::Device), valido ate a proxima chamada de run_stiffness.
  const double * coo_values() const;

  //! true se coo_values() aponta para memoria que o host nao acessa (GPU).
  bool values_on_device() const;

  //! Copia o vetor de valores do COO para o host (ntot entradas).
  void copy_coo_values(double * dst) const;

  //! Detalhe de implementacao (definido em mech_kokkos.cpp).
  struct ImplBase;

private:
  ImplBase * impl;
};

} // namespace mechk

#endif
