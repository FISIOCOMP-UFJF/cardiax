// Kernel Kokkos da montagem da mecanica: Updated Lagrangian + Guccione
// incompressivel (mean dilatation), com tensao ativa e estabilizacao Ka.
//
// E uma copia, em arrays fixos e sem funcoes virtuais, do que fazem
// UpdatedLagrangian::elem_resid/elem_stiff/mean_dilatation,
// Guccione::strain_energy, IncompressibleMaterial::active_strain_energy,
// HyperelasticMaterial::calc_fd_stress/calc_fd_elastensor/push_forward,
// IncompressibleMaterial::sp_volumetric_elastensor e Tensor4::get_matrix.
// As diferencas finitas (eps 1e-8 na tensao, 1e-4 na tangente) sao as mesmas,
// entao o resultado so difere do caminho Armadillo por arredondamento.
//
// Uma thread por elemento. A Ke de cada elemento vai direto para o seu trecho
// do vetor de valores do COO, sem regiao critica.

#include "mech_kokkos.hpp"

#include <Kokkos_Core.hpp>
#include <petscsys.h>
#include <petsc/private/petscimpl.h>   // use_gpu_aware_mpi

#include <cmath>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace mechk {

namespace {

// --------------------------------------------------------------------------
// Algebra 3x3 (ordem de linha)
// --------------------------------------------------------------------------

KOKKOS_INLINE_FUNCTION double det3(const double * m)
{
  return m[0] * (m[4] * m[8] - m[5] * m[7])
       - m[1] * (m[3] * m[8] - m[5] * m[6])
       + m[2] * (m[3] * m[7] - m[4] * m[6]);
}

KOKKOS_INLINE_FUNCTION void inv3(const double * m, double * r)
{
  const double id = 1.0 / det3(m);
  r[0] =  (m[4] * m[8] - m[5] * m[7]) * id;
  r[1] = -(m[1] * m[8] - m[2] * m[7]) * id;
  r[2] =  (m[1] * m[5] - m[2] * m[4]) * id;
  r[3] = -(m[3] * m[8] - m[5] * m[6]) * id;
  r[4] =  (m[0] * m[8] - m[2] * m[6]) * id;
  r[5] = -(m[0] * m[5] - m[2] * m[3]) * id;
  r[6] =  (m[3] * m[7] - m[4] * m[6]) * id;
  r[7] = -(m[0] * m[7] - m[1] * m[6]) * id;
  r[8] =  (m[0] * m[4] - m[1] * m[3]) * id;
}

// --------------------------------------------------------------------------
// Material: Guccione + termo ativo + estabilizacao (por ponto de integracao)
// --------------------------------------------------------------------------

struct MatPoint
{
  double f[3], s[3], n[3];      // direcoes locais (colunas de R)
  double Cg, bf, bt, bfs;       // Guccione
  double K;                     // penalidade volumetrica dentro da energia
  double Ta;                    // tensao ativa (ja com carga e fator da regiao)
  double Ka, lp;                // estabilizacao (Ka = 0 desliga)
};

// Guccione::strain_energy + IncompressibleMaterial::active_strain_energy
KOKKOS_INLINE_FUNCTION double strain_energy(const MatPoint & mp, const double * E)
{
  const double * R[3] = {mp.f, mp.s, mp.n};   // R[i][a] = R(a,i)

  // El = R^T E R
  double El[9];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
    {
      double sum = 0.0;
      for (int a = 0; a < 3; a++)
      {
        double t = 0.0;
        for (int b = 0; b < 3; b++) t += E[a * 3 + b] * R[j][b];
        sum += R[i][a] * t;
      }
      El[i * 3 + j] = sum;
    }

  double C[9];
  for (int k = 0; k < 9; k++) C[k] = 2.0 * El[k];
  C[0] += 1.0; C[4] += 1.0; C[8] += 1.0;
  const double J = Kokkos::sqrt(det3(C));

  const double Q = mp.bf * El[0] * El[0]
                 + mp.bt * (El[4] * El[4] + El[8] * El[8] + El[5] * El[5] + El[7] * El[7])
                 + mp.bfs * (El[1] * El[1] + El[3] * El[3] + El[2] * El[2] + El[6] * El[6]);

  const double term1 = (mp.Cg / 2.) * (Kokkos::exp(Q) - 1.);
  const double term2 = (mp.K / 2.0) * ((J - 1) * (J - 1));

  // termo ativo com o C completo (nao isocorico): I4f = f0 . C f0
  double I4f = 0.0;
  for (int a = 0; a < 3; a++)
  {
    double t = 0.0;
    for (int b = 0; b < 3; b++)
      t += (2.0 * E[a * 3 + b] + (a == b ? 1.0 : 0.0)) * mp.f[b];
    I4f += mp.f[a] * t;
  }
  double term3 = 0.5 * mp.Ta * (I4f - 1.0);
  if (mp.Ka > 0.0 && I4f > 0.0)
  {
    const double dlam = Kokkos::sqrt(I4f) - mp.lp;
    term3 += 0.5 * mp.Ka * dlam * dlam;
  }

  return term1 + term2 + term3;
}

// E + s*delta_tensor(i,j,eps): d(i,i) = eps, d(i,j) = d(j,i) = eps/2
KOKKOS_INLINE_FUNCTION void add_delta(double * M, int i, int j, double v)
{
  if (i == j) M[i * 3 + i] += v;
  else { M[i * 3 + j] += 0.5 * v; M[j * 3 + i] += 0.5 * v; }
}

// HyperelasticMaterial::calc_fd_stress (PK2)
KOKKOS_INLINE_FUNCTION void fd_stress(const MatPoint & mp, const double * E, double * S)
{
  const double eps = 1.0e-8;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j <= i; j++)
    {
      double Ep[9], Em[9];
      for (int k = 0; k < 9; k++) { Ep[k] = E[k]; Em[k] = E[k]; }
      add_delta(Ep, i, j,  eps);
      add_delta(Em, i, j, -eps);
      const double v = (strain_energy(mp, Ep) - strain_energy(mp, Em)) / (2. * eps);
      S[i * 3 + j] = v;
      S[j * 3 + i] = v;
    }
}

// HyperelasticMaterial::calc_fd_elastensor (material, A[i][j][k][l] = A[27i+9j+3k+l])
KOKKOS_INLINE_FUNCTION void fd_elastensor(const MatPoint & mp, const double * E, double * A)
{
  const double eps  = 1.0e-4;
  const double eps2 = eps * eps;
  const double psi0 = strain_energy(mp, E);

  double Ep[9], Em[9], Epp[9], Emp[9], Epm[9], Emm[9];
  for (int i = 0; i < 3; i++)
    for (int j = 0; j <= i; j++)
    {
      for (int m = 0; m < 9; m++) { Ep[m] = E[m]; Em[m] = E[m]; }
      add_delta(Ep, i, j,  eps);
      add_delta(Em, i, j, -eps);
      for (int k = 0; k < 3; k++)
        for (int l = 0; l <= k; l++)
        {
          double v;
          if (i == k && j == l)
          {
            v = (strain_energy(mp, Ep) - 2. * psi0 + strain_energy(mp, Em)) / eps2;
          }
          else
          {
            for (int m = 0; m < 9; m++)
            { Epp[m] = Ep[m]; Emp[m] = Em[m]; Epm[m] = Ep[m]; Emm[m] = Em[m]; }
            add_delta(Epp, k, l,  eps);
            add_delta(Emp, k, l,  eps);
            add_delta(Epm, k, l, -eps);
            add_delta(Emm, k, l, -eps);
            const double psipp = strain_energy(mp, Epp);
            const double psimp = strain_energy(mp, Emp);
            const double psipm = strain_energy(mp, Epm);
            const double psimm = strain_energy(mp, Emm);
            v = (psipp - (psimp + psipm) + psimm) / (4. * eps2);
          }
          // simetrias menores: A_ijkl = A_jikl = A_ijlk
          A[27 * i + 9 * j + 3 * k + l] = v;
          A[27 * j + 9 * i + 3 * k + l] = v;
          A[27 * i + 9 * j + 3 * l + k] = v;
          A[27 * j + 9 * i + 3 * l + k] = v;
        }
    }
}

// As = (1/J) F F F F : Am, em 4 contracoes (972 multiplicacoes em vez de 6561)
KOKKOS_INLINE_FUNCTION void push_forward4(const double * F, double oneJ,
                                          const double * Am, double * As, double * T)
{
  // T(a,B,C,D) = F(a,A) Am(A,B,C,D)
  for (int a = 0; a < 3; a++)
    for (int r = 0; r < 27; r++)
      T[27 * a + r] = F[a * 3 + 0] * Am[r] + F[a * 3 + 1] * Am[27 + r] + F[a * 3 + 2] * Am[54 + r];
  // As(a,b,C,D) = F(b,B) T(a,B,C,D)
  for (int a = 0; a < 3; a++)
    for (int b = 0; b < 3; b++)
      for (int r = 0; r < 9; r++)
        As[27 * a + 9 * b + r] = F[b * 3 + 0] * T[27 * a + r]
                               + F[b * 3 + 1] * T[27 * a + 9 + r]
                               + F[b * 3 + 2] * T[27 * a + 18 + r];
  // T(a,b,c,D) = F(c,C) As(a,b,C,D)
  for (int ab = 0; ab < 9; ab++)
    for (int c = 0; c < 3; c++)
      for (int d = 0; d < 3; d++)
        T[9 * ab + 3 * c + d] = F[c * 3 + 0] * As[9 * ab + d]
                              + F[c * 3 + 1] * As[9 * ab + 3 + d]
                              + F[c * 3 + 2] * As[9 * ab + 6 + d];
  // As(a,b,c,d) = (1/J) F(d,D) T(a,b,c,D)
  for (int abc = 0; abc < 27; abc++)
    for (int d = 0; d < 3; d++)
      As[3 * abc + d] = oneJ * (F[d * 3 + 0] * T[3 * abc]
                              + F[d * 3 + 1] * T[3 * abc + 1]
                              + F[d * 3 + 2] * T[3 * abc + 2]);
}

// Tensor4::get_matrix (3D), Voigt: 0=xx 1=yy 2=zz 3=xy 4=yz 5=xz
KOKKOS_INLINE_FUNCTION void voigt_matrix(const double * T, double * D)
{
  const int vi[6] = {0, 1, 2, 0, 1, 0};
  const int vj[6] = {0, 1, 2, 1, 2, 2};
  for (int r = 0; r < 6; r++)
    for (int c = 0; c < 6; c++)
    {
      if (r >= 3 && c < 3) continue;          // copiado da parte de cima
      const int i = vi[r], j = vj[r], k = vi[c], l = vj[c];
      if (c < 3) D[r * 6 + c] = T[27 * i + 9 * j + 3 * k + l];
      else       D[r * 6 + c] = 0.5 * (T[27 * i + 9 * j + 3 * k + l] + T[27 * i + 9 * j + 3 * l + k]);
    }
  for (int r = 3; r < 6; r++)
    for (int c = 0; c < 3; c++)
      D[r * 6 + c] = D[c * 6 + r];
}

// Coluna da matriz B (Voigt) do dof (comp k, no com gradiente g): 3 entradas
KOKKOS_INLINE_FUNCTION void bcol(int k, const double * g, int * idx, double * val)
{
  if (k == 0)      { idx[0] = 0; val[0] = g[0]; idx[1] = 3; val[1] = g[1]; idx[2] = 5; val[2] = g[2]; }
  else if (k == 1) { idx[0] = 1; val[0] = g[1]; idx[1] = 3; val[1] = g[0]; idx[2] = 4; val[2] = g[2]; }
  else             { idx[0] = 2; val[0] = g[2]; idx[1] = 4; val[1] = g[1]; idx[2] = 5; val[2] = g[0]; }
}

// --------------------------------------------------------------------------
// Kernel por elemento
// --------------------------------------------------------------------------

template <class MS>
struct KernelData
{
  using DV = Kokkos::View<double *, MS>;
  using IV = Kokkos::View<int *, MS>;

  int nelem = 0, nint = 0;
  IV conn;
  DV N, dN, w, x0;
  DV x, fib, matprm, Ta, Ka, lamprev, tsc, vol0, eps, eL;
  DV vals;                       // Ke (COO) ou Re
  DV F, ep, eJ, stress, strain;
  double kappa = 0, energy_K = 0, load = 1;
  bool use_alg = false, has_ka = false;
};

template <class MS, int NEN, bool STIFF>
struct ElemKernel
{
  static constexpr int NDOF = 3 * NEN;
  KernelData<MS> d;

  // gradientes cartesianos e det(J) do mapeamento no ponto q
  KOKKOS_INLINE_FUNCTION void shape_grad(int q, double (*xe)[3],
                                         double (*g)[3], double & detJ) const
  {
    double jac[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (int a = 0; a < NEN; a++)
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          jac[i * 3 + j] += d.dN((q * NEN + a) * 3 + j) * xe[a][i];
    detJ = det3(jac);
    double ji[9];
    inv3(jac, ji);
    for (int a = 0; a < NEN; a++)
      for (int j = 0; j < 3; j++)
      {
        double s = 0.0;
        for (int k = 0; k < 3; k++) s += d.dN((q * NEN + a) * 3 + k) * ji[k * 3 + j];
        g[a][j] = s;
      }
  }

  KOKKOS_INLINE_FUNCTION void operator()(const int e, int & nneg) const
  {
    const int nint = d.nint;
    double xe[NEN][3], x0e[NEN][3];
    int pn[NEN];
    for (int a = 0; a < NEN; a++)
    {
      pn[a] = d.conn(e * NEN + a);
      for (int i = 0; i < 3; i++)
      {
        xe[a][i]  = d.x(pn[a] * 3 + i);
        x0e[a][i] = d.x0(pn[a] * 3 + i);
      }
    }

    MatPoint mp;
    for (int i = 0; i < 3; i++)
    {
      mp.f[i] = d.fib(e * 9 + i);
      mp.s[i] = d.fib(e * 9 + 3 + i);
      mp.n[i] = d.fib(e * 9 + 6 + i);
    }
    mp.Cg  = d.matprm(e * 4 + 0);
    mp.bf  = d.matprm(e * 4 + 1);
    mp.bt  = d.matprm(e * 4 + 2);
    mp.bfs = d.matprm(e * 4 + 3);
    mp.K   = d.energy_K;
    const double ascale = d.load * d.tsc(e);

    double g[NEN][3], detJ;

    // ---- mean dilatation -------------------------------------------------
    double evol = 0.0, elacd[NEN][3];
    for (int a = 0; a < NEN; a++) elacd[a][0] = elacd[a][1] = elacd[a][2] = 0.0;
    for (int q = 0; q < nint; q++)
    {
      shape_grad(q, xe, g, detJ);
      const double wq = d.w(q) * detJ;
      for (int a = 0; a < NEN; a++)
        for (int j = 0; j < 3; j++) elacd[a][j] += g[a][j] * wq;
      evol += wq;
    }
    const double Jbar = evol / d.vol0(e);
    double press, xkapp;
    if (!d.use_alg)
    {
      press = d.kappa * (Jbar - 1.0);
      xkapp = d.kappa * 1.0 * Jbar;
    }
    else
    {
      const double kappa = d.eps(e);
      press = kappa * (Jbar - 1.0) + d.eL(e) * 1.0;
      xkapp = kappa * 1.0 * Jbar;
    }
    d.ep(e) = press;
    d.eJ(e) = Jbar;

    double * out = d.vals.data() + (size_t) e * (STIFF ? NDOF * NDOF : NDOF);
    if (STIFF)
    {
      for (int id = 0; id < 3; id++)
        for (int a = 0; a < NEN; a++)
          for (int jd = 0; jd < 3; jd++)
            for (int b = 0; b < NEN; b++)
              out[(id * NEN + a) * NDOF + jd * NEN + b] = xkapp * elacd[a][id] * elacd[b][jd] / evol;
    }
    else
    {
      for (int r = 0; r < NDOF; r++) out[r] = 0.0;
    }

    // ---- pontos de integracao --------------------------------------------
    for (int q = 0; q < nint; q++)
    {
      shape_grad(q, xe, g, detJ);
      if (STIFF && !(detJ > 0)) nneg++;
      const double wq = d.w(q) * detJ;

      // F^{-1} = dX/dx, F = inv
      double finvr[9];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
        {
          double s = 0.0;
          for (int a = 0; a < NEN; a++) s += x0e[a][i] * g[a][j];
          finvr[i * 3 + j] = s;
        }
      double F[9];
      inv3(finvr, F);
      double * Fo = d.F.data() + ((size_t) e * nint + q) * 9;
      for (int k = 0; k < 9; k++) Fo[k] = F[k];

      // E = (F^T F - I)/2
      double E[9];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          E[i * 3 + j] = 0.5 * (F[i] * F[j] + F[3 + i] * F[3 + j] + F[6 + i] * F[6 + j]
                                - (i == j ? 1.0 : 0.0));
      const double J = det3(F);

      // tensao ativa e estabilizacao interpoladas no ponto
      double Ta_ip = 0.0, Ka_ip = 0.0, lp_ip = 0.0;
      for (int a = 0; a < NEN; a++)
      {
        const double Na = d.N(q * NEN + a);
        Ta_ip += Na * d.Ta(pn[a]);
        if (d.has_ka) { Ka_ip += Na * d.Ka(pn[a]); lp_ip += Na * d.lamprev(pn[a]); }
      }
      mp.Ta = Ta_ip * ascale;
      if (d.has_ka && Ka_ip > 0.0 && lp_ip > 0.0) { mp.Ka = Ka_ip * ascale; mp.lp = lp_ip; }
      else                                        { mp.Ka = 0.0; mp.lp = 0.0; }

      // sigma = F S F^T / J + p I
      double S[9], FS[9], sig[9];
      fd_stress(mp, E, S);
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          FS[i * 3 + j] = F[i * 3] * S[j] + F[i * 3 + 1] * S[3 + j] + F[i * 3 + 2] * S[6 + j];
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          sig[i * 3 + j] = (FS[i * 3] * F[j * 3] + FS[i * 3 + 1] * F[j * 3 + 1]
                            + FS[i * 3 + 2] * F[j * 3 + 2]) / J;
      sig[0] += press; sig[4] += press; sig[8] += press;

      if (!STIFF)
      {
        // Re += B^T sigma_voigt * detJxW (Voigt usa a parte de cima de sigma)
        const double sv[6] = {sig[0], sig[4], sig[8], sig[1], sig[5], sig[2]};
        for (int k = 0; k < 3; k++)
          for (int a = 0; a < NEN; a++)
          {
            int idx[3]; double val[3];
            bcol(k, g[a], idx, val);
            out[k * NEN + a] += (val[0] * sv[idx[0]] + val[1] * sv[idx[1]] + val[2] * sv[idx[2]]) * wq;
          }
        double * so = d.stress.data() + ((size_t) e * nint + q) * 9;
        double * eo = d.strain.data() + ((size_t) e * nint + q) * 9;
        for (int k = 0; k < 9; k++) { so[k] = sig[k]; eo[k] = E[k]; }
      }
      else
      {
        double A[81], As[81], T[81], D[36];
        fd_elastensor(mp, E, A);
        push_forward4(F, 1.0 / J, A, As, T);
        // parte volumetrica: p (d_ij d_kl - 2 d_ik d_jl)
        for (int i = 0; i < 3; i++)
          for (int k = 0; k < 3; k++)
          {
            As[27 * i + 9 * i + 3 * k + k] += press;
            As[27 * i + 9 * k + 3 * i + k] -= 2.0 * press;
          }
        voigt_matrix(As, D);

        // sigma * g_b, para a parte geometrica
        double sg[NEN][3];
        for (int b = 0; b < NEN; b++)
          for (int m = 0; m < 3; m++)
            sg[b][m] = sig[m * 3] * g[b][0] + sig[m * 3 + 1] * g[b][1] + sig[m * 3 + 2] * g[b][2];

        for (int ks = 0; ks < 3; ks++)
          for (int b = 0; b < NEN; b++)
          {
            const int s = ks * NEN + b;
            int is[3]; double vs[3];
            bcol(ks, g[b], is, vs);
            double t[6];
            for (int v = 0; v < 6; v++)
              t[v] = D[v * 6 + is[0]] * vs[0] + D[v * 6 + is[1]] * vs[1] + D[v * 6 + is[2]] * vs[2];
            for (int kr = 0; kr < 3; kr++)
              for (int a = 0; a < NEN; a++)
              {
                int ir[3]; double vr[3];
                bcol(kr, g[a], ir, vr);
                double kv = vr[0] * t[ir[0]] + vr[1] * t[ir[1]] + vr[2] * t[ir[2]];
                if (kr == ks)
                  kv += g[a][0] * sg[b][0] + g[a][1] * sg[b][1] + g[a][2] * sg[b][2];
                out[(kr * NEN + a) * NDOF + s] += kv * wq;
              }
          }
      }
    }
  }
};

// --------------------------------------------------------------------------
// Registro para liberar as Views antes do Kokkos::finalize (chamado pelo
// PetscFinalize, que e quem inicializa o Kokkos)
// --------------------------------------------------------------------------

std::mutex reg_mutex;
std::set<ElasticityKernel *> * registry = nullptr;
bool hook_installed = false;

} // namespace

struct ElasticityKernel::ImplBase
{
  virtual ~ImplBase() {}
  virtual void release() = 0;
  virtual void set_state(const State & st) = 0;
  virtual void run_residual() = 0;
  virtual void get_residual(double * Re, const Output & out) = 0;
  virtual int  run_stiffness(std::size_t ntot, const double * tail) = 0;
  virtual void get_stiffness_outputs(const Output & out) = 0;
  virtual void get_outputs(const Output & out) = 0;
  virtual const double * coo_values() const = 0;
  virtual bool values_on_device() const = 0;
  virtual void copy_coo_values(double * dst) const = 0;
};

namespace {

template <class ES>
struct Impl : ElasticityKernel::ImplBase
{
  using MS = typename ES::memory_space;
  using DV = Kokkos::View<double *, MS>;
  using IV = Kokkos::View<int *, MS>;
  using HostC = Kokkos::View<const double *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
  using HostW = Kokkos::View<double *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

  int nen, ndof;
  KernelData<MS> d;
  DV coo;          // valores do COO (Ke + fronteira)
  DV re;           // Re
  std::size_t coo_n = 0;
  bool alive = true;

  static void up(DV & v, const double * src, std::size_t n, const char * name)
  {
    if (v.extent(0) != n) v = DV(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(name)), n);
    Kokkos::deep_copy(v, HostC(src, n));
  }

  static void down(double * dst, const DV & v, std::size_t n)
  {
    if (dst) Kokkos::deep_copy(HostW(dst, n), Kokkos::subview(v, std::make_pair((std::size_t) 0, n)));
  }

  static DV alloc(const char * name, std::size_t n)
  {
    return DV(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(name)), n);
  }

  Impl(const Setup & s) : nen(s.nen), ndof(3 * s.nen)
  {
    d.nelem = s.nelem;
    d.nint  = s.nint;
    d.conn = IV(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string("mechk_conn")), (size_t) s.nelem * s.nen);
    Kokkos::deep_copy(d.conn, Kokkos::View<const int *, Kokkos::HostSpace,
                      Kokkos::MemoryTraits<Kokkos::Unmanaged>>(s.conn, (size_t) s.nelem * s.nen));
    up(d.N,  s.N,  (size_t) s.nint * s.nen, "mechk_N");
    up(d.dN, s.dN, (size_t) s.nint * s.nen * 3, "mechk_dN");
    up(d.w,  s.w,  (size_t) s.nint, "mechk_w");
    up(d.x0, s.x0, (size_t) s.npts * 3, "mechk_x0");
    d.x = alloc("mechk_x", (size_t) s.npts * 3);
    d.F      = alloc("mechk_F", (size_t) s.nelem * s.nint * 9);
    d.ep     = alloc("mechk_ep", s.nelem);
    d.eJ     = alloc("mechk_eJ", s.nelem);
    d.stress = alloc("mechk_stress", (size_t) s.nelem * s.nint * 9);
    d.strain = alloc("mechk_strain", (size_t) s.nelem * s.nint * 9);
    re       = alloc("mechk_re", (size_t) s.nelem * ndof);
  }

  void release() override
  {
    d = KernelData<MS>();
    coo = DV();
    re = DV();
    alive = false;
  }

  void set_state(const State & st) override
  {
    check();
    const size_t ne = d.nelem;
    const size_t np = d.x0.extent(0) / 3;
    up(d.x,      st.x,        np * 3, "mechk_x");
    // estaticos: so quando passados (nullptr = manter)
    if (st.fib)      up(d.fib,    st.fib,      ne * 9, "mechk_fib");
    if (st.matprm)   up(d.matprm, st.matprm,   ne * 4, "mechk_matprm");
    if (st.ta_scale) up(d.tsc,    st.ta_scale, ne,     "mechk_tsc");
    if (st.vol0)     up(d.vol0,   st.vol0,     ne,     "mechk_vol0");
    if (d.fib.extent(0) != ne * 9 || d.matprm.extent(0) != ne * 4 ||
        d.tsc.extent(0) != ne || d.vol0.extent(0) != ne)
      throw std::runtime_error("mechk: dados estaticos (fib/matprm/ta_scale/vol0) nunca enviados");
    up(d.Ta,     st.Ta,       np,     "mechk_Ta");
    d.has_ka = (st.Ka != nullptr && st.lamprev != nullptr);
    if (d.has_ka)
    {
      up(d.Ka,      st.Ka,      np, "mechk_Ka");
      up(d.lamprev, st.lamprev, np, "mechk_lamprev");
    }
    d.use_alg = st.use_alg;
    if (st.use_alg)
    {
      up(d.eps, st.eps, ne, "mechk_eps");
      up(d.eL,  st.eL,  ne, "mechk_eL");
    }
    d.kappa = st.kappa;
    d.energy_K = st.energy_K;
    d.load  = st.load;
  }

  template <int NEN, bool STIFF>
  int launch()
  {
    int nneg = 0;
    ElemKernel<MS, NEN, STIFF> k{d};
    Kokkos::parallel_reduce(STIFF ? "mechk_stiffness" : "mechk_residual",
                            Kokkos::RangePolicy<ES>(0, d.nelem), k, nneg);
    Kokkos::fence();
    return nneg;
  }

  template <bool STIFF>
  int dispatch()
  {
    switch (nen)
    {
      case 4:  return launch<4, STIFF>();
      case 8:  return launch<8, STIFF>();
      case 10: return launch<10, STIFF>();
      case 27: return launch<27, STIFF>();
    }
    throw std::runtime_error("mechk: elemento com " + std::to_string(nen) + " nos nao suportado");
  }

  void check() const
  {
    if (!alive) throw std::runtime_error("mechk: Kokkos ja foi finalizado");
  }

  void download_common(const Output & out)
  {
    const size_t ne = d.nelem;
    down(out.F,  d.F,  ne * d.nint * 9);
    down(out.ep, d.ep, ne);
    down(out.eJ, d.eJ, ne);
  }

  void run_residual() override
  {
    check();
    d.vals = re;
    dispatch<false>();
  }

  void get_residual(double * Re, const Output & out) override
  {
    check();
    const size_t ne = d.nelem;
    down(Re, re, ne * ndof);
    download_common(out);
    down(out.stress, d.stress, ne * d.nint * 9);
    down(out.strain, d.strain, ne * d.nint * 9);
  }

  int run_stiffness(std::size_t ntot, const double * tail) override
  {
    check();
    const size_t nnz_elem = (size_t) d.nelem * ndof * ndof;
    if (ntot < nnz_elem) throw std::runtime_error("mechk: vetor COO menor que as Ke dos elementos");
    if (coo.extent(0) != ntot) coo = alloc("mechk_coo", ntot);
    coo_n = ntot;
    if (ntot > nnz_elem)
      Kokkos::deep_copy(Kokkos::subview(coo, std::make_pair(nnz_elem, ntot)),
                        HostC(tail, ntot - nnz_elem));
    d.vals = coo;
    return dispatch<true>();
  }

  void get_stiffness_outputs(const Output & out) override
  {
    check();
    download_common(out);
  }

  void get_outputs(const Output & out) override
  {
    check();
    download_common(out);
    down(out.stress, d.stress, (size_t) d.nelem * d.nint * 9);
    down(out.strain, d.strain, (size_t) d.nelem * d.nint * 9);
  }

  const double * coo_values() const override { return coo.data(); }

  bool values_on_device() const override
  {
    return !Kokkos::SpaceAccessibility<Kokkos::HostSpace, MS>::accessible;
  }

  void copy_coo_values(double * dst) const override { down(dst, coo, coo_n); }
};

} // namespace

// --------------------------------------------------------------------------

bool ElasticityKernel::available(Space s)
{
  if (s == Space::Host) return true;
  return !std::is_same<Kokkos::DefaultExecutionSpace, Kokkos::DefaultHostExecutionSpace>::value;
}

std::string ElasticityKernel::space_name(Space s)
{
  return s == Space::Device ? Kokkos::DefaultExecutionSpace::name()
                            : Kokkos::DefaultHostExecutionSpace::name();
}

ElasticityKernel::ElasticityKernel(Space s, const Setup & setup) : impl(nullptr)
{
  // O PETSc inicializa o Kokkos (e o finaliza no PetscFinalize). Na inicializacao
  // do dispositivo ele aborta se o MPI nao for GPU-aware (o MPICH do conda nao e);
  // o Cardiax roda em um processo so, entao desliga a checagem se ninguem passou
  // -use_gpu_aware_mpi.
  PetscBool has_opt = PETSC_FALSE;
  PetscOptionsHasName(NULL, NULL, "-use_gpu_aware_mpi", &has_opt);
  if (!has_opt && use_gpu_aware_mpi)
  {
    // a opcao so e lida no PetscInitialize; aqui muda direto a global que ela define
    use_gpu_aware_mpi = PETSC_FALSE;
    PetscPrintf(PETSC_COMM_WORLD, " mechk: -use_gpu_aware_mpi 0 (MPI sem suporte a GPU)\n");
  }
  if (PetscKokkosInitializeCheck() != 0)
    throw std::runtime_error("mechk: PetscKokkosInitializeCheck falhou");

  if (s == Space::Device) impl = new Impl<Kokkos::DefaultExecutionSpace>(setup);
  else                    impl = new Impl<Kokkos::DefaultHostExecutionSpace>(setup);

  std::lock_guard<std::mutex> lock(reg_mutex);
  if (!registry) registry = new std::set<ElasticityKernel *>();
  registry->insert(this);
  if (!hook_installed)
  {
    hook_installed = true;
    Kokkos::push_finalize_hook([]() {
      std::lock_guard<std::mutex> lk(reg_mutex);
      if (registry)
        for (ElasticityKernel * k : *registry) k->impl->release();
    });
  }
}

ElasticityKernel::~ElasticityKernel()
{
  {
    std::lock_guard<std::mutex> lock(reg_mutex);
    if (registry) registry->erase(this);
  }
  // Views so podem ser destruidas com o Kokkos ainda ativo; depois do
  // finalize o hook ja as liberou (release) e o delete nao toca no Kokkos.
  delete impl;
}

void ElasticityKernel::set_state(const State & st) { impl->set_state(st); }
void ElasticityKernel::run_residual() { impl->run_residual(); }
void ElasticityKernel::get_residual(double * Re, const Output & out) { impl->get_residual(Re, out); }
int  ElasticityKernel::run_stiffness(std::size_t ntot, const double * tail)
{
  return impl->run_stiffness(ntot, tail);
}
void ElasticityKernel::get_stiffness_outputs(const Output & out) { impl->get_stiffness_outputs(out); }
void ElasticityKernel::get_outputs(const Output & out) { impl->get_outputs(out); }

const double * ElasticityKernel::coo_values() const { return impl->coo_values(); }
bool ElasticityKernel::values_on_device() const { return impl->values_on_device(); }
void ElasticityKernel::copy_coo_values(double * dst) const { impl->copy_coo_values(dst); }

} // namespace mechk
