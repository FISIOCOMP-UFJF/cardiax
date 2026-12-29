#include "cardiacproblem.hpp"
#include "util/pugixml.hpp"
#include <stdexcept>
#include <vector>
#include <cmath>

CardiacProblem::CardiacProblem()
{
  // setup default parameter values
  parameters.add("surface_to_volume", 0.14);
  parameters.add("theta_method", 0.5);
  parameters.add("pcgtol", 1.0e-16);
  parameters.add("maxnz", 40);
}

CardiacProblem::~CardiacProblem()
{
  writer->close();
  delete mesh;
  delete writer;
  delete warmup;
}

void CardiacProblem::set_parameters(const toml::table & cfg)
{
  auto set_double = [&](const std::string & pkey, std::string_view path) {
    if (auto v = cfg.at_path(path).value<double>())
      parameters[pkey] = *v;
  };
  auto set_int = [&](const std::string & pkey, std::string_view path) {
    if (auto v = cfg.at_path(path).value<int>())
      parameters[pkey] = *v;
  };

  set_double("surface_to_volume", "physical.surface_to_volume");
  set_double("theta_method",      "numerics.theta");
  set_double("pcgtol",            "numerics.rel_tol");
  set_int   ("maxnz",             "numerics.maxnz");
  set_double("sigma_l", "physical.sigma_f");
  set_double("sigma_t", "physical.sigma_s");
  set_double("sigma_n", "physical.sigma_n");
}

// ======================================================================
//  Pseudo-ECG
// ======================================================================

void CardiacProblem::calc_cond_tensor(int e, int ndim, arma::mat & sigma)
{
  sigma = cond.at(e, ndim, get_fiber(e), get_trans(e), get_normal(e));
}

void CardiacProblem::read_ecg_toml(const toml::table & cfg)
{
  // [ecg]
  //   sigma_b   = 20.0
  //   leads = [ { x = ..., y = ..., z = ... [, name = "..."] }, ... ]   (mesh units, outside tissue)
  double sigma_b = 20.0;
  sigma_b = cfg.at_path("ecg.sigma_b").value_or(sigma_b);
  parameters.add("sigma_b", sigma_b);

  std::vector<arma::vec3>  electrodes;
  std::vector<std::string> names;

  if (auto leads = cfg.at_path("ecg.leads").as_array())
  {
    for (size_t k = 0; k < leads->size(); k++)
    {
      const auto * lead = (*leads)[k].as_table();
      if (!lead)
        throw std::runtime_error("[ecg] leads[" + std::to_string(k) +
                                 "] must be { x = ..., y = ..., z = ... }");

      auto x = (*lead)["x"].value<double>();
      auto y = (*lead)["y"].value<double>();
      auto z = (*lead)["z"].value<double>();
      if (!x || !y || !z)
        throw std::runtime_error("[ecg] leads[" + std::to_string(k) +
                                 "] is missing x, y or z");

      electrodes.push_back(arma::vec3({ *x, *y, *z }));
      names.push_back((*lead)["name"].value_or("elec" + std::to_string(k)));
    }
  }

  if (!electrodes.empty())
  {
    cout << "Pseudo-ECG from TOML [ecg]" << endl;
    set_ecg(electrodes, names, sigma_b, "output_ecg.dat");
  }
}

void CardiacProblem::set_ecg(const std::vector<arma::vec3> & electrodes,
                             const std::vector<std::string> & names,
                             double sigma_b, const std::string & filename,
                             bool append, bool header)
{
  if (electrodes.empty())
    return;
  if (!(sigma_b > 0.0))
    throw std::runtime_error("[ecg] sigma_b must be > 0");
  if (!names.empty() && names.size() != electrodes.size())
    throw std::runtime_error("[ecg] number of names differs from number of electrodes");

  ecg_electrodes = electrodes;
  ecg_sigma_b    = sigma_b;
  ecg_names.clear();
  for (size_t p = 0; p < electrodes.size(); p++)
    ecg_names.push_back(names.empty() ? "elec" + std::to_string(p) : names[p]);

  cout << "Pseudo-ECG: " << ecg_electrodes.size() << " lead(s), sigma_b = "
       << ecg_sigma_b << " -> " << filename << endl;
  for (size_t p = 0; p < ecg_electrodes.size(); p++)
    cout << "  " << ecg_names[p] << " = ("
         << ecg_electrodes[p](0) << ", "
         << ecg_electrodes[p](1) << ", "
         << ecg_electrodes[p](2) << ")" << endl;

  if (ecg_file.is_open())
    ecg_file.close();
  ecg_file.open(filename.c_str(), append ? std::ios::app : std::ios::out);
  if (!ecg_file.is_open())
    throw std::runtime_error("[ecg] cannot open " + filename);

  if (header && !append)
  {
    ecg_file << "# t";
    for (size_t p = 0; p < ecg_names.size(); p++)
      ecg_file << " " << ecg_names[p];
    ecg_file << "\n";
  }
}

void CardiacProblem::compute_pseudo_ecg(const arma::vec & vm, double time)
{
  // Nothing to do if no electrodes were configured.
  if(ecg_electrodes.empty())
    return;

  const int nelec = ecg_electrodes.size();
  std::vector<double> phi(nelec, 0.0);

  ecg_integrate(vm, phi);

  // Write one row: time  phi_1  phi_2 ... phi_nelec
  if(ecg_file.is_open())
  {
    ecg_file << time;
    for(int p = 0; p < nelec; p++)
      ecg_file << " " << phi[p];
    ecg_file << "\n";
    ecg_file.flush();
  }
}

void CardiacProblem::ecg_integrate(const arma::vec & vm, std::vector<double> & phi)
{
  const int nelec = ecg_electrodes.size();

  // phi(x') = -1/(4*pi*sigma_b) * sum  (sigma*grad Vm) . (x - x') / |x - x'|^3 * detJxW
  const double coef = -1.0 / (4.0 * M_PI * ecg_sigma_b);

  FiniteElement & fe = fespace.createFE(0);
  const int ndim = fe.get_ndim();
  const int ndof = fe.ndofs();

  arma::mat dshape;
  arma::mat gradn(ndof, ndim);
  arma::mat jacinv(ndim, ndim);
  arma::mat sigma(ndim, ndim);
  arma::vec shape;
  std::vector<int> dnums;

  // Local nodal Vm values for the current element.
  arma::vec vm_loc(ndof);

  for(int e = 0; e < mesh->get_n_elements(); e++)
  {
    // Conductivity tensor for this element (same as used in the stiffness matrix).
    calc_cond_tensor(e, ndim, sigma);

    // Gather nodal Vm for this element.
    fespace.get_element_dofs(e, dnums);
    for(int a = 0; a < ndof; a++)
      vm_loc(a) = vm(dnums[a]);

    Quadrature * qd = Quadrature::create(fe.order(), fe.type());
    Mapping em = fe.get_mapping(e);

    for(int q = 0; q < qd->get_num_ipoints(); q++)
    {
      const arma::vec & qpoint = qd->get_point(q);

      fe.calc_shape(qpoint, shape);
      fe.calc_deriv_shape(qpoint, dshape);
      em.calc_jacobian(dshape);

      const double detJxW = qd->get_weight(q) * em.get_det_jacobian();
      jacinv = em.get_inv_jacobian();

      // Physical gradient of the shape functions.
      gradn = dshape * jacinv;               // (ndof x ndim)

      // grad(Vm) at this quadrature point: sum_a Vm_a * gradN_a
      arma::vec gradVm = gradn.t() * vm_loc; // (ndim)

      // Apply conductivity: sigma * grad(Vm)
      arma::vec sgradVm = sigma * gradVm;    // (ndim)

      // Physical coordinates of this quadrature point: x_q = sum_a N_a * X_a
      arma::vec3 xq; xq.zeros();
      for(int a = 0; a < ndof; a++)
      {
        arma::vec3 Xa = mesh->get_point(dnums[a]); // node coordinates
        for(int d = 0; d < ndim; d++)
          xq(d) += shape(a) * Xa(d);
      }

      // Accumulate contribution to each electrode.
      for(int p = 0; p < nelec; p++)
      {
        arma::vec3 r = xq - ecg_electrodes[p];   // x_q - x'
        double dist = arma::norm(r, 2);
        if(dist < 1.0e-12) continue;             // skip singularity
        double inv_r3 = 1.0 / (dist * dist * dist);

        // sigma*grad(Vm) . r / |r|^3
        double dotp = 0.0;
        for(int d = 0; d < ndim; d++)
          dotp += sgradVm(d) * r(d);

        phi[p] += coef * dotp * inv_r3 * detJxW;
      }
    }

    delete qd;
  }

  delete & fe;
}

void CardiacProblem::setup(std::string & b, std::string & c, std::string & m,
                           double dt, double T, double pr, double pa)
{
  cout << "Setup of cardiac problem" << endl;
  const double theta = parameters["theta_method"];

  timestep  = dt;
  totaltime = T;
  printrate = pr;
  printrate_apd = pa;
  
  mesh_filename = b;
  stimuli_filename = b;

  cell_name = c;
  odesolver = m;

  cout << "Parabolic solver: ";
  if (theta == 0.0)      cout << "Explicit Euler" << endl;
  else if (theta == 1.0) cout << "Implicit Euler" << endl;
  else if (theta == 0.5) cout << "Crank-Nicolson" << endl;
}

// void CardiacProblem::setup_types(std::string & f)
// {
//   if( !file_exists(f) )
//     cout << "Cells: all cells are of the same type" << endl;
//   else
//   {
//     cout << "Cells: configuring cell types" << endl;
   
//     int aux, size;
//     int * vtypes;
//     ifstream in(f.c_str());
//     in >> size;
//     vtypes = new int[size];

//     for(int i=0; i<size; i++)
//     {
//       in >> aux;
//       vtypes[i] = aux;
//     }

//     cells->set_cell_types(size, vtypes);   
//     delete [] vtypes;
//   }
// }

void CardiacProblem::setup_types(const std::string & f)
{
  // 0 = EPI, 1 = MCELL, 2 = ENDO, 3 = APEX, 4 = BASE
  ifstream in(f.c_str());
  if (!in)
    throw std::runtime_error("cell types: cannot open '" + f + "'");

  const int npts = mesh->get_n_points();
  int size = 0;
  if (!(in >> size) || size != npts)
    throw std::runtime_error("cell types: '" + f + "' must start with the number of mesh nodes (" +
                             std::to_string(npts) + "), found " + std::to_string(size));

  std::vector<int> vtypes(size);
  int count[BASE + 1] = {0};
  for (int i = 0; i < size; i++)
  {
    if (!(in >> vtypes[i]))
      throw std::runtime_error("cell types: '" + f + "' has only " + std::to_string(i) +
                               " valid tags, expected " + std::to_string(size));
    if (vtypes[i] < EPI || vtypes[i] > BASE)
      throw std::runtime_error("cell types: invalid tag " + std::to_string(vtypes[i]) +
                               " at node " + std::to_string(i) + " in '" + f + "'");
    count[vtypes[i]]++;
  }

  cells->set_cell_types(size, vtypes.data());

  cout << "Cells: types from " << f << ": " << count[EPI] << " epi, "
       << count[MCELL] << " mid, " << count[ENDO] << " endo, "
       << count[APEX] << " apex, " << count[BASE] << " base" << endl;
}


// ===========================================================================
// Coordenadas biventriculares consistentes (Cobiveco)
//
// Cada campo e um bloco proprio dentro de <mesh>, no mesmo estilo do
// <eikonal>, com um valor por NO:
//
//   <tm size="2840">
//       <node id="0" value="0.412345" />
//       ...
//   </tm>
//
// Blocos separados (em vez de um unico bloco com varios atributos por no)
// porque os campos tem origens diferentes -- o LAT vem de um solver eikonal,
// as coordenadas vem do Cobiveco -- e sao regerados em momentos diferentes.
// ===========================================================================

namespace {

//! Le um bloco <name><node id=".." value=".."/></name> de dentro de <mesh>.
//! Retorna o numero de nos lidos, ou 0 se o bloco nao existe.
int read_nodal_field(const pugi::xml_document & doc, const char * name,
                     arma::vec & v, int ndofs)
{
  v.zeros(ndofs);

  pugi::xml_node blk = doc.child("mesh").child(name);
  if (!blk) return 0;

  int n = 0, out_of_range = 0;
  for (pugi::xml_node nd = blk.child("node"); nd; nd = nd.next_sibling("node"))
  {
    const int i = nd.attribute("id").as_int();
    if (i < 0 || i >= ndofs) { out_of_range++; continue; }
    v(i) = nd.attribute("value").as_double();
    n++;
  }

  cout << "   " << name << ": " << n << "/" << ndofs << " nodes";
  if (n > 0) cout << ", min " << v.min() << " max " << v.max();
  if (out_of_range > 0) cout << " (" << out_of_range << " id(s) out of range)";
  cout << endl;

  if (n > 0 && n != ndofs)
    cout << " *** WARNING: block <" << name << "> incomplete; nodes without a"
         << " value were left at zero." << endl;

  return n;
}

} // namespace

void CardiacProblem::read_cobiveco(const std::string & mshfile)
{
  const int ndofs = mesh->get_n_points();

  pugi::xml_document doc;
  if (!doc.load_file(mshfile.c_str()))
  {
    cout << " Cobiveco: could not open " << mshfile << endl;
    return;
  }

  cout << " -- Reading Cobiveco coordinates from mesh file --" << endl;

  arma::vec tv;
  const int n_tv = read_nodal_field(doc, "tv", tv,     ndofs);
  const int n_tm = read_nodal_field(doc, "tm", cbv_tm, ndofs);
  const int n_rt = read_nodal_field(doc, "rt", cbv_rt, ndofs);
  const int n_ab = read_nodal_field(doc, "ab", cbv_ab, ndofs);
  (void) n_rt;

  cbv_has_ab = (n_ab > 0);

  // tv e binaria; guarda-se como inteiro para deixar explicito que esse campo
  // nao deve ser interpolado.
  cbv_tv.zeros(ndofs);
  if (n_tv > 0)
  {
    for (int i = 0; i < ndofs; i++) cbv_tv(i) = (tv(i) > 0.5) ? 1 : 0;
    cout << "   tv: " << arma::accu(cbv_tv == 0) << " nodes in the LV, "
         << arma::accu(cbv_tv == 1) << " nodes in the RV" << endl;
  }

  cbv_loaded = (n_tm > 0);
  if (!cbv_loaded)
    cout << " No Cobiveco coordinates in the mesh; cell types left unchanged."
         << endl;
}

void CardiacProblem::set_cell_types_from_tm(double endo_mid, double mid_epi)
{
  if (!cbv_loaded) return;

  if (cells == nullptr)
  {
    cout << " *** set_cell_types_from_tm() called before init();"
         << " cell types left unchanged." << endl;
    return;
  }

  const int n = static_cast<int>(cbv_tm.n_elem);
  std::vector<int> vtypes(n);

  int n_endo = 0, n_mid = 0, n_epi = 0;
  for (int i = 0; i < n; i++)
  {
    const double tm = cbv_tm(i);
    if      (tm <  endo_mid) { vtypes[i] = ENDO;  n_endo++; }
    else if (tm <= mid_epi)  { vtypes[i] = MCELL; n_mid++;  }
    else                     { vtypes[i] = EPI;   n_epi++;  }
  }

  cells->set_cell_types(n, vtypes.data());

  cout << " Cell type from tm (endo < " << endo_mid
       << " <= mid <= " << mid_epi << " < epi): "
       << n_endo << " endo, " << n_mid << " mid, " << n_epi << " epi" << endl;

  // If there are almost no mid cells the mesh does not resolve the wall
  // thickness, and transmural heterogeneity collapses to an endo/epi step.
  if (20 * n_mid < n)
    cout << " *** WARNING: fewer than 5% of the cells are mid. The mesh"
         << " probably lacks the transmural resolution needed for"
         << " endo/mid/epi heterogeneity." << endl;
}

void CardiacProblem::set_apicobasal_from_ab()
{
  if (!cbv_has_ab) return;

  if (cells == nullptr)
  {
    cout << " *** set_apicobasal_from_ab() called before init();"
         << " apicobasal gradient disabled." << endl;
    return;
  }

  cells->set_apicobasal(cbv_ab);

  // The factor is the one the cell model applies; printing it here puts the
  // effective range in the log, which is what is worth checking.
  const double f_min = std::pow(0.2, 2.0 * cbv_ab.min() - 1.0);
  const double f_max = std::pow(0.2, 2.0 * cbv_ab.max() - 1.0);
  cout << " Apicobasal gradient on: ab from " << cbv_ab.min() << " to "
       << cbv_ab.max() << " -> GKs factor from " << f_min
       << " (most apical) to " << f_max << " (most basal)" << endl;

  if (cbv_ab.min() < 0.0 || cbv_ab.max() > 1.0)
    cout << " *** WARNING: ab outside [0,1]; the GKs factor extrapolates"
         << " beyond the intended 5x-0.2x range." << endl;
}


void CardiacProblem::set_fiber_stretch(const arma::vec & lam,
                                       const arma::vec & lam_rate)
{
  if (cells == nullptr)
  {
    cout << " *** set_fiber_stretch() chamado antes de init();"
         << " acoplamento mecano-eletrico desligado." << endl;
    return;
  }

  // Uma celula por no da malha (ver init()). Um vetor de outro tamanho
  // significa que a mecanica e a EP estao em malhas diferentes, e escrever
  // assim mesmo daria estiramento no no errado, silenciosamente.
  if (lam.n_elem != static_cast<arma::uword>(cells->size()))
  {
    cout << " *** set_fiber_stretch(): lambda tem " << lam.n_elem
         << " valores mas ha " << cells->size() << " celulas; ignorado."
         << endl;
    return;
  }

  cells->set_stretch(lam);

  if (lam_rate.n_elem == lam.n_elem)
    cells->set_stretch_rate(lam_rate);
  else
    cells->set_stretch_rate(arma::vec());
}


// ===========================================================================
//  Pre-condicionamento ("warm up") do modelo celular
//
//  As condicoes iniciais publicadas de um modelo ionico sao um repouso
//  aproximado, nao o ciclo limite no BCL da simulacao. Comecar dali faz com
//  que os primeiros batimentos do modelo acoplado estejam integrando o
//  transitorio lento das concentracoes -- e portanto que a mecanica e a
//  circulacao desses ciclos sejam transitorias tambem.
//
//  Aqui o modelo celular 0D e resolvido isoladamente por varios batimentos e
//  o estado resultante substitui as condicoes iniciais de cada no. O custo e
//  controlado agrupando as celulas por (tipo, faixa apicobasal): o ciclo
//  limite depende dos parametros da celula, nao da sua posicao.
// ===========================================================================

void CardiacProblem::warmup_cells(const arma::vec & lat)
{
  if (cells == nullptr || cellmodel == nullptr) return;

  // ---- primeira chamada: le as opcoes e roda o pre-condicionamento ----
  if (!warmup_tried)
  {
    warmup_tried = true;

    // Os defaults saem da configuracao corrente do problema, convertidos
    // para milissegundos: o warm up usa, por default, o mesmo passo de tempo
    // e o mesmo periodo da simulacao acoplada. -warmup_bcl e -warmup_dt
    // sobrescrevem qualquer um dos dois.
    const double ms_per_unit = cells->get_solver_time_unit_ms();

    // BCL do warm up: warmup_bcl quando definido (caminho acoplado, onde
    // totaltime cobre varios batimentos e portanto NAO serve como BCL),
    // senao totaltime (caminho legado, onde -t e um batimento).
    const double default_bcl =
      (warmup_bcl > 0.0 ? warmup_bcl : totaltime) * ms_per_unit;

    CellWarmup::Options opt =
      CellWarmup::options_from_command_line(default_bcl,
                                            timestep * ms_per_unit,
                                            cell_name,
                                            mesh_filename);

    if (!opt.enabled) return;

    warmup = new CellWarmup(cellmodel, opt);

    if (!warmup->run(cells->get_cell_types(),
                     cells->get_apicobasal(),
                     cells->size()))
    {
      // O warm up falhou (divergiu, parametros invalidos). Mantem as
      // condicoes iniciais originais em vez de aplicar um estado suspeito.
      delete warmup;
      warmup = nullptr;
    }
  }

  if (warmup == nullptr || !warmup->ready()) return;

  // ---- aplica o estado do ciclo limite em cada no --------------------
  const int    n           = cells->size();
  const double ms_per_unit = cells->get_solver_time_unit_ms();
  const bool   have_lat    = (lat.n_elem == static_cast<arma::uword>(n));

  if (warmup->uses_lat() && !have_lat)
    cout << " *** warm up: -warmup_lat 1 requested, but there is no per-node"
         << " LAT; every cell starts at the same phase." << endl;

  arma::vec y(cells->get_ode_size());

  for (int i = 0; i < n; i++)
  {
    // lat arrives in the solver time unit; CellWarmup works in ms.
    const double lat_ms = have_lat ? lat(i) * ms_per_unit : 0.0;
    warmup->state_for_cell(i, lat_ms, y.memptr());
    cells->set_system_state(i, y.memptr());
  }

  cout << " Initial conditions of " << n << " cell(s) replaced by the"
       << " limit-cycle state (phase " << warmup->get_phase_ms()
       << " ms";
  if (warmup->uses_lat() && have_lat) cout << ", shifted by each node's LAT";
  cout << ")." << endl;
}

void CardiacProblem::write_data(const arma::vec & u, const std::string & s, int * step)
{
  if (tip.time2print())
  {
    if (s == "dv")
    {
      // dv: write the second half of u (the ve component of a stacked vector)
      arma::vec current = u( arma::span(u.size()/2, u.size()-1) );
      writer->write_point_field_step(*step, current.memptr(), "ve");
    }
    else
    {
      writer->write_point_field_step(*step, u.memptr(), s);
    }

    *step = *step + 1;
  }
}

// void CardiacProblem::write_data(const arma::vec & u, const std::string & s, int * step)
// {
//   if (tip.time2print())
//   {
//     std::string aux = s.substr(s.length() - 2);

//     if (aux == "ve")
//       writer->write_ve_step(*step, u.memptr());
//     else if (aux == "vm")
//       writer->write_vm_step(*step, u.memptr());
//     else if(aux=="dv")
//     {
//       arma::vec current = u( arma::span(u.size()/2, u.size()-1) );
//       writer->write_ve_step(*step, current.memptr());
//     }
    
//     *step = *step + 1;
//   }
// }

void CardiacProblem::write_data(const arma::vec & u, const arma::vec & displ,
                                const std::string & s, int step)
{
    if (tip.time2print())
    {
        // potentials scalar field (name passed through directly)
        writer->write_point_field_step(step, u.memptr(), s);

        // displacement vector field
        writer->write_displ_step(step, displ.memptr());
    }
}

void CardiacProblem::write_data_text(const arma::vec & vm, int * step)
{
  //if (tip.time2print())
  //{
    char buffer[256];
    sprintf(buffer,"output/vm_text/vm_%05d.txt", *step);
    string name(buffer);   
    vm.save(name, arma::raw_ascii);
    *step = *step + 1;
  //}
}

std::vector<double> CardiacProblem::direction_field(int which)
{
  const int ne = mesh->get_n_elements();
  std::vector<double> d(3 * ne);
  for (int e = 0; e < ne; e++)
  {
    const arma::vec3 v = (which == 0) ? get_fiber(e)
                       : (which == 1) ? get_trans(e)
                                      : get_normal(e);
    for (int k = 0; k < 3; k++)
      d[3*e + k] = v(k);
  }
  return d;
}