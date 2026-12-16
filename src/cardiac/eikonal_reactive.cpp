#include "eikonal_reactive.hpp"
#include "mesh/writer_hdf5.hpp"
#include <iostream>
#include <cmath>
#include "util/pugixml.hpp"


using namespace std;

EikonalReactive::EikonalReactive()
    : CardiacProblem(), stim_val(0.0), stim_apply(false), stim_apply_nodes(false) {
    mesh = new Mesh();
    writer = new WriterHDF5(mesh);

    parameters.rename("Eikonal_parameters");
    parameters.add("vel_f", 0.006);
    parameters.add("vel_s", 0.0002);
    parameters.add("vel_n", 0.0002);
}

EikonalReactive::~EikonalReactive() {
    delete cells;
    delete cellmodel;
}

void EikonalReactive::setup(std::string & b, std::string & c, std::string & m,
                            double dt, double T, double pr, double pa) {
    timestep  = dt;
    totaltime = T;
    printrate = pr;
    printrate_apd = pa;
  
    mesh_filename = b;
    stimuli_filename = b;

    cell_name = c;
    odesolver = m;
}

void EikonalReactive::init() {
    tip = TimeParameters(timestep, totaltime, printrate);

    mesh->read_xml(mesh_filename);
    stimuli.read_xml(stimuli_filename);

    fespace.set_mesh(mesh);
    ndofs = mesh->get_n_points();

    stim_values.zeros(ndofs);

    std::size_t pos  = mesh_filename.find(".xml");
    std::string output = mesh_filename.substr(0,pos) + "_output";
    int nsteps = tip.get_size(); 
    writer->open(output, nsteps+1, timestep);

    //
    // setup eikonal solver manually
    //

    // read root nodes from the mesh XML (kept on pugixml here)
    root_nodes.clear();
    root_times.clear();
    {
        pugi::xml_document doc;
        doc.load_file(mesh_filename.c_str());
        pugi::xml_node eik = doc.child("mesh").child("eikonal");
        if (eik) {
            for (pugi::xml_node n = eik.child("root_node"); n; n = n.next_sibling("root_node")) {
                root_nodes.push_back(n.attribute("id").as_int());
                root_times.push_back(n.attribute("time").as_double());
            }
        }
    }

    eikonal_solver.set_mesh(mesh);                    // share the already-loaded mesh
    eikonal_solver.set_velocities(parameters["vel_f"],
                                  parameters["vel_s"],
                                  parameters["vel_n"]);
    eikonal_solver.set_root_nodes(root_nodes, root_times);
    eikonal_solver.solve();
    lat = eikonal_solver.get_lat();

    // eikonal_solver.set_velocities(parameters["vel_f"], parameters["vel_s"], parameters["vel_n"]);
    // eikonal_solver.solve(mesh_filename);
    // lat = eikonal_solver.get_lat();

    // Construtor POR NOME (igual ao Monodomain): cria uma copia do modelo
    // celular por thread OpenMP (omp_get_max_threads(), ja fixado pelo
    // omp_set_num_threads() do main). O construtor que recebe um modelo pronto
    // cria UMA copia so, e os lacos paralelos de Cells::advance() indexam
    // ode[tid] -> leitura fora do array assim que ha mais de uma thread.
    cells = new Cells(ndofs, cell_name, odesolver, timestep, totaltime, 1.0);
    cellmodel = &cells->get_model();
    cells->init();
}

void EikonalReactive::read_eikonal_solution(const std::string &mshfile) {
    std::cout << "\n\n -- Initializing local activation time (Reading from file) --" << std::endl; 
    
    pugi::xml_document doc;
    doc.load_file(mshfile.c_str());

    lat.zeros(ndofs);
    pugi::xml_node eikonal_data = doc.child("mesh").child("eikonal");
    int n_read = 0;
    
    if (eikonal_data.child("node")) {
        for(pugi::xml_node node = eikonal_data.child("node"); node; node = node.next_sibling("node")) {
            int index = node.attribute("id").as_int(); 
            if(index >= 0 && index < (int)ndofs) {
                // The per-node LAT is given in MILLISECONDS.
                lat(index) = node.attribute("lat").as_double(); 
                n_read++;
            }
        }
    }
    
    if(n_read != (int) ndofs) {
        pugi::xml_node pvloop_data = doc.child("mesh").child("pvloop");
        double begin_active_stress = 0.0;
        
        if(pvloop_data) {
            begin_active_stress = pvloop_data.attribute("passive_time").as_double() * ms_to_solver_time(); 
        }
            
        lat.fill(begin_active_stress);
        std::cout << " No valid/complete per-node LAT found. Using uniform activation: " 
                  << begin_active_stress << std::endl;
    }

    std::cout << "\n\n -- Finishing local activation time (Reading from file) --" << std::endl; 

}

void EikonalReactive::initial_conditions() {
    tip.reset();
    cells->init();
    warmup_cells(lat);

    int lat_idx = cells->get_model().lat_var_index();

    if (lat_idx >= 0)
        cells->set_var(lat_idx, lat);

    cells->advance(tip.time(), timestep, stim_val, stim_nodes);
}

void EikonalReactive::advance() {
    if( !tip.finished() ) {
        tip.increase_time();
        timer.enter("ODEs");
        solve_odes();
        timer.leave();
    }
}

void EikonalReactive::solve_odes() {
    stimuli.check(tip.time(), *mesh, stim_nodes, &stim_val, &stim_apply);
  
    if (stim_apply) {
        cells->advance(tip.time(), timestep, stim_val, stim_nodes);
        stim_nodes.clear();
    } else if(stim_apply_nodes) {
        cells->advance(tip.time(), timestep, stim_values);
        stim_values.fill(0);
        stim_apply_nodes = false;
    } else {
        cells->advance(tip.time(), timestep);
    }
}

void EikonalReactive::set_stimulus_value(int index, double val) {
    stim_apply_nodes = true;
    stim_values(index) = val;
}

void EikonalReactive::apply_lat_stimulus(double amplitude, double duration, double period) {
    if (stim_values.n_elem != lat.n_elem) {
        stim_values.zeros(lat.n_elem);
    }

    double t = tip.time();
    if (period > 0.0) t = std::fmod(t, period);

    bool any = false;
    for (arma::uword i = 0; i < lat.n_elem; i++) {
        if (t >= lat(i) && t < lat(i) + duration) {
            stim_values(i) = amplitude;
            any = true;
        }
    }

    if (any) stim_apply_nodes = true;
}


void EikonalReactive::apply_lat_stimulus(double amplitude, double duration,
                                 double period, double offset)
{
  // Stimulate every node whose local activation time has been reached, for
  // `duration` after it. This is what drives ionic cell models such as
  // ToRORdLand, which need an actual depolarising current: unlike the
  // phenomenological Kerckhoffs model, they do not read the activation time
  // directly.
  //
  // lat and duration are in the solver time unit (seconds here, so a 2 ms
  // stimulus is duration = 0.002).
  if (stim_values.n_elem != lat.n_elem)
  {
    std::cout << " Warning: stimulus buffer (" << stim_values.n_elem
              << ") and LAT vector (" << lat.n_elem
              << ") have different sizes; resizing." << std::endl;
    stim_values.zeros(lat.n_elem);
  }

  double t = tip.time();

  // A origem do relogio do estimulo e `offset`: a primeira ativacao ocorre
  // em t = offset. Com offset = 0 (default) nada muda.
  t -= offset;

  // lat is fixed and t grows monotonically, so without folding the time back
  // into a single beat the activation window [lat, lat+duration) is crossed
  // only during the first beat and every later beat runs unstimulated.
  //
  // fmod preserva o sinal do dividendo, entao antes de offset o t dobrado
  // seria negativo e poderia cair dentro de [lat, lat+duration) de um no com
  // LAT proximo de zero -- estimulando o tecido ANTES da hora. O segundo
  // fmod normaliza para [0, period).
  if (period > 0.0) t = std::fmod(std::fmod(t, period) + period, period);
  else if (t < 0.0) return;   // ainda nao chegou a primeira ativacao

  bool any = false;

  for (arma::uword i = 0; i < lat.n_elem; i++)
  {
    if (t >= lat(i) && t < lat(i) + duration)
    {
      stim_values(i) = amplitude;
      any = true;
    }
  }

  if (any)
    stim_apply_nodes = true;
}


void EikonalReactive::solve() {
    //Do nothing
}

void EikonalReactive::set_conductivity(int cond) {
    eikonal_solver.set_conductivity(cond);
}

// ======================================================================
//  Pseudo-ECG na geometria deformada pela mecanica
// ======================================================================

void EikonalReactive::cond_tensor_deformed(int e, int ndim, const arma::mat & F,
                                           arma::mat & sigma)
{
  // Os valores principais (sigma_l, sigma_t, sigma_n) sao do tecido; as
  // direcoes acompanham a deformacao: f = F f0 normalizado, s = F s0
  // ortogonalizado em relacao a f, n = f x s
  const arma::vec3 f0 = get_fiber(e), s0 = get_trans(e);
  arma::vec3 f = F * f0;
  f /= arma::norm(f, 2);
  arma::vec3 s = F * s0;
  s -= arma::dot(s, f) * f;
  s /= arma::norm(s, 2);
  const arma::vec3 n = arma::cross(f, s);
  sigma = cond.at(e, ndim, f, s, n);
}

void EikonalReactive::ecg_integrate(const arma::vec & vm, std::vector<double> & phi)
{
  // Pseudo-ECG na configuracao ATUAL x = X + u (set_current_coordinates):
  // grad Vm, o volume e a distancia ao eletrodo sao medidos na geometria
  // deformada. Sem coordenadas da mecanica, x = X (a propria malha).
  if (xcur.n_rows == 0)
  {
    xcur.set_size(mesh->get_n_points(), 3);
    for (int i = 0; i < mesh->get_n_points(); i++)
      for (int k = 0; k < 3; k++)
        xcur(i, k) = mesh->get_point(i)(k);
  }

  const int nelec = ecg_electrodes.size();
  const double coef = -1.0 / (4.0 * M_PI * ecg_sigma_b);

  if ((int) xcur.n_rows != mesh->get_n_points() || (int) xcur.n_cols < 3)
    throw std::runtime_error("[ecg] current coordinates do not match the mesh");

  FiniteElement & fe = fespace.createFE(0);
  const int ndim = fe.get_ndim();
  const int ndof = fe.ndofs();

  arma::mat dshape;
  arma::mat gradn(ndof, ndim);
  arma::mat sigma(ndim, ndim);
  arma::mat F(ndim, ndim);
  arma::vec shape;
  std::vector<int> dnums;
  std::vector<arma::vec3> xpts(ndof);
  arma::vec vm_loc(ndof);

  for(int e = 0; e < mesh->get_n_elements(); e++)
  {
    fespace.get_element_dofs(e, dnums);
    for(int a = 0; a < ndof; a++)
    {
      vm_loc(a) = vm(dnums[a]);
      for(int d = 0; d < 3; d++)
        xpts[a](d) = xcur(dnums[a], d);
    }

    Quadrature * qd = Quadrature::create(fe.order(), fe.type());
    Mapping em0 = fe.get_mapping(e);              // referencia (X)
    Mapping emx(xpts, ndim, em0.get_index());     // atual (x = X + u)

    for(int q = 0; q < qd->get_num_ipoints(); q++)
    {
      const arma::vec & qpoint = qd->get_point(q);

      fe.calc_shape(qpoint, shape);
      fe.calc_deriv_shape(qpoint, dshape);
      em0.calc_jacobian(dshape);
      emx.calc_jacobian(dshape);

      // F = dx/dX = (dx/dxi)(dX/dxi)^-1
      F = emx.get_jacobian() * em0.get_inv_jacobian();
      cond_tensor_deformed(e, ndim, F, sigma);

      const double detJxW = qd->get_weight(q) * emx.get_det_jacobian();
      gradn = dshape * emx.get_inv_jacobian();    // grad_x N   (ndof x ndim)
      arma::vec sgradVm = sigma * (gradn.t() * vm_loc);

      arma::vec3 xq; xq.zeros();
      for(int a = 0; a < ndof; a++)
        xq += shape(a) * xpts[a];

      for(int p = 0; p < nelec; p++)
      {
        arma::vec3 r = xq - ecg_electrodes[p];
        double dist = arma::norm(r, 2);
        if(dist < 1.0e-12) continue;
        double inv_r3 = 1.0 / (dist * dist * dist);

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
