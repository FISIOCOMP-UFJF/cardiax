#include "bidomain.hpp"

//#define USE_ISOTROPIC

// Conductivities Rodrigo code
//   sigma_l(0.0001543), sigma_t(0.0000324),  sigma_n(0.0000120)
//
// 15.43 -> 0.0001543
// 3.24  -> 0.0000324
// 1.20  -> 0.0000120
// 10.29 -> 0.0001029
// 9.04  -> 0.0000904
// 5.15  -> 0.0000515
//
//  sigma_il(0.0001543), sigma_it(0.0000324), sigma_in(0.0000120), 
//  sigma_el(0.0001029), sigma_et(0.0000904), sigma_en(0.0000515)
//
// Old values
//  sigma_il(0.000300), sigma_it(0.000100), sigma_in(0.000031525), 
//  sigma_el(0.000200), sigma_et(0.000165), sigma_en(0.000135140)
//

Bidomain::Bidomain()
// HF changes
//: sigma_il(0.5 * 0.000300), sigma_it(0.5 * 0.000100), sigma_in(0.5 * 0.000031525), 
//  sigma_el(0.5 * 0.000200), sigma_et(0.5 * 0.000165), sigma_en(0.5 * 0.000135140)

// NORMAL
: sigma_il(0.000300), sigma_it(0.000100), sigma_in(0.000031525), 
  sigma_el(0.000200), sigma_et(0.000165), sigma_en(0.000135140)

//: sigma_il(2.0 * 0.000300), sigma_it(2 * 0.000100), sigma_in(2 * 0.000031525), 
//  sigma_el(2.0 * 0.000200), sigma_et(2 * 0.000165), sigma_en(2 * 0.000135140)

//:  sigma_il(0.001543), sigma_it(0.000324), sigma_in(0.000120), 
//   sigma_el(0.001029), sigma_et(0.000904), sigma_en(0.000515)
{
  mesh = new Mesh();
  writer = new WriterHDF5(mesh);
}

Bidomain::~Bidomain()
{
  delete cells;
  delete cellmodel;
}

void Bidomain::set_parameters(const toml::table & cfg)
{
  // surface_to_volume, theta, rel_tol and maxnz, as in the monodomain
  CardiacProblem::set_parameters(cfg);

  // Conductivities (mS/um): sigma_i* intracellular, sigma_e* extracellular.
  // A missing value is an error, so that no run mixes in the defaults.
  const PropertyType type = ConductivityModel::from_string(
      cfg["physical"]["conductivity_type"].value_or("isotropic"));

  auto sigma = [&](const std::string & key, bool needed) {
    auto v = cfg["physical"][key].value<double>();
    if (!v && needed)
      throw std::runtime_error("[physical] " + key + " is missing");
    return v.value_or(0.0);
  };
  const bool need_s = (type != ISOTROPIC);
  const bool need_n = (type == ORTHOTROPIC);

  sigma_il = sigma("sigma_if", true);
  sigma_it = sigma("sigma_is", need_s);
  sigma_in = sigma("sigma_in", need_n);
  sigma_el = sigma("sigma_ef", true);
  sigma_et = sigma("sigma_es", need_s);
  sigma_en = sigma("sigma_en", need_n);

  cond.set_type(type);
  cond.set_default({ sigma_il, sigma_it, sigma_in });
  cond_e.set_type(type);
  cond_e.set_default({ sigma_el, sigma_et, sigma_en });

  if (auto node = cfg.at_path("cell_model.celltypes"))
  {
    if (!node.is_string())
      throw std::runtime_error("[cell_model] celltypes must be a file name");
    celltypes_filename = node.value_or(std::string());
  }

  output_filename = cfg["output"]["filename"].value_or(std::string());

  // Transmembrane stimuli, same block as in the monodomain
  stimuli.read_toml(cfg, "stimuli.tissue");

  // Extracellular current, uA/cm^3: negative = cathode, positive = anode
  stimuli_e.read_toml(cfg, "stimuli.extracellular");

  // Ground (ve = 0): [bidomain] ground = [ { min = [x,y,z], max = [x,y,z] }, ... ]
  if (auto node = cfg.at_path("bidomain.ground"))
  {
    const toml::array * boxes = node.as_array();
    if (!boxes)
      throw std::runtime_error("[bidomain] ground must be a list of { min, max }");

    for (const toml::node & item : *boxes)
    {
      arma::vec3 lo, hi;
      for (int d = 0; d < 3; d++)
      {
        const std::string k = "[" + std::to_string(d) + "]";
        auto a = toml::node_view<const toml::node>(item).at_path("min" + k).value<double>();
        auto c = toml::node_view<const toml::node>(item).at_path("max" + k).value<double>();
        if (!a || !c)
          throw std::runtime_error("[bidomain] ground: each region needs min = [x,y,z] and max = [x,y,z]");
        lo(d) = std::min(*a, *c);
        hi(d) = std::max(*a, *c);
      }
      ground_boxes.push_back({lo, hi});
    }
  }
  if (!stimuli_e.empty() && ground_boxes.empty())
    throw std::runtime_error("[stimuli] extracellular needs a [bidomain] ground to collect the current");

  // pseudo-ECG: [ecg] block; uses cond, the intracellular tensor
  read_ecg_toml(cfg);
}

void Bidomain::assemble_matrices()
{
  const int n  = mesh->get_nen();
  const int nz = parameters["maxnz"];
  const double um2_to_cm2  = 1.0e-8;
  const double theta = parameters["theta_method"];
  const double surf_to_vol = parameters["surface_to_volume"];
  const double kappa = (surf_to_vol/timestep) * um2_to_cm2;
  const double dtkappa = 1.0/kappa;
  
  cout << endl << " Assembling PETSc-FEM matrices" << endl;

  // Matrices
  Aie.create(ndof,ndof,nz);
  Ai.create(ndof_tissue,ndof_tissue,nz);
  Mi.create(ndof_tissue,ndof_tissue,nz);
  Ki.create(ndof_tissue,ndof_tissue,nz);

  // RHS vectors
  vm0.create(ndof_tissue);
  vm1.create(ndof_tissue);
  b0.create(ndof_tissue);
  b1.create(ndof_tissue);
  aux_vec.create(ndof_tissue);
  ve.create(ndof);
  be.create(ndof);
  mass.zeros(ndof);

  arma::mat elmat_ki(n,n), elmat_kie(n,n), elmat_m(n,n), elmat_b(n,n);
  std::vector<int> dnums;

  FiniteElement & fe = fespace.createFE(0);

  for(int e=0; e<mesh->get_n_elements(); e++)
  {
    calc_elmat_stiff_ie(e, fe, elmat_ki, elmat_kie);
    calc_elmat_mass(e, fe, elmat_m);

    fespace.get_element_dofs(e,dnums);
    
    //get_dof_nums(e,dnums);    
    for(uint i=0; i<dnums.size(); i++) dnums[i] = bidomap[(uint)dnums[i]];       

    for(int i=0;i<n;i++)
      mass(dnums[i]) += arma::accu(elmat_m.row(i));

    // tissue (see setup_nodes)
    if (num_bath_elems == 0)
    {
      // assembly of elliptic problem matrix
      for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
          Aie.add(dnums[i], dnums[j], elmat_kie(i,j));

      // assembly of parabolic problem matrices
      for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
        {
          double aval = elmat_m(i,j) + theta * dtkappa * elmat_ki(i,j);
          double mval = elmat_m(i,j) - (1.0 - theta) * dtkappa * elmat_ki(i,j);
          double kval = elmat_ki(i,j);

          Ai.add(dnums[i], dnums[j], aval);
          Mi.add(dnums[i], dnums[j], mval);
          Ki.add(dnums[i], dnums[j], kval);
        }
    }
    // bath
    else
    {
      calc_elmat_bath(e, fe, elmat_b);

      // assembly of elliptic problem matrix
      for(int i=0;i<n;i++)
        for(int j=0;j<n;j++)
          Aie.add(dnums[i], dnums[j], elmat_kie(i,j));
    }
  }

  Mi.assemble();
  Ai.assemble();
  Ki.assemble();
  Aie.assemble();

  // ve is defined up to a constant: ve = 0 at the ground nodes
  Aie.zero_rows_cols(ground_nodes.size(), ground_nodes.data(), 1.0);

  cout << " End of PETSc-FEM matrices assembly" << endl;

  par_solver.init();
  par_solver.set_solver_type("cg");
  par_solver.set_preconditioner("jacobi");

  // The elliptic problem is the expensive one and has its own options (-ell_*)
  ell_solver.init();
  ell_solver.set_options_prefix("ell_");
  ell_solver.set_solver_type("cg");
  ell_solver.set_preconditioner("icc");

  delete &fe;
}

void Bidomain::calc_cond_tensors(const int index, const int ndim,
                                 arma::mat & sigma_i, arma::mat & sigma_e)
{
  const arma::vec3 f = get_fiber(index);
  const arma::vec3 t = get_trans(index);
  const arma::vec3 n = get_normal(index);

  sigma_i = cond.at(index, ndim, f, t, n);     // intracellular
  sigma_e = cond_e.at(index, ndim, f, t, n);   // extracellular
}

void Bidomain::calc_elmat_bath(const int iel, const FiniteElement & fe,
			       arma::mat & elmat_b)
{
  int ndim = fe.get_ndim();
  int ndof = fe.ndofs();
  double detJxW;

  Quadrature * qd = Quadrature::create(fe.order(),fe.type());
  arma::mat dshape;
  arma::mat gradn(ndof,ndim);
  arma::mat jacinv(ndim,ndim);
  //Matrix sigma_i(ndim,ndim);
  //Matrix sigma_e(ndim,ndim);
  Mapping em = fe.get_mapping(iel);

  elmat_b.zeros();

  const double sigmab = 0.0010; // mS/um

  //calc_cond_tensors(iel,ndim,sigma_i,sigma_e);

  for(int q=0; q<qd->get_num_ipoints(); q++)
  {
    fe.calc_deriv_shape(qd->get_point(q),dshape);
    em.calc_jacobian(dshape);

    detJxW = qd->get_weight(q) * em.get_det_jacobian();
    jacinv = em.get_inv_jacobian();

    gradn = dshape * jacinv;

    elmat_b += (detJxW * sigmab) * gradn * gradn.t();
  }

  delete qd;
}

void Bidomain::calc_elmat_mass(const int iel, const FiniteElement & fe, 
			       arma::mat & elmat)
{
  double detJxW;
  Mapping em = fe.get_mapping(iel);
  arma::vec shape;
  arma::mat dshape;

  Quadrature * qd = Quadrature::create(2*fe.order(),fe.type());

  elmat.zeros();

  for(int q=0; q<qd->get_num_ipoints(); q++)
  {
    fe.calc_shape(qd->get_point(q), shape);
    fe.calc_deriv_shape(qd->get_point(q), dshape);
    em.calc_jacobian(dshape);

    detJxW = qd->get_weight(q) * em.get_det_jacobian();

    elmat += detJxW * shape * shape.t();
  }

  delete qd;
}

void Bidomain::calc_elmat_stiff_ie(const int iel, const FiniteElement & fe,
				   arma::mat & elmat_i, arma::mat & elmat_ie)
{
  int ndim = fe.get_ndim();
  int ndof = fe.ndofs();
  double detJxW;

  Quadrature * qd = Quadrature::create(fe.order(),fe.type());
  arma::mat dshape;
  arma::mat gradn(ndof,ndim);
  arma::mat jacinv(ndim,ndim);
  arma::mat sigma_i(ndim,ndim);
  arma::mat sigma_e(ndim,ndim);

  Mapping em = fe.get_mapping(iel);

  elmat_i.zeros();
  elmat_ie.zeros();

  calc_cond_tensors(iel,ndim,sigma_i,sigma_e);

  for(int q=0; q<qd->get_num_ipoints(); q++)
  {
    fe.calc_deriv_shape(qd->get_point(q),dshape);
    em.calc_jacobian(dshape);

    detJxW = qd->get_weight(q) * em.get_det_jacobian();
    jacinv = em.get_inv_jacobian();

    gradn = dshape * jacinv;

    elmat_i  += detJxW * (gradn * sigma_i) * gradn.t();
    elmat_ie += detJxW * (gradn * (sigma_i + sigma_e)) * gradn.t();
  }

  delete qd;
}

void Bidomain::get_dof_nums(int i, std::vector<int> & dnums)
{
  fespace.get_element_dofs(i,dnums);
  for (uint i=0; i<dnums.size(); i++)
    dnums[i] = bidomap[(uint)dnums[i]];
}

void Bidomain::init()
{
  cout << " Bidomain solver" << endl;
  cout << " Bidomain conductivities (il,it,in) : " << scientific;
  cout << sigma_il << "\t" << sigma_it << "\t" << sigma_in << endl;
  cout << " Bidomain conductivities (el,et,en) : ";
  cout << sigma_el << "\t" << sigma_et << "\t" << sigma_en << endl;
  
  tip = TimeParameters(timestep, totaltime, printrate);

  const std::size_t pos = mesh_filename.rfind(".xml");
  if (pos == std::string::npos)
    throw std::runtime_error("the mesh must be a .xml file: " + mesh_filename);
  
  const std::string output = output_filename.empty()
      ? mesh_filename.substr(0, pos) + "_output" : output_filename;
  
  mesh->read_xml(mesh_filename);

  // renumber DoFs if necessary
  setup_nodes();

  fespace.set_mesh(mesh);
  ndof = mesh->get_n_points();
  i_stim.zeros(ndof_tissue);
  i_extra.zeros(ndof);
  setup_ground();


  cout << parameters.str();

  // setup data writer
  // frame 0 is the initial condition, so frame k is at t = k * dt_output
  const int nframes = tip.get_nsteps() / tip.pr() + 1;
  writer->add_field("vm", FieldLoc::Point, FieldKind::Transient);
  writer->add_field("ve", FieldLoc::Point, FieldKind::Transient);
  writer->add_field("fiber", FieldLoc::Cell, FieldKind::Static, 3);
  if (!celltypes_filename.empty())
    writer->add_field("celltype", FieldLoc::Point, FieldKind::Static);
  writer->open(output, nframes, tip.pr() * timestep);
  writer->write_static_field(direction_field(0).data(), "fiber");

  // setup model and cells (one copy of the model per OpenMP thread)
  cells = new Cells(ndof_tissue, cell_name, odesolver, timestep, totaltime, 1.0);
  cellmodel = &cells->get_model();
  neq = cells->get_ode_size();
  set_solver_time_unit_ms(1.0);   // this solver runs in ms

  if (!celltypes_filename.empty())
  {
    setup_types(celltypes_filename);
    const arma::vec ct = arma::conv_to<arma::vec>::from(cells->get_cell_types());
    writer->write_static_field(ct.memptr(), "celltype");
  }

  tmp_vm.resize(ndof_tissue);
  tmp_ve.resize(ndof);

  assemble_matrices();
}

void Bidomain::initial_conditions()
{
  tip.reset();

  // initial conditions
  cells->init();
  cells->get_var(0,vm1);
  cells->get_var(0,tmp_vm);
  tmp_ve.zeros();
}

void Bidomain::setup_nodes()
{
  // Every element is tissue, whatever its marker: the mesh reader gives marker 0
  // to elements without one. A bath will need its own list of markers.
  num_tissue_elems = mesh->get_n_elements();
  num_bath_elems   = 0;
  ndof_tissue      = mesh->get_n_points();
  ndof_bath        = 0;

  bidomap.clear();
  for (uint k = 0; k < ndof_tissue; k++)
    bidomap[k] = k;

  cout << " Bidomain without bath/torso" << endl;
  cout << " Number of nodes (vm and ve)     " << ndof_tissue << endl;
  cout << " Number of tissue elements       " << num_tissue_elems << endl;
}

void Bidomain::setup_ground()
{
  const std::vector<arma::vec3> & pts = mesh->get_points();

  ground_nodes.clear();
  for (uint i = 0; i < pts.size(); i++)
    for (const auto & box : ground_boxes)
      if (arma::all(pts[i] >= box.first) && arma::all(pts[i] <= box.second))
      {
        ground_nodes.push_back(i);
        break;
      }

  if (!ground_boxes.empty() && ground_nodes.empty())
    throw std::runtime_error("[bidomain] ground: no mesh node inside the given regions");

  // Without a ground, node 0 only sets the reference of ve
  if (ground_nodes.empty()) ground_nodes.push_back(0);
  cout << " Number of ground nodes          " << ground_nodes.size() << endl;
}

void Bidomain::solve ()
{
  cout << "\n Simulating\n\n" << flush;

  // setup initial conditions on cells
  initial_conditions();

  // loop in time
  int vm_step=1;
  int ve_step=1;

  writer->write_vm_step(0, tmp_vm.memptr());
  writer->write_ve_step(0, tmp_ve.memptr());

  while( !tip.finished() )
  {
    tip.increase_time();
    
    timer.enter("ODEs");
    solve_odes();
    timer.leave();
    
    timer.enter("Parabolic");
    solve_parabolic();
    timer.leave();
    
    timer.enter("Elliptic");
    solve_elliptic();
    timer.leave();

    // write_data only writes at the output steps
    write_data(tmp_vm, "vm", &vm_step);
    write_data(tmp_ve, "ve", &ve_step);

    if (tip.time2print()) compute_pseudo_ecg(tmp_vm, tip.time());

    if (tip.time2print()) cout << endl;
  }
  
  timer.summary();  
}

void Bidomain::solve_odes()
{
  i_stim.zeros();
  stimuli.add_active(tip.time(), *mesh, i_stim);
  cells->advance(tip.time(), timestep, i_stim);

  cells->get_var(0,vm0);
  vm0.assemble();
}

void Bidomain::solve_parabolic()
{
  const double pcgtol = parameters["pcgtol"];

  // (M + theta*c*Ki) vm1 = (M - (1-theta)*c*Ki) vm0 - c*Ki*ve,  c = dt/(chi*Cm)
  const double um2_to_cm2  = 1.0e-8;
  const double surf_to_vol = parameters["surface_to_volume"];
  const double dtkappa = timestep / (surf_to_vol * um2_to_cm2);

  std::pair<PetscInt,PetscReal> ir;

  Mi.mult(vm0, b0);
  aux_vec.copy_values(ndof_tissue,ve);
  Ki.mult(aux_vec, b1);
  b1.scale(-dtkappa);
  b1.add_vec(b0);

  ir = par_solver.solve(Ai, vm1, b1,  pcgtol);

  if (tip.time2print())
  {
    cout << " Time " << tip.time();
    cout << " Parabolic its " << ir.first;
    cout << " rnorm " << scientific << ir.second;
  }

  // Copy solution from PETSc Vec to my Vector
  vm1.get_data(tmp_vm.memptr());

  // Copy data from tmp_vm to state variables array
  cells->set_var(0,tmp_vm);
}

void Bidomain::solve_elliptic()
{
  const double pcgtol = parameters["pcgtol"];

  // div((sigma_i + sigma_e) grad(ve)) = - div(sigma_i grad(vm))
  std::pair<PetscInt,PetscReal> ir;

  Ki.mult(vm1, aux_vec); // temp
  be.set(0.0); // form be = [be_tmp 0]
  be.copy_values(ndof_tissue, aux_vec);
  be.scale(-1.0);

  // extracellular current, from uA/cm^3 to uA/um^3
  if (!stimuli_e.empty())
  {
    i_extra.zeros();
    stimuli_e.add_active(tip.time(), *mesh, i_extra);
    i_extra %= 1.0e-12 * mass;
    for (uint n = 0; n < ndof; n++)
      if (i_extra(n) != 0.0) be.add(n, i_extra(n));
    be.assemble();
  }

  for (int n : ground_nodes) be.set(n, 0.0);
  be.assemble();

  ir = ell_solver.solve(Aie, ve, be, pcgtol);

  if (tip.time2print())
    cout << "  Elliptic its " << ir.first << " rnorm " << ir.second;

  // copy solution from PETSc Vec to my Vector
  ve.get_data(tmp_ve.memptr());
}

/*
void Bidomain::write_data_vm(const arma::vec & u, const std::string & s, 
			    int * step)
{
  if (tip.time2print())
  {
    char buf[256];
    sprintf(buf,"%s_%03d.vtu",s.c_str(),*step);
    *step = *step + 1;
    std::string file(buf);

    ofstream vtu;
    vtu.open(file.c_str());
    vtkout.set_points(tissueset);
    vtkout.set_cells(connec_vm);
    vtkout.write_point_data(u, "vm");
    vtkout.write_vtu(file.c_str());
    vtu.close();
  }
}

void Bidomain::write_data_ve(const arma::vec & u, const std::string & s, 
			    int * step)
{
  if (tip.time2print())
  {
    // use bidomap to create the correct Ve vector to output
    arma::vec ve;
    ve.resize(u.size());
    std::map<uint, uint>::iterator p;
    for(uint k=0; k<bidomap.size(); k++)
      ve(k) = u(bidomap[k]);

    // prepare to save
    char buf[256];
    sprintf(buf,"%s_%03d.vtu",s.c_str(),*step);
    *step = *step + 1;
    std::string file(buf);

    ofstream vtu;
    vtu.open(file.c_str());
    vtkout.set_points(mesh->get_points());
    vtkout.set_cells(connec);
    vtkout.write_point_data(ve, "ve");    
    vtkout.write_vtu(file.c_str());
    vtu.close();
  }
}
*/

