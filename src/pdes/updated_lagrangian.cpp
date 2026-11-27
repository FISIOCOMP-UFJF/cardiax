#include "updated_lagrangian.hpp"
#include "materials/guccione.hpp"

void UpdatedLagrangian::apply_active_stabilization(MaterialData * md,
                                                  const arma::vec & Ka_e,
                                                  const arma::vec & lamprev_e,
                                                  const arma::vec & shape,
                                                  double scale, int nubf) const
{
  if (Ka_e.n_elem == 0) return;

  double Ka_ip = 0.0, lamprev_ip = 0.0;
  for (int j = 0; j < nubf; ++j)
  {
    Ka_ip      += shape(j) * Ka_e(j);
    lamprev_ip += shape(j) * lamprev_e(j);
  }

  // A non-positive lambda_prev means the field was never filled; leaving the
  // stabilisation off is safer than differencing against zero.
  if (Ka_ip <= 0.0 || lamprev_ip <= 0.0) return;

  // Ka is scaled exactly like Ta (load factor and region factor), so that the
  // stabilisation switches off together with the tension it stabilises: in a
  // passive region (ta_scale = 0) there is no velocity feedback to cure.
  md->set_active_stabilization(Ka_ip * scale, lamprev_ip);
}

double UpdatedLagrangian::al_augment(double tol)
{
  int ne = msh.get_n_elements();
  double he;
  double barJ;
  double alnorm;

  IncompressibleMaterial *imat = (IncompressibleMaterial *)material;

  alnorm = 0.0;
  for (int ie = 0; ie < ne; ie++)
  {
    barJ = eJ(ie);
    he = imat->h(barJ);

    // Calculate |h(Jbar)| to check tol
    // alnorm += eL(ie) * eL(ie);
    alnorm += he * he;

    // Update Lambda if the elements violates |detF-1.0| >= tol
    // See Brinkhues 2013
    if (fabs(barJ - 1.0) > tol)
    {
      eL(ie) += eps(ie) * (barJ - 1.0);
    }

    // Old
    // eL(ie) += eps(ie) * he; // or eps(ie) * (barJ - 1.0);
  }

  alnorm = sqrt(alnorm);
  return alnorm;
}

void UpdatedLagrangian::al_update(int increment)
{
  if (material->is_incompressible())
  {
    int ne = msh.get_n_elements();

    if (increment == 1)
    {
      // Store Lambda^1
      for (int ie = 0; ie < ne; ie++)
        eL0(ie) = eL(ie);
    }
    else
    {
      // Update the value of the penalty parameter
      for (int ie = 0; ie < ne; ie++)
      {
        // adaptative kappa
        // eps(ie) = fabs( eps0(ie) * ( eL(ie) / eL0(ie) ) );
      }
    }
  }
}

inline void UpdatedLagrangian::calc_B_matrix(const arma::mat &gradn,
                                             arma::mat &B) const
{
  B.zeros();

  int Nr = gradn.n_rows;    // ndof
  int Nd = msh.get_n_dim(); // ndim
  int Nb = Nr / Nd;         // nubf

  if (Nd == 2)
  {
    // e,x
    for (int i = 0; i < Nb; i++)
      B(0, i) = gradn(i, 0);
    // e,y
    for (int i = Nb; i < 2 * Nb; i++)
      B(1, i) = gradn(i, 1);
    // ex,y
    for (int i = 0; i < Nb; i++)
      B(2, i) = gradn(i, 1);
    for (int i = Nb; i < 2 * Nb; i++)
      B(2, i) = gradn(i, 0);
  }
  else if (Nd == 3)
  {
    // e,x
    for (int i = 0; i < Nb; i++)
      B(0, i) = gradn(i, 0);
    // e,y
    for (int i = Nb; i < 2 * Nb; i++)
      B(1, i) = gradn(i, 1);
    // e,z
    for (int i = 2 * Nb; i < 3 * Nb; i++)
      B(2, i) = gradn(i, 2);

    // ex,y
    for (int i = 0; i < Nb; i++)
      B(3, i) = gradn(i, 1);
    for (int i = Nb; i < 2 * Nb; i++)
      B(3, i) = gradn(i, 0);
    // ey,z
    for (int i = Nb; i < 2 * Nb; i++)
      B(4, i) = gradn(i, 2);
    for (int i = 2 * Nb; i < 3 * Nb; i++)
      B(4, i) = gradn(i, 1);
    // ex,z
    for (int i = 0; i < Nb; i++)
      B(5, i) = gradn(i, 2);
    for (int i = 2 * Nb; i < 3 * Nb; i++)
      B(5, i) = gradn(i, 0);
  }
}

void UpdatedLagrangian::calc_H_matrix(const arma::mat &gradn,
                                      arma::mat &H) const
{
  H.zeros();

  int ndofs = gradn.n_rows;    // number of dofs
  int ndime = msh.get_n_dim(); // number of dimensions
  int nnode = ndofs / ndime;   // number of nodes

  if (ndime == 1) // line
  {
    // to implement
  }
  else if ((ndime == 2 && nnode == 3) || // tri or
           (ndime == 2 && nnode == 4))   // quad
  {
    for (int i = 0; i < nnode; i++)
    {
      H(0, i) = gradn(i % nnode, 0);
      H(1, i) = gradn(i % nnode, 1);
    }

    for (int i = nnode; i < 2 * nnode; i++)
    {
      H(2, i) = gradn(i % nnode, 0);
      H(3, i) = gradn(i % nnode, 1);
    }
  }
  else if (ndime == 3)
  {
    for (int i = 0; i < nnode; i++)
    {
      H(0, i) = gradn(i % nnode, 0);
      H(1, i) = gradn(i % nnode, 1);
      H(2, i) = gradn(i % nnode, 2);
    }
    for (int i = nnode; i < 2 * nnode; i++)
    {
      H(3, i) = gradn(i % nnode, 0);
      H(4, i) = gradn(i % nnode, 1);
      H(5, i) = gradn(i % nnode, 2);
    }
    for (int i = 2 * nnode; i < 3 * nnode; i++)
    {
      H(6, i) = gradn(i % nnode, 0);
      H(7, i) = gradn(i % nnode, 1);
      H(8, i) = gradn(i % nnode, 2);
    }
  }
}

void UpdatedLagrangian::elem_resid(const int iel, const MxFE *fe,
                                   const Quadrature *qd, arma::vec &Re)
{
  int ndim = fe->get_ndim();
  int ndof = fe->get_ndofs_u();
  int nubf = ndof / ndim;
  int nint = qd->get_num_ipoints();
  double detJxW, detF, press;

  arma::vec shape;
  arma::mat dshape, gradn(ndof, ndim), jacinv(ndim, ndim);
  arma::mat sigma_voigt(nvoig, 1), B(nvoig, ndof);
  arma::mat33 btens, *F, S, Sa, sigma;
  arma::vec3 qpt;

  std::vector<arma::vec3> elem_xe(nubf);
  std::vector<arma::vec3> elem_x0(nubf);
  std::vector<int> pnums(nubf);

  get_element_x(iel, elem_xe);
  get_element_x0(iel, elem_x0);

  Mapping em = fe->get_mapping(iel, elem_xe);

  Re.zeros();
  press = 0;

  arma::vec Ta_e(nubf);
  msh.get_element_pt_nums(iel, pnums);
  const arma::vec &Ta = material->get_Ta(); 

  // Active tension multiplier of this element's region: 1.0 for contractile
  // myocardium, 0.0 for purely passive regions (valve plugs, scar). Constant
  // over the element, so it is looked up once instead of per quadrature point.
  const double ta_scale_el = material->active_scale(msh.get_element_index(iel));

  // Stabilisation fields (see apply_active_stabilization). Left empty if the caller did
  // not provide them, which keeps the plain segregated behaviour.
  const bool stab_on = material->has_active_stabilization();
  arma::vec Ka_e, lamprev_e;
  if (stab_on)
  {
    const arma::vec &Ka  = material->get_Ka();
    const arma::vec &Lam = material->get_lambda_prev();
    Ka_e.set_size(nubf);
    lamprev_e.set_size(nubf);
    for(int i=0;i<nubf;i++)
    {
      Ka_e(i)      = Ka(pnums[i]);
      lamprev_e(i) = Lam(pnums[i]);
    }
  }

  for(int i=0;i<nubf;i++)
    Ta_e(i) = Ta(pnums[i]);

  // Mean dilatation method (only the pressure; the residual has no tangent)
  if (material->is_incompressible())
    mean_dilatation(iel, fe, qd, press, nullptr);

  // Loop over integration points
  for (int q = 0; q < qd->get_num_ipoints(); q++)
  {
    qpt = qd->get_point(q);
    fe->calc_shape_u(qpt, shape);
    fe->calc_deriv_shape_u(qpt, dshape);
    em.calc_jacobian(dshape, nubf);
    detJxW = qd->get_weight(q) * em.get_det_jacobian();
    jacinv = em.get_inv_jacobian();
    gradn = (dshape * jacinv);

    F = vecF[iel * nint + q];

    lcg_tensor(gradn, elem_x0, &detF, F, btens);
    calc_B_matrix(gradn, B);

    


    // Compute stress and elasticity tensor
    MaterialData *md = new MaterialData(msh.get_element(iel), *F);

    double Ta_ip = 0.0;
    for (int j = 0; j < nubf; ++j)
      Ta_ip += shape(j) * Ta_e(j);

    md->set_active_stress(Ta_ip * lc.load() * ta_scale_el);

    // The stabilisation term is evaluated inside the strain energy, from the
    // deformation of the CURRENT iterate, so that both the stress and the
    // tangent see it. Here we only hand over its coefficients.
    apply_active_stabilization(md, Ka_e, lamprev_e, shape,
                               lc.load() * ta_scale_el, nubf);

    if (material->is_incompressible())
    {
      IncompressibleMaterial *im;
      im = static_cast<IncompressibleMaterial *>(material);
      
      im->calc_fd_stress(iel, md, S);
      im->push_forward(*F, S, sigma);

      im->add_pressure(press, sigma);
    }
    else
    {
      material->cauchy_stress(md, sigma);
    }

    // convert sigma stress tensor to format for matricial manipulation
    voigtvec(ndim, sigma, sigma_voigt);

    // internal nodal forces
    Re += (B.t() * sigma_voigt) * detJxW;

    // store stresses
    stressdb.tube(iel, q) = arma::vectorise(sigma, 1);
    straindb.tube(iel, q) = arma::vectorise(md->lagrangian_strain(), 1);

    delete md;
  }
}

void UpdatedLagrangian::elem_stiff(const int iel, const MxFE *fe,
                                   const Quadrature *qd, arma::mat &Ke)
{
  int ndim = fe->get_ndim();
  int ndof = fe->get_ndofs_u();
  int nubf = ndof / ndim;
  int nint = qd->get_num_ipoints();
  double detJxW, detF, press;

  arma::vec shape;
  arma::mat dshape;
  arma::mat gradn(ndof, ndim);
  arma::mat jacinv(ndim, ndim);
  arma::mat sigma_voigt(nvoig, 1);
  arma::mat sigma2(ndim * ndim, ndim * ndim);
  arma::mat B(nvoig, ndof), D(nvoig, nvoig), H(ndim * ndim, ndof);
  arma::mat33 btens, *F, S, Sa, sigma;
  arma::vec3 qpt;

  Tensor4 elastensorM, elastensorA, elastensor, elastensorM_global;

  elastensorA.zero();
  elastensorM.zero();

  std::vector<arma::vec3> elem_xe(nubf);
  std::vector<arma::vec3> elem_x0(nubf);
  std::vector<int> pnums(nubf);

  get_element_x(iel, elem_xe);
  get_element_x0(iel, elem_x0);

  Mapping em = fe->get_mapping(iel, elem_xe);

  Ke.zeros();
  press = 0;

  arma::vec Ta_e(nubf);
  msh.get_element_pt_nums(iel, pnums);
  const arma::vec &Ta = material->get_Ta(); 

  // Active tension multiplier of this element's region: 1.0 for contractile
  // myocardium, 0.0 for purely passive regions (valve plugs, scar). Constant
  // over the element, so it is looked up once instead of per quadrature point.
  const double ta_scale_el = material->active_scale(msh.get_element_index(iel));

  // Stabilisation fields (see apply_active_stabilization). Left empty if the caller did
  // not provide them, which keeps the plain segregated behaviour.
  const bool stab_on = material->has_active_stabilization();
  arma::vec Ka_e, lamprev_e;
  if (stab_on)
  {
    const arma::vec &Ka  = material->get_Ka();
    const arma::vec &Lam = material->get_lambda_prev();
    Ka_e.set_size(nubf);
    lamprev_e.set_size(nubf);
    for(int i=0;i<nubf;i++)
    {
      Ka_e(i)      = Ka(pnums[i]);
      lamprev_e(i) = Lam(pnums[i]);
    }
  }

  for(int i=0;i<nubf;i++){
    Ta_e(i) = Ta(pnums[i]);
  }
  // mean dilatation method
  if (material->is_incompressible())
  {
    mean_dilatation(iel, fe, qd, press, &Ke);
  }

  // loop over integration points
  for (int q = 0; q < qd->get_num_ipoints(); q++)
  {
    qpt = qd->get_point(q);
    fe->calc_shape_u(qpt, shape);
    fe->calc_deriv_shape_u(qpt, dshape);
    em.calc_jacobian(dshape, nubf);
    detJxW = qd->get_weight(q) * em.get_det_jacobian();

    double jacdet = em.get_det_jacobian();
    if (!(jacdet > 0))
    {
      cerr << "Negative Jacobian determinant at element = " << iel << endl;
      exit(1);
    }

    jacinv = em.get_inv_jacobian();
    gradn = (dshape * jacinv);

    F = vecF[iel * nint + q];

    lcg_tensor(gradn, elem_x0, &detF, F, btens);
    calc_B_matrix(gradn, B);
    calc_H_matrix(gradn, H);
   

    // Compute stress and elasticity tensor
    MaterialData *md = new MaterialData(msh.get_element(iel), *F);

    double Ta_ip = 0.0;
    for (int j = 0; j < nubf; ++j)
      Ta_ip += shape(j) * Ta_e(j);

    md->set_active_stress(Ta_ip * lc.load() * ta_scale_el);

    // The stabilisation term is evaluated inside the strain energy, from the
    // deformation of the CURRENT iterate, so that both the stress and the
    // tangent see it. Here we only hand over its coefficients.
    apply_active_stabilization(md, Ka_e, lamprev_e, shape,
                               lc.load() * ta_scale_el, nubf);
    
    if (material->is_incompressible())
    {
      IncompressibleMaterial *im;
      im = static_cast<IncompressibleMaterial *>(material);

      im->calc_fd_stress(iel, md, S);
      im->push_forward(*F, S, sigma);

      im->add_pressure(press, sigma);
      im->calc_fd_elastensor(md, elastensorM);
      im->push_forward(*F, elastensorM, elastensor);

      // analytical
      im->sp_volumetric_elastensor(press, elastensor);

      // converts to Voigt notation
      elastensor.get_matrix(D);
    }
    else
    {      
      material->cauchy_stress(md, sigma);
      material->sp_elastensor(md, D);
    }

    // create and convert sigma stress tensor to matrix
    sigma2 = arma::kron(arma::eye(ndim, ndim), sigma.submat(0, 0, ndim - 1, ndim - 1));
    voigtvec(ndim, sigma, sigma_voigt);

    // material stiffness matrix - constitutive contribution (elmat_const)
    Ke += (B.t() * D * B) * detJxW;
    // geometrical stiffness matrix - stress contribution (elmat_sigma)
    Ke += (H.t() * sigma2 * H) * detJxW;

    delete md;
  }
}

void UpdatedLagrangian::lcg_tensor(const arma::mat &gradn,
                                   const std::vector<arma::vec3> &x0,
                                   double *J, arma::mat33 *pF,
                                   arma::mat &btens)
{
  int ndim = gradn.n_cols;
  int nnod = gradn.n_rows;
  int nubf = nnod / ndim;
  arma::mat33 &F = *pF;
  arma::mat33 finvr;

  finvr.zeros();

  if (ndim == 2)
    finvr(2, 2) = 1.0;

  // Compute F^{-1}
  for (int id = 0; id < ndim; id++)
    for (int jd = 0; jd < ndim; jd++)
    {
      finvr(id, jd) = 0.0;
      for (int k = 0; k < nubf; k++)
        finvr(id, jd) += x0[k][id] * gradn(k, jd);
    }

  // Compute determinant
  *J = arma::det(finvr);

  if (*J == 0.0)
    *J = 1.0;
  *J = 1.0 / (*J);

  F = arma::inv(finvr);

  // compute b = F F^T
  btens = F * F.t();
}

void UpdatedLagrangian::mean_dilatation(const int iel, const MxFE *fe,
                                        const Quadrature *qd, double &press,
                                        arma::mat *Ke)
{
  int nint = qd->get_num_ipoints();
  int ndim = fe->get_ndim();
  int ndof = fe->get_ndofs_u();
  int nubf = ndof / ndim;
  double detJxW;
  arma::vec shape;
  arma::mat dshape;
  arma::mat gradn(ndof, ndim), jacinv(ndim, ndim), elacd(nubf, 4);
  arma::vec3 qpt;

  std::vector<arma::vec3> elem_xe(nubf);
  get_element_x(iel, elem_xe);

  Mapping em = fe->get_mapping(iel, elem_xe);

  elacd.zeros();

  if (material->is_incompressible())
  {
    IncompressibleMaterial *im = (IncompressibleMaterial *)material;

    double evol, Jbar, xkapp, kappa;
    evol = 0.0;

    // loops over Gauss points and finds the current volume
    // and average cartesian derivatives
    for (int q = 0; q < nint; q++)
    {
      qpt = qd->get_point(q);
      fe->calc_shape_u(qpt, shape);
      fe->calc_deriv_shape_u(qpt, dshape);
      em.calc_jacobian(dshape, nubf);
      detJxW = qd->get_weight(q) * em.get_det_jacobian();
      jacinv = em.get_inv_jacobian();
      gradn = (dshape * jacinv);

      // compute average cartesian derivatives
      for (int i = 0; i < nubf; i++)
        for (int j = 0; j < ndim; j++)
          elacd(i, j) = elacd(i, j) + gradn(i, j) * detJxW;

      // compute element volume
      evol = evol + detJxW;
    }

    Jbar = evol / vol0(iel);

    if (!use_alg) // do NOT use AL
    {
      kappa = im->get_kappa();
      press = kappa * im->dUdJ(Jbar);
      xkapp = kappa * im->d2UdJJ(Jbar) * Jbar;
    }
    else // use augmented lagrangian
    {
      kappa = eps(iel);
      press = kappa * im->dUdJ(Jbar);
      xkapp = kappa * im->d2UdJJ(Jbar) * Jbar;
      press += eL(iel) * im->dhdp(Jbar);
      xkapp += eL(iel) * im->d2hdpp(Jbar);
    }

    ep(iel) = press;
    eJ(iel) = Jbar;

    // dilatational tangent stiffness component
    if (Ke)
    for (int i = 0; i < nubf; i++)
      for (int id = 0; id < ndim; id++)
        for (int j = 0; j < nubf; j++)
          for (int jd = 0; jd < ndim; jd++)
          {
            int ii, jj;
            double sum;
            ii = id * nubf + i;
            jj = jd * nubf + j;
            sum = xkapp * elacd(i, id) * elacd(j, jd) / evol;
            (*Ke)(ii, jj) += sum;
          }
  }
}

void UpdatedLagrangian::pre_solve()
{

  cout << "Solving nonlinear problem (UL) using NonlinearSolver" << endl;
  cout << "Initial inner volume: " << calc_volume(true) << endl;
  static bool start = true;

  if (start)
  {
    start = false;
    
    int nelem = msh.get_n_elements();
    cout << "Number of Elements " << nelem << endl;

    arma::vec dta = (material->get_Ta() / lc.get_nincs());
    material->set_dTa(dta);  //TODO; probably this is unecessary
  }
  cout << "End of UL pre solve" << endl;
}

void UpdatedLagrangian::solve()
{
  static NonlinearSolver *nls = NULL;
  static int cont = 1;

  int nits;
  int num_nz_prescribed = get_num_nz_prescribed();
  int n_nodes = msh.get_n_points();
  int n_dim = msh.get_n_dim();

  // create nonlinear solver
  if (nls == NULL)
  {
    nls = new NewtonLineSearch(this);
    nls->init();
  }
  body_forces();
  assemble_traction();
#ifdef CARDIAX_KOKKOS
  kk_static_dirty = true;   // fibras/regioes/vol0 reenviados ao kernel uma vez por solve
#endif

  // use augmented lagrangian
  use_alg = false;

  // per-increment PV history: only meaningful for a monotonic load ramp
  bool first_call = !pv_history_is_open();
  if (pv_record_increments)
  {
    open_pv_history(this->basename);
    if (first_call)
      record_pv_history(0);
  }

  if (output_step)
    output_vtk(cont, 0);

  // load increment loop
  while (lc.has_load())
  {
    lc.update();

    u = 0.0;
    udisp.zeros();
    react = 0.0;
    
    // augmented Lagrangian
    int al_iter = 0;

    double al_tol = 0.01;
    double al_norm = 0;
    double al_norm0 = 0;
    double al_reln;

    al_norm0 = arma::norm(eL, 2);

    do
    {
      al_iter++;
      evaluate_forces(((Newton *)nls)->residual());
      
      if (num_nz_prescribed > 0)
      {
        cout << "Prescribing non-zero displacements" << endl;
        prescribe_displacements();
        react = 0.0;
      }

      // call the nonlinear solver
      nits = nls->solve();

      // traz do kernel Kokkos F, ep, eJ, tensao e deformacao (sem Kokkos: nada)
      kernel_sync_host();

      // output deformation from this load increment
      if (output_step)
        output_vtk(cont, lc.increment());

      first_step = true;
      log << nits << " ";

      // augmented Lagrangian
      al_norm0 = al_norm;
      al_norm = al_augment(al_tol);
      al_reln = fabs((al_norm - al_norm0) / (al_norm));

      if (!use_alg)
        al_reln = 0;
      else
        cout << "   ALG step " << al_iter << " - lagnorm " << al_reln << endl;

    } while (al_reln > al_tol);

    // update penalty parameter
    al_update(lc.increment());

    // record pressure and volume of both cavities for this increment
    if (pv_record_increments)
      record_pv_history(lc.increment());
    if(save_state){
      std::vector<double> flat_x(num_dofs, 0.0);
      
      for(int i = 0; i < n_nodes; i++) {
          for(int d = 0; d < n_dim; d++) {
              flat_x[(i * n_dim) + d] = x[i][d];
          }
      }

      writer.write_mech_checkpoint(
          0.0,      
          0.0,                 
          lc.increment(),      
          lc.load(), 
          flat_x.data(),       
          fext0.memptr(),      
          num_dofs             
      );
    }
      
  }

  // NOTE: the PV history file is intentionally left open here. solve() may
  // be called once per cardiac-cycle step by an outer driver, and closing
  // it now would truncate the history on the next call. It is closed in
  // run() (standalone path) or by the driver via close_pv_history().

  // prepare to leave
  cont += 1;     // counter for output
  fext0 += fext; // save nodal loads
  log << calc_volume() << endl;
  

  // TO-DO: these should be moved to the application (cardiac/pvloop)
  // cout << "End inner volume: " << calc_volume() << endl;
  // cout << "End LV cavity volume: " << volume_LV() << endl;
  // cout << "End RV cavity volume: " << volume_RV() << endl;
  
  //nls->timer.summary();

  // cout << " Done" << endl;
}

// ---------------------------------------------------------------------------
// Montagem em Kokkos (src/pdes/kokkos/mech_kokkos.hpp)
// ---------------------------------------------------------------------------

#ifdef CARDIAX_KOKKOS

bool UpdatedLagrangian::kernel_ready()
{
  if (kk_mode == 0) return false;
  if (kk_mode > 0) return true;

  kk_mode = CommandLineArgs::read("-mech_kokkos", 0,
      "montagem da mecanica (UL + Guccione) em Kokkos: 0 = laco OpenMP original, "
      "1 = GPU (espaco padrao do Kokkos), 2 = threads na CPU (espaco de host do Kokkos)",
      "mecanica");
  if (kk_mode == 0) return false;
  kk_check = CommandLineArgs::read("-mech_kokkos_check", 0,
      "1 = compara cada Ke/Re do kernel Kokkos com o caminho Armadillo (lento)",
      "mecanica") != 0;

  const int nelem = msh.get_n_elements();
  const int npts  = msh.get_n_points();
  const int nen   = msh.get_nen();

  const char * why = nullptr;
  Guccione * gm = dynamic_cast<Guccione *>(material);
  if (gm == nullptr)                       why = "o material nao e Guccione";
  else if (msh.get_n_dim() != 3)           why = "so 3D";
  else if (nen != 4 && nen != 8 && nen != 10 && nen != 27)
                                           why = "elemento nao suportado (nos por elemento)";
  else if ((int) material->get_Ta().n_elem != npts)
                                           why = "Ta nao e nodal";
  if (why != nullptr)
  {
    cout << " -mech_kokkos " << kk_mode << ": " << why << "; usando o laco OpenMP." << endl;
    kk_mode = 0;
    return false;
  }

  mechk::Space sp = (kk_mode == 1) ? mechk::Space::Device : mechk::Space::Host;
  if (!mechk::ElasticityKernel::available(sp))
  {
    cout << " -mech_kokkos 1: Kokkos sem GPU; usando o espaco de host." << endl;
    sp = mechk::Space::Host;
  }

  // elemento de referencia nos pontos de integracao
  MxFE * fe = fespace.createFE();
  Quadrature * qd = Quadrature::create(0, fe->get_type());
  const int nint = qd->get_num_ipoints();
  std::vector<double> N((size_t) nint * nen), dN((size_t) nint * nen * 3), w(nint);
  arma::vec shape;
  arma::mat dshape;
  for (int q = 0; q < nint; q++)
  {
    const arma::vec3 qpt = qd->get_point(q);
    fe->calc_shape_u(qpt, shape);
    fe->calc_deriv_shape_u(qpt, dshape);
    w[q] = qd->get_weight(q);
    for (int a = 0; a < nen; a++)
    {
      N[q * nen + a] = shape(a);
      for (int j = 0; j < 3; j++) dN[(q * nen + a) * 3 + j] = dshape(a, j);
    }
  }
  delete qd;
  delete fe;

  if (vecF.size() != (size_t) nelem * nint || ep.n_elem != (arma::uword) nelem)
  {
    cout << " -mech_kokkos " << kk_mode << ": vecF/ep com tamanho inesperado; usando o laco OpenMP." << endl;
    kk_mode = 0;
    return false;
  }

  std::vector<int> conn((size_t) nelem * nen), pn;
  for (int e = 0; e < nelem; e++)
  {
    msh.get_element_pt_nums(e, pn);
    for (int a = 0; a < nen; a++) conn[(size_t) e * nen + a] = pn[a];
  }
  std::vector<double> xref((size_t) npts * 3);
  for (int p = 0; p < npts; p++)
    for (int i = 0; i < 3; i++) xref[(size_t) p * 3 + i] = x0[p](i);

  mechk::Setup su;
  su.nelem = nelem; su.nen = nen; su.nint = nint; su.npts = npts;
  su.conn = conn.data(); su.N = N.data(); su.dN = dN.data(); su.w = w.data();
  su.x0 = xref.data();
  kk.reset(new mechk::ElasticityKernel(sp, su));
  kk_mode = (sp == mechk::Space::Device) ? 1 : 2;

  cout << " Montagem Kokkos (-mech_kokkos " << kk_mode << "): espaco "
       << mechk::ElasticityKernel::space_name(sp) << ", " << nelem << " elementos, "
       << nen << " nos, " << nint << " pontos de integracao" << endl;
  return true;
}

void UpdatedLagrangian::kernel_state(mechk::State & st)
{
  const int npts  = msh.get_n_points();
  const int nelem = msh.get_n_elements();
  Guccione * gm = static_cast<Guccione *>(material);

  kk_x.resize((size_t) npts * 3);
  for (int p = 0; p < npts; p++)
    for (int i = 0; i < 3; i++) kk_x[(size_t) p * 3 + i] = x[p](i);

  // fibras, constantes, fator ativo e volume inicial de cada elemento: ficam
  // no espaco do kernel e so sao reenviados uma vez por solve() (kk_static_dirty)
  if (kk_static_dirty)
  {
    kk_fib.resize((size_t) nelem * 9);
    kk_prm.resize((size_t) nelem * 4);
    kk_tsc.resize(nelem);
    for (int e = 0; e < nelem; e++)
    {
      const Element & el = msh.get_element(e);
      const arma::vec3 & f = el.get_fiber();
      const arma::vec3 & s = el.get_trans();
      const arma::vec3 & n = el.get_normal();
      double * fb = &kk_fib[(size_t) e * 9];
      for (int i = 0; i < 3; i++) { fb[i] = f(i); fb[3 + i] = s(i); fb[6 + i] = n(i); }
      gm->region_params(el.get_index(), &kk_prm[(size_t) e * 4]);
      kk_tsc[e] = material->active_scale(msh.get_element_index(e));
    }
    st.fib      = kk_fib.data();
    st.matprm   = kk_prm.data();
    st.ta_scale = kk_tsc.data();
    st.vol0     = vol0.memptr();
    kk_static_dirty = false;
  }

  st.x        = kk_x.data();
  st.Ta       = material->get_Ta().memptr();
  if (material->has_active_stabilization())
  {
    st.Ka      = material->get_Ka().memptr();
    st.lamprev = material->get_lambda_prev().memptr();
  }
  st.use_alg = use_alg;
  if (use_alg)
  {
    st.eps = eps.memptr();
    st.eL  = eL.memptr();
  }
  st.kappa    = gm->get_kappa();
  st.energy_K = gm->energy_K();
  st.load     = lc.load();
}

void UpdatedLagrangian::kernel_compare(const double * kv, bool stiff)
{
  const int nelem = msh.get_n_elements();
  const int ndof  = msh.get_n_dim() * msh.get_nen();
  const size_t blk = stiff ? (size_t) ndof * ndof : (size_t) ndof;
  double dmax = 0.0, vmax = 0.0, rel_el = 0.0;
  int e_worst = -1;

  #pragma omp parallel
  {
    MxFE * fe = fespace.createFE();
    Quadrature * qd = Quadrature::create(0, fe->get_type());
    arma::mat Ke(ndof, ndof);
    arma::vec Re(ndof);
    double l_dmax = 0.0, l_vmax = 0.0, l_rel = 0.0;
    int l_worst = -1;

    #pragma omp for schedule(dynamic)
    for (int e = 0; e < nelem; e++)
    {
      const double * k = kv + (size_t) e * blk;
      double de = 0.0, ve = 0.0;
      if (stiff)
      {
        elem_stiff(e, fe, qd, Ke);
        for (int a = 0; a < ndof; a++)
          for (int b = 0; b < ndof; b++)
          {
            de = std::max(de, std::fabs(Ke(a, b) - k[a * ndof + b]));
            ve = std::max(ve, std::fabs(Ke(a, b)));
          }
      }
      else
      {
        elem_resid(e, fe, qd, Re);
        for (int a = 0; a < ndof; a++)
        {
          de = std::max(de, std::fabs(Re(a) - k[a]));
          ve = std::max(ve, std::fabs(Re(a)));
        }
      }
      l_dmax = std::max(l_dmax, de);
      l_vmax = std::max(l_vmax, ve);
      if (ve > 0 && de / ve > l_rel) { l_rel = de / ve; l_worst = e; }
    }

    #pragma omp critical
    {
      dmax = std::max(dmax, l_dmax);
      vmax = std::max(vmax, l_vmax);
      if (l_rel > rel_el) { rel_el = l_rel; e_worst = l_worst; }
    }
    delete qd;
    delete fe;
  }

  cout << scientific << setprecision(3)
       << " [mech_kokkos_check] " << (stiff ? "Ke" : "Re")
       << ": max|kokkos - arma| = " << dmax << ", max|arma| = " << vmax
       << ", relativa global = " << (vmax > 0 ? dmax / vmax : 0.0)
       << ", pior elemento " << e_worst << " (relativa " << rel_el << ")" << endl;
}

void UpdatedLagrangian::kernel_copy_F()
{
  for (size_t k = 0; k < vecF.size(); k++)
  {
    double * m = vecF[k]->memptr();      // arma: ordem de coluna
    const double * f = &kk_F[k * 9];     // kernel: ordem de linha
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) m[i + 3 * j] = f[i * 3 + j];
  }
}

void UpdatedLagrangian::kernel_sync_host()
{
  if (!kk || !kk_out_dirty) return;
  timer.enter("Kokkos: sincroniza host");
  const int nelem = msh.get_n_elements();
  const int nint  = (int) (vecF.size() / nelem);
  const size_t nq = (size_t) nelem * nint * 9;
  kk_F.resize(nq);
  kk_stress.resize(nq);
  kk_strain.resize(nq);
  mechk::Output out;
  out.F = kk_F.data(); out.ep = ep.memptr(); out.eJ = eJ.memptr();
  out.stress = kk_stress.data(); out.strain = kk_strain.data();
  kk->get_outputs(out);
  kernel_copy_F();
  #pragma omp parallel for
  for (int e = 0; e < nelem; e++)
    for (int q = 0; q < nint; q++)
      for (int c = 0; c < 9; c++)
      {
        const size_t k = ((size_t) e * nint + q) * 9 + c;
        stressdb(e, q, c) = kk_stress[k];
        straindb(e, q, c) = kk_strain[k];
      }
  kk_out_dirty = false;
  timer.leave();
}

bool UpdatedLagrangian::kernel_residual(std::vector<double> & Re_buf)
{
  if (!kernel_ready()) return false;

  timer.enter("Residual: estado Kokkos");
  mechk::State st;
  kernel_state(st);
  kk->set_state(st);
  timer.leave();

  timer.enter("Residual: kernel Kokkos");
  kk->run_residual();
  timer.leave();

  timer.enter("Residual: retorno Kokkos");
  // so o Re volta; F, ep, eJ, tensao e deformacao ficam no espaco do kernel
  // ate kernel_sync_host() (fim do Newton)
  kk->get_residual(Re_buf.data(), mechk::Output());
  kk_out_dirty = true;
  if (kk_check) kernel_compare(Re_buf.data(), false);
  timer.leave();
  return true;
}

bool UpdatedLagrangian::kernel_stiffness(petsc::Matrix & K, std::vector<double> & coo_v,
                                         size_t nnz_elem)
{
  if (!kernel_ready()) return false;

  timer.enter("Stiffness: estado Kokkos");
  mechk::State st;
  kernel_state(st);
  kk->set_state(st);
  timer.leave();

  timer.enter("Stiffness: kernel Kokkos");
  const int nneg = kk->run_stiffness(coo_v.size(), coo_v.data() + nnz_elem);
  timer.leave();
  if (nneg > 0)
  {
    cerr << "Negative Jacobian determinant in " << nneg
         << " integration points (kernel Kokkos)" << endl;
    exit(1);
  }

  kk_out_dirty = true;   // F, ep, eJ ficam no espaco do kernel (kernel_sync_host)
  if (kk_check)
  {
    timer.enter("Stiffness: retorno Kokkos");
    std::vector<double> kv(coo_v.size());
    kk->copy_coo_values(kv.data());
    kernel_compare(kv.data(), true);
    timer.leave();
  }

  timer.enter("Stiffness: COO Kokkos");
  if (!kk->values_on_device())
    K.set_values_coo(kk->coo_values(), INSERT_VALUES);
  else
  {
    // aijkokkos aceita os valores direto da GPU; os outros tipos precisam do host
    PetscBool on_gpu = PETSC_FALSE;
    PetscObjectTypeCompareAny((PetscObject) K.mat(), &on_gpu, MATSEQAIJKOKKOS,
                              MATMPIAIJKOKKOS, MATAIJKOKKOS, "");
    if (on_gpu)
      K.set_values_coo(kk->coo_values(), INSERT_VALUES);
    else
    {
      kk->copy_coo_values(coo_v.data());
      K.set_values_coo(coo_v.data(), INSERT_VALUES);
    }
  }
  timer.leave();
  return true;
}

#else // sem Kokkos

void UpdatedLagrangian::kernel_sync_host() {}

bool UpdatedLagrangian::kernel_residual(std::vector<double> &)
{
  static bool warned = false;
  if (!warned)
  {
    warned = true;
    if (CommandLineArgs::read("-mech_kokkos", 0, "montagem da mecanica em Kokkos "
                              "(este build nao tem Kokkos)", "mecanica") != 0)
      cout << " -mech_kokkos: Cardiax compilado sem Kokkos; usando o laco OpenMP." << endl;
  }
  return false;
}

bool UpdatedLagrangian::kernel_stiffness(petsc::Matrix &, std::vector<double> &, size_t)
{
  return false;
}

#endif
