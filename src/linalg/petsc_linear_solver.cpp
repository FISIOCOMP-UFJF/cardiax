#include "petsc_linear_solver.hpp"
#include "util/command_line_args.h"
#include <chrono>
#include <sstream>

namespace petsc
{

#ifdef AMGX_SOLVER
// Definition of the instance counter declared in the header. Zero-initialised
// before any LinearSolver can be constructed, including file-scope statics.
int LinearSolver::_amgx_live = 0;
#endif

void callback(const char *msg, int length)
{
        const char *aux = msg;
}

/* Escolha do backend, feita em runtime (o PETSc e sempre compilado; o AMGX
   so quando encontrado pelo CMake):
     -linsolver petsc|amgx  escolha explicita;
     sem -linsolver         PETSc se houver opcoes -ksp_* / -pc_* no banco de
                            opcoes do PETSc (linha de comando, PETSC_OPTIONS,
                            .petscrc), senao AMGX quando disponivel.
   A decisao e tomada uma vez por processo e impressa na primeira chamada. */
bool LinearSolver::select_amgx()
{
  static int cached = -1;
  if (cached >= 0) return cached == 1;

#ifdef AMGX_SOLVER
  const bool have_amgx = true;
#else
  const bool have_amgx = false;
#endif

  const std::string choice = CommandLineArgs::read("-linsolver", std::string("auto"),
      "backend do solver linear: auto | petsc | amgx (auto: amgx se compilado, "
      "petsc se houver opcoes -ksp_*/-pc_*)", "solver linear");

  // Procura opcoes de KSP/PC sem prefixo no banco de opcoes do PETSc.
  bool petsc_opts = false;
  std::string petsc_opt_name;
  char * all = nullptr;
  if (PetscOptionsGetAll(NULL, &all) == 0 && all)
  {
    std::istringstream is(all);
    std::string tok;
    while (is >> tok)
      if (tok.rfind("-ksp_", 0) == 0 || tok.rfind("-pc_", 0) == 0)
      { petsc_opts = true; petsc_opt_name = tok; break; }
    PetscFree(all);
  }

  bool use_amgx;
  std::string why;
  if (choice == "petsc")
  { use_amgx = false; why = "-linsolver petsc"; }
  else if (choice == "amgx")
  {
    use_amgx = have_amgx;
    why = have_amgx ? "-linsolver amgx"
                    : "-linsolver amgx pedido, mas o cardiax foi compilado sem AMGX";
  }
  else
  {
    if (choice != "auto")
      std::cout << "[LinearSolver] WARNING: -linsolver '" << choice
                << "' desconhecido, usando auto." << std::endl;
    if (petsc_opts)
    { use_amgx = false; why = "opcao PETSc " + petsc_opt_name + " na linha de comando"; }
    else if (have_amgx)
    { use_amgx = true;  why = "padrao (AMGX disponivel)"; }
    else
    { use_amgx = false; why = "padrao (compilado sem AMGX)"; }
  }

  std::cout << "[LinearSolver] backend: " << (use_amgx ? "AMGX" : "PETSc KSP")
            << " (" << why << ")" << std::endl;

  cached = use_amgx ? 1 : 0;
  return use_amgx;
}

void LinearSolver::init()
{
  ierr = KSPCreate(PETSC_COMM_WORLD, &_ksp);
  CHKERRABORT(PETSC_COMM_WORLD, ierr);

  set_solver_type();

  ierr = KSPSetFromOptions (_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  _use_amgx = select_amgx();

#ifdef AMGX_SOLVER
  if (!_use_amgx) return;

  // AMGX_initialize() is global and must be paired with exactly one
  // AMGX_finalize(). _amgx_live counts the instances that currently hold AMGX
  // objects, so the library is brought up on the first one and taken down by
  // the destructor of the last -- not once per LinearSolver, which is what
  // used to happen.
  if (_amgx_live == 0) {
      AMGX_SAFE_CALL(AMGX_initialize());
      AMGX_SAFE_CALL(AMGX_register_print_callback(&callback));
  }

  const std::string amgxConfigPath = CommandLineArgs::read("-amgx", "./configs/CG_DILU.json");
  const std::string fallbackConfig = 
      "{\"config_version\": 2, \"solver\": {"
      "\"preconditioner\": {\"scope\": \"precond\", \"solver\": \"MULTICOLOR_DILU\"},"
      "\"store_res_history\": 1, \"solver\": \"CG\", \"print_solve_stats\": 0,"
      "\"obtain_timings\": 1, \"max_iters\": 2000, \"monitor_residual\": 1,"
      "\"scope\": \"main\", \"tolerance\": 1e-05, \"norm\": \"L2\"}}";

  std::ifstream fileCheck(amgxConfigPath);
  if (fileCheck.good()) {
      fileCheck.close();
      std::cout << "[AMGX] Using config file: " << amgxConfigPath << std::endl;
      AMGX_SAFE_CALL(AMGX_config_create_from_file(&_amgx_config, amgxConfigPath.c_str()));
  } else {
      std::cout << "[AMGX] WARNING: file '" << amgxConfigPath << "' not found." << std::endl;
      std::cout << "[AMGX] Using fallback configuration (CG + MULTICOLOR_DILU)." << std::endl;
      AMGX_SAFE_CALL(AMGX_config_create(&_amgx_config, fallbackConfig.c_str()));
  }

  AMGX_SAFE_CALL(AMGX_resources_create_simple(&_amgx_rsrc, _amgx_config));

  AMGX_SAFE_CALL(AMGX_matrix_create(&_amgx_A, _amgx_rsrc, AMGX_mode_dDDI));
  AMGX_SAFE_CALL(AMGX_vector_create(&_amgx_b, _amgx_rsrc, AMGX_mode_dDDI));
  AMGX_SAFE_CALL(AMGX_vector_create(&_amgx_x, _amgx_rsrc, AMGX_mode_dDDI));
  AMGX_SAFE_CALL(AMGX_solver_create(&_amgx_solver, _amgx_rsrc, AMGX_mode_dDDI, _amgx_config));

  // Set last: the destructor keys off this flag, so it must only become true
  // once every handle above exists.
  _amgx_ready = true;
  _amgx_live++;

#endif
}


void LinearSolver::set_options_prefix(const char * prefix)
{
  ierr = KSPSetOptionsPrefix(_ksp, prefix);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
}

void LinearSolver::converged_reason()
{
  KSPConvergedReason kr;
  ierr = KSPGetConvergedReason(_ksp, &kr);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  cout << endl;
  cout << "PETSc KSP Converged Reason = " << kr << endl;
  cout << endl;
}

void LinearSolver::set_solver_type()
{
//  ierr = KSPSetType(_ksp, KSPCG);
//  ierr = KSPSetType(_ksp, KSPGMRES);

  ierr = KSPGetPC(_ksp, &_pc);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

//  ierr = PCSetType(_pc, PCJACOBI);
//  CHKERRABORT(PETSC_COMM_WORLD,ierr);
}

void LinearSolver::set_solver_type(const char * type)
{
  string ksptype(type);
  set_solver_type(ksptype);
}

void LinearSolver::set_solver_type(std::string & type)
{
  if(type == "cg")
  {
    ierr = KSPSetType(_ksp, KSPCG);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "bicg")
  {
    ierr = KSPSetType(_ksp, KSPBICG);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "gmres")
  {
    ierr = KSPSetType(_ksp, KSPGMRES);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "bcgs")
  {
    ierr = KSPSetType(_ksp, KSPBCGS);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "tfqmr")
  {
    ierr = KSPSetType(_ksp, KSPTFQMR);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "richardson")
  {
    ierr = KSPSetType(_ksp, KSPRICHARDSON);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }

}
  
void LinearSolver::set_preconditioner(const char * type)
{
  string pctype(type);
  set_preconditioner(pctype);
}

void LinearSolver::set_preconditioner(std::string & type)
{
  ierr = KSPGetPC(_ksp, &_pc);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  if(type == "none")
  {
    ierr = PCSetType(_pc, PCNONE);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "jacobi")
  {
    ierr = PCSetType(_pc, PCJACOBI);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "bjacobi")
  {
    ierr = PCSetType(_pc, PCBJACOBI);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "sor")
  {
    ierr = PCSetType(_pc, PCSOR);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "eisenstat")
  {
    ierr = PCSetType(_pc, PCEISENSTAT);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "icc")
  {
    ierr = PCSetType(_pc, PCICC);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  } 
  else if(type == "ilu")
  {
    ierr = PCSetType(_pc, PCILU);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  } 
  else if(type == "asm")
  {
    ierr = PCSetType(_pc, PCASM);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }   
  else if(type == "lu")      // direct solver
  {
    ierr = PCSetType(_pc, PCLU);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if(type == "cholesky") // direct solver
  {
    ierr = PCSetType(_pc, PCCHOLESKY);
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
}

void LinearSolver::set_ordering(const char * otype)
{
  string type(otype);

  if (type == "rcm")
  
{    ierr = PCFactorSetMatOrderingType(_pc,"rcm");
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
  else if (type == "amd")
  {
    ierr = PCFactorSetMatOrderingType(_pc,"amd");
    CHKERRABORT(PETSC_COMM_WORLD,ierr);
  }
}


void LinearSolver::MatlabView(petsc::Matrix & A)
{
      /*
      PetscViewer vm;

      PetscViewerASCIIOpen(PETSC_COMM_WORLD, "Amat.m", &vm);

      PetscViewerSetFormat(vm, PETSC_VIEWER_ASCII_MATLAB);

      MatView(A.mat(),vm);
      PetscViewerDestroy(&vm);
      */
}

std::pair<PetscInt, PetscReal> LinearSolver::solveFieldSplit (petsc::Matrix & A,
                                                    petsc::Vector & x,
                                                    petsc::Vector & b,
                                                    const double tol)
{
  PetscInt its;
  PetscReal rnorm;
  KSPConvergedReason reason;
  int N = A.size();

  std::cout<<"Solve using Field Split\n";

  // Create Index Sets
  PetscInt T_indices[N/2];
  PetscInt P_indices[N/2];

  for (int i = 0; i < N/2; ++i)
  {
    P_indices[i] = i;
    T_indices[i] = i + N/2;
  }

  IS P_IS, T_IS;
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/2, P_indices, PETSC_COPY_VALUES, &P_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/2, T_indices, PETSC_COPY_VALUES, &T_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);

// Solve the system
  //ierr = KSPCreate(PETSC_COMM_WORLD, &_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetType(_ksp, KSPGMRES);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetOperators(_ksp, A.mat(), A.mat());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetFromOptions(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPGetPC(_ksp, &_pc);CHKERRABORT(PETSC_COMM_WORLD,ierr);

// Define the fieldsplit for the global matrix
  ierr = PCFieldSplitSetIS(_pc, "P", P_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "T", T_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetUp(_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetTolerances(_ksp, tol, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSolve(_ksp,b.vec(),x.vec());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetIterationNumber(_ksp,&its);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetResidualNorm(_ksp, &rnorm);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetConvergedReason(_ksp, &reason);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  if (reason < 0)
  {
    cout << "PETSC Converged Reason = " << reason << endl;
    print_error("petsc_linear_solver.cpp", "solve", "KSP not converged");
  }

  std::pair<PetscInt,PetscReal> ir(its,rnorm);
  return ir;
}

std::pair<PetscInt, PetscReal> LinearSolver::solve_3_FieldSplit (petsc::Matrix & A,
                                                              petsc::Vector & x,
                                                              petsc::Vector & b,
                                                              const double tol)
{
  PetscInt its;
  PetscReal rnorm;
  KSPConvergedReason reason;
  int N = A.size();

  //std::cout<<"Solve using 3 Field Split\n";

  // Create Index Sets
  PetscInt X_indices[N/3];
  PetscInt Y_indices[N/3];
  PetscInt Z_indices[N/3];

  for (int i = 0; i < N/3; ++i)
  {
    X_indices[i] = i;
    Y_indices[i] = i + N/3;
    Z_indices[i] = i + 2*N/3;
  }

  IS X_IS, Y_IS, Z_IS;
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, X_indices, PETSC_COPY_VALUES, &X_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, Y_indices, PETSC_COPY_VALUES, &Y_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, Z_indices, PETSC_COPY_VALUES, &Z_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

// Solve the system
  ierr = KSPCreate(PETSC_COMM_WORLD, &_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetType(_ksp, KSPGMRES);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetOperators(_ksp, A.mat(), A.mat());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetFromOptions(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPGetPC(_ksp, &_pc);CHKERRABORT(PETSC_COMM_WORLD,ierr);

// Define the fieldsplit for the global matrix
  ierr = PCFieldSplitSetIS(_pc, "X", X_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "Y", Y_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "Z", Z_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPSetUp(_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);

  //ierr = KSPSetTolerances(_ksp, tol, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
  //CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSolve(_ksp,b.vec(),x.vec());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetIterationNumber(_ksp,&its);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetResidualNorm(_ksp, &rnorm);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetConvergedReason(_ksp, &reason);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = ISDestroy(&X_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISDestroy(&Y_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISDestroy(&Z_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPDestroy(&_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  if (reason < 0)
  {
    cout << "PETSC Converged Reason = " << reason << endl;
    print_error("petsc_linear_solver.cpp", "solve", "KSP not converged");
  }

  std::pair<PetscInt,PetscReal> ir(its,rnorm);
  return ir;
}

#ifdef AMGX_SOLVER
std::pair<PetscInt, PetscReal> LinearSolver::solve_amgx(petsc::Matrix &A,
                                                       petsc::Vector &x,
                                                       petsc::Vector &b)
{
    int its = 0;
    double rnorm = 0.0;

    int n, nnz, *row_ptrs, *col_indices;
    double *values;
    nnz = A.get_nnz();
    n = A.size();

    row_ptrs = new int[n + 1];
    col_indices = new int[nnz];
    values = new double[nnz];

    A.get_CSR(&n, row_ptrs, col_indices, values);

    for(int i = 0; i < n + 1; i++) {
      row_ptrs[i] -= 1;
    }
    for(int i = 0; i < nnz; i++) {
      col_indices[i] -= 1;
    }

    AMGX_SAFE_CALL(AMGX_matrix_upload_all(_amgx_A, n, nnz, 1, 1, row_ptrs, col_indices, values, NULL));

    double *b_values = b.get_array();
    double *x_values = x.get_array();
    AMGX_SAFE_CALL(AMGX_vector_upload(_amgx_b, b.size(), 1, b_values));
    AMGX_SAFE_CALL(AMGX_vector_upload(_amgx_x, x.size(), 1, x_values));

    AMGX_SAFE_CALL(AMGX_solver_setup(_amgx_solver, _amgx_A));

    AMGX_SAFE_CALL(AMGX_solver_solve(_amgx_solver, _amgx_b, _amgx_x));

    double *data = new double[x.size()];
    AMGX_SAFE_CALL(AMGX_vector_download(_amgx_x, data));
    x.set_data(data);
    delete[] data;
    
    AMGX_SAFE_CALL(AMGX_solver_get_iterations_number(_amgx_solver, &its)); 
    AMGX_SAFE_CALL(AMGX_solver_get_iteration_residual(_amgx_solver, its, 0, &rnorm));

    delete[] row_ptrs;
    delete[] col_indices;
    delete[] values;

    // Return iteration count and residual norm
    return std::make_pair((PetscInt)its, (PetscReal)rnorm);
}

std::pair<PetscInt, PetscReal>
LinearSolver::solve_constant_matrix_amgx(petsc::Matrix &A,
                    petsc::Vector &x,
                    petsc::Vector &b)
{
    int its = 0;
    double rnorm = 0.0;

    /*
     * A matriz é enviada e o solver é configurado
     * somente na primeira chamada.
     */
    if (!_matrix_uploaded)
    {
        int n = A.size();
        int nnz = A.get_nnz();

        int *row_ptrs = new int[n + 1];
        int *col_indices = new int[nnz];
        double *values = new double[nnz];

        A.get_CSR(&n,row_ptrs,col_indices,values);

        // Conversão de índices de 1-based para 0-based
        for (int i = 0; i < n + 1; i++)
            row_ptrs[i] -= 1;

        for (int i = 0; i < nnz; i++)
            col_indices[i] -= 1;

        AMGX_SAFE_CALL(AMGX_matrix_upload_all(_amgx_A,n,nnz,1,1,row_ptrs,col_indices,values,NULL));

        AMGX_SAFE_CALL(AMGX_solver_setup(_amgx_solver,_amgx_A));

        _matrix_uploaded = true;

        delete[] row_ptrs;
        delete[] col_indices;
        delete[] values;
    }

    /*
     * Em todas as chamadas, atualiza somente os vetores.
     */
    double *b_values = b.get_array();
    double *x_values = x.get_array();

    AMGX_SAFE_CALL(AMGX_vector_upload(_amgx_b,b.size(),1,b_values));

    AMGX_SAFE_CALL(AMGX_vector_upload(_amgx_x,x.size(),1,x_values));

    AMGX_SAFE_CALL(AMGX_solver_solve(_amgx_solver,_amgx_b,_amgx_x));

    double *data = new double[x.size()];

    AMGX_SAFE_CALL(AMGX_vector_download(_amgx_x,data));

    x.set_data(data);

    delete[] data;

    AMGX_SAFE_CALL(AMGX_solver_get_iterations_number(_amgx_solver,&its));

    AMGX_SAFE_CALL(AMGX_solver_get_iteration_residual(_amgx_solver,its,0,&rnorm));

    return std::make_pair(
        static_cast<PetscInt>(its),
        static_cast<PetscReal>(rnorm)
    );
}
#endif

std::pair<PetscInt, PetscReal> LinearSolver::solve (petsc::Matrix & A,
                                                    petsc::Vector & x,
                                                    petsc::Vector & b,
                                                    const double tol)
{
#ifdef AMGX_SOLVER
  if (_use_amgx) return solve_amgx(A, x, b);
#endif
  return solve_petsc(A, x, b, tol);
}

std::pair<PetscInt, PetscReal> LinearSolver::solve_petsc (petsc::Matrix & A,
                                                          petsc::Vector & x,
                                                          petsc::Vector & b,
                                                          const double tol)
{
  PetscInt its;
  PetscReal rnorm;
  KSPConvergedReason reason;

  // old code
  //ierr = KSPSetOperators(_ksp, A.mat(), A.mat(), SAME_NONZERO_PATTERN);

  ierr = KSPSetOperators(_ksp, A.mat(), A.mat());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetTolerances(_ksp, tol, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // use NON-zero initial guess
//  ierr = KSPSetInitialGuessNonzero(_ksp, PETSC_TRUE);
//  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetFromOptions(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetUp(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSolve(_ksp,b.vec(),x.vec());
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetIterationNumber(_ksp,&its);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetResidualNorm(_ksp, &rnorm);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPGetConvergedReason(_ksp, &reason);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  if (reason < 0)
  {
    cout << "PETSC Converged Reason = " << reason << endl;
    print_error("petsc_linear_solver.cpp", "solve", "KSP not converged");    
  }
  
  std::pair<PetscInt,PetscReal> ir(its,rnorm);

  //save matrix in CSR format
  //A.store_CSR();
  //b.save_array("rhs.txt");
  //x.save_array("solution_petsc.txt");

  return ir;
}

std::pair<PetscInt, PetscReal>
LinearSolver::solve_constant_matrix(petsc::Matrix &A,
                    petsc::Vector &x,
                    petsc::Vector &b,
                    const double tol)
{
#ifdef AMGX_SOLVER
  if (_use_amgx) return solve_constant_matrix_amgx(A, x, b);
#endif
  return solve_petsc(A, x, b, tol);
}

   
void LinearSolver::use_umfpack()
{
  // command line arguments
  //     -ksp_type preonly -pc_type lu -pc_factor_mat_solver_package umfpack

  // -ksp_type preonly
  ierr = KSPSetType(_ksp, KSPPREONLY);
  CHKERRABORT(PETSC_COMM_WORLD, ierr);

  // -pc_type lu
  ierr = PCSetType(_pc, PCLU);
  CHKERRABORT(PETSC_COMM_WORLD, ierr);
 
  // -pc_factor_mat_solver_package umfpack
  ierr = PCFactorSetMatSolverPackage(_pc, "umfpack");
  CHKERRABORT(PETSC_COMM_WORLD, ierr);
}

void LinearSolver::use_mumps()
{
  // command line arguments
  //     -ksp_type preonly -pc_type lu -pc_factor_mat_solver_package mumps

  // -ksp_type preonly
  ierr = KSPSetType(_ksp, KSPPREONLY);
  CHKERRABORT(PETSC_COMM_WORLD, ierr);

  // -pc_type lu
  ierr = PCSetType(_pc, PCLU);
  CHKERRABORT(PETSC_COMM_WORLD, ierr);

  ierr = PCFactorSetMatSolverPackage(_pc, "mumps");
  CHKERRABORT(PETSC_COMM_WORLD, ierr);
}


void LinearSolver::use_fieldsplit(int N)
{
  /*
   This option should be used with the following command line arguments
    -pc_type fieldsplit
    -fieldsplit_X_pc_type hypre -fieldsplit_X_pc_hypre_type boomeramg \
                                -fieldsplit_X_ksp_type gmres\
                                -fieldsplit_X_ksp_rtol 0.001

    -fieldsplit_Y_pc_type hypre -fieldsplit_Y_pc_hypre_type boomeramg \
                                -fieldsplit_Y_ksp_type gmres \
                                -fieldsplit_Y_ksp_rtol 0.001

    -fieldsplit_Z_pc_type hypre -fieldsplit_Z_pc_hypre_type boomeramg \
                                -fieldsplit_Z_ksp_type gmres \
                                -fieldsplit_Z_ksp_rtol 0.001

    or at least some variation of it.
   */
  std::cout << "Solve using 3 Field Split" << std::endl;

  // create arrays with dofs numbers
  PetscInt xidxs[N/3], yidxs[N/3], zidxs[N/3];
  for (int i = 0; i < N/3; ++i)
  {
    xidxs[i] = i;         // x-displacement dofs
    yidxs[i] = i + N/3;   // y-displacement dofs
    zidxs[i] = i + 2*N/3; // z-displacement dofs
  }

  // create PETSc IndexSets (IS)
  IS X_IS, Y_IS, Z_IS;
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, xidxs, PETSC_COPY_VALUES, &X_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, yidxs, PETSC_COPY_VALUES, &Y_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/3, zidxs, PETSC_COPY_VALUES, &Z_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // Solve the system
  //ierr = KSPCreate(PETSC_COMM_WORLD, &_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // setup solver
  ierr = KSPSetType(_ksp, KSPGMRES);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetFromOptions(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // setup preconditioner
  ierr = KSPGetPC(_ksp, &_pc);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // define the fieldsplit for the global matrix
  ierr = PCFieldSplitSetIS(_pc, "X", X_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "Y", Y_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "Z", Z_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
}

void LinearSolver::use_fieldsplit_2D(int N)
{
  std::cout << "Solve using 2 Field Split\n";

  // Create Index Sets
  PetscInt X_indices[N/2];
  PetscInt Y_indices[N/2];

  for (int i = 0; i < N/2; ++i)
  {
    X_indices[i] = i;
    Y_indices[i] = i + N/2;
  }

  IS X_IS, Y_IS;  
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/2, X_indices, PETSC_COPY_VALUES, &X_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);  
  ierr = ISCreateGeneral(PETSC_COMM_WORLD, N/2, Y_indices, PETSC_COPY_VALUES, &Y_IS);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // Solve the system
  //ierr = KSPCreate(PETSC_COMM_WORLD, &_ksp);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  //ierr = KSPSetType(_ksp, KSPGMRES);CHKERRABORT(PETSC_COMM_WORLD,ierr);

  ierr = KSPSetFromOptions(_ksp);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = KSPGetPC(_ksp, &_pc);CHKERRABORT(PETSC_COMM_WORLD,ierr);

  // Define the fieldsplit for the global matrix
  ierr = PCFieldSplitSetIS(_pc, "X", X_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
  ierr = PCFieldSplitSetIS(_pc, "Y", Y_IS);CHKERRABORT(PETSC_COMM_WORLD,ierr);
}

void LinearSolver::use_hypre()
{
  // cmdline: 

  // -ksp_type preonly
  //ierr = KSPSetType(_ksp, KSPGMRES);
  //CHKERRABORT(PETSC_COMM_WORLD, ierr);

  // -pc_type lu
  //ierr = PCSetType(_pc, PCHYPRE);
  // CHKERRABORT(PETSC_COMM_WORLD, ierr);
}

void LinearSolver::view()
{
  ierr = KSPView(_ksp,PETSC_VIEWER_STDOUT_WORLD);
  CHKERRABORT(PETSC_COMM_WORLD,ierr);
}

} // namespace PETSc
