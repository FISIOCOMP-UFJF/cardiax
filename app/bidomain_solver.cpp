//
// FEM solver for Bidomain equations
// Bernardo M. Rocha
//

#include <iostream>
#include <string>
#include "util/toml.hpp"
#include "util/util.hpp"
#include "util/command_line_args.h"
#include "cardiac/bidomain.hpp"

static char help[] = "Bidomain Cardiac Solver.\n\n";

void usage()
{
  cout << endl;
  cout << " Usage: bidomain -f <config.toml> [OPTIONS]" << endl << endl;
  cout << "    -f       <config.toml>   TOML input file (required)" << endl;
  cout << endl;
  cout << "  Command-line options override the values from the TOML file:" << endl;
  cout << "    -dt      <dt>            time step (ms)" << endl;
  cout << "    -t       <tend>          total time of simulation (ms)" << endl;
  cout << "    -pr      <pr>            print rate to output file (ms)" << endl;
  cout << "    -c       <cellmodel>     string that identifies the ionic model" << endl;
  cout << "    -m       <odesolver>     ODE solver (ExplicitEuler, ...)" << endl;
  cout << "    -num_threads <n>         number of OpenMP threads" << endl;
  cout << endl;
  exit(0);
}

int main(int argc, const char *argv[])
{
  CommandLineArgs::init(argc, argv);

  std::string inputfile = CommandLineArgs::read("-f", "");
  if (inputfile.empty()) usage();

  toml::table cfg;
  try
  {
    cfg = toml::parse_file(inputfile);
  }
  catch (const toml::parse_error & err)
  {
    cerr << " *** ERROR parsing '" << inputfile << "':\n" << err << endl;
    return 1;
  }

  auto mshfile_opt = cfg.at_path("problem.mesh").value<std::string>();
  if (!mshfile_opt)
  {
    cerr << " *** ERROR: missing mandatory config key: problem.mesh" << endl;
    return 1;
  }
  std::string mshname = *mshfile_opt;
  std::string model   = cfg["problem"]["model"].value_or("bidomain");
  if (model != "bidomain")
  {
    cerr << " *** ERROR: problem.model is '" << model << "', expected 'bidomain'" << endl;
    return 1;
  }

  double dt = cfg["time"]["dt"].value_or(0.1);
  double T  = cfg["time"]["t_end"].value_or(10.0);
  double tp = cfg["time"]["dt_output"].value_or(1.0);

  std::string cellmodel = cfg["cell_model"]["name"].value_or("TT2");
  std::string odesolver = cfg["numerics"]["ode_solver"].value_or("ExplicitEuler");
  int num_threads = cfg["numerics"]["num_threads"].value_or(omp_get_max_threads());

  override_double(dt,          "-dt");
  override_double(T,           "-t");
  override_double(tp,          "-pr");
  override_str   (cellmodel,   "-c");
  override_str   (odesolver,   "-m");
  override_int   (num_threads, "-num_threads");

  // start PETSc
  PetscErrorCode ierr;
  ierr = PetscInitialize(&argc, (char ***)&argv, (char *) 0, help); CHKERRQ(ierr);
  ierr = PetscOptionsClearValue(NULL, "-f"); CHKERRQ(ierr);

  apply_petsc_options_from_toml(cfg);

  omp_set_num_threads(num_threads);
  cout << "Bidomain solver with " << num_threads << " OpenMP threads" << endl;

  try
  {
    Bidomain bidomain;
    bidomain.setup(mshname, cellmodel, odesolver, dt, T, tp, tp);
    bidomain.set_parameters(cfg);
    bidomain.init();
    bidomain.solve();
  }
  catch (const std::exception & ex)
  {
    cerr << " *** ERROR: " << ex.what() << endl;
    return 1;
  }

  ierr = PetscFinalize(); CHKERRQ(ierr);
  return 0;
}
