#ifndef MAIN_TIMER_START
#define MAIN_TIMER_START(A, S) Teuchos::RCP<Teuchos::TimeMonitor> A = Teuchos::rcp(new Teuchos::TimeMonitor(*Teuchos::TimeMonitor::getNewTimer(std::string("Main") + std::string(S))));
#endif

#ifndef MAIN_TIMER_STOP
#define MAIN_TIMER_STOP(A) A.reset();
#endif

#include <Tpetra_Core.hpp>

#include "feddlib/core/FEDDCore.hpp"
#include "feddlib/core/General/BCBuilder.hpp"
#include "feddlib/core/Mesh/MeshPartitioner.hpp"
#include "feddlib/core/FE/Domain.hpp"
#include "feddlib/core/General/ExporterParaView.hpp"
#include "feddlib/core/LinearAlgebra/MultiVector.hpp"

#include "feddlib/problems/Solver/NonLinearSolver.hpp"
#include "feddlib/problems/specific/NavierStokesAssFE.hpp"

#include <boost/numeric/odeint.hpp>

/*!
 Main of steady-state Generalized Newtonian fluid flow problem with generalized Newtonian shear stress tensor assumption
 where we use the Power-law viscosity model
 eta( gamma_dot) = K* gamma_dot(n-1)

***********************************************************************************************


 Here two simple test cases to see correctness of code are:
    1. Set exponent n=1 in Power-Law - Then viscosity model gives eta = K so a constant viscosity - Compare results from Newtonian solver using K as viscosity with results obtained from generalized-Newtonian assembly
       The solution should only differ in the outlet region due to the different natural boundary conditions obtained from using the conventional formulation (Laplace operator) and stress-divergence formulation
    2. Add for a plane 2D-Flow in a rectangular channel an additional boundary integral term to obtain same outlet condition for both formulation then results should not differ from each other
    3. For Poiseuille-Flow set the analytical velocity profile for a Power-Law fluid and see if correct pressure gradient is recovered

@IMPORTANT
 Here we have to check that IF we want to compute a comparison between Navier-Stokes and
 Power-Law Model that K has to correspond to kinematicViscosity*density
 If not we are not comparing the same flow

 Updated Version (Thomas Hecht): That version includes Carreau and Carreau-Yasuda viscosity models. Accordingly, the corresponding inflow conditions for the associated channel problem are also included.

 @brief steady-state generalized-Newtonian Flow of power-law/ carreau/ carreau-yasuda fluid main
 @author Thomas Hecht
 */

using namespace std;
using namespace Teuchos;
using namespace FEDD;
using namespace boost::numeric::odeint;
using state_type = std::array<double,2 >;

// These are the boundary conditions already defined


void zeroDirichlet(double* x, double* res, double t, const double* parameters){

    res[0] = 0.;

    return;
}

void zeroDirichlet2D(double* x, double* res, double t, const double* parameters){

    res[0] = 0.;
    res[1] = 0.;

    return;
}
void one(double* x, double* res, double t, const double* parameters){

    res[0] = 1.;
    res[1] = 1.;

    return;
}
void two(double* x, double* res, double t, const double* parameters){

    res[0] = 2.;
    res[1] = 2.;

    return;
}
void three(double* x, double* res, double t, const double* parameters){

    res[0] = 3.;
    res[1] = 3.;

    return;
}
void four(double* x, double* res, double t, const double* parameters){

    res[0] = 4.;
    res[1] = 4.;

    return;
}

void inflowParabolic2D(double* x, double* res, double t, const double* parameters){

    double H = parameters[1];
    res[0] = 4*parameters[0]*x[1]*(H-x[1])/(H*H);
    res[1] = 0.;

    return;
}


/*For a 2D-Poiseulle-Flow of a Power-Law fluid with eta=K*gamma^(n-1) an analytical solution for the velocity field
  can be derived depending on K, n, H and the pressure gradient dp/dx
  So a simple test case for the generalized-Newtonian fluid solver is a 2D-Poiseuille Flow, prescribing the analytical velocity profile u(y) and
  checking if correct pressure gradient is recovered
*/
void inflowPowerLaw2D(double *x, double *res, double t, const double *parameters)
{

    double K = parameters[0];  //
    double n = parameters[1];  // For n=1.0 we have parabolic inflow profile (Newtonian case)
    double H = parameters[2];  // Height of Channel
    double dp = parameters[3]; // dp/dx constant pressure gradient along channel

    // This corresponds to the analytical solution of a Poiseuille like Plug-flow of a Power-Law fluid
    res[0] = (n / (n + 1.0)) * std::pow(dp / (K), 1.0 / n) * (std::pow(H / (2.0), (n + 1.0) / n) - std::pow(std::abs((H / 2.0) - x[1]), (n + 1.0) / n));
    res[1] = 0.;

    return;
}


/* Under some assumptions, this is the corresponding analytical channel solution for the Carreau viscosity model:
   eta = eta_inf + (eta_0 - eta_infty) (1 + (lambda * gamma)^2)^((n-1)/2).
   Refer to the Thomas Hecht's Master's thesis or to Griffiths' Non-Newtonian channel flow --- exact solutions.
*/
void inflowCarreau2D(double *x, double *res, double t, const double *parameters)
{

    double H = parameters[2];  // Height of Channel
    double dp = parameters[3]; // dp/dx constant pressure gradient along channel
    double eta0 = parameters[5]; // zero shear rate viscosity
    double lambda = parameters[6]; // characteristic time parameter
    // This corresponds to the analytical solution of a Poiseuille like plug-flow of a Carreau fluid for power-law index n=0.
    // 
    res[0] = (std::sqrt(std::pow(eta0, 2.0) - std::pow(lambda * dp * (H / (2.0) - x[1]), 2.0)) - std::sqrt(std::pow(eta0, 2.0) - std::pow(lambda * dp * H / (2.0), 2.0))) /(std::pow(lambda, 2.0)* dp);
    res[1] = 0.;

    return;
}


// Function to compute the value z used as the argument of the hypergeometric function 2F1(a,b,c,-z)
double zVal_solver(double tVal, double a, double n, double tol_2F1, int maxIts_2F1)
{

  // define t^a

  double ta =  std::pow(tVal, a);

  // start value for Newton method
  // z_0 = max(t^a, (t^a)^(1/n))

  double z = std::max(ta, std::pow(ta, 1.0 / n));

  double res = 1.0;
  int count = 1;

  // Newton method
  while ( res > tol_2F1 && count <= maxIts_2F1)
  {
    // f(z) = z(1+z)^(n-1)-t^a
    
    double f = z * std::pow(1.0 + z, n - 1.0) - ta;

    //f'(z) = (1+n*z)*(1+z)^(n-2)

    double df = (1.0 + n * z) * std::pow(1.0 + z, n - 2.0);

    // Newton step

    z -=  f / df;

    // compute the residual

    double f_new = z * std::pow(1.0 + z, n - 1.0) - ta;

    res = std::abs(f_new) / std::max(1.0, ta);

    ++ count;

  }

  return z;


}


// Numerical evaluation of the hypergeometric 2F1 function.
struct Hypergeometric2F1System
{
    double a;
    double b;
    double c;

    /* Defines the first-order system corresponding to the differential equation of the Gauss hypergeometric function
       z(1-z)F''(z)  + [c-(a+b+1)z]F'(z) - ab F(z) ) = 0.
       The state vector is y = [F, F']^T.
    */

    void operator()(const state_type& y, state_type& dydz, double z) const
    {   
        // F'(z) = y[1]
        dydz[0] = y[1];
        
        // F''(z) obtained by rearranging the hypergeometric ODE
        dydz[1] = (a*b*y[0] - (c - (a + b + 1.0)*z)*y[1]) / (z*(1.0-z));
    }

};

double hypergeometric2F1ODE(double a, double b, double c, double z_target)
{
    // At z = 0, the Gauss hypergeometric function satisfies 2F1(a,b;c,0) = 1.
    if (z_target == 0.0)
        return 1.0;

    /* Start slightly away from the singular point z = 0. The inital values are obtained from the
       Taylor expansion of the hypergeometric function around z = 0.
    */
    const double eps = 1e-8;
    const double z_start = -eps;

    // Taylor expansion of F(z) at z = -eps
    const double F0 =  1.0 - (a*b/c)*eps + (a*(a+1.0)*b*(b+1.0) /(2.0*c*(c+1.0))) * eps*eps;
     
    // Taylor expansion of F'(z) at z = -eps
    const double Fp0 = (a*b/c) - (a*(a+1.0)*b*(b+1.0) /(c*(c+1.0))) * eps;
    
    // Initial state vector [F(z_start), F'(z_start)]
    state_type y = {F0, Fp0};
     
     // Define the hypergeometric differential equation
     Hypergeometric2F1System system{a,b,c};
      
     /* Controlled Dormand-Prince Runge-Kutta method for adaptive integration of the 
        differential equation.
     */
     auto stepper = make_controlled(
            1e-12, //absolute tolerance
            1e-12, // relative tolerance
            runge_kutta_dopri5<state_type>()

     );
    
     /* Integrate from z_start to the desired negative argument. The negative initial
        step is required since z_target < z_start.
     */
    integrate_adaptive(stepper, system, y, z_start, z_target, -1e-4);
    
    // Return the value of the hypergeometric function at z_target.
    return y[0];

}


/* Under some assumptions, this is the corresponding analytical channel solution for the Carreau-Yasuda viscosity model:
   eta = eta_inf + (eta_0 - eta_infty) (1 + (lambda * gamma)^a)^((n-1)/a).
   Refer to the Thomas Hecht's Master's thesis.
*/
void inflowCarreauYasuda2D(double *x, double *res, double t, const double *parameters)
{

    double n = parameters[10];  // Fluidindex n
    double H = parameters[2];  // Height of Channel
    double dp = parameters[3]; // dp/dx constant pressure gradient along channel
    double eta0 = parameters[5]; // zero shear rate viscosity eta0
    double lambda = parameters[6]; // characteristic time parameter lambda
    double a = parameters[7];       // inflection parameter a
    double tol_2F1 = parameters[8];  // Newton scheme tolerance
    int maxIts_2F1 = static_cast<int>(parameters[9]);  // Newton scheme max iterations


    // Hypergeometric function parameters

    double A = (1.0 + a - n) / a;
    double B1 = 2.0 / a;
    double C1 = 2.0 / a + 1.0;

    double B2 = 2.0 / a + 1.0;
    double C2 = 2.0 / a + 2.0;

    /* Compute z(0) from
     t(0) = lambda * dp /eta0 *H/2
     */

    double t0 = lambda * dp / eta0 * H / (2.0);
    double z0 = zVal_solver(t0,a,n,tol_2F1,maxIts_2F1);

    // Evaluate the hypergeometric functions at -z(0)

   
    double  hF1_0 = hypergeometric2F1ODE(A, B1, C1, -z0);
    double  hF2_0 = hypergeometric2F1ODE(A, B2, C2, -z0);

    double u_z0part = std::pow(z0, 2.0 / a) / (2.0) * hF1_0 + n * std::pow(z0, 2.0 / a + 1.0) / (2.0 + a) * hF2_0;

    // Compute t(y) and z(y)

    double ty = lambda * dp / eta0 * std::abs(H / (2.0) - x[1]);
    double zy = zVal_solver(ty,a,n,tol_2F1,maxIts_2F1);

   // Evaluate the hypergeometric functions at -z(y)

    double  hF1 = hypergeometric2F1ODE(A, B1, C1, -zy);
    double  hF2 = hypergeometric2F1ODE(A, B2, C2, -zy);
  
    
    double u_zy_part = std::pow(zy, 2.0 / a) / (2.0) * hF1 + n * std::pow(zy, 2.0 / a + 1.0) / (2.0 + a) * hF2;


    // This corresponds to the solution of a Poiseuille like plug-flow of a Carreau-Yasuda fluid
    res[0] = eta0 / (std::pow(lambda, (2.0)) * dp) * (u_z0part - u_zy_part);
    res[1] = 0.;

    return;
}

void inflowParabolic2D(double *x, double *res, double t, const double *parameters)
{

    double H = parameters[2];
    double v_max = parameters[4];
    res[0] = 4 * v_max * x[1] * (H - x[1]) / (H * H);
    res[1] = 0.;

    return;
}



typedef unsigned UN;
typedef default_sc SC;
typedef default_lo LO;
typedef default_go GO;
typedef default_no NO;

using namespace FEDD;

// Now the main starts
int main(int argc, char *argv[])
{

    typedef MeshPartitioner<SC, LO, GO, NO> MeshPartitioner_Type;
    typedef Teuchos::RCP<Domain<SC, LO, GO, NO>> DomainPtr_Type;

    typedef Matrix<SC, LO, GO, NO> Matrix_Type;
    typedef Teuchos::RCP<Matrix_Type> MatrixPtr_Type;

    // MPI boilerplate
    Tpetra::ScopeGuard tpetraScope (&argc, &argv); // initializes MPI
    {
    Teuchos::RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();

    bool verbose(comm->getRank() == 0);

    if (verbose)
    {
        cout << "###############################################################" << endl;
        cout << "##################### Steady Flow of Generalized Newtonian Fluid ####################" << endl;
        cout << "###############################################################" << endl;
    }

    // Command Line Parameters
    Teuchos::CommandLineProcessor myCLP;

    string xmlProblemFile = "parametersProblem.xml";
    myCLP.setOption("problemfile", &xmlProblemFile, ".xml file with Inputparameters.");

    string xmlPrecFile = "parametersPrec.xml";
    myCLP.setOption("precfile", &xmlPrecFile, ".xml file with Inputparameters.");
    string xmlSolverFile = "parametersSolver.xml";
    myCLP.setOption("solverfile", &xmlSolverFile, ".xml file with Inputparameters.");

    string xmlTekoPrecFile = "parametersTeko.xml";
    myCLP.setOption("tekoprecfile", &xmlTekoPrecFile, ".xml file with Inputparameters.");

    double length = 4.;
    myCLP.setOption("length", &length, "length of domain.");

    myCLP.recogniseAllOptions(true);
    myCLP.throwExceptions(false);
    Teuchos::CommandLineProcessor::EParseCommandLineReturn parseReturn = myCLP.parse(argc, argv);
    if (parseReturn == Teuchos::CommandLineProcessor::PARSE_HELP_PRINTED)
    {
        return EXIT_SUCCESS;
    }
    // Einlesen von Parameterwerten
    {
        ParameterListPtr_Type parameterListProblem = Teuchos::getParametersFromXmlFile(xmlProblemFile);

        ParameterListPtr_Type parameterListPrec = Teuchos::getParametersFromXmlFile(xmlPrecFile);

        ParameterListPtr_Type parameterListSolver = Teuchos::getParametersFromXmlFile(xmlSolverFile);

        ParameterListPtr_Type parameterListPrecTeko = Teuchos::getParametersFromXmlFile(xmlTekoPrecFile);

        int dim = parameterListProblem->sublist("Parameter").get("Dimension", 3);

        std::string discVelocity = parameterListProblem->sublist("Parameter").get("Discretization Velocity", "P2");
        std::string discPressure = parameterListProblem->sublist("Parameter").get("Discretization Pressure", "P1");

        string meshType = parameterListProblem->sublist("Parameter").get("Mesh Type", "structured");
        string meshName = parameterListProblem->sublist("Parameter").get("Mesh Name", "circle2D_1800.mesh");
        string meshDelimiter = parameterListProblem->sublist("Parameter").get("Mesh Delimiter", " ");
        int m = parameterListProblem->sublist("Parameter").get("H/h", 5);
        string linearization = parameterListProblem->sublist("General").get("Linearization", "FixedPoint");

        string precMethod = parameterListProblem->sublist("General").get("Preconditioner Method", "Monolithic");
        int mixedFPIts = parameterListProblem->sublist("General").get("MixedFPIts", 1);
        int n;

        ParameterListPtr_Type parameterListAll(new Teuchos::ParameterList(*parameterListProblem));
        if (!precMethod.compare("Monolithic"))
            parameterListAll->setParameters(*parameterListPrec);
        else
            parameterListAll->setParameters(*parameterListPrecTeko);
        parameterListAll->setParameters(*parameterListSolver);

        int minNumberSubdomains;
        if (!meshType.compare("structured"))
        {
            minNumberSubdomains = 1;
        }
        else if (!meshType.compare("structured_bfs"))
        {
            minNumberSubdomains = (int)2 * length + 1;
        }

        int numProcsCoarseSolve = parameterListProblem->sublist("General").get("Mpi Ranks Coarse", 0);
        int size = comm->getSize() - numProcsCoarseSolve;

        // Inside we construct the mesh so define connectivities etc.
        {
            DomainPtr_Type domainPressure;
            DomainPtr_Type domainVelocity;

            domainPressure.reset(new Domain<SC, LO, GO, NO>(comm, dim));
            domainVelocity.reset(new Domain<SC, LO, GO, NO>(comm, dim));

            MeshPartitioner_Type::DomainPtrArray_Type domainP1Array(1);
            domainP1Array[0] = domainPressure;

            ParameterListPtr_Type pListPartitioner = sublist(parameterListProblem, "Mesh Partitioner");
            MeshPartitioner<SC, LO, GO, NO> partitionerP1(domainP1Array, pListPartitioner, "P1", dim);

            partitionerP1.readAndPartition();

            if (discVelocity == "P2")
                domainVelocity->buildP2ofP1Domain(domainPressure); // jumps
            else
                domainVelocity = domainPressure;

            //          **********************  BOUNDARY CONDITIONS ***********************************
            std::string bcType = parameterListProblem->sublist("Parameter").get("BC Type", "parabolic");
            // We can here differentiate between different problem cases and boundary conditions

            /***** For boundary condition read parameter values */
            // So parameter[0] is K, [1] is n, ...
            /*******************************************************************************/
            std::vector<double> parameter_vec(1, parameterListProblem->sublist("Material").get("PowerLawParameter K", 0.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("PowerLaw index n", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Parameter").get("Height Inflow", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Parameter").get("Constant Pressure Gradient", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Parameter").get("MaxVelocity", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("ZeroShearRateViscosity_eta0", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("CharacteristicTime_Lambda", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("InflectionPoint_a", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("tol_2F1_Newton", 1.));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("maxIts_2F1_Newton", 1));
            parameter_vec.push_back(parameterListProblem->sublist("Material").get("FluidIndex_n", 1.));

            Teuchos::RCP<BCBuilder<SC, LO, GO, NO>> bcFactory(new BCBuilder<SC, LO, GO, NO>());

            if (!bcType.compare("rectangle")){
                if (dim == 2)
                {
                    // Flags for rectangular channel inside this folder rectangular_200.mesh
                    //            1
                    //   ------------------
                    //   |                |
                    // 4 |                | 3
                    //   |                |
                    //   ------------------
                    //            2
                    //************* POISEUILLE FLOW  *************
                    bcFactory->addBC(zeroDirichlet2D, 1, 0, domainVelocity, "Dirichlet", dim);                // wall
                    bcFactory->addBC(zeroDirichlet2D, 2, 0, domainVelocity, "Dirichlet", dim, parameter_vec); // wall

                    bcFactory->addBC(inflowPowerLaw2D, 4, 0, domainVelocity, "Dirichlet", dim, parameter_vec); // Analytical solution Power-Law 2D Poiseuille flow based on parameters and pressure gradient
                }
                else if (dim == 3)
                {

                    // Flags for straight circular tube inside this folder
                    //
                    //
                    //
                    //
                }
            }
            else if (!bcType.compare("channel_PL") || !bcType.compare("vessel_PL") || !bcType.compare("benchmark_PL") || !bcType.compare("bfs_PL") ) {
                  bcFactory->addBC(zeroDirichlet2D, 1, 0, domainVelocity, "Dirichlet", dim); // wall
                  bcFactory->addBC(inflowPowerLaw2D, 2, 0, domainVelocity, "Dirichlet", dim, parameter_vec); // inflow
//                    bcFactory->addBC(dummyFunc, 3, 0, domainVelocity, "Neumann", dim);
            }
            else if (!bcType.compare("channel_Ca") || !bcType.compare("vessel_Ca") || !bcType.compare("benchmark_Ca") || !bcType.compare("bfs_Ca")) {
                  bcFactory->addBC(zeroDirichlet2D, 1, 0, domainVelocity, "Dirichlet", dim); // wall
                  bcFactory->addBC(inflowCarreau2D, 2, 0, domainVelocity, "Dirichlet", dim, parameter_vec); // inflow
//                    bcFactory->addBC(dummyFunc, 3, 0, domainVelocity, "Neumann", dim);
            }
            else if (!bcType.compare("channel_CY") || !bcType.compare("vessel_CY") || !bcType.compare("benchmark_CY") || !bcType.compare("bfs_CY")) {
                  bcFactory->addBC(zeroDirichlet2D, 1, 0, domainVelocity, "Dirichlet", dim); // wall
                  bcFactory->addBC(inflowCarreauYasuda2D, 2, 0, domainVelocity, "Dirichlet", dim, parameter_vec); // inflow
//                    bcFactory->addBC(dummyFunc, 3, 0, domainVelocity, "Neumann", dim);
            }

            //          **********************  CALL SOLVER ***********************************
            NavierStokesAssFE<SC, LO, GO, NO> navierStokesAssFE(domainVelocity, discVelocity, domainPressure, discPressure, parameterListAll);

            {
                MAIN_TIMER_START(NavierStokesAssFE, " AssFE:   Assemble System and solve");
                navierStokesAssFE.addBoundaries(bcFactory);
                navierStokesAssFE.initializeProblem();
                navierStokesAssFE.assemble();

                navierStokesAssFE.setBoundariesRHS();

                std::string nlSolverType = parameterListProblem->sublist("General").get("Linearization", "FixedPoint");
                NonLinearSolver<SC, LO, GO, NO> nlSolverAssFE(nlSolverType);
                nlSolverAssFE.solve(navierStokesAssFE); // jumps into NonLinearSolver_def.hpp

                MAIN_TIMER_STOP(NavierStokesAssFE);
                comm->barrier();
            }

            //          **********************  POST-PROCESSING ***********************************
            Teuchos::TimeMonitor::report(cout, "Main");

            const Teuchos::RCP<const MultiVector<SC, LO, GO, NO>> solutionVelocity =
                    navierStokesAssFE.getSolution()->getBlock(0);
                const Teuchos::RCP<const MultiVector<SC, LO, GO, NO>> solutionPressure =
                    navierStokesAssFE.getSolution()->getBlock(1);
                auto& referenceSolution = parameterListProblem->sublist("Reference Solution");

                if (referenceSolution.get("Export HDF5", false)) {
                    HDF5Export<SC, LO, GO, NO> exporterV(solutionVelocity->getMap(), "solution_velocity");
                    exporterV.writeVariablesHDF5("velocity", solutionVelocity);
                    exporterV.closeExporter();

                    HDF5Export<SC, LO, GO, NO> exporterP(solutionPressure->getMap(), "solution_pressure");
                    exporterP.writeVariablesHDF5("pressure", solutionPressure);
                    exporterP.closeExporter();
                }

                if (!referenceSolution.get("Import HDF5", true)) {
                    if (verbose) {
                        std::cerr << "Reference solution import is disabled. The regression comparison was skipped."
                                << std::endl;
                    }
                    return EXIT_FAILURE;
                }

                HDF5Import<SC, LO, GO, NO> importerV(solutionVelocity->getMap(),
                                                    referenceSolution.get<std::string>("Velocity File"));
                const auto solutionImportedVelocity = importerV.readVariablesHDF5("velocity");

                HDF5Import<SC, LO, GO, NO> importerP(solutionPressure->getMap(),
                                                    referenceSolution.get<std::string>("Pressure File"));
                const auto solutionImportedPressure = importerP.readVariablesHDF5("pressure");

                // Calculating the error per node
                Teuchos::RCP<MultiVector<SC, LO, GO, NO>> errorValuesVelocity = Teuchos::rcp(new MultiVector<SC, LO, GO, NO>(navierStokesAssFE.getSolution()->getBlock(0)->getMap()));
                Teuchos::RCP<MultiVector<SC, LO, GO, NO>> errorValuesPressure = Teuchos::rcp(new MultiVector<SC, LO, GO, NO>(navierStokesAssFE.getSolution()->getBlock(1)->getMap()));

                // this = alpha*A + beta*B + gamma*this
                errorValuesVelocity->update(1., *solutionVelocity, -1., *solutionImportedVelocity, 0.);
                errorValuesPressure->update(1., *solutionPressure, -1., *solutionImportedPressure, 0.);

                // Computing norm
                Teuchos::Array<SC> normV(1);
                Teuchos::Array<SC> normP(1);

                errorValuesVelocity->normInf(normV);
                errorValuesPressure->normInf(normP);

                double normErrorV = normV[0];
                double normErrorP = normP[0];

                solutionVelocity->normInf(normV);
                solutionPressure->normInf(normP);

                double normVe = normV[0];
                double normPr = normP[0];
                // Output of error
                if (comm->getRank() == 0) {
                    std::cout << " --------------------------------------------------" << std::endl;
                    std::cout << "  Error Report " << std::endl;
                    std::cout << "   || velocity_current - velocity_stored||_inf = " << normErrorV << std::endl;
                    std::cout << "   || pressure_current - pressure_stored||_inf = " << normErrorP << std::endl;
                    std::cout << "   || velocity_current - velocity_stored||_inf/|| velocity_current||_inf = " << normErrorV/normVe << std::endl;
                    std::cout << "   || pressure_current - pressure_stored||_inf/|| pressure_current ||_inf = " << normErrorP/normPr << std::endl;
                    std::cout << "   || velocity_current||_inf = " << normVe << std::endl;
                    std::cout << "   || pressure_current ||_inf = " << normPr << std::endl;
                    std::cout << " --------------------------------------------------" << std::endl;
                }

                // Throwing exception, if error is too great.
                TEUCHOS_TEST_FOR_EXCEPTION(normErrorV/normVe > 1.e-9 || normErrorP/normPr > 1.e-9 , std::logic_error,
                                            "Difference between current solution and "
                                            "stored solution greater than 1e-9.");
           
        }
    }
    Teuchos::TimeMonitor::report(cout);
    }
    
    return EXIT_SUCCESS;
}
