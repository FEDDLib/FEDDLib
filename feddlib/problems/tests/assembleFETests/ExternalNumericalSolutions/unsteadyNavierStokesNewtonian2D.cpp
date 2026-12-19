/*!
 Newtonian, unsteady Navier-Stokes

 2026-11: Based on the test unsteadyNavierStokesAssFE.
 */


#include <Tpetra_Core.hpp>

#include <Teuchos_StackedTimer.hpp>

#include "feddlib/core/FEDDCore.hpp"
#include "feddlib/core/FE/Domain.hpp"
#include "feddlib/core/Mesh/MeshPartitioner.hpp"
#include "feddlib/core/LinearAlgebra/MultiVector.hpp"
#include "feddlib/core/General/BCBuilder.hpp"
#include "feddlib/problems/Solver/DAESolverInTime.hpp"
#include "feddlib/problems/specific/NavierStokes.hpp"

#include "feddlib/core/General/HDF5Export.hpp"
#include "feddlib/core/General/HDF5Import.hpp"

using namespace std;

void zeroDirichlet2D(double* x, double* res, double t, const double* parameters){

    res[0] = 0.;
    res[1] = 0.;

    return;
}

void inflowParabolic2D(double* x, double* res, double t, const double* parameters){

    double H = parameters[1];
    if(t<1.0)
    {
    	res[0] = 4.*parameters[0]*x[1]*(H-x[1])/(H*H)*(0.5 * cos(M_PI*t/1.0 +M_PI) + 0.5);
    	res[1] = 0.;
    }
    else
    {
    	res[0] = 4.*parameters[0]*x[1]*(H-x[1])/(H*H);
    	res[1] = 0.;
    }
    return;
}

typedef default_sc SC;
typedef default_lo LO;
typedef default_go GO;
typedef default_no NO;
using namespace Teuchos;

using namespace FEDD;
int main(int argc, char *argv[]) {
    typedef MeshPartitioner<SC,LO,GO,NO> MeshPartitioner_Type;
    typedef Teuchos::RCP<Domain<SC,LO,GO,NO> > DomainPtr_Type;

    // MPI boilerplate
    Tpetra::ScopeGuard tpetraScope (&argc, &argv); // initializes MPI
    Teuchos::RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();

    bool verbose (comm->getRank() == 0);
    if (verbose) {
        std::cout << "###############################################################" << std::endl;
        std::cout << "################### Unsteady Navier-Stokes ####################" << std::endl;
        std::cout << "###############################################################" << std::endl;
    }

    // Command Line Parameters
    Teuchos::CommandLineProcessor myCLP;

    string xmlProblemFile = "parametersProblem.xml";
    myCLP.setOption("problemfile",&xmlProblemFile,".xml file with Inputparameters.");
    string xmlSolverFile = "parametersSolver.xml";
    myCLP.setOption("solverfile",&xmlSolverFile,".xml file with Inputparameters.");

    myCLP.recogniseAllOptions(true);
    myCLP.throwExceptions(false);
    Teuchos::CommandLineProcessor::EParseCommandLineReturn parseReturn = myCLP.parse(argc,argv);
    if (parseReturn == Teuchos::CommandLineProcessor::PARSE_HELP_PRINTED) {
        return EXIT_SUCCESS;
    }
    if (parseReturn != Teuchos::CommandLineProcessor::PARSE_SUCCESSFUL) {
        return EXIT_FAILURE;
    }

    Teuchos::RCP<StackedTimer> stackedTimer =  rcp(new StackedTimer("Unsteady Navier-Stokes",true));
    TimeMonitor::setStackedTimer(stackedTimer);

    {
        ParameterListPtr_Type parameterListProblem = Teuchos::getParametersFromXmlFile(xmlProblemFile);

        ParameterListPtr_Type parameterListSolver = Teuchos::getParametersFromXmlFile(xmlSolverFile);

        Teuchos::ParameterList& problemParameters = parameterListProblem->sublist("Parameter");
        const int dim = problemParameters.get("Dimension", 2);
        const std::string meshType = problemParameters.get("Mesh Type", "unstructured");
        const std::string feTypeV = problemParameters.get("Discretization Velocity", "P2");
        const std::string feTypeP = problemParameters.get("Discretization Pressure", "P1");
        TEUCHOS_TEST_FOR_EXCEPTION(dim != 2, std::logic_error,
                                   "Expected Dimension 2, got " << dim << ".");
        TEUCHOS_TEST_FOR_EXCEPTION(meshType != "unstructured", std::logic_error,
                                   "Expected Mesh Type 'unstructured', got '" << meshType << "'.");
        TEUCHOS_TEST_FOR_EXCEPTION(feTypeV != "P2" || feTypeP != "P1", std::logic_error,
                                   "Expected P2 velocity and P1 pressure, got "
                                   << feTypeV << " velocity and " << feTypeP << " pressure.");

        const std::string bcType = problemParameters.get<std::string>("BC Type");
        double inflowHeight = 1.0;
        if (bcType == "channel" || bcType == "vessel") {
            inflowHeight = 0.30;
        }
        else if (bcType == "para_benchmark") {
            inflowHeight = 0.41;
        }
        else {
            TEUCHOS_TEST_FOR_EXCEPTION(bcType != "bfs", std::logic_error,
                                       "Unsupported BC Type '" << bcType
                                       << "'. Expected channel, vessel, para_benchmark, or bfs.");
        }
        std::vector<double> inflowParameters = {
            problemParameters.get("MaxVelocity", 1.0), inflowHeight
        };

        ParameterListPtr_Type parameterListAll(new Teuchos::ParameterList(*parameterListProblem));
        parameterListAll->setParameters(*parameterListSolver);

        Teuchos::RCP<Teuchos::Time> totalTime(Teuchos::TimeMonitor::getNewCounter("main: Total Time"));
        Teuchos::RCP<Teuchos::Time> buildMesh(Teuchos::TimeMonitor::getNewCounter("main: Build Mesh"));
        
        {
            Teuchos::TimeMonitor totalTimeMonitor(*totalTime);
            DomainPtr_Type domainPressure(new Domain<SC,LO,GO,NO>(comm, dim));
            DomainPtr_Type domainVelocity(new Domain<SC,LO,GO,NO>(comm, dim));

            {
                Teuchos::TimeMonitor buildMeshMonitor(*buildMesh);
                if (verbose)
                    cout << "-- Building Mesh ..." << flush;

                MeshPartitioner_Type::DomainPtrArray_Type domains(1);
                domains[0] = domainPressure;
                ParameterListPtr_Type meshParameters = sublist(parameterListProblem, "Mesh Partitioner");
                MeshPartitioner_Type partitioner(domains, meshParameters, feTypeP, dim);
                partitioner.readAndPartition();
                domainVelocity->buildP2ofP1Domain(domainPressure);
            }

            Teuchos::RCP<BCBuilder<SC,LO,GO,NO>> bcFactory(new BCBuilder<SC,LO,GO,NO>());
            bcFactory->addBC(zeroDirichlet2D, 1, 0, domainVelocity, "Dirichlet", dim); // wall and obstacle
            bcFactory->addBC(inflowParabolic2D, 2, 0, domainVelocity, "Dirichlet", dim, inflowParameters);
            // The outlet (flag 3) uses the natural boundary condition.

            NavierStokes<SC,LO,GO,NO> navierStokes( domainVelocity, feTypeV, domainPressure, feTypeP, parameterListAll );

            navierStokes.addBoundaries(bcFactory);

            navierStokes.initializeProblem();
            
            navierStokes.assemble();

            navierStokes.setBoundariesRHS();

            DAESolverInTime<SC,LO,GO,NO> daeTimeSolver(parameterListAll, comm);
            SmallMatrix<int> defTS(2);
            defTS[0][0] = 1;
            defTS[0][1] = 1;
            defTS[1][0] = 0;
            defTS[1][1] = 0;

            daeTimeSolver.defineTimeStepping(defTS);

            daeTimeSolver.setProblem(navierStokes);

            daeTimeSolver.setupTimeStepping();

            daeTimeSolver.advanceInTime();

            navierStokes.infoParameter();

            const Teuchos::RCP<const MultiVector<SC, LO, GO, NO>> solutionVelocity =
                navierStokes.getSolution()->getBlock(0);
            const Teuchos::RCP<const MultiVector<SC, LO, GO, NO>> solutionPressure =
                navierStokes.getSolution()->getBlock(1);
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
            Teuchos::RCP<MultiVector<SC, LO, GO, NO>> errorValuesVelocity = Teuchos::rcp(new MultiVector<SC, LO, GO, NO>(navierStokes.getSolution()->getBlock(0)->getMap()));
            Teuchos::RCP<MultiVector<SC, LO, GO, NO>> errorValuesPressure = Teuchos::rcp(new MultiVector<SC, LO, GO, NO>(navierStokes.getSolution()->getBlock(1)->getMap()));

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
    stackedTimer->stop("Unsteady Navier-Stokes");
	StackedTimer::OutputOptions options;
	options.output_fraction = options.output_histogram = options.output_minmax = true;
	stackedTimer->report((std::cout),comm,options);

    return EXIT_SUCCESS;
}
