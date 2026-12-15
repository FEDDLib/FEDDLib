#ifndef NONLINEARSOLVER_DEF_hpp
#define NONLINEARSOLVER_DEF_hpp

#include <cmath>
#include <stdexcept>

/*!
 Definition of NonLinearSolver

 @brief  NonLinearSolver
 @author Christian Hochmuth
 @version 1.0
 @copyright CH
 */

namespace FEDD {


template<class SC,class LO,class GO,class NO>
NonLinearSolver<SC,LO,GO,NO>::NonLinearSolver():
type_("")
{}


template<class SC,class LO,class GO,class NO>
NonLinearSolver<SC,LO,GO,NO>::NonLinearSolver(std::string type):
type_(type)
{}

template<class SC,class LO,class GO,class NO>
NonLinearSolver<SC,LO,GO,NO>::~NonLinearSolver(){

}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solve(NonLinearProblem_Type &problem,vec_dbl_ptr_Type valuesForExport){

    if (!type_.compare("FixedPoint")) {
        solveFixedPoint(problem,valuesForExport);
    }
    else if(!type_.compare("Newton")){
        solveNewton(problem,valuesForExport);
    }
    else if(!type_.compare("FixedPointNewton")){
        solveFixedPointNewton(problem, valuesForExport);
    }
    else if(!type_.compare("NOX")){
#ifdef FEDD_HAVE_NOX
        solveNOX(problem,valuesForExport);
#else
        throw std::invalid_argument("Steady nonlinear solver method 'NOX' requires NOX support.");
#endif
    }
    else {
        throw std::invalid_argument("Unsupported steady nonlinear solver method: " + type_);
    }

}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solve(TimeProblem_Type &problem, double time, vec_dbl_ptr_Type valuesForExport){
    // Include residual/assembly work and convergence checks around linear solves.
    static const Teuchos::RCP<Teuchos::Time> counter =
        Teuchos::TimeMonitor::getNewCounter("FEDD - NonLinearSolver - Solve");
    Teuchos::TimeMonitor timer(*counter);

    if (!type_.compare("FixedPoint")) {
        solveIterative(problem, time, valuesForExport, false);
    }
    else if(!type_.compare("Newton")){
        solveNewton(problem,time, valuesForExport);
    }
    else if(!type_.compare("NOX")){
#ifdef FEDD_HAVE_NOX
        solveNOX(problem, valuesForExport);
#endif
    }
    else if(!type_.compare("Extrapolation")){
        solveExtrapolation(problem, time);
    }
}

#ifdef FEDD_HAVE_NOX
template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveNOX(NonLinearProblem_Type &problem,vec_dbl_ptr_Type valuesForExport){

    bool verbose = problem.getVerbose();
    Teuchos::RCP<NonLinearProblem<SC,LO,GO,NO> > problemPtr = Teuchos::rcpFromRef(problem);
    Teuchos::RCP<Teuchos::ParameterList> p = sublist(problemPtr->getParameterList(),"ThyraSolver");
//    p->set("Preconditioner Type", "None"); // CH 16.04.19: preconditioner will be built seperately
//    sublist( sublist(p, "Linear Solver Types") , "Belos")->set("Left Preconditioner If Unspecified",true);
    problemPtr->getLinearSolverBuilder()->setParameterList(p);

    Teuchos::RCP<Thyra::LinearOpWithSolveFactoryBase<SC> > lowsFactory = problemPtr->getLinearSolverBuilder()->createLinearSolveStrategy("");

	//problemPtr->set_W_factory(lowsFactory);

    // Create the initial guess
    Teuchos::RCP<Thyra::VectorBase<SC> > initial_guess = problemPtr->getNominalValues().get_x()->clone_v();
    Thyra::V_S(initial_guess.ptr(),Teuchos::ScalarTraits<SC>::zero());

    Teuchos::RCP<Thyra::LinearOpBase<SC> > W_op = problemPtr->create_W_op();
    Teuchos::RCP<Thyra::PreconditionerBase<SC> > W_prec = problemPtr->create_W_prec();

    // cout << " NonLinearSolver<SC,LO,GO,NO>::solveNOX " << endl;
    
    // problemPtr->create_W_op();

    Teuchos::RCP<NOX::Thyra::Group> nox_group(new NOX::Thyra::Group(initial_guess,
                                                                    problemPtr.getConst(),
                                                                    W_op,
                                                                    lowsFactory.getConst(),
                                                                    W_prec,
                                                                    Teuchos::null,
                                                                    Teuchos::null,
                                                                    Teuchos::null));

    nox_group->computeF();

    // Create the NOX status tests and the solver
    // Create the convergence tests

    Teuchos::RCP<NOX::StatusTest::NormUpdate> updateTol =
        Teuchos::rcp(new NOX::StatusTest::NormUpdate( problemPtr->getParameterList()->sublist("Parameter").get("updateTol",1.0e-6) ) );
    
    Teuchos::RCP<NOX::StatusTest::RelativeNormF> relresid =
        Teuchos::rcp(new NOX::StatusTest::RelativeNormF( problemPtr->getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-4) ) );
    
    Teuchos::RCP<NOX::StatusTest::NormWRMS> wrms =
        Teuchos::rcp(new NOX::StatusTest::NormWRMS(problemPtr->getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-4), problemPtr->getParameterList()->sublist("Parameter").get("absNonLinTol",1.0e-6)));
    
    Teuchos::RCP<NOX::StatusTest::NormF> absRes =
        Teuchos::rcp(new NOX::StatusTest::NormF( problemPtr->getParameterList()->sublist("Parameter").get("absNonLinTol",1.0e-6) ) );
    
    Teuchos::RCP<NOX::StatusTest::Combo> converged;
    
    if ( !problemPtr->getParameterList()->sublist("Parameter").get("Combo","AND").compare("AND") )
        converged = Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::AND));
    else if (!problemPtr->getParameterList()->sublist("Parameter").get("Combo","AND").compare("OR") )
        converged = Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::OR));
    
    if ( problemPtr->getParameterList()->sublist("Parameter").get("Use rel tol",true) )
        converged->addStatusTest(relresid);
    if ( problemPtr->getParameterList()->sublist("Parameter").get("Use update tol",false) )
        converged->addStatusTest(updateTol);
    if (problemPtr->getParameterList()->sublist("Parameter").get("Use WRMS",false))
        converged->addStatusTest(wrms);
    if (problemPtr->getParameterList()->sublist("Parameter").get("Use abs tol",false))
        converged->addStatusTest(absRes);

    Teuchos::RCP<NOX::StatusTest::MaxIters> maxiters =
    Teuchos::rcp(new NOX::StatusTest::MaxIters(problemPtr->getParameterList()->sublist("Parameter").get("MaxNonLinIts",10)));
    Teuchos::RCP<NOX::StatusTest::FiniteValue> fv =
    Teuchos::rcp(new NOX::StatusTest::FiniteValue);
    Teuchos::RCP<NOX::StatusTest::Combo> combo =
    Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::OR));
    combo->addStatusTest(fv);
    combo->addStatusTest(converged);
    combo->addStatusTest(maxiters);

    // Create nox parameter list
    Teuchos::RCP<Teuchos::ParameterList> nl_params = sublist(problemPtr->getParameterList(),"NOXSolver");

    // Create the solver
    Teuchos::RCP<NOX::Solver::Generic> solver = NOX::Solver::buildSolver(nox_group, combo, nl_params);
    NOX::StatusTest::StatusType solveStatus = solver->solve();
    double nonLinearIts = solver->getSolverStatistics()->linearSolve.allNonlinearSolves_NumLinearSolves;
    double linearIts = solver->getSolverStatistics()->linearSolve.allNonlinearSolves_NumLinearIterations;

    linearIts/=nonLinearIts;
    if (verbose){
        std::cout << "############################################################" << std::endl;
        std::cout << "### Total nonlinear iterations : " << nonLinearIts << "  with an average of " << linearIts << " linear iterations ###" << std::endl;
        std::cout << "############################################################" << std::endl;
    }
    
    if ( problemPtr->getParameterList()->sublist("Parameter").get("Cancel MaxNonLinIts",false) ) {
        TEUCHOS_TEST_FOR_EXCEPTION((int)nonLinearIts == problemPtr->getParameterList()->sublist("Parameter").get("MaxNonLinIts",10) ,std::runtime_error,"Maximum nonlinear Iterations reached. Problem might have converged in the last step. Still we cancel here.");
    }
	nonLinearIts_ = nonLinearIts;

}
    
template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveNOX(TimeProblem_Type &problem, vec_dbl_ptr_Type valuesForExport){
    
    bool verbose = problem.getVerbose();
    Teuchos::RCP<TimeProblem_Type> problemPtr = Teuchos::rcpFromRef(problem);
    Teuchos::RCP<Teuchos::ParameterList> p = sublist(problemPtr->getParameterList(),"ThyraSolver");

    problemPtr->getLinearSolverBuilder()->setParameterList(p);
    
    Teuchos::RCP<Thyra::LinearOpWithSolveFactoryBase<SC> >
    lowsFactory = problemPtr->getLinearSolverBuilder()->createLinearSolveStrategy("");
    
    TEUCHOS_TEST_FOR_EXCEPTION(problemPtr->getSolution()->getNumVectors()>1, std::runtime_error, "With the current implementation NOX can only be used with 1 MultiVector column.");
    // Create the initial guess and fill with last solution
    Teuchos::RCP<Thyra::VectorBase<SC> > initialGuess = problemPtr->getNominalValues().get_x()->clone_v();
    // Try to convert to a ProductVB. If resulting pointer is not null we need to use the ProductMV below, otherwise it is a monolithic vector.
    Teuchos::RCP<Thyra::ProductVectorBase<SC> > initialGuessProd = Teuchos::rcp_dynamic_cast<Thyra::ProductVectorBase<SC> >(initialGuess);
    Teuchos::RCP<Thyra::MultiVectorBase<SC> > solMV;
    if (!initialGuessProd.is_null())
        solMV = problemPtr->getSolution()->getProdThyraMultiVector();
    else
        solMV = problemPtr->getSolution()->getThyraMultiVector();

    Thyra::assign(initialGuess.ptr(), *solMV->col(0));
    //Thyra::V_S(initialGuess.ptr(),Teuchos::ScalarTraits<SC>::zero());
    Teuchos::RCP<Thyra::LinearOpBase<SC> > W_op = problemPtr->create_W_op();
    Teuchos::RCP<Thyra::PreconditionerBase<SC> > W_prec = problemPtr->create_W_prec();
    // problemPtr->create_W_op();

    Teuchos::RCP<NOX::Thyra::Group> nox_group(new NOX::Thyra::Group(initialGuess,
                                                                    problemPtr.getConst(),
                                                                    W_op,
                                                                    lowsFactory.getConst(),
                                                                    W_prec,
                                                                    Teuchos::null,
                                                                    Teuchos::null,
                                                                    Teuchos::null));
    
    nox_group->computeF();
    
   // Create the NOX status tests and the solver
    // Create the convergence tests
    Teuchos::RCP<NOX::StatusTest::NormUpdate> updateTol =
        Teuchos::rcp(new NOX::StatusTest::NormUpdate( problemPtr->getParameterList()->sublist("Parameter").get("updateTol",1.0e-6) ) );
    
    Teuchos::RCP<NOX::StatusTest::RelativeNormF> relresid =
        Teuchos::rcp(new NOX::StatusTest::RelativeNormF( problemPtr->getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-4) ) );
    
    Teuchos::RCP<NOX::StatusTest::NormWRMS> wrms =
        Teuchos::rcp(new NOX::StatusTest::NormWRMS(problemPtr->getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-4), problemPtr->getParameterList()->sublist("Parameter").get("absNonLinTol",1.0e-6)));
    
    Teuchos::RCP<NOX::StatusTest::NormF> absRes =
        Teuchos::rcp(new NOX::StatusTest::NormF( problemPtr->getParameterList()->sublist("Parameter").get("absNonLinTol",1.0e-6) ) );
    
    Teuchos::RCP<NOX::StatusTest::Combo> converged;
    
    if ( !problemPtr->getParameterList()->sublist("Parameter").get("Combo","AND").compare("AND") )
        converged = Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::AND));
    else if (!problemPtr->getParameterList()->sublist("Parameter").get("Combo","AND").compare("OR") )
        converged = Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::OR));
    
    if ( problemPtr->getParameterList()->sublist("Parameter").get("Use rel tol",true) )
        converged->addStatusTest(relresid);
    if ( problemPtr->getParameterList()->sublist("Parameter").get("Use update tol",false) )
        converged->addStatusTest(updateTol);
    if (problemPtr->getParameterList()->sublist("Parameter").get("Use WRMS",false))
        converged->addStatusTest(wrms);
    if (problemPtr->getParameterList()->sublist("Parameter").get("Use abs tol",false))
        converged->addStatusTest(absRes);

    Teuchos::RCP<NOX::StatusTest::MaxIters> maxiters =
    Teuchos::rcp(new NOX::StatusTest::MaxIters(problemPtr->getParameterList()->sublist("Parameter").get("MaxNonLinIts",10)));
    Teuchos::RCP<NOX::StatusTest::FiniteValue> fv =
    Teuchos::rcp(new NOX::StatusTest::FiniteValue);
    Teuchos::RCP<NOX::StatusTest::Combo> combo =
    Teuchos::rcp(new NOX::StatusTest::Combo(NOX::StatusTest::Combo::OR));
    combo->addStatusTest(fv);
    combo->addStatusTest(converged);
    combo->addStatusTest(maxiters);
    
    // Create nox parameter list
    Teuchos::RCP<Teuchos::ParameterList> nl_params = sublist(problemPtr->getParameterList(),"NOXSolver");
    // Create the solver
    Teuchos::RCP<NOX::Solver::Generic> solver =
    NOX::Solver::buildSolver(nox_group, combo, nl_params);
    NOX::StatusTest::StatusType solveStatus = solver->solve();
    
    double nonLinearIts = solver->getSolverStatistics()->linearSolve.allNonlinearSolves_NumLinearSolves;
    double linearIts = solver->getSolverStatistics()->linearSolve.allNonlinearSolves_NumLinearIterations;
    
    lastSolveReport_ = NonlinearSolveReport();
    lastSolveReport_.linearSolveCount = static_cast<int>(nonLinearIts);
    lastSolveReport_.nonlinearIterations = solver->getNumIterations();
    lastSolveReport_.totalLinearIterations = static_cast<int>(linearIts);
    lastSolveReport_.maximumLinearIterations = configuredLinearIterationLimit(*problemPtr->getParameterList());
    lastSolveReport_.finalCriterion = solver->getSolutionGroup().getNormF();
    lastSolveReport_.finite = std::isfinite(lastSolveReport_.finalCriterion);
    lastSolveReport_.converged = solveStatus == NOX::StatusTest::Converged;
    nonLinearIts_ = lastSolveReport_.nonlinearIterations;
    linearIts = lastSolveReport_.averageLinearIterations();
    if (verbose){
        std::cout << "############################################################" << std::endl;
        std::cout << "### Total nonlinear iterations : " << nonLinearIts << "  with an average of " << linearIts << " linear iterations ###" << std::endl;
        std::cout << "############################################################" << std::endl;
    }
    
    if (!problemPtr->getParameterList()->sublist("Timestepping Parameter").get("Failure recovery", false) &&
        problemPtr->getParameterList()->sublist("Parameter").get("Cancel MaxNonLinIts",false)) {
        TEUCHOS_TEST_FOR_EXCEPTION(!lastSolveReport_.converged, std::runtime_error, "NOX solve did not converge.");
    }
    
    if (!valuesForExport.is_null()) {
        if (valuesForExport->size() == 2){
            (*valuesForExport)[0] = linearIts;
            (*valuesForExport)[1] = nonLinearIts;
        }
    }
}
#endif

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveFixedPoint(NonLinearProblem_Type &problem,vec_dbl_ptr_Type valuesForExport){

    bool verbose = problem.getVerbose();
    TEUCHOS_TEST_FOR_EXCEPTION(problem.getRhs()->getNumVectors()!=1,std::logic_error,"We need to change the code for numVectors>1.");
    // -------
    // fix point iteration
    // -------
    double	gmresIts = 0.;
    double residual0 = 1.;
    double residual = 1.;
    
    double tol = problem.getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-6);
    int maxNonLinIts = problem.getParameterList()->sublist("Parameter").get("MaxNonLinIts",10);
    int nlIts=0;

    double criterionValue = 1.;
    std::string criterion = problem.getParameterList()->sublist("Parameter").get("Criterion","Residual");


    while ( nlIts < maxNonLinIts ) {

        // This will compute the residual vector
        problem.calculateNonLinResidualVec("reverse");

        // Analogous to Newton but we assemble here only the parts which are needed for Fixed Point Iteration 
        problem.assemble("FixedPoint");

        problem.setBoundariesSystem();
        
        if (criterion=="Residual")
            residual = problem.calculateResidualNorm();
        
        if (nlIts==0)
            residual0 = residual;
    
        if (criterion=="Residual"){
            criterionValue = residual/residual0;
            if (verbose)
                std::cout << "### Fixed Point iteration : " << nlIts << "  relative nonlinear residual : " << criterionValue << std::endl;
            if ( criterionValue < tol )
                break;
        }

        // Set the current Nonlinear Step in the Problem class
        problem.setNonlinearIterationStep(nlIts);
        gmresIts += problem.solveAndUpdate( criterion, criterionValue );
        nlIts++;
        if(criterion=="Update"){
            if (verbose)
                std::cout << "### Fixed Point iteration : " << nlIts << "  residual of update : " << criterionValue << std::endl;
            if ( criterionValue < tol )
                break;
        }
        // ####### end FPI #######
    }

    gmresIts/=nlIts;
    if (verbose)
        std::cout << "### Total FPI : " << nlIts << "  with average gmres its : " << gmresIts << std::endl;
    if ( problem.getParameterList()->sublist("Parameter").get("Cancel MaxNonLinIts",false) ) {
        TEUCHOS_TEST_FOR_EXCEPTION( nlIts == maxNonLinIts ,std::runtime_error,"Maximum nonlinear Iterations reached. Problem might have converged in the last step. Still we cancel here.");
    }
    
}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveNewton( NonLinearProblem_Type &problem, vec_dbl_ptr_Type valuesForExport ){

    bool verbose = problem.getVerbose();

    TEUCHOS_TEST_FOR_EXCEPTION(problem.getRhs()->getNumVectors()!=1,std::logic_error,"We need to change the code for numVectors>1.")
    // -------
    // Newton
    // -------
    double	gmresIts = 0.;
    double residual0 = 1.;
    double residual = 1.;
    double tol = problem.getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-6);
    int nlIts=0;
    int maxNonLinIts = problem.getParameterList()->sublist("Parameter").get("MaxNonLinIts",10);
    double criterionValue = 1.;
    std::string criterion = problem.getParameterList()->sublist("Parameter").get("Criterion","Residual");

    while ( nlIts < maxNonLinIts ) {
        //this makes only sense for Navier-Stokes/Stokes, for other problems, e.g., non linear elasticity, it should do nothing.

        problem.calculateNonLinResidualVec("reverse");

        if (criterion=="Residual")
            residual = problem.calculateResidualNorm();

        problem.assemble("Newton");

        problem.setBoundariesSystem();

        if (nlIts==0)
            residual0 = residual;
        
        if (criterion=="Residual"){
            criterionValue = residual/residual0;
            if (verbose)
                std::cout << "### Newton iteration : " << nlIts << "  relative nonlinear residual : " << criterionValue << std::endl;
            if ( criterionValue < tol )
                break;
        }
        // PRINT INFOS
        // Set the current Nonlinear Step in the Problem class
        problem.setNonlinearIterationStep(nlIts);
        gmresIts += problem.solveAndUpdate( criterion, criterionValue );
        nlIts++;
        if(criterion=="Update"){
            if (verbose)
                std::cout << "### Newton iteration : " << nlIts << "  residual of update : " << criterionValue << std::endl;
            if ( criterionValue < tol )
                break;
        }

        // ####### end FPI #######
    }

    gmresIts/=nlIts;
    if (verbose)
        std::cout << "### Total Newton iterations : " << nlIts << "  with average gmres its : " << gmresIts << std::endl;
    if ( problem.getParameterList()->sublist("Parameter").get("Cancel MaxNonLinIts",false) ) {
        TEUCHOS_TEST_FOR_EXCEPTION(nlIts == maxNonLinIts ,std::runtime_error,"Maximum nonlinear Iterations reached. Problem might have converged in the last step. Still we cancel here.");
    }

    if (!valuesForExport.is_null()) {
        if (valuesForExport->size() == 2){
            (*valuesForExport)[0] = gmresIts;
            (*valuesForExport)[1] = nlIts;
        }
    }
}


/*
@TODO: In future user would like to switch between linearization based on the fact that the criteriumValue is not
       decreasing "enough" or that the it is increasing -> For this one would need to store the previous criterionValues in a vector
*/
template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveFixedPointNewton( NonLinearProblem_Type &problem, vec_dbl_ptr_Type valuesForExport ){

    bool verbose = problem.getVerbose();

    TEUCHOS_TEST_FOR_EXCEPTION(problem.getRhs()->getNumVectors()!=1,std::logic_error,"We need to change the code for numVectors>1.")
    // -------
    // FixedPoint-Newton
    // -------
    double	gmresIts = 0.;
    double residual0 = 1.;
    double residual = 1.;
    double tol = problem.getParameterList()->sublist("Parameter").get("relNonLinTol",1.0e-6);
    int nlIts=0;
    int maxNonLinIts = problem.getParameterList()->sublist("Parameter").get("MaxNonLinIts",10);
    double criterionValue = 1.;
    std::string criterion = problem.getParameterList()->sublist("Parameter").get("Criterion","Residual");

    std::string linearization = problem.getParameterList()->sublist("General").get("Initial_Linearization", "FixedPoint"); // Default is FixedPoint for first iteration
    Teuchos::RCP<NonLinearProblem<SC,LO,GO,NO> > problemPtr = Teuchos::rcpFromRef(problem);
    Teuchos::RCP<Teuchos::ParameterList> parameterListGeneral = sublist(problemPtr->getParameterList(),"General");
    bool linearizationChanged = false;


    if (verbose)
        std::cout << "####### Run FixedPoint-Newton Combination with Initial Linearization: " << linearization << " ####### " << std::endl;

    while ( nlIts < maxNonLinIts ) { // User still can decinde on a maximum number of nonlinear iterations

        // Compute residual vector 
        problem.calculateNonLinResidualVec("reverse");    // Based on current solution (which is in first iteration the initial guess) compute the nonlinear residual vector

        if (criterion=="Residual")
            residual = problem.calculateResidualNorm();   // Compute norm of nonlinear residual vector


        if (nlIts==0) 
            residual0 = residual;                         // Store initial residual for relative convergence check
        
        if (criterion=="Residual"){                       // Check convergence based on relative nonlinear residual
            criterionValue = residual/residual0;
            if (verbose)
                std::cout << "### " << linearization << "  iteration : " << nlIts << "  relative nonlinear residual : " << criterionValue << std::endl;
            // One could add here a check for if nlIts=0 then initial linearization is shown which is not used for assemble?
            if ( criterionValue < tol )
                break;
        }

        // Use the user-defined switching strategy to decide whether to switch linearization and which one to use
        linearizationChanged = this->switchingStrategy_(linearization, nlIts, criterionValue, parameterListGeneral); // Get the next linearization type
        if (linearizationChanged) 
        {
            if (verbose)
                std::cout << "### Switching linearization to " << linearization << " in iteration " << nlIts << std::endl;
            problem.changeAssFELinearization(linearization); // Change linearization in all elements based on chosen strategy (Picard/ Newton) - But only if different from previous one
        }

        problem.assemble(linearization);


        problem.setBoundariesSystem();


        // PRINT INFOS
        // Set the current Nonlinear Step in the Problem class
        problem.setNonlinearIterationStep(nlIts);
        gmresIts += problem.solveAndUpdate( criterion, criterionValue );
        nlIts++;
        if(criterion=="Update"){
            if (verbose)
                std::cout << "### " << linearization << " iteration : " << nlIts << "  residual of update : " << criterionValue << std::endl;
            if ( criterionValue < tol )
                break;
        }

        // ####### end FPI #######
    }

    gmresIts/=nlIts;
    if (verbose)
        std::cout << "### Total " << "nonlinear" << "  iterations : " << nlIts << "  with average gmres its : " << gmresIts << std::endl;
    if ( problem.getParameterList()->sublist("Parameter").get("Cancel MaxNonLinIts",false) ) {
        TEUCHOS_TEST_FOR_EXCEPTION(nlIts == maxNonLinIts ,std::runtime_error,"Maximum nonlinear Iterations reached. Problem might have converged in the last step. Still we cancel here.");
    }

    if (!valuesForExport.is_null()) {
        if (valuesForExport->size() == 2){
            (*valuesForExport)[0] = gmresIts;
            (*valuesForExport)[1] = nlIts;
        }
    }
}




template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveFixedPoint(TimeProblem_Type &problem, double time){
    solveIterative(problem, time, Teuchos::null, false);
}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveNewton(TimeProblem_Type &problem, double time, vec_dbl_ptr_Type valuesForExport){
    solveIterative(problem, time, valuesForExport, true);
}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveIterative(TimeProblem_Type &problem, double time,
                                               vec_dbl_ptr_Type valuesForExport, bool newton){
    problem.setBoundariesRHS(time);
    TEUCHOS_TEST_FOR_EXCEPTION(problem.getRhs()->getNumVectors()!=1, std::logic_error,
                               "We need to change the code for numVectors>1.");
    auto parameters = problem.getParameterList();
    const double tolerance = parameters->sublist("Parameter").get("relNonLinTol", 1.e-6);
    const int maximum = parameters->sublist("Parameter").get("MaxNonLinIts", 10);
    const auto criterion = parameters->sublist("Parameter").get("Criterion", "Residual");
    const bool external = parameters->sublist("Timestepping Parameter").get("Class", "Multistep") == "External";
    const bool recovery = parameters->sublist("Timestepping Parameter").get("Failure recovery", false);
    const auto label = newton ? "Newton" : "Fixed Point";
    lastSolveReport_ = NonlinearSolveReport();
    lastSolveReport_.maximumLinearIterations = configuredLinearIterationLimit(*parameters);
    double initialResidual = 0.;
    double criterionValue = 1.;
    while (lastSolveReport_.nonlinearIterations < maximum) {
        problem.calculateNonLinResidualVec(external ? "external" : "reverse", time);
        if (criterion == "Residual") {
            const double residual = problem.calculateResidualNorm();
            if (lastSolveReport_.nonlinearIterations == 0) initialResidual = residual;
            criterionValue = initialResidual == 0. ? residual : residual / initialResidual;
            if (problem.getVerbose())
                std::cout << "### " << label << " iteration : " << lastSolveReport_.nonlinearIterations
                          << "  relative nonlinear residual : " << criterionValue << std::endl;
            if (!std::isfinite(criterionValue) || criterionValue < tolerance) break;
        }
        if (newton) {
            static const Teuchos::RCP<Teuchos::Time> counter =
                Teuchos::TimeMonitor::getNewCounter("FEDD - NonLinearSolver - Jacobian Assembly");
            Teuchos::TimeMonitor timer(*counter);
            problem.assemble("Newton");
        }
        else problem.combineSystems();
        problem.setBoundariesSystem();
        lastSolveReport_.totalLinearIterations += problem.solveAndUpdate(
            external ? "ResidualAceGen" : criterion, criterionValue);
        ++lastSolveReport_.linearSolveCount;
        ++lastSolveReport_.nonlinearIterations;
        lastSolveReport_.linearSolvesConverged &= problem.lastLinearSolveConverged();
        if (criterion == "Update") {
            if (problem.getVerbose())
                std::cout << "### " << label << " iteration : " << lastSolveReport_.nonlinearIterations
                          << "  residual of update : " << criterionValue << std::endl;
            if (!std::isfinite(criterionValue) || criterionValue < tolerance) break;
        }
        if (recovery && !lastSolveReport_.linearSolvesConverged) break;
    }
    // Check the final permitted update before classifying the iteration limit as failure.
    if (criterion == "Residual" && lastSolveReport_.nonlinearIterations > 0 &&
        lastSolveReport_.nonlinearIterations == maximum) {
        problem.calculateNonLinResidualVec(external ? "external" : "reverse", time);
        const double residual = problem.calculateResidualNorm();
        criterionValue = initialResidual == 0. ? residual : residual / initialResidual;
    }
    lastSolveReport_.finalCriterion = criterionValue;
    int localFinite = std::isfinite(criterionValue) ? 1 : 0;
    for (UN block = 0; block < problem.getSolution()->size(); ++block) {
        const auto data = problem.getSolution()->getBlock(block)->getData(0);
        for (UN row = 0; row < data.size(); ++row)
            if (!std::isfinite(data[row])) localFinite = 0;
    }
    int globalFinite = 0, globalLinear = 0;
    const int localLinear = lastSolveReport_.linearSolvesConverged ? 1 : 0;
    Teuchos::reduceAll(*problem.getComm(), Teuchos::REDUCE_MIN, 1, &localFinite, &globalFinite);
    Teuchos::reduceAll(*problem.getComm(), Teuchos::REDUCE_MIN, 1, &localLinear, &globalLinear);
    lastSolveReport_.finite = globalFinite != 0;
    lastSolveReport_.linearSolvesConverged = globalLinear != 0;
    lastSolveReport_.converged = lastSolveReport_.finite && criterionValue < tolerance;
    nonLinearIts_ = lastSolveReport_.nonlinearIterations;
    if (problem.getVerbose())
        std::cout << "### Total " << label << " iteration : " << nonLinearIts_
                  << "  with average gmres its : " << lastSolveReport_.averageLinearIterations() << std::endl;
    if (!valuesForExport.is_null() && valuesForExport->size() == 2) {
        (*valuesForExport)[0] = lastSolveReport_.averageLinearIterations();
        (*valuesForExport)[1] = nonLinearIts_;
    }
    // The recovery driver preserves the preceding valid state before cancelling.
    if (!recovery && parameters->sublist("Parameter").get("Cancel MaxNonLinIts", false))
        TEUCHOS_TEST_FOR_EXCEPTION(!lastSolveReport_.converged, std::runtime_error,
                                   "Nonlinear solve did not converge within MaxNonLinIts.");
}

template<class SC,class LO,class GO,class NO>
void NonLinearSolver<SC,LO,GO,NO>::solveExtrapolation(TimeProblem<SC,LO,GO,NO> &problem, double time){

    bool verbose = problem.getVerbose();

    problem.assemble("Extrapolation");

    problem.setBoundaries(time); // Setting boundaries to system rhs. The rest of the rhs (e.g. M*u_t) must/should be implemented in DAESolver

    int gmresIts = problem.solve();
    lastSolveReport_ = NonlinearSolveReport();
    lastSolveReport_.converged = lastSolveReport_.linearSolvesConverged = problem.lastLinearSolveConverged();
    lastSolveReport_.linearSolveCount = 1;
    lastSolveReport_.totalLinearIterations = gmresIts;
    lastSolveReport_.maximumLinearIterations = configuredLinearIterationLimit(*problem.getParameterList());

    if (verbose) {
        std::cout << "### GMRES Its : " << gmresIts << std::endl;
    }
}
}
#endif
