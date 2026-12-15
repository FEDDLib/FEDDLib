#include "feddlib/problems/abstract/Problem.hpp"
#include "feddlib/core/General/DefaultTypeDefs.hpp"
#include <Tpetra_Core.hpp>
#include <Teuchos_CommHelpers.hpp>
#include <iostream>

namespace {
using Base = FEDD::Problem<default_sc, default_lo, default_go, default_no>;

// No mesh or solve is needed: the defect was a side effect of diagnostic output.
class DiagnosticProblem : public Base {
public:
    DiagnosticProblem(ParameterListPtr_Type& parameters, CommConstPtr_Type comm)
        : Base(parameters, comm) { dim_ = 2; }
    void info() override {}
    void getValuesOfInterest(FEDD::vec_dbl_Type&) override {}
    void computeValuesOfInterestAndExport() override {}
    void assemble(std::string) const override {}
};
}

int main(int argc, char* argv[])
{
    Tpetra::ScopeGuard guard(&argc, &argv);
    auto comm = Tpetra::getDefaultComm();
    auto parameters = Teuchos::rcp(new Teuchos::ParameterList());
    parameters->sublist("Parameter").set("Model", "Laplace");
    const Teuchos::ParameterList original(*parameters);
    DiagnosticProblem problem(parameters, comm);

    int failures = 0;
    for (bool full : {false, true}) {
        problem.infoParameter(full, "Geometry");
        if (!Teuchos::haveSameValues(*parameters, original)) {
            ++failures;
            std::cerr << "Rank " << comm->getRank()
                      << ": infoParameter changed the live configuration (full=" << full << ").\n";
        }
    }
    // These are the defaults used later by Geometry::assemble. Printing must
    // leave them available on every rank, including the rank that prints.
    auto& geometry = parameters->sublist("Parameter");
    if (geometry.get("Distance Laplace", 0.03) != 0.03 ||
        geometry.get("Coefficient Laplace", 1000.) != 1000.)
        ++failures;
    int globalFailures = 0;
    Teuchos::reduceAll(*comm, Teuchos::REDUCE_SUM, 1, &failures, &globalFailures);
    return globalFailures == 0 ? 0 : 1;
}
