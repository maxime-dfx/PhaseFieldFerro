#include "Tests/include/TestFramework.h"
#include "Utils/include/PetscGuard.h"
#include <cstdlib>

int main(int argc, char* argv[]) {
    // Initialisation RAII (S'occupe de Initialize/Finalize automatiquement pour PETSc)
    PetscGuard petsc_guard(argc, argv);

    int failures = Testing::run_all(argc, argv);
    return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
