#include "Core/include/SimulationApp.h"
#include "Utils/include/PetscGuard.h"
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc > 1 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::cout << "PhaseFieldFerro - Moteur de simulation element fini ferroelectrique & fracture\n"
                  << "Usage: PhaseFieldFerro [options] [config.toml]\n\n"
                  << "Arguments:\n"
                  << "  config.toml      Chemin vers le fichier de configuration TOML (defaut: ../input/config.toml)\n\n"
                  << "Options:\n"
                  << "  -h, --help       Affiche ce message d'aide et quitte\n";
        return EXIT_SUCCESS;
    }

    // Initialisation RAII (S'occupe de Initialize/Finalize automatiquement pour PETSc)
    PetscGuard petsc_guard(argc, argv);

    // Mode Production
    try {
        SimulationApp app(argc, argv);
        app.setup();
        app.run();
    } catch (const std::exception& e) {
        std::cerr << "[ERREUR FATALE] " << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
