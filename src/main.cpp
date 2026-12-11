#include "core/cli.hpp"
#include "core/config.hpp"
#include "core/registry.hpp"
#include "utils/logger.hpp"
#include <iostream>
#include <filesystem>
#include <fstream>

int main(int argc, char** argv) {
    using namespace combustion;
    
    try {
        auto cli = CliParser{}.parse(argc, argv);
        const auto& opts = cli.options();
        
        if (opts.help) {
            cli.print_help(Registry::instance().available_simulators());
            return 0;
        }
        
        if (opts.command == "list") {
            std::cout << "Módulos disponibles:\n";
            for (const auto& name : Registry::instance().available_simulators()) {
                auto sim = Registry::instance().create(name);
                std::cout << "  - " << name << ": " << sim->description() << "\n";
            }
            return 0;
        }
        
        if (opts.command.empty()) {
            std::cerr << "Error: no se especificó un comando. Usa --help.\n";
            return 1;
        }
        
        auto config = ConfigLoader::load(opts.config_file, opts.overrides);
        
        if (!Registry::instance().has(opts.command)) {
            std::cerr << "Error: módulo '" << opts.command << "' no existe.\n";
            return 1;
        }
        
        auto simulator = Registry::instance().create(opts.command);
        Logger::setContext(simulator->name());
        
        std::string validation_error;
        if (!simulator->validate(config.parameters, validation_error)) {
            std::cerr << "Error de validación: " << validation_error << "\n";
            return 1;
        }
        
        std::cout << "[INFO] Ejecutando módulo: " << simulator->name() << "\n";
        SimulationConfig sim_config{config.parameters, json{}};
        auto result = simulator->run(sim_config);
        
        if (!result.success) {
            std::cerr << "[ERROR] Fallo en simulación: " << result.error_message << "\n";
            return 1;
        }
        
        std::filesystem::create_directories(opts.output_dir);
        auto output_path = std::filesystem::path(opts.output_dir) / (opts.command + "_result.json");
        std::ofstream out(output_path);
        out << result.data.dump(4); // JSON con indentación de 4 espacios
        std::cout << "[INFO] Resultados guardados en: " << output_path.string() << "\n";
        
        return 0;
        
    } catch (const std::exception& e) {
        std::cerr << "[ERROR] Excepción fatal: " << e.what() << "\n";
        return 1;
    }
}
