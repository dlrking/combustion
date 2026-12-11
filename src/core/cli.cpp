#include "core/cli.hpp"
#include <iostream>

namespace combustion {

CliParser CliParser::parse(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            options_.help = true;
        } else if (arg == "--config" && i + 1 < argc) {
            options_.config_file = argv[++i];
        } else if (arg == "--output" && i + 1 < argc) {
            options_.output_dir = argv[++i];
        } else if (arg == "--param" && i + 2 < argc) {
            options_.overrides[argv[++i]] = argv[++i];
        } else if (arg == "--verbose" || arg == "-v") {
            options_.verbose = true;
        } else if (arg[0] != '-') {
            if (options_.command.empty()) {
                options_.command = arg;
            }
        }
    }
    
    if (options_.output_dir.empty()) {
        options_.output_dir = "output";
    }
    
    return *this;
}

void CliParser::print_help(const std::vector<std::string>& available) const {
    std::cout << "Uso: combustion <comando> [opciones]\n\n";
    std::cout << "Comandos disponibles:\n";
    for (const auto& cmd : available) {
        std::cout << "  " << cmd << "\n";
    }
    std::cout << "\nOpciones:\n";
    std::cout << "  --config <archivo>  Archivo YAML de configuración\n";
    std::cout << "  --output <directorio> Directorio de salida (default: output)\n";
    std::cout << "  --param <clave> <valor> Sobrescribir parámetro\n";
    std::cout << "  --help, -h            Mostrar esta ayuda\n";
}

} // namespace combustion
