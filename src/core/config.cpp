#include "core/config.hpp"
#include <fstream>
#include <yaml-cpp/yaml.h>

namespace combustion {

SimulationConfig ConfigLoader::load(const std::string& file_path, const std::map<std::string, std::string>& overrides) {
    json params;
    
    if (!file_path.empty() && std::filesystem::exists(file_path)) {
        try {
            YAML::Node yaml = YAML::LoadFile(file_path);
            std::string yaml_str = YAML::Dump(yaml);
            params = json::parse(yaml_str);
        } catch (const std::exception& e) {
            throw std::runtime_error("Error al parsear YAML: " + std::string(e.what()));
        }
    } else {
        params = json::object();
    }
    
    // Aplicar overrides de la línea de comandos (formato clave: "a.b.c", valor: "123")
    for (const auto& [key, value] : overrides) {
        // Nota: implementación simplificada de override. 
        // Para anidación profunda se requeriría un parser de JSON pointer.
        params[key] = value; 
    }
    
    return SimulationConfig{params, json::object()};
}

} // namespace combustion
