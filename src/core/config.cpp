#include "core/config.hpp"
#include <fstream>
#include <yaml-cpp/yaml.h>

namespace combustion {

// Conversion recursiva YAML -> nlohmann::json. (YAML::Dump no produce JSON
// valido para scalares anidados; hay que recorrer el arbol.)
static json yaml_to_json(const YAML::Node& node) {
    using namespace YAML;
    switch (node.Type()) {
        case NodeType::Scalar: {
            const std::string& s = node.Scalar();
            // null
            if (s.empty() || s == "~" || s == "null" || s == "Null" || s == "NULL")
                return json();
            // bool
            if (s == "true" || s == "True" || s == "TRUE") return true;
            if (s == "false"|| s == "False"|| s == "FALSE") return false;
            // numeros
            try { size_t p1=0, p2=0;
                  long long i = std::stoll(s, &p1);
                  if (p1 == s.size()) return i;
                  double d = std::stod(s, &p2);
                  if (p2 == s.size()) return d;
            } catch (...) {}
            return s;
        }
        case NodeType::Sequence: {
            json arr = json::array();
            for (const auto& item : node) arr.push_back(yaml_to_json(item));
            return arr;
        }
        case NodeType::Map: {
            json obj = json::object();
            for (YAML::const_iterator it = node.begin(); it != node.end(); ++it)
                obj[it->first.as<std::string>()] = yaml_to_json(it->second);
            return obj;
        }
        default:
            return json();
    }
}

SimulationConfig ConfigLoader::load(const std::string& file_path, const std::map<std::string, std::string>& overrides) {
    json params;
    
    if (!file_path.empty() && std::filesystem::exists(file_path)) {
        try {
            YAML::Node yaml = YAML::LoadFile(file_path);
            params = yaml_to_json(yaml);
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
