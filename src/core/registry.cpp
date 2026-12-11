#include "core/registry.hpp"

namespace combustion {

Registry& Registry::instance() {
    static Registry instance;
    return instance;
}

void Registry::register_simulator(const std::string& name, SimulatorFactory factory) {
    factories_[name] = std::move(factory);
}

std::unique_ptr<Simulator> Registry::create(const std::string& name) const {
    auto it = factories_.find(name);
    if (it == factories_.end()) {
        throw std::runtime_error("Módulo no registrado: " + name);
    }
    return it->second();
}

std::vector<std::string> Registry::available_simulators() const {
    std::vector<std::string> names;
    for (const auto& pair : factories_) {
        names.push_back(pair.first);
    }
    return names;
}

bool Registry::has(const std::string& name) const {
    return factories_.find(name) != factories_.end();
}

} // namespace combustion
