#pragma once
#include "core/simulator.hpp"
#include <string>
#include <map>

namespace combustion {

class ConfigLoader {
public:
    static SimulationConfig load(const std::string& file_path, const std::map<std::string, std::string>& overrides);
};

} // namespace combustion
