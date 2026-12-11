#pragma once
#include <string>
#include <memory>
#include <nlohmann/json.hpp>

namespace combustion {

using json = nlohmann::json;

struct SimulationResult {
    bool success;
    std::string error_message;
    json data;
    json outputs_for_next_module;
};

struct SimulationConfig {
    json parameters;
    json inputs_from_previous_module;
};

class Simulator {
public:
    virtual ~Simulator() = default;
    virtual std::string name() const = 0;
    virtual std::string description() const = 0;
    virtual SimulationResult run(const SimulationConfig& config) = 0;
    virtual json default_parameters() const = 0;
    virtual bool validate(const json& config, std::string& error) const = 0;
};

using SimulatorFactory = std::function<std::unique_ptr<Simulator>()>;

} // namespace combustion
