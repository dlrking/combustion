#pragma once
#include "core/simulator.hpp"
#include <map>
#include <vector>

namespace combustion {

class Registry {
public:
    static Registry& instance();
    void register_simulator(const std::string& name, SimulatorFactory factory);
    std::unique_ptr<Simulator> create(const std::string& name) const;
    std::vector<std::string> available_simulators() const;
    bool has(const std::string& name) const;

private:
    std::map<std::string, SimulatorFactory> factories_;
};

#define REGISTER_SIMULATOR(name, cls) \
    namespace { \
        struct cls##_registrar { \
            cls##_registrar() { \
                Registry::instance().register_simulator( \
                    name, []() { return std::make_unique<cls>(); }); \
            } \
        } cls##_registrar_instance; \
    }

} // namespace combustion
