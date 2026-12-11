#include "core/simulator.hpp"
#include "core/registry.hpp"
#include "utils/logger.hpp"

namespace combustion {

class DummySimulator : public Simulator {
public:
    std::string name() const override { return "dummy"; }
    std::string description() const override { return "Módulo de prueba para validar la arquitectura."; }
    
    json default_parameters() const override {
        json j;
        j["mensaje"] = "Hola desde el módulo dummy";
        j["valor_prueba"] = 42;
        return j;
    }
    
    bool validate(const json& config, std::string& error) const override {
        if (!config.contains("mensaje")) {
            error = "Falta el parámetro 'mensaje'";
            return false;
        }
        return true;
    }
    
    SimulationResult run(const SimulationConfig& config) override {
        Logger::setContext("DUMMY");
        SimulationResult result;
        
        try {
            LOG_INF("Iniciando simulación dummy...");
            LOG_INF("Mensaje recibido: ") << config.parameters["mensaje"].get<std::string>();
            
            result.success = true;
            result.data["status"] = "OK";
            result.data["eco"] = config.parameters["mensaje"];
            result.outputs_for_next_module["dummy_passed"] = true;
            
            LOG_INF("Simulación dummy completada exitosamente.");
        } catch (const std::exception& e) {
            LOG_ERR(std::string("Excepción: ") + e.what());
            result.success = false;
            result.error_message = e.what();
        }
        
        Logger::setContext("SISTEMA");
        return result;
    }
};

REGISTER_SIMULATOR("dummy", DummySimulator)

} // namespace combustion
