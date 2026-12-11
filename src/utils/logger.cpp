#include "utils/logger.hpp"

namespace combustion {

thread_local std::string Logger::current_context_ = "SISTEMA";

} // namespace combustion
