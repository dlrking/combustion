cmake_minimum_required(VERSION 3.16)
project(CombustionCpp VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON) # Para soporte de IDEs como VS Code/CLion

# Encontrar dependencias (asumiendo que el entorno conda combustion_cpp está activo)
find_package(yaml-cpp REQUIRED)
find_package(nlohmann_json REQUIRED)

# Incluir directorios de cabeceras
include_directories(${CMAKE_SOURCE_DIR}/include)

# Archivos fuente del núcleo
set(CORE_SRCS
    src/core/registry.cpp
    src/core/config.cpp
    src/core/cli.cpp
    src/utils/logger.cpp
)

# Archivos fuente de los módulos
set(MODULE_SRCS
    src/modules/dummy.cpp
    src/fuel/fuel_db.cpp
    src/gasifier/gasifier_0d.cpp
)

# Ejecutable principal
add_executable(combustion src/main.cpp ${CORE_SRCS} ${MODULE_SRCS})

# Enlazar dependencias
target_link_libraries(combustion PRIVATE
    yaml-cpp
    nlohmann_json::nlohmann_json
)

# Copiar carpeta de configuración al directorio de build (opcional pero útil)
file(COPY ${CMAKE_SOURCE_DIR}/config DESTINATION ${CMAKE_BINARY_DIR})
