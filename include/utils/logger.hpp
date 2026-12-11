#pragma once
#include <string>
#include <sstream>
#include <iostream>

// INSTRUCCIÓN: Ajusta esta ruta a la ubicación real de tu escriba.h
// Por ahora, usamos un fallback si no se encuentra, para que compile el esqueleto.
#ifdef HAVE_ESCRIBA
#include "escriba.h"
#else
// Fallback mínimo para que el esqueleto compile sin tu Escriba real aún
enum class NivelDeRegistro { DEPURACION, INFORMACION, ADVERTENCIA, ERROR };
class Escriba {
public:
    static Escriba& obtenerInstancia() { static Escriba i; return i; }
    void escribirBorrador(const std::string&, NivelDeRegistro, const std::string&, const std::string& msg) {
        // Fallback: solo imprime en consola
        std::cout << "[LOG] " << msg << std::endl;
    }
};
#endif

namespace combustion {

class Logger {
public:
    static void setContext(const std::string& context) { current_context_ = context; }
    static std::string getContext() { return current_context_; }

    #define LOG_INF(msg) Escriba::obtenerInstancia().escribirBorrador(Logger::getContext(), NivelDeRegistro::INFORMACION, __func__, msg)
    #define LOG_ADV(msg) Escriba::obtenerInstancia().escribirBorrador(Logger::getContext(), NivelDeRegistro::ADVERTENCIA, __func__, msg)
    #define LOG_ERR(msg) Escriba::obtenerInstancia().escribirBorrador(Logger::getContext(), NivelDeRegistro::ERROR, __func__, msg)
    
    #ifndef NDEBUG
        #define LOG_DEP(msg) Escriba::obtenerInstancia().escribirBorrador(Logger::getContext(), NivelDeRegistro::DEPURACION, __func__, msg)
    #else
        #define LOG_DEP(msg)
    #endif

    class Stream {
    public:
        Stream(NivelDeRegistro level) : level_(level) {}
        ~Stream() {
            Escriba::obtenerInstancia().escribirBorrador(Logger::getContext(), level_, "StreamLog", ss_.str());
        }
        template<typename T>
        Stream& operator<<(const T& value) {
            ss_ << value;
            return *this;
        }
    private:
        std::stringstream ss_;
        NivelDeRegistro level_;
    };

    static Stream infoStream() { return Stream(NivelDeRegistro::INFORMACION); }
    static Stream warnStream() { return Stream(NivelDeRegistro::ADVERTENCIA); }
    static Stream errorStream() { return Stream(NivelDeRegistro::ERROR); }

private:
    static thread_local std::string current_context_;
};

} // namespace combustion
