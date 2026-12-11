#pragma once
#include <string>
#include <vector>
#include <map>

namespace combustion {

struct CliOptions {
    std::string command;
    std::string config_file;
    std::string output_dir;
    std::map<std::string, std::string> overrides;
    bool verbose = false;
    bool help = false;
};

class CliParser {
public:
    CliParser parse(int argc, char** argv);
    void print_help(const std::vector<std::string>& available) const;
    const CliOptions& options() const { return options_; }

private:
    CliOptions options_;
};

} // namespace combustion
