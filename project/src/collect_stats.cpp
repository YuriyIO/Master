#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

struct Entry {
    int parts;
    std::string content;
};

static std::string strip_leading_parts_header(const std::string& s) {
    size_t line_end = s.find('\n');
    std::string first_line = (line_end == std::string::npos)
                                 ? s
                                 : s.substr(0, line_end);

    static const std::regex re(R"(^\s*=+\s*Parts:\s*\d+\s*=+\s*$)",
                               std::regex::icase);
    if (std::regex_match(first_line, re)) {
        if (line_end == std::string::npos) return "";
        return s.substr(line_end + 1);
    }
    return s;
}

static std::string read_file(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    if (!in) {
        throw std::runtime_error("cannot open file: " + p.string());
    }
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

static void write_file(const fs::path& p, const std::string& data) {
    std::ofstream out(p, std::ios::binary);
    if (!out) {
        throw std::runtime_error("cannot write file: " + p.string());
    }
    out.write(data.data(), static_cast<std::streamsize>(data.size()));
}

static bool parse_parts(const std::string& dirname,
                        const std::string& prefix,
                        int& out_parts) {
    if (dirname.size() <= prefix.size()) return false;
    if (dirname.compare(0, prefix.size(), prefix) != 0) return false;

    std::string suffix = dirname.substr(prefix.size());
    if (suffix.empty()) return false;

    for (char c : suffix) {
        if (!std::isdigit(static_cast<unsigned char>(c))) return false;
    }

    try {
        out_parts = std::stoi(suffix);
    } catch (...) {
        return false;
    }
    return true;
}

static std::string trim_newlines(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && (s[b] == '\n' || s[b] == '\r')) ++b;
    while (e > b && (s[e - 1] == '\n' || s[e - 1] == '\r')) --e;
    return s.substr(b, e - b);
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <matrix_name>\n";
        std::cerr << "Example: " << argv[0]
                  << " channel_500x100x100_b050\n";
        return 1;
    }

    const std::string matrix = argv[1];
    const std::string prefix = "Partitions_" + matrix + "_";

    std::error_code ec;
    fs::path cwd = fs::current_path(ec);
    if (ec) {
        std::cerr << "Error: cannot get current directory: "
                  << ec.message() << "\n";
        return 1;
    }

    std::vector<Entry> entries;

    for (auto it = fs::directory_iterator(cwd, ec);
         !ec && it != fs::directory_iterator(); it.increment(ec)) {
        const auto& de = *it;
        if (!de.is_directory()) continue;

        const std::string dirname = de.path().filename().string();
        int parts = 0;
        if (!parse_parts(dirname, prefix, parts)) {
            continue;
        }

        fs::path stats_path =
            de.path() / (matrix + "_stats.txt");

        if (!fs::is_regular_file(stats_path, ec) || ec) {
            std::cerr << "Warning: " << stats_path.string()
                      << " not found, skipping\n";
            ec.clear();
            continue;
        }

        std::string content;
        try {
            content = read_file(stats_path);
        } catch (const std::exception& ex) {
            std::cerr << "Warning: " << ex.what() << ", skipping\n";
            continue;
        }

        content = strip_leading_parts_header(content);
        content = trim_newlines(content);
        content.push_back('\n');

        entries.push_back({parts, std::move(content)});
    }

    if (ec) {
        std::cerr << "Warning: directory iteration error: "
                  << ec.message() << "\n";
    }

    if (entries.empty()) {
        std::cerr << "No valid stats files found.\n";
        return 2;
    }

    std::sort(entries.begin(), entries.end(),
              [](const Entry& a, const Entry& b) {
                  return a.parts < b.parts;
              });

    std::ostringstream out;
    for (size_t i = 0; i < entries.size(); ++i) {
        if (i > 0) out << "\n\n\n";
        out << "==================== Parts: " << entries[i].parts
            << " ====================\n";
        out << entries[i].content;
    }

    const std::string out_name = matrix + "_result.txt";
    try {
        write_file(cwd / out_name, out.str());
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 3;
    }

    std::cout << "Wrote " << out_name << " (" << entries.size()
              << " sections:";
    for (size_t i = 0; i < entries.size(); ++i) {
        std::cout << (i == 0 ? " " : ", ") << entries[i].parts;
    }
    std::cout << ")\n";

    return 0;
}