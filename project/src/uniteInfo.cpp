#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <filesystem>
#include <iomanip>
#include <algorithm>
#include <sstream>
#include <regex>

namespace fs = std::filesystem;

struct DetailStats {
    std::string avg = "N/A", min = "N/A", max = "N/A", diff = "N/A", avg_dev = "N/A", std_dev = "N/A";

    std::string toString() const {
        if (avg == "N/A") return "N/A";
        std::ostringstream ss;
        ss << std::right
           << "avg: "       << std::setw(8) << avg
           << "  min: "     << std::setw(6) << min
           << "  max: "     << std::setw(6) << max
           << "  diff: "    << std::setw(8) << diff
           << "  avg_dev: " << std::setw(8) << avg_dev
           << "  std_dev: " << std::setw(8) << std_dev;
        return ss.str();
    }
};

struct PartitionReport {
    std::string reportTitle;
    std::string baseTitle;
    int libraryRank;
    int imbalance = 0;
    std::string edgeCut = "N/A";
    std::string depth = "N/A";
    std::string noVertexParts = "N/A"; 
    std::string timeTotal = "N/A";
    std::string timeSolve = "N/A";
    
    std::map<std::string, DetailStats> details;
};

int extractImbalance(const std::string& fname) {
    static const std::regex re(R"(imbalance_(\d+))");
    std::smatch m;
    if (std::regex_search(fname, m, re)) return std::stoi(m[1]);
    return 0;
}

std::string stripImbalance(const std::string& title) {
    static const std::regex re(R"(\s*imbalance\s+\d+\s*$)");
    return std::regex_replace(title, re, "");
}

int getLibraryPriority(const std::string& title) {
    if (title.find("ParHIP") != std::string::npos)    return 1;
    if (title.find("dKaMinPar") != std::string::npos) return 2;
    if (title.find("ParMETIS") != std::string::npos)  return 3;
    if (title.find("PT-SCOTCH") != std::string::npos) return 4;
    if (title.find("Zoltan2") != std::string::npos)   return 6;
    if (title.find("Zoltan") != std::string::npos)    return 5;
    return 99;
}

std::string trim(const std::string& s) {
    size_t first = s.find_first_not_of(" = \t\r\n");
    if (first == std::string::npos) return "";
    size_t last = s.find_last_not_of(" = \t\r\n");
    return s.substr(first, (last - first + 1));
}

std::string extractValue(const std::string& line, const std::string& key) {
    size_t pos = line.find(key);
    if (pos == std::string::npos) return "N/A";
    std::string sub = line.substr(pos + key.length());
    std::stringstream ss(sub);
    std::string val;
    ss >> val;
    return val;
}

void parseLineToDetail(const std::string& line, DetailStats& d) {
    d.avg     = extractValue(line, "avg:");
    d.min     = extractValue(line, "min:");
    d.max     = extractValue(line, "max:");
    d.diff    = extractValue(line, "diff:");
    d.avg_dev = extractValue(line, "avg_dev:");
    d.std_dev = extractValue(line, "std_dev:");
}

int main(int argc, char* argv[]) {
    if (argc < 2) return 1;

    std::string folderPath = argv[1];
    std::vector<PartitionReport> reports;
    std::string fileName;

    for (const auto& entry : fs::directory_iterator(folderPath)) {
        if (entry.is_regular_file() && entry.path().filename().string().find("_info") != std::string::npos) {
            std::ifstream file(entry.path());
            if (!file.is_open()) continue;

            std::string fname = entry.path().filename().string();
            PartitionReport rep;
            rep.imbalance = extractImbalance(fname);
            std::string line;
            while (std::getline(file, line)) {
                if (line.find("PARTITION REPORT:") != std::string::npos) {
                    rep.reportTitle = trim(line.substr(line.find(":") + 1));
                }
                else if (line.find("File:") != std::string::npos) {
                    std::string value = trim(line.substr(line.find(":") + 1));
                    fileName = std::filesystem::path(value).stem().string();
                }
                else if (line.find("Edge Cut:") != std::string::npos) rep.edgeCut = extractValue(line, "Edge Cut:");
                else if (line.find("Empty Parts:") != std::string::npos) rep.noVertexParts = extractValue(line, "Empty Parts:");
                else if (line.find("Time Total (sec):") != std::string::npos) rep.timeTotal = extractValue(line, "Time Total (sec):");
                else if (line.find("Time Solve Only (sec):") != std::string::npos) rep.timeSolve = extractValue(line, "Time Solve Only (sec):");
                else if (line.find("Vertices:") != std::string::npos) parseLineToDetail(line, rep.details["Vertices"]);
                else if (line.find("Edges:") != std::string::npos) parseLineToDetail(line, rep.details["Edges"]);
                else if (line.find("Boundary:") != std::string::npos) parseLineToDetail(line, rep.details["Boundary"]);
                else if (line.find("Neighbors:") != std::string::npos) parseLineToDetail(line, rep.details["Neighbors"]);
                else if (line.find("Comps:") != std::string::npos) parseLineToDetail(line, rep.details["Comps"]);
                else if (line.find("Depth:") != std::string::npos) rep.depth = extractValue(line, "Depth:"); 
            }
            rep.baseTitle = stripImbalance(rep.reportTitle);
            rep.libraryRank = getLibraryPriority(rep.reportTitle);
            reports.push_back(rep);
        }
    }

    std::sort(reports.begin(), reports.end(),
    [](const PartitionReport& a, const PartitionReport& b) {
        if (a.libraryRank != b.libraryRank) return a.libraryRank < b.libraryRank;
        if (a.baseTitle   != b.baseTitle)   return a.baseTitle   < b.baseTitle;
        return a.imbalance < b.imbalance;
    });
 
    fs::path outPath = fs::path(folderPath) / (fileName + "_stats.txt");
    std::ofstream out(outPath);
    if (!out.is_open()) return 1;

    std::vector<std::pair<std::string, std::string>> allMetrics = {
        {"Edge Cut", "edge_cut"},
        {"Empty Parts", "no_vertex_parts"}, 
        {"Boundary", "detail"},
        {"Neighbors", "detail"},
        {"Comps", "detail"},
        {"Depth", "depth_single"},   
        {"Vertices", "detail"},
        {"Edges", "detail"},
        {"Time: Total, Solve Only (sec)", "time_combined"}
    };

    auto isZoltan2 = [](const PartitionReport& r) {
        return r.reportTitle.find("Zoltan2") != std::string::npos;
    };


    for (const auto& m : allMetrics) {
        out << "==================== " << m.first << " ====================\n";

        for (size_t i = 0; i < reports.size(); ++i) {
            if (i > 0) {
                const auto& cur  = reports[i];
                const auto& prev = reports[i-1];

                bool rankChanged = cur.libraryRank != prev.libraryRank;
                bool titleChanged = cur.baseTitle  != prev.baseTitle;

                bool needBlank = rankChanged || (titleChanged && !isZoltan2(cur));

                if (needBlank) out << "\n";
            }

            std::string displayTitle = reports[i].baseTitle;
            if (reports[i].imbalance > 0)
                displayTitle += " imbalance " + std::to_string(reports[i].imbalance);

            out << std::left << std::setw(50) << displayTitle << ": ";

            if (m.second == "edge_cut") {
                out << reports[i].edgeCut;
            } else if (m.second == "no_vertex_parts") {
                out << reports[i].noVertexParts;
            } else if (m.second == "depth_single") {
                out << reports[i].depth;
            } else if (m.second == "time_combined") {
                out << reports[i].timeTotal << ", " << reports[i].timeSolve;
            } else {
                out << reports[i].details[m.first].toString();
            }
            out << "\n";
        }
        out << "\n\n";
    }

    out.close();
    return 0;
}