#include <iostream>
#include <iomanip>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <cctype>
#include <cstring>
#include "tsplib.h"
#include "island_model.h"

// Known optimal values for common TSPLIB benchmark instances
static double knownOptimal(const std::string& raw_name) {
    // Normalise: lowercase, strip path and extension
    std::string name = raw_name;
    auto slash = name.find_last_of("/\\");
    if (slash != std::string::npos) name = name.substr(slash + 1);
    auto dot = name.rfind('.');
    if (dot != std::string::npos) name = name.substr(0, dot);
    std::transform(name.begin(), name.end(), name.begin(), ::tolower);

    static const std::unordered_map<std::string, double> OPT = {
        // EUC_2D instances
        {"berlin52", 7542},   {"eil51",  426},    {"eil76",    538},
        {"eil101",   629},    {"st70",   675},    {"rat99",   1211},
        {"kroA100", 21282},   {"kroB100", 22141}, {"kroC100", 20749},
        {"kroD100", 21294},   {"kroE100", 22068}, {"lin105",  14379},
        {"pr76",   108159},   {"pr107",  44303},  {"pr124",   59030},
        {"pr136",  96772},    {"pr144",  58537},  {"pr152",   73682},
        {"pr226",  80369},    {"pr264",  49135},  {"pr299",   48191},
        {"pr439", 107217},    {"ch130",   6110},  {"ch150",    6528},
        {"tsp225",  3919},    {"a280",    2579},  {"pcb442",  50778},
        {"rat783",  8806},    {"u1060", 224094},  {"rl1304", 252948},
        // GEO instances
        {"ulysses16", 6859},  {"ulysses22", 7013},{"gr96",   55209},
        {"gr202",  40160},    {"gr666", 294358},
    };

    auto it = OPT.find(name);
    return (it != OPT.end()) ? it->second : -1.0;
}

static void printHelp(const char* prog) {
    std::cout
        << "Usage: " << prog << " <tsp_file> [options]\n\n"
        << "Algorithm selection:\n"
        << "  --algo  <AS|ACS|MMAS>    ACO variant (default: MMAS)\n\n"
        << "Island Model:\n"
        << "  --islands  <N>           Number of parallel islands (default: 1)\n"
        << "  --migrate  <N>           Migration interval in iterations (default: 50)\n\n"
        << "ACO parameters:\n"
        << "  --ants     <N>           Ants per island (default: 20)\n"
        << "  --iter     <N>           Total iterations (default: 500)\n"
        << "  --alpha    <f>           Pheromone exponent (default: 1.0)\n"
        << "  --beta     <f>           Heuristic exponent (default: 2.0)\n"
        << "  --rho      <f>           Evaporation rate   (default: 0.1)\n"
        << "  --Q        <f>           AS deposit const   (default: 1.0)\n"
        << "  --q0       <f>           ACS exploitation prob (default: 0.9)\n"
        << "  --xi       <f>           ACS local update rate (default: 0.1)\n\n"
        << "Misc:\n"
        << "  --optimal  <f>           Known optimal (overrides built-in table)\n"
        << "  --seed     <N>           Base random seed (default: 42)\n"
        << "  --help                   Show this message\n";
}

int main(int argc, char* argv[]) {
    if (argc < 2) { printHelp(argv[0]); return 1; }
    if (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0) {
        printHelp(argv[0]); return 0;
    }

    std::string tsp_file = argv[1];

    IslandModel::Config cfg;
    cfg.aco.n_ants    = 20;
    cfg.aco.max_iter  = 500;
    cfg.aco.alpha     = 1.0;
    cfg.aco.beta      = 2.0;
    cfg.aco.rho       = 0.1;
    cfg.aco.Q         = 1.0;
    cfg.aco.q0        = 0.9;
    cfg.aco.xi        = 0.1;
    cfg.n_islands     = 1;
    cfg.migrate_interval = 70;  // Tuned: best avg gap on 5 TSPLIB instances
    cfg.base_seed     = 42;
    cfg.algo          = AlgoType::MMAS;
    double manual_opt = -1.0;

    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if ((a == "--algo") && i+1 < argc) {
            std::string v = argv[++i];
            if      (v == "AS")   cfg.algo = AlgoType::AS;
            else if (v == "ACS")  cfg.algo = AlgoType::ACS;
            else if (v == "MMAS") cfg.algo = AlgoType::MMAS;
            else { std::cerr << "Unknown algo: " << v << "\n"; return 1; }
        }
        else if (a == "--islands" && i+1 < argc) cfg.n_islands           = std::stoi(argv[++i]);
        else if (a == "--migrate" && i+1 < argc) cfg.migrate_interval     = std::stoi(argv[++i]);
        else if (a == "--ants"   && i+1 < argc) cfg.aco.n_ants           = std::stoi(argv[++i]);
        else if (a == "--iter"   && i+1 < argc) cfg.aco.max_iter         = std::stoi(argv[++i]);
        else if (a == "--alpha"  && i+1 < argc) cfg.aco.alpha            = std::stod(argv[++i]);
        else if (a == "--beta"   && i+1 < argc) cfg.aco.beta             = std::stod(argv[++i]);
        else if (a == "--rho"    && i+1 < argc) cfg.aco.rho              = std::stod(argv[++i]);
        else if (a == "--Q"      && i+1 < argc) cfg.aco.Q                = std::stod(argv[++i]);
        else if (a == "--q0"     && i+1 < argc) cfg.aco.q0               = std::stod(argv[++i]);
        else if (a == "--xi"     && i+1 < argc) cfg.aco.xi               = std::stod(argv[++i]);
        else if (a == "--optimal"&& i+1 < argc) manual_opt               = std::stod(argv[++i]);
        else if (a == "--seed"   && i+1 < argc) cfg.base_seed            = std::stoul(argv[++i]);
        else { std::cerr << "Unknown option: " << a << "\n"; return 1; }
    }

    // Load TSPLIB instance
    TSPInstance inst;
    try { inst = TSPInstance::load(tsp_file); }
    catch (const std::exception& e) {
        std::cerr << "Error loading instance: " << e.what() << "\n";
        return 1;
    }

    double opt = (manual_opt > 0) ? manual_opt : knownOptimal(inst.name.empty() ? tsp_file : inst.name);

    std::string algo_str =
        (cfg.algo == AlgoType::AS) ? "AS" : (cfg.algo == AlgoType::ACS) ? "ACS" : "MMAS";

    // Print experiment header
    std::cout << std::string(55, '=') << "\n"
              << "  Instance  : " << inst.name << " (" << inst.n << " cities)\n"
              << "  Algorithm : " << algo_str << "\n"
              << "  Islands   : " << cfg.n_islands << "\n"
              << "  Ants/isl  : " << cfg.aco.n_ants << "\n"
              << "  Iterations: " << cfg.aco.max_iter << "\n"
              << "  alpha=" << cfg.aco.alpha
              << "  beta=" << cfg.aco.beta
              << "  rho=" << cfg.aco.rho << "\n";
    if (cfg.algo == AlgoType::ACS)
        std::cout << "  q0=" << cfg.aco.q0 << "  xi=" << cfg.aco.xi << "\n";
    if (opt > 0)
        std::cout << "  Optimal   : " << std::fixed << std::setprecision(0) << opt << "\n";
    std::cout << std::string(55, '-') << "\n";

    // Run
    IslandModel::Result res = IslandModel::run(inst.dist, cfg);

    // Print results
    std::cout << std::fixed;
    std::cout << "  Best tour : " << std::setprecision(2) << res.best_length << "\n"
              << "  Time      : " << std::setprecision(3) << res.elapsed_sec << " s\n";

    if (opt > 0) {
        double gap = (res.best_length - opt) / opt * 100.0;
        std::cout << "  Gap       : " << std::setprecision(4) << gap << " %\n";
    }
    std::cout << std::string(55, '=') << "\n";

    return 0;
}
