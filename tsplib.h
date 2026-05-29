#pragma once
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <cctype>

// ---- distance helpers (free functions, avoid private-static / lambda UB under -O2) ----

inline double tsp_euc2d(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2, dy = y1 - y2;
    return std::floor(std::sqrt(dx*dx + dy*dy) + 0.5);
}

inline double tsp_geo_torad(double deg) {
    const double PI = 3.141592653589793;
    int d = (int)deg;
    double m = deg - d;
    return PI * (d + 5.0 * m / 3.0) / 180.0;
}

inline double tsp_geodist(double lat1, double lon1, double lat2, double lon2) {
    const double RRR = 6378.388;
    double lt1 = tsp_geo_torad(lat1), lg1 = tsp_geo_torad(lon1);
    double lt2 = tsp_geo_torad(lat2), lg2 = tsp_geo_torad(lon2);
    double q1 = std::cos(lg1 - lg2);
    double q2 = std::cos(lt1 - lt2);
    double q3 = std::cos(lt1 + lt2);
    return std::floor(RRR * std::acos(0.5 * ((1+q1)*q2 - (1-q1)*q3)) + 1.0);
}

inline double tsp_attdist(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2, dy = y1 - y2;
    double r = std::sqrt((dx*dx + dy*dy) / 10.0);
    int t = (int)(r + 0.5);
    return (t < r) ? (double)(t + 1) : (double)t;
}

// ---- TSPInstance ----

struct TSPInstance {
    std::string name;
    int n = 0;
    std::vector<std::vector<double>> dist;

    static TSPInstance load(const std::string& filename) {
        std::ifstream f(filename);
        if (!f) throw std::runtime_error("Cannot open: " + filename);

        TSPInstance inst;
        std::string edge_type = "EUC_2D";
        std::vector<double> xs, ys;
        bool in_coords = false;
        std::string line;

        while (std::getline(f, line)) {
            // Strip CR and trailing spaces
            while (!line.empty() && (line.back() == '\r' || line.back() == ' '))
                line.pop_back();

            if (line == "NODE_COORD_SECTION") { in_coords = true; continue; }
            if (line == "EOF" || line == "TOUR_SECTION") break;

            if (in_coords) {
                std::istringstream ss(line);
                int idx; double x, y;
                if (ss >> idx >> x >> y) { xs.push_back(x); ys.push_back(y); }
            } else {
                std::size_t colon = line.find(':');
                if (colon == std::string::npos) continue;
                std::string key = line.substr(0, colon);
                std::string val = line.substr(colon + 1);
                while (!key.empty() && key.back() == ' ') key.pop_back();
                while (!val.empty() && val.front() == ' ') val = val.substr(1);

                if (key.find("NAME") != std::string::npos)
                    inst.name = val;
                else if (key.find("DIMENSION") != std::string::npos)
                    inst.n = std::stoi(val);
                else if (key.find("EDGE_WEIGHT_TYPE") != std::string::npos)
                    edge_type = val;
            }
        }

        inst.n = (int)xs.size();
        inst.dist.assign(inst.n, std::vector<double>(inst.n, 0.0));

        for (int i = 0; i < inst.n; i++) {
            for (int j = 0; j < inst.n; j++) {
                if (i == j) continue;
                if (edge_type == "GEO")
                    inst.dist[i][j] = tsp_geodist(xs[i], ys[i], xs[j], ys[j]);
                else if (edge_type == "ATT")
                    inst.dist[i][j] = tsp_attdist(xs[i], ys[i], xs[j], ys[j]);
                else
                    inst.dist[i][j] = tsp_euc2d(xs[i], ys[i], xs[j], ys[j]);
            }
        }
        return inst;
    }
};
