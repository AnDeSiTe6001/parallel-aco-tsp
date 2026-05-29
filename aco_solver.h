#pragma once
#include <vector>
#include <random>
#include <limits>
#include <cmath>
#include <string>
#include <algorithm>

struct ACOConfig {
    int    n_ants    = 20;
    int    max_iter  = 500;
    double alpha     = 1.0;   // pheromone exponent
    double beta      = 2.0;   // heuristic exponent
    double rho       = 0.1;   // evaporation rate
    double Q         = 1.0;   // AS: pheromone deposit constant
    double q0        = 0.9;   // ACS: exploitation probability
    double xi        = 0.1;   // ACS: local update rate
};

// Abstract base for all ACO variants
class ACOSolver {
public:
    virtual ~ACOSolver() = default;

    virtual void initialize(const std::vector<std::vector<double>>& dist,
                            const ACOConfig& cfg, unsigned seed) = 0;
    virtual void runOneIteration() = 0;
    virtual double getBestLength() const = 0;
    virtual const std::vector<int>& getBestTour() const = 0;
    virtual void injectSolution(const std::vector<int>& tour, double len) = 0;
    virtual std::string name() const = 0;

protected:
    ACOConfig cfg_;
    int n_ = 0;
    std::vector<std::vector<double>> dist_;
    std::vector<std::vector<double>> ph_;   // pheromone matrix
    std::vector<std::vector<double>> eta_;  // heuristic = 1/dist
    std::vector<int>  best_tour_;
    double best_len_ = std::numeric_limits<double>::max();
    std::mt19937 rng_;

    void initBase(const std::vector<std::vector<double>>& dist,
                  const ACOConfig& cfg, unsigned seed) {
        dist_ = dist;
        cfg_  = cfg;
        n_    = (int)dist.size();
        rng_.seed(seed);
        best_len_ = std::numeric_limits<double>::max();
        best_tour_.clear();

        eta_.assign(n_, std::vector<double>(n_, 0.0));
        for (int i = 0; i < n_; i++)
            for (int j = 0; j < n_; j++)
                if (i != j && dist_[i][j] > 1e-9)
                    eta_[i][j] = 1.0 / dist_[i][j];
    }

    // Nearest-neighbour tour length from city 0 (used for tau initialisation)
    double nnTourLen() const {
        std::vector<bool> vis(n_, false);
        double len = 0.0;
        int cur = 0; vis[0] = true;
        for (int step = 1; step < n_; step++) {
            double bd = std::numeric_limits<double>::max(); int bj = -1;
            for (int j = 0; j < n_; j++)
                if (!vis[j] && dist_[cur][j] < bd) { bd = dist_[cur][j]; bj = j; }
            len += bd; vis[bj] = true; cur = bj;
        }
        return len + dist_[cur][0];
    }

    double tourLen(const std::vector<int>& t) const {
        double len = 0.0;
        for (int i = 0; i < n_; i++) len += dist_[t[i]][t[(i+1)%n_]];
        return len;
    }

    void tryUpdateBest(const std::vector<int>& t, double len) {
        if (len < best_len_) { best_len_ = len; best_tour_ = t; }
    }

    // Standard roulette-wheel construction (AS / MMAS style)
    std::vector<int> constructRoulette() {
        std::vector<bool> vis(n_, false);
        std::vector<int>  tour; tour.reserve(n_);
        std::uniform_int_distribution<int> startD(0, n_-1);
        int cur = startD(rng_);
        tour.push_back(cur); vis[cur] = true;

        for (int step = 1; step < n_; step++) {
            double total = 0.0;
            std::vector<double> w(n_, 0.0);
            for (int j = 0; j < n_; j++) {
                if (!vis[j]) {
                    w[j] = std::pow(ph_[cur][j], cfg_.alpha)
                         * std::pow(eta_[cur][j], cfg_.beta);
                    total += w[j];
                }
            }
            int next = -1;
            if (total > 0.0) {
                std::uniform_real_distribution<double> ud(0.0, total);
                double r = ud(rng_), cum = 0.0;
                for (int j = 0; j < n_; j++) {
                    if (!vis[j]) { cum += w[j]; if (cum >= r) { next = j; break; } }
                }
            }
            // Fallback: pick any unvisited city
            if (next == -1)
                for (int j = 0; j < n_; j++) if (!vis[j]) { next = j; break; }

            tour.push_back(next); vis[next] = true; cur = next;
        }
        return tour;
    }
};
