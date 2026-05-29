#pragma once
#include "aco_solver.h"

// Ant Colony System (Dorigo & Gambardella 1997)
// - Pseudo-random proportional rule: exploitation vs exploration
// - Local pheromone update during construction (evaporate toward tau_0)
// - Global update: only global-best ant deposits pheromone
class AntColonySystem final : public ACOSolver {
    double tau0_ = 0.0;

public:
    void initialize(const std::vector<std::vector<double>>& dist,
                    const ACOConfig& cfg, unsigned seed) override {
        initBase(dist, cfg, seed);
        tau0_ = 1.0 / (n_ * nnTourLen());
        ph_.assign(n_, std::vector<double>(n_, tau0_));
    }

    void runOneIteration() override {
        std::vector<std::vector<int>> tours(cfg_.n_ants);
        std::vector<double>           lens(cfg_.n_ants);

        for (int k = 0; k < cfg_.n_ants; k++) {
            tours[k] = constructACS();
            lens[k]  = tourLen(tours[k]);
            tryUpdateBest(tours[k], lens[k]);
        }

        // Global pheromone update: evaporate all, deposit only on global-best tour
        for (auto& row : ph_)
            for (auto& v : row) v *= (1.0 - cfg_.rho);

        double delta = cfg_.rho / best_len_;
        for (int i = 0; i < n_; i++) {
            int a = best_tour_[i], b = best_tour_[(i+1)%n_];
            ph_[a][b] += delta;
            ph_[b][a] += delta;
        }
    }

    double getBestLength() const override { return best_len_; }
    const std::vector<int>& getBestTour() const override { return best_tour_; }
    void injectSolution(const std::vector<int>& t, double len) override { tryUpdateBest(t, len); }
    std::string name() const override { return "ACS"; }

private:
    std::vector<int> constructACS() {
        std::vector<bool> vis(n_, false);
        std::vector<int>  tour; tour.reserve(n_);
        std::uniform_int_distribution<int>    startD(0, n_-1);
        std::uniform_real_distribution<double> ud01(0.0, 1.0);

        int cur = startD(rng_);
        tour.push_back(cur); vis[cur] = true;

        for (int step = 1; step < n_; step++) {
            int next = -1;

            if (ud01(rng_) < cfg_.q0) {
                // Exploitation: deterministically select best neighbour
                double bestVal = -1.0;
                for (int j = 0; j < n_; j++) {
                    if (!vis[j]) {
                        // ACS uses alpha=1 implicitly; keep configurable via pow
                        double val = std::pow(ph_[cur][j], cfg_.alpha)
                                   * std::pow(eta_[cur][j], cfg_.beta);
                        if (val > bestVal) { bestVal = val; next = j; }
                    }
                }
            } else {
                // Exploration: proportional selection
                double total = 0.0;
                std::vector<double> w(n_, 0.0);
                for (int j = 0; j < n_; j++) {
                    if (!vis[j]) {
                        w[j] = std::pow(ph_[cur][j], cfg_.alpha)
                             * std::pow(eta_[cur][j], cfg_.beta);
                        total += w[j];
                    }
                }
                if (total > 0.0) {
                    double r = ud01(rng_) * total, cum = 0.0;
                    for (int j = 0; j < n_; j++) {
                        if (!vis[j]) { cum += w[j]; if (cum >= r) { next = j; break; } }
                    }
                }
            }

            // Fallback
            if (next == -1)
                for (int j = 0; j < n_; j++) if (!vis[j]) { next = j; break; }

            // Local pheromone update: evaporate toward tau_0 on the traversed edge
            ph_[cur][next] = (1.0 - cfg_.xi) * ph_[cur][next] + cfg_.xi * tau0_;
            ph_[next][cur] = ph_[cur][next];

            tour.push_back(next); vis[next] = true; cur = next;
        }
        return tour;
    }
};
