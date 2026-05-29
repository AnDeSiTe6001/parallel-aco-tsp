#pragma once
#include "aco_solver.h"

// Ant System (Dorigo et al. 1991)
// - All ants deposit pheromone proportional to tour quality
// - Evaporate then deposit: tau_ij <- (1-rho)*tau_ij + sum_k Q/L_k
class AntSystem final : public ACOSolver {
public:
    void initialize(const std::vector<std::vector<double>>& dist,
                    const ACOConfig& cfg, unsigned seed) override {
        initBase(dist, cfg, seed);
        double tau0 = 1.0 / (n_ * nnTourLen());
        ph_.assign(n_, std::vector<double>(n_, tau0));
    }

    void runOneIteration() override {
        std::vector<std::vector<int>> tours(cfg_.n_ants);
        std::vector<double>           lens(cfg_.n_ants);

        for (int k = 0; k < cfg_.n_ants; k++) {
            tours[k] = constructRoulette();
            lens[k]  = tourLen(tours[k]);
            tryUpdateBest(tours[k], lens[k]);
        }

        // Evaporation
        for (auto& row : ph_)
            for (auto& v : row) v *= (1.0 - cfg_.rho);

        // Deposit: every ant contributes Q/L_k
        for (int k = 0; k < cfg_.n_ants; k++) {
            double delta = cfg_.Q / lens[k];
            for (int i = 0; i < n_; i++) {
                int a = tours[k][i], b = tours[k][(i+1)%n_];
                ph_[a][b] += delta;
                ph_[b][a] += delta;
            }
        }
    }

    double getBestLength() const override { return best_len_; }
    const std::vector<int>& getBestTour() const override { return best_tour_; }
    void injectSolution(const std::vector<int>& t, double len) override { tryUpdateBest(t, len); }
    std::string name() const override { return "AS"; }
};
