#pragma once
#include "aco_solver.h"

// Max-Min Ant System (Stützle & Hoos 2000)
// - Only best ant deposits pheromone (global-best or iteration-best)
// - Pheromone clamped to [tau_min, tau_max] to prevent stagnation
// - Reinitialise to tau_max when no improvement for STAG_LIMIT iterations
class MMAS final : public ACOSolver {
    double tau_max_  = 0.0;
    double tau_min_  = 0.0;
    int    stag_cnt_ = 0;
    static constexpr int STAG_LIMIT = 100;

public:
    void initialize(const std::vector<std::vector<double>>& dist,
                    const ACOConfig& cfg, unsigned seed) override {
        initBase(dist, cfg, seed);
        double nn = nnTourLen();
        tau_max_ = 1.0 / (cfg_.rho * nn);
        tau_min_ = tau_max_ / (2.0 * n_);
        ph_.assign(n_, std::vector<double>(n_, tau_max_));
    }

    void runOneIteration() override {
        std::vector<std::vector<int>> tours(cfg_.n_ants);
        std::vector<double>           lens(cfg_.n_ants);

        // Find iteration-best
        double   ib_len  = std::numeric_limits<double>::max();
        int      ib_idx  = 0;
        double   prev_gb = best_len_;

        for (int k = 0; k < cfg_.n_ants; k++) {
            tours[k] = constructRoulette();
            lens[k]  = tourLen(tours[k]);
            tryUpdateBest(tours[k], lens[k]);
            if (lens[k] < ib_len) { ib_len = lens[k]; ib_idx = k; }
        }

        // Update pheromone bounds when global best improves
        if (best_len_ < prev_gb) {
            tau_max_ = 1.0 / (cfg_.rho * best_len_);
            tau_min_ = tau_max_ / (2.0 * n_);
            stag_cnt_ = 0;
        } else {
            stag_cnt_++;
        }

        // Evaporation
        for (auto& row : ph_)
            for (auto& v : row) v *= (1.0 - cfg_.rho);

        // Deposit: use global-best tour for exploitation pressure
        // Switch to iteration-best occasionally for exploration (every 5 iters)
        const std::vector<int>& depositor =
            (stag_cnt_ % 5 == 0) ? tours[ib_idx] : best_tour_;
        double dep_len = (stag_cnt_ % 5 == 0) ? ib_len : best_len_;
        double delta   = 1.0 / dep_len;

        for (int i = 0; i < n_; i++) {
            int a = depositor[i], b = depositor[(i+1)%n_];
            ph_[a][b] += delta;
            ph_[b][a] += delta;
        }

        // Clamp to [tau_min, tau_max]
        for (auto& row : ph_)
            for (auto& v : row)
                v = std::max(tau_min_, std::min(tau_max_, v));

        // Reinitialise on stagnation
        if (stag_cnt_ >= STAG_LIMIT) {
            for (auto& row : ph_) std::fill(row.begin(), row.end(), tau_max_);
            stag_cnt_ = 0;
        }
    }

    double getBestLength() const override { return best_len_; }
    const std::vector<int>& getBestTour() const override { return best_tour_; }

    void injectSolution(const std::vector<int>& t, double len) override {
        if (len < best_len_) {
            tryUpdateBest(t, len);
            tau_max_ = 1.0 / (cfg_.rho * best_len_);
            tau_min_ = tau_max_ / (2.0 * n_);
            stag_cnt_ = 0;
        }
    }

    std::string name() const override { return "MMAS"; }
};
