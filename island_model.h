#pragma once
#include "aco_solver.h"
#include "ant_system.h"
#include "ant_colony_system.h"
#include "mmas.h"
#include <memory>
#include <vector>
#include <chrono>
#include <limits>
#include <omp.h>

enum class AlgoType { AS, ACS, MMAS };

// Island Model: K independent ACO colonies running in parallel (OpenMP).
// Every `migrate_interval` iterations, islands exchange their best solutions
// using a unidirectional ring topology.
class IslandModel {
public:
    struct Config {
        AlgoType algo             = AlgoType::MMAS;
        int      n_islands        = 4;
        int      migrate_interval = 50;  // iterations between migrations
        ACOConfig aco;
        unsigned  base_seed       = 42;
    };

    struct Result {
        double           best_length = 0.0;
        std::vector<int> best_tour;
        double           elapsed_sec = 0.0;
        int              n_islands   = 0;
        std::string      algo_name;
    };

    static Result run(const std::vector<std::vector<double>>& dist, const Config& cfg) {
        int K = cfg.n_islands;

        // Allocate one solver per island
        std::vector<std::unique_ptr<ACOSolver>> islands(K);
        for (int i = 0; i < K; i++) {
            islands[i] = makeSolver(cfg.algo);
            islands[i]->initialize(dist, cfg.aco, cfg.base_seed + (unsigned)i);
        }

        const int total_iter = cfg.aco.max_iter;
        const int mig_int    = std::max(1, cfg.migrate_interval);
        const int n_phases   = (total_iter + mig_int - 1) / mig_int;

        auto t0 = std::chrono::steady_clock::now();

        for (int phase = 0; phase < n_phases; phase++) {
            int iters = std::min(mig_int, total_iter - phase * mig_int);

            // --- Parallel: each island runs independently ---
            #pragma omp parallel for num_threads(K) schedule(static, 1)
            for (int i = 0; i < K; i++) {
                for (int it = 0; it < iters; it++)
                    islands[i]->runOneIteration();
            }

            if (K == 1) continue;  // no migration needed

            // --- Sequential: ring migration ---
            // Snapshot best from each island (avoid reading while another writes)
            std::vector<double>           snap_len(K);
            std::vector<std::vector<int>> snap_tour(K);
            for (int i = 0; i < K; i++) {
                snap_len[i]  = islands[i]->getBestLength();
                snap_tour[i] = islands[i]->getBestTour();
            }
            // Island i receives from island (i-1+K)%K
            for (int i = 0; i < K; i++) {
                int src = (i - 1 + K) % K;
                if (snap_len[src] < islands[i]->getBestLength())
                    islands[i]->injectSolution(snap_tour[src], snap_len[src]);
            }
        }

        auto t1 = std::chrono::steady_clock::now();

        // Gather global best across all islands
        Result res;
        res.best_length = std::numeric_limits<double>::max();
        res.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
        res.n_islands   = K;
        res.algo_name   = islands[0]->name();

        for (int i = 0; i < K; i++) {
            if (islands[i]->getBestLength() < res.best_length) {
                res.best_length = islands[i]->getBestLength();
                res.best_tour   = islands[i]->getBestTour();
            }
        }
        return res;
    }

private:
    static std::unique_ptr<ACOSolver> makeSolver(AlgoType t) {
        switch (t) {
            case AlgoType::AS:   return std::make_unique<AntSystem>();
            case AlgoType::ACS:  return std::make_unique<AntColonySystem>();
            case AlgoType::MMAS: return std::make_unique<MMAS>();
        }
        return nullptr;
    }
};
