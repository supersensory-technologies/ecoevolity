/******************************************************************************
 * Copyright (C) 2015-2016 Jamie R. Oaks.
 *
 * This file is part of Ecoevolity.
 *
 * Ecoevolity is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.
 *
 * Ecoevolity is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
 * more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with Ecoevolity.  If not, see <http://www.gnu.org/licenses/>.
******************************************************************************/

#ifndef ECOEVOLITY_LIKELIHOOD_HPP
#define ECOEVOLITY_LIKELIHOOD_HPP

#include <algorithm>
#include <memory>
#include <vector>

#ifdef BUILD_WITH_THREADS
#include <future>
#endif

#include "node.hpp"
#include "matrix.hpp"
#include "error.hpp"
#include "assert.hpp"

BiallelicPatternProbabilityMatrix get_leaf_partials(
        const unsigned int red_allele_count,
        const unsigned int allele_count,
        const bool markers_are_dominant
        );

void compute_leaf_partials(
        PopulationNode& node,
        const unsigned int red_allele_count,
        const unsigned int allele_count,
        const bool markers_are_dominant
        );

BiallelicPatternProbabilityMatrix get_top_of_branch_partials(
        const BiallelicPatternProbabilityMatrix& bottom_partials,
        const double population_size,
        const double branch_length,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        QMatrixSolveCache& solve_cache
        );

void compute_top_of_branch_partials(
        PopulationNode& node,
        const double u,
        const double v,
        const double mutation_rate, 
        const double ploidy
        );

void merge_top_of_branch_partials(
        const unsigned int allele_count_child1,
        const unsigned int allele_count_child2,
        std::vector<double> & top_partials_child1,
        std::vector<double> & top_partials_child2,
        unsigned int & merged_allele_count,
        std::vector<double> & merged_pattern_probs);

// Hash the bits of a fixed battery through the likelihood code and the
// C library's log, exp and pow. Resume requires matching probes; they can
// detect arithmetic differences but do not prove that every calculation on
// another build or CPU would agree.
std::string get_arithmetic_fingerprint();

BiallelicPatternProbabilityMatrix merge_child_partials(
        const std::vector<const BiallelicPatternProbabilityMatrix *>& child_top_partials);

void compute_internal_partials(
        PopulationNode& node);

void compute_pattern_partials(
        PopulationNode& node,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        );

std::vector< std::vector<double> > compute_root_probabilities(
        const unsigned int N,
        const double population_size,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        );

std::vector< std::vector<double> > compute_root_probabilities(
        const PopulationNode& root,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        );

/**
 * The root's conditional probabilities, computed once and shared by every
 * pattern of a likelihood calculation. They depend on the root population
 * size, u, v, the mutation rate and the ploidy, and on the root's allele count
 * N only through how many rows are kept: the vector behind row n is the same
 * for every N >= n, so the table for the largest N asked for so far serves
 * every smaller one, bit for bit. Not thread safe: one per worker.
 */
class RootConditionals {
    public:
        RootConditionals(
                const double population_size,
                const double u,
                const double v,
                const double mutation_rate,
                const double ploidy) :
            population_size_(population_size),
            u_(u),
            v_(v),
            mutation_rate_(mutation_rate),
            ploidy_(ploidy),
            held_(false),
            allele_count_(0) { }

        /**
         * Rows 1..N hold exactly what compute_root_probabilities() returns
         * for N, and a table for a larger count may be returned. Recomputed
         * only when N exceeds the allele count held (or is zero, so the
         * behaviour for a root without alleles is that of the direct call).
         */
        const std::vector< std::vector<double> > & get(const unsigned int N);

        unsigned int get_allele_count() const {
            return this->allele_count_;
        }

    private:
        double population_size_;
        double u_;
        double v_;
        double mutation_rate_;
        double ploidy_;
        bool held_;
        unsigned int allele_count_;
        std::vector< std::vector<double> > conditionals_;
};

double compute_root_likelihood(
        const BiallelicPatternProbabilityMatrix& root_bottom_partials,
        const double root_population_size,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        );

double compute_root_likelihood(
        const PopulationNode& root,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy
        );

/**
 * compute_root_likelihood() taking the conditionals from `root_conditionals`,
 * whose parameters are those the root's likelihood is computed under.
 */
double compute_root_likelihood(
        const BiallelicPatternProbabilityMatrix& root_bottom_partials,
        RootConditionals& root_conditionals
        );

double compute_pattern_likelihood(
        PopulationNode& root,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        );

/**
 * compute_pattern_likelihood() taking the root's conditionals from `root_conditionals`.
 */
double compute_pattern_likelihood(
        PopulationNode& root,
        const std::vector<unsigned int>& red_allele_counts,
        const std::vector<unsigned int>& allele_counts,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        RootConditionals& root_conditionals
        );

void compute_constant_pattern_log_likelihood_correction(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> > & unique_allele_counts,
        const std::vector<unsigned int> & unique_allele_count_weights,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const bool state_frequencies_are_constrained,
        double& constant_log_likelihood_correction
        );

double get_log_likelihood_for_pattern_range(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const unsigned int start_index,
        const unsigned int stop_index,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant
        );

// Memory budget for the partials of one tile of patterns at the largest
// allele count; get_log_likelihood_for_pattern_range_by_node() takes the
// patterns through the tree a tile at a time.
const std::size_t LIKELIHOOD_TILE_BUDGET_BYTES = 16 << 20;

/**
 * Same result as get_log_likelihood_for_pattern_range(), computed node by
 * node: every pattern of a tile has its partials for a node computed
 * together, so each branch's work for those patterns runs back to back.
 *
 * The nodes' own partials are left untouched: the partials of a tile live in
 * local vectors, and nothing reads a node's partials after a likelihood
 * calculation.
 */
double get_log_likelihood_for_pattern_range_by_node(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const unsigned int start_index,
        const unsigned int stop_index,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const std::size_t tile_budget_bytes = LIKELIHOOD_TILE_BUDGET_BYTES
        );

double get_log_likelihood(
        PopulationNode& root,
        const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
        const std::vector< std::vector<unsigned int> >& allele_count_matrix,
        const std::vector<unsigned int>& pattern_weights,
        const std::vector< std::vector<unsigned int> > & unique_allele_counts,
        const std::vector<unsigned int> & unique_allele_count_weights,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        const bool markers_are_dominant,
        const bool state_frequencies_are_constrained,
        const bool constant_sites_removed,
        double& constant_log_likelihood_correction,
        unsigned int nthreads = 1
        );

#endif
