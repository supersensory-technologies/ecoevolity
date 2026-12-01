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
#include <cstdint>
#include <cstring>
#include <list>
#include <map>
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

/**
 * get_top_of_branch_partials() for every pattern's bottom partials on one
 * branch, with identical results, solving patterns with the same allele
 * count together (QMatrix::solve_lanes()).
 */
void get_top_of_branch_partials_for_patterns(
        const std::vector<BiallelicPatternProbabilityMatrix>& bottom_partials,
        const double population_size,
        const double branch_length,
        const double u,
        const double v,
        const double mutation_rate,
        const double ploidy,
        QMatrixSolveCache& solve_cache,
        std::vector<BiallelicPatternProbabilityMatrix>& top_partials
        );

void merge_top_of_branch_partials(
        const unsigned int allele_count_child1,
        const unsigned int allele_count_child2,
        std::vector<double> & top_partials_child1,
        std::vector<double> & top_partials_child2,
        unsigned int & merged_allele_count,
        std::vector<double> & merged_pattern_probs);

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

// Memory budget for the branch partials kept between likelihoods, shared
// out evenly among a tree's workers. On 45 populations and 477 patterns,
// 32 MiB kept nearly all the speed of 128 MiB at well under half the memory.
const std::size_t LIKELIHOOD_CACHE_BUDGET_BYTES = 32 << 20;

/**
 * Top-of-branch partials kept between likelihood calculations, one cache
 * per worker (pattern range).
 *
 * A branch's partials depend only on the subtree below its top (topology,
 * child order, leaves, and every branch length and population size in it),
 * the shared parameters and the patterns. They are reused when all of
 * these match bit for bit, which most proposals allow for every branch
 * off the path from the changed node to the root. The cache never holds
 * more than its budget: admitting an entry evicts the least recently used
 * ones as needed (a partial still in use stays alive through its shared
 * owner), and an entry larger than the whole budget is not kept. Copies
 * start empty.
 */
class BranchPartialsCache {
    public:
        BranchPartialsCache() { }
        BranchPartialsCache(const BranchPartialsCache&) { }
        BranchPartialsCache& operator=(const BranchPartialsCache&) {
            this->clear();
            return * this;
        }

        // Starts a calculation: forgets every entry unless the shared
        // parameters and the allele counts of the patterns (rows of both
        // matrices from start to stop) are the ones the entries were
        // computed from. Comparing the counts themselves means any change
        // to the data, in place or not, empties the cache.
        void begin(
                const std::vector<uint64_t>& shared_key,
                const std::vector< std::vector<unsigned int> >& red_allele_count_matrix,
                const std::vector< std::vector<unsigned int> >& allele_count_matrix,
                unsigned int start_index,
                unsigned int stop_index,
                std::size_t budget_bytes);
        // The top partials for this key, marked most recently used, or
        // null; when found, last_bottom_partials (if given) receives the
        // bottom partials of the tile's last pattern.
        std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> > find(
                const std::vector<uint64_t>& key,
                BiallelicPatternProbabilityMatrix * last_bottom_partials);
        void insert(
                const std::vector<uint64_t>& key,
                const std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> >& top_partials,
                const BiallelicPatternProbabilityMatrix& last_bottom_partials);
        void clear();

        std::size_t get_bytes() const { return this->bytes_; }
        std::size_t get_number_of_entries() const { return this->entries_.size(); }

    private:
        // Keys of the entries, most recently used first; they point at the
        // keys stored in entries_, which never move.
        typedef std::list<const std::vector<uint64_t> *> RecencyList;

        struct Entry {
            std::shared_ptr<const std::vector<BiallelicPatternProbabilityMatrix> > top_partials;
            // Bottom partials of the tile's last pattern
            BiallelicPatternProbabilityMatrix last_bottom_partials;
            std::size_t bytes = 0;
            RecencyList::iterator recency;
        };

        void evict_least_recently_used();

        std::vector<uint64_t> shared_key_;
        std::vector< std::vector<unsigned int> > red_allele_counts_;
        std::vector< std::vector<unsigned int> > allele_counts_;
        std::map<std::vector<uint64_t>, Entry> entries_;
        RecencyList recency_;
        std::size_t bytes_ = 0;
        std::size_t budget_bytes_ = 0;
};

/**
 * Same result, and the same final node partials, as
 * get_log_likelihood_for_pattern_range(), computed node by node: every
 * pattern of a tile has its partials for a node computed together, so each
 * branch's work for those patterns runs back to back. With a cache,
 * branches whose partials it holds are not recomputed.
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
        const std::size_t tile_budget_bytes = LIKELIHOOD_TILE_BUDGET_BYTES,
        BranchPartialsCache * cache = nullptr,
        const std::size_t cache_budget_bytes = LIKELIHOOD_CACHE_BUDGET_BYTES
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
        unsigned int nthreads = 1,
        std::vector<BranchPartialsCache> * caches = nullptr
        );

#endif
