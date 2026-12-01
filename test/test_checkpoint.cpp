#include "catch.hpp"

#include <cmath>
#include <csignal>
#include <fstream>
#include <functional>
#include <limits>
#include <sstream>
#include <streambuf>

#include <sys/wait.h>
#include <unistd.h>

#include "ecoevolity/checkpoint.hpp"
#include "ecoevolity/phycoeval.hpp"
#include "ecoevolity/rng.hpp"
#include "ecoevolity/path.hpp"

#include "utils_for_testing.hpp"


namespace {

std::string slurp(const std::string & path) {
    std::ifstream in(path.c_str(), std::ios::in | std::ios::binary);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void spit(const std::string & path, const std::string & text) {
    std::ofstream out(path.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    out << text;
}

// Swallows everything written to it, and calls a function whenever a
// complete line of output has been written. Used to catch the moment phycoeval
// reaches some generation, by replacing the buffer of std::cout.
class LineWatcher : public std::streambuf {
    protected:
        std::string line_;
        std::function<void(const std::string &)> on_line_;

        int_type overflow(int_type c) {
            if (c == traits_type::eof()) {
                return traits_type::not_eof(c);
            }
            if (c == '\n') {
                std::string line = this->line_;
                this->line_.clear();
                this->on_line_(line);
            }
            else {
                this->line_ += static_cast<char>(c);
            }
            return c;
        }

    public:
        LineWatcher(std::function<void(const std::string &)> on_line) :
            on_line_(on_line) { }
};

class CoutRedirect {
    protected:
        std::streambuf * original_;
    public:
        CoutRedirect(std::streambuf * buffer) :
            original_(std::cout.rdbuf(buffer)) { }
        ~CoutRedirect() {
            std::cout.rdbuf(this->original_);
        }
};

int run_phycoeval(const std::vector<std::string> & arguments) {
    std::vector<std::string> storage = arguments;
    std::vector<char *> argv;
    for (auto & s : storage) {
        argv.push_back(&s[0]);
    }
    argv.push_back(NULL);
    return phycoeval_main<BasePopulationTree>(
            static_cast<int>(storage.size()),
            &argv[0]);
}

// With shared_sizes, the model is set up like many empirical analyses: one
// population size shared by all branches, a comb starting tree, a fixed
// alpha of the beta prior on node heights, and fixed state frequencies.
// Shared and fixed parameters are saved and restored differently from
// branch-specific and estimated ones.
void write_config(const std::string & path, bool shared_sizes = false) {
    std::ofstream os;
    os.open(path);
    os << "data:\n";
    os << "    ploidy: 2\n";
    os << "    constant_sites_removed: false\n";
    os << "    yaml_allele_counts:\n";
    os << "        path: species-6-genomes-2-chars-300-simulated.yml\n";
    os << "tree_model:\n";
    os << "    tree_space: generalized\n";
    os << "    starting_tree: " << (shared_sizes ? "comb" : "random") << "\n";
    os << "    tree_prior:\n";
    os << "        uniform_root_and_betas:\n";
    os << "            parameters:\n";
    os << "                root_height:\n";
    os << "                    estimate: true\n";
    os << "                    prior:\n";
    os << "                        gamma_distribution:\n";
    os << "                            shape: 10.0\n";
    os << "                            mean: 0.05\n";
    if (! shared_sizes) {
        os << "                alpha_of_node_height_beta_prior:\n";
        os << "                    value: 1.0\n";
        os << "                    estimate: true\n";
        os << "                    prior:\n";
        os << "                        exponential_distribution:\n";
        os << "                            mean: 1.0\n";
    }
    os << "branch_parameters:\n";
    os << "    population_size:\n";
    os << "        equal_population_sizes: " << (shared_sizes ? "true" : "false") << "\n";
    os << "        value: 0.004\n";
    os << "        estimate: true\n";
    os << "        prior:\n";
    os << "            gamma_distribution:\n";
    os << "                shape: 20.0\n";
    os << "                mean: 0.004\n";
    os << "mutation_parameters:\n";
    os << "    freq_1:\n";
    os << "        value: 0.5\n";
    if (shared_sizes) {
        os << "        estimate: false\n";
    }
    else {
        os << "        estimate: true\n";
        os << "        prior:\n";
        os << "            beta_distribution:\n";
        os << "                alpha: 2.0\n";
        os << "                beta: 2.0\n";
    }
    os << "    mutation_rate:\n";
    os << "        value: 1.0\n";
    os << "        estimate: false\n";
    os << "mcmc_settings:\n";
    os << "    chain_length: 120\n";
    os << "    sample_frequency: 10\n";
    os.close();
}

} // namespace


TEST_CASE("Testing checkpoint number encoding", "[checkpoint]") {

    SECTION("Testing doubles round trip exactly") {
        std::vector<double> values = {
            0.0, -0.0, 1.0, 0.1, 1.0 / 3.0, 123456789.123456789,
            std::numeric_limits<double>::min(),
            std::numeric_limits<double>::denorm_min(),
            std::numeric_limits<double>::max(),
            std::numeric_limits<double>::infinity(),
            -std::numeric_limits<double>::infinity(),
        };
        for (double x : values) {
            double y = checkpoint::string_to_double(checkpoint::double_to_string(x));
            REQUIRE(y == x);
            REQUIRE(std::signbit(y) == std::signbit(x));
        }
        REQUIRE(std::isnan(checkpoint::string_to_double(
                checkpoint::double_to_string(std::numeric_limits<double>::quiet_NaN()))));
    }

    SECTION("Testing bad numbers throw") {
        REQUIRE_THROWS_AS(checkpoint::string_to_double("1.0x"), EcoevolityError);
        REQUIRE_THROWS_AS(checkpoint::string_to_double(""), EcoevolityError);
        REQUIRE_THROWS_AS(checkpoint::string_to_unsigned("-1"), EcoevolityError);
        REQUIRE_THROWS_AS(checkpoint::string_to_unsigned("12a"), EcoevolityError);
        REQUIRE(checkpoint::string_to_integer("-12") == -12);
        REQUIRE(checkpoint::string_to_unsigned("12") == 12);
    }
}


TEST_CASE("Testing checkpoint file", "[checkpoint]") {

    SECTION("Testing round trip") {
        RandomNumberGenerator rng(123);
        std::string path = "data/tmp-checkpoint-file-" + rng.random_string(10) + ".txt";

        checkpoint::CheckpointFile file;
        file.add_field("generation", 1234);
        file.add_field("path", "some dir/with spaces.log");
        file.add_section("alpha", "line 1\nline 2\n");
        file.add_section("empty", "");
        file.write(path);
        REQUIRE(path::exists(path));
        REQUIRE(! path::exists(path + ".tmp"));

        checkpoint::CheckpointFile read = checkpoint::CheckpointFile::read(path);
        REQUIRE(read.get_unsigned("generation") == 1234);
        REQUIRE(read.get_field("path") == "some dir/with spaces.log");
        REQUIRE(read.get_section("alpha").size() == 2);
        REQUIRE(read.get_section("alpha").at(1) == "line 2");
        REQUIRE(read.get_section("empty").size() == 0);
        REQUIRE(read.to_string() == file.to_string());
        REQUIRE(! read.has_field("nope"));
        REQUIRE_THROWS_AS(read.get_field("nope"), EcoevolityError);

        // Replacing is atomic and complete
        checkpoint::CheckpointFile second;
        second.add_field("generation", 5);
        second.write(path);
        REQUIRE(checkpoint::CheckpointFile::read(path).get_unsigned("generation") == 5);

        std::remove(path.c_str());
    }

    SECTION("Testing corrupt and truncated files are detected") {
        RandomNumberGenerator rng(123);
        std::string path = "data/tmp-checkpoint-file-" + rng.random_string(10) + ".txt";
        checkpoint::CheckpointFile file;
        file.add_field("generation", 1234);
        file.add_section("alpha", "line 1\nline 2\n");
        std::string text = file.to_string();

        std::string changed = text;
        changed.replace(changed.find("1234"), 4, "1235");
        spit(path, changed);
        REQUIRE_THROWS_AS(checkpoint::CheckpointFile::read(path), EcoevolityError);

        spit(path, text.substr(0, text.size() - 10));
        REQUIRE_THROWS_AS(checkpoint::CheckpointFile::read(path), EcoevolityError);

        spit(path, "");
        REQUIRE_THROWS_AS(checkpoint::CheckpointFile::read(path), EcoevolityError);

        spit(path, text);
        REQUIRE_NOTHROW(checkpoint::CheckpointFile::read(path));
        std::remove(path.c_str());
    }
}


TEST_CASE("Testing rolling back log files", "[checkpoint]") {

    SECTION("Testing log is cut to checkpoint, and mismatches are caught") {
        RandomNumberGenerator rng(123);
        std::string path = "data/tmp-checkpoint-log-" + rng.random_string(10) + ".log";
        spit(path, "line 1\nline 2\n");
        checkpoint::CheckpointFile file;
        checkpoint::record_log_file(file, "state", path);

        spit(path, "line 1\nline 2\nline 3\nhalf a li");
        checkpoint::roll_back_log_file(file, "state", path);
        REQUIRE(slurp(path) == "line 1\nline 2\n");

        // Shorter than at the checkpoint
        spit(path, "line 1\n");
        REQUIRE_THROWS_AS(
                checkpoint::roll_back_log_file(file, "state", path),
                EcoevolityError);

        // A different file
        spit(path, "line X\nline Y\nline 3\n");
        REQUIRE_THROWS_AS(
                checkpoint::roll_back_log_file(file, "state", path),
                EcoevolityError);
        std::remove(path.c_str());
    }
}


TEST_CASE("Testing random number generator checkpointing", "[checkpoint]") {

    SECTION("Testing restored generator continues the same sequence") {
        RandomNumberGenerator rng(98765);
        // Odd number of normal draws, so that an implementation that caches
        // the second variate of a pair has one pending
        for (unsigned int i = 0; i < 101; ++i) {
            rng.uniform_real();
            rng.normal();
            rng.gamma(2.5, 0.3);
            rng.uniform_int(0, 1000);
        }
        rng.normal();
        std::ostringstream state;
        rng.write_state(state);
        std::vector<std::string> lines;
        std::istringstream in(state.str());
        std::string line;
        while (std::getline(in, line)) {
            lines.push_back(line);
        }

        RandomNumberGenerator restored(1);
        restored.read_state(lines);
        REQUIRE(restored.get_seed() == 98765);

        for (unsigned int i = 0; i < 500; ++i) {
            REQUIRE(rng.normal() == restored.normal());
            REQUIRE(rng.gamma(0.7, 1.9) == restored.gamma(0.7, 1.9));
            REQUIRE(rng.uniform_real() == restored.uniform_real());
            REQUIRE(rng.uniform_int(-5, 5000) == restored.uniform_int(-5, 5000));
            REQUIRE(rng.uniform_positive_int(77) == restored.uniform_positive_int(77));
        }
        std::vector<double> alpha = {0.5, 1.5, 3.0};
        REQUIRE(rng.dirichlet(alpha) == restored.dirichlet(alpha));
    }

    SECTION("Testing malformed state is rejected") {
        RandomNumberGenerator rng(1);
        std::vector<std::string> lines = {"seed 1", "engine 1 2 3"};
        REQUIRE_THROWS_AS(rng.read_state(lines), EcoevolityError);
    }
}

namespace {

// Gives the test the multiplier SubtreePruneRegraftRevJumpSampler keeps on
// log scale
class LogScaleTuningRevJumpSampler : public SubtreePruneRegraftRevJumpSampler<BasePopulationTree> {
    public:
        double get_ln_distance_multiplier() const {
            return this->ln_distance_multiplier_;
        }
        void set_ln_distance_multiplier(double value) {
            this->ln_distance_multiplier_ = value;
        }
};

}

TEST_CASE("Testing operator tuning checkpointing", "[checkpoint]") {

    SECTION("Testing a tuning kept on log scale is restored exactly") {
        // log(exp(x)) does not give back x for some of these with some math
        // libraries, and never for -1e-300 (exp gives exactly 1)
        for (double ln_multiplier : {-0.29271057693277092, 0.1, -2.718281828459045,
                1.2345678901234567, 0.0, -1e-300}) {
            LogScaleTuningRevJumpSampler op;
            op.set_ln_distance_multiplier(ln_multiplier);
            LogScaleTuningRevJumpSampler restored;
            restored.restore_checkpoint_state(op.checkpoint_state());
            REQUIRE(restored.get_ln_distance_multiplier() == ln_multiplier);
            REQUIRE(restored.checkpoint_state() == op.checkpoint_state());
        }
    }
}

namespace {

std::vector<std::string> lines_of(const std::string & text) {
    std::vector<std::string> lines;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        lines.push_back(line);
    }
    return lines;
}

// A non-root internal node of the tree
std::shared_ptr<PopulationNode> non_root_internal_node(BasePopulationTree & tree) {
    for (auto node : tree.get_root_ptr()->get_internal_nodes()) {
        if (node != tree.get_root_ptr()) {
            return node;
        }
    }
    return nullptr;
}

unsigned int nodes_with_root_height_prior(BasePopulationTree & tree) {
    unsigned int n = 0;
    for (auto node : tree.get_root_ptr()->get_internal_nodes()) {
        if (node->get_node_height_prior()) {
            REQUIRE(node->get_node_height_prior() == tree.get_root_node_height_prior());
            ++n;
        }
    }
    return n;
}

}

TEST_CASE("Testing tree checkpointing keeps node height priors", "[checkpoint]") {

    SECTION("Testing a non-root height that kept the root height prior is restored with it") {
        // SubtreePruneRegraftRevJumpSampler gives a node it adds above the
        // root the root height prior and leaves it on the old root too
        RandomNumberGenerator rng(271828);
        PopulationTreeSettings settings("data/config-checkpoint-resume.yml");
        BasePopulationTree tree(settings, rng, true, true, true, false);
        std::shared_ptr<PopulationNode> node = non_root_internal_node(tree);
        REQUIRE(node);
        node->set_node_height_prior(tree.get_root_node_height_prior());
        const unsigned int with_prior = nodes_with_root_height_prior(tree);
        REQUIRE(with_prior >= 2);
        std::ostringstream written;
        tree.write_checkpoint_state(written);

        RandomNumberGenerator other_rng(1);
        BasePopulationTree restored(settings, other_rng, true, true, true, false);
        restored.read_checkpoint_state(lines_of(written.str()));
        REQUIRE(nodes_with_root_height_prior(restored) == with_prior);
        std::ostringstream rewritten;
        restored.write_checkpoint_state(rewritten);
        REQUIRE(rewritten.str() == written.str());
    }

    SECTION("Testing another prior on a node height is refused") {
        RandomNumberGenerator rng(271828);
        PopulationTreeSettings settings("data/config-checkpoint-resume.yml");
        BasePopulationTree tree(settings, rng, true, true, true, false);
        std::shared_ptr<PopulationNode> node = non_root_internal_node(tree);
        REQUIRE(node);
        node->set_node_height_prior(std::make_shared<ExponentialDistribution>(10.0));
        std::ostringstream written;
        REQUIRE_THROWS_AS(tree.write_checkpoint_state(written), EcoevolityError);
    }
}


TEST_CASE("Testing phycoeval checkpoint option errors", "[checkpoint]") {

    SECTION("Testing bad options") {
        RandomNumberGenerator rng(839798);
        std::string tag = rng.random_string(10);
        std::string cfg_path = "data/tmp-config-" + tag + "-checkpoint.yml";
        write_config(cfg_path);

        // An interval is a number of samples, and at least one
        REQUIRE_THROWS_AS(
                (run_phycoeval({"phycoeval", "--seed", "1", "--checkpoint-every=0", cfg_path})),
                EcoevolityError);
        REQUIRE_THROWS_AS(
                (run_phycoeval({"phycoeval", "--seed", "1", "--checkpoint-every=-10", cfg_path})),
                EcoevolityError);
        // and a whole number: the option parser would read these as 1 and 10
        REQUIRE_THROWS_AS(
                (run_phycoeval({"phycoeval", "--seed", "1", "--checkpoint-every=1.5", cfg_path})),
                EcoevolityError);
        REQUIRE_THROWS_AS(
                (run_phycoeval({"phycoeval", "--seed", "1", "--checkpoint-every=10x", cfg_path})),
                EcoevolityError);
        REQUIRE_THROWS_AS(
                (run_phycoeval({"phycoeval", "--seed", "1",
                        "--resume=data/tmp-no-such-checkpoint-" + tag + ".txt", cfg_path})),
                EcoevolityError);
        // Nothing was started
        REQUIRE(! path::exists("data/tmp-config-" + tag + "-checkpoint-state-run-1.log"));

        std::remove(cfg_path.c_str());
    }
}


// Runs a function in a child process, and returns how it ended: its exit
// status, or 1000 + the number of the signal that killed it
namespace {

int exit_status_of_child(const std::function<int()> & child) {
    std::cout.flush();
    std::cerr.flush();
    pid_t pid = fork();
    if (pid == 0) {
        ::_exit(child());
    }
    int status = 0;
    waitpid(pid, &status, 0);
    if (WIFEXITED(status)) {
        return WEXITSTATUS(status);
    }
    return 1000 + WTERMSIG(status);
}

} // namespace

TEST_CASE("Testing a repeated stop signal is one request to stop",
        "[checkpoint]") {

    SECTION("Testing a repeat within a second is ignored") {
        // Twice in a row, as GNU timeout sends it
        const int status = exit_status_of_child([]() {
            checkpoint::StopSignalGuard guard(true);
            std::raise(SIGTERM);
            std::raise(SIGTERM);
            std::raise(SIGINT);
            return (checkpoint::pending_stop_signal() == SIGTERM) ? 0 : 1;
        });
        REQUIRE(status == 0);
    }

    SECTION("Testing a second signal after that exits at once") {
        const int status = exit_status_of_child([]() {
            checkpoint::StopSignalGuard guard(true);
            std::raise(SIGTERM);
            // longer than STOP_SIGNAL_REPEAT_NS, which a repeat has to be
            // within to be ignored
            usleep(1500000);
            std::raise(SIGTERM);
            return 0;
        });
        REQUIRE(status == checkpoint::EXIT_STATUS_FORCED);
    }

    SECTION("Testing a signal restarts the system calls it interrupts") {
        const int status = exit_status_of_child([]() {
            checkpoint::StopSignalGuard guard(true);
            struct sigaction current;
            if (sigaction(SIGTERM, NULL, &current) != 0) {
                return 2;
            }
            return ((current.sa_flags & SA_RESTART) != 0) ? 0 : 1;
        });
        REQUIRE(status == 0);
    }
}

TEST_CASE("Testing phycoeval writes a checkpoint when stopped between periodic ones",
        "[checkpoint]") {

    SECTION("Testing a checkpoint is written when a signal stops the run before the first periodic one") {
        RandomNumberGenerator rng(839798);
        const std::string tag = rng.random_string(10) + "-signal";
        const std::string cfg_path = "data/tmp-config-" + tag + "-ckpt.yml";
        const std::string base = "data/tmp-config-" + tag + "-ckpt";
        const std::string state_path = base + "-state-run-1.log";
        const std::string tree_path = base + "-trees-run-1.nex";
        const std::string oper_path = base + "-operator-run-1.log";
        const std::string checkpoint_path = base + "-checkpoint-run-1.txt";
        write_config(cfg_path);
        for (const std::string & leftover : {state_path, tree_path, oper_path, checkpoint_path}) {
            std::remove(leftover.c_str());
        }

        // Stopped at generation 100 by a signal that arrives twice
        bool checkpoint_before_stop = false;
        bool signalled = false;
        {
            LineWatcher watcher(
                [&](const std::string & line) {
                    if ((! signalled) && path::exists(checkpoint_path)) {
                        checkpoint_before_stop = true;
                    }
                    if (line.compare(0, 4, "100\t") == 0) {
                        signalled = true;
                        std::raise(SIGTERM);
                        std::raise(SIGTERM);
                    }
                });
            CoutRedirect quiet(&watcher);
            // 100 samples, a thousand generations: the chain (120) never gets there
            int ret = run_phycoeval({"phycoeval", "--seed", "20240601",
                    "--checkpoint-every=100", cfg_path});
            REQUIRE(ret == checkpoint::EXIT_STATUS_STOPPED);
        }
        REQUIRE(! checkpoint_before_stop);
        REQUIRE(path::exists(checkpoint_path));
        {
            std::string trees = slurp(tree_path);
            REQUIRE(trees.substr(trees.size() - 4) != "END;");
        }

        // and resumed to the end
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            int ret = run_phycoeval({"phycoeval", "--resume=" + checkpoint_path, cfg_path});
            REQUIRE(ret == 0);
        }
        {
            std::string trees = slurp(tree_path);
            REQUIRE(trees.substr(trees.size() - 4) == "END;");
        }
        REQUIRE(! path::exists(checkpoint_path));

        std::remove(cfg_path.c_str());
        std::remove(state_path.c_str());
        std::remove(tree_path.c_str());
        std::remove(oper_path.c_str());
    }
}

TEST_CASE("Testing phycoeval stop and resume gives identical output",
        "[checkpoint]") {

    // Catch runs the test case once for each of these sections, each time
    // followed by the stop-and-resume test below them
    bool shared_sizes = false;
    SECTION("Testing with branch-specific population sizes") {
        shared_sizes = false;
    }
    SECTION("Testing with one shared population size") {
        shared_sizes = true;
    }

    // SIGTERM, SIGKILL-like, and resume
    {
        RandomNumberGenerator rng(839798);
        std::string tag = rng.random_string(10) + (shared_sizes ? "-shared" : "");
        const std::string cfg_path = "data/tmp-config-" + tag + "-ckpt.yml";
        const std::string base = "data/tmp-config-" + tag + "-ckpt";
        const std::string state_path = base + "-state-run-1.log";
        const std::string tree_path = base + "-trees-run-1.nex";
        const std::string oper_path = base + "-operator-run-1.log";
        const std::string checkpoint_path = base + "-checkpoint-run-1.txt";
        const std::string prefix_a = "data/tmp-a-" + tag + "-";
        write_config(cfg_path, shared_sizes);

        // Leftovers of an earlier failed run would change the output paths
        const std::string a_base = prefix_a + "tmp-config-" + tag + "-ckpt";
        const std::vector<std::string> leftovers = {
            state_path, tree_path, oper_path, checkpoint_path,
            checkpoint_path + ".tmp",
            a_base + "-state-run-1.log", a_base + "-trees-run-1.nex",
            a_base + "-operator-run-1.log"};
        for (auto const & leftover : leftovers) {
            std::remove(leftover.c_str());
        }

        const std::string seed = "20240601";

        // A: uninterrupted run, no checkpointing
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            int ret = run_phycoeval({"phycoeval", "--seed", seed,
                    "--prefix", prefix_a, cfg_path});
            REQUIRE(ret == 0);
        }
        const std::string a_state = slurp(prefix_a + "tmp-config-" + tag + "-ckpt-state-run-1.log");
        const std::string a_trees = slurp(prefix_a + "tmp-config-" + tag + "-ckpt-trees-run-1.nex");
        const std::string a_oper = slurp(prefix_a + "tmp-config-" + tag + "-ckpt-operator-run-1.log");
        REQUIRE(a_trees.substr(a_trees.size() - 4) == "END;");
        REQUIRE(! path::exists(checkpoint_path));

        // B: checkpoints every 4 samples (40 generations); at generation 100
        // (not a checkpoint generation) the run is sent SIGTERM, and stops
        std::string snapshot_checkpoint;
        std::string snapshot_state;
        std::string snapshot_trees;
        std::string snapshot_oper;
        std::string snapshot_log_checkpoint;
        {
            LineWatcher watcher(
                [&](const std::string & line) {
                    if (line == "Checkpoint written after generation 80") {
                        snapshot_checkpoint = slurp(checkpoint_path);
                    }
                    if (line.compare(0, 4, "100\t") == 0) {
                        // As if the process were killed here: the checkpoint
                        // is the one from generation 80, but the logs go on
                        // to generation 100
                        snapshot_state = slurp(state_path);
                        snapshot_trees = slurp(tree_path);
                        snapshot_oper = slurp(oper_path);
                        std::raise(SIGTERM);
                    }
                });
            CoutRedirect quiet(&watcher);
            int ret = run_phycoeval({"phycoeval", "--seed", seed,
                    "--checkpoint-every=4", cfg_path});
            REQUIRE(ret == checkpoint::EXIT_STATUS_STOPPED);
        }
        REQUIRE(path::exists(checkpoint_path));
        REQUIRE(! path::exists(checkpoint_path + ".tmp"));
        {
            std::string trees = slurp(tree_path);
            REQUIRE(trees.substr(trees.size() - 4) != "END;");
        }
        REQUIRE(! snapshot_checkpoint.empty());
        // The stopped run has everything up to generation 100 and no more
        REQUIRE(slurp(state_path) == snapshot_state);

        // The stopped run is not a prefix problem: what is logged so far is
        // what the uninterrupted run logged
        REQUIRE(a_state.compare(0, snapshot_state.size(), snapshot_state) == 0);
        REQUIRE(a_trees.compare(0, snapshot_trees.size(), snapshot_trees) == 0);

        // A mismatching config is refused, and leaves the logs alone
        {
            std::string changed_cfg_path = "data/tmp-config-" + tag + "-changed.yml";
            std::string text = slurp(cfg_path);
            text.replace(text.find("chain_length: 120"), 17, "chain_length: 130");
            spit(changed_cfg_path, text);
            REQUIRE_THROWS_AS(
                    (run_phycoeval({"phycoeval", "--resume=" + checkpoint_path,
                            changed_cfg_path})),
                    EcoevolityError);
            REQUIRE(slurp(state_path) == snapshot_state);
            std::remove(changed_cfg_path.c_str());
        }

        // Resume after the SIGTERM
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            int ret = run_phycoeval({"phycoeval", "--resume=" + checkpoint_path, cfg_path});
            REQUIRE(ret == 0);
        }
        REQUIRE(slurp(state_path) == a_state);
        REQUIRE(slurp(tree_path) == a_trees);
        REQUIRE(slurp(oper_path) == a_oper);
        REQUIRE(! path::exists(checkpoint_path));

        // Resume as if the run had been killed after the checkpoint at
        // generation 80, with logs that go further than the checkpoint, and
        // a half-written tree on the end
        spit(checkpoint_path, snapshot_checkpoint);
        spit(state_path, snapshot_state + "100");
        spit(tree_path, snapshot_trees + "    TREE gen1");
        spit(oper_path, snapshot_oper);
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            int ret = run_phycoeval({"phycoeval", "--seed", seed,
                    "--resume=" + checkpoint_path, cfg_path});
            REQUIRE(ret == 0);
        }
        REQUIRE(slurp(state_path) == a_state);
        REQUIRE(slurp(tree_path) == a_trees);
        REQUIRE(slurp(oper_path) == a_oper);

        std::remove(cfg_path.c_str());
        std::remove(state_path.c_str());
        std::remove(tree_path.c_str());
        std::remove(oper_path.c_str());
        std::remove((prefix_a + "tmp-config-" + tag + "-ckpt-state-run-1.log").c_str());
        std::remove((prefix_a + "tmp-config-" + tag + "-ckpt-trees-run-1.nex").c_str());
        std::remove((prefix_a + "tmp-config-" + tag + "-ckpt-operator-run-1.log").c_str());
    }
}


TEST_CASE("Testing what a run plans to checkpoint and how it ended", "[checkpoint]") {

    SECTION("Testing a plan is valid or does not exist") {
        const checkpoint::LogPaths logs = {"t.nex", "s.log", "o.log"};
        const checkpoint::Identity identity = {std::make_pair(std::string("seed"), std::string("1"))};
        REQUIRE_THROWS_AS(checkpoint::Plan::start("c.txt", 0, logs, identity), EcoevolityError);
        REQUIRE_THROWS_AS(checkpoint::Plan::start("", 10, logs, identity), EcoevolityError);
        const checkpoint::Plan started = checkpoint::Plan::start("c.txt", 10, logs, identity);
        REQUIRE(started.path() == "c.txt");
        REQUIRE(started.every() == 10);
        REQUIRE(started.logs().state == "s.log");
        REQUIRE(! started.resuming());
        REQUIRE_THROWS_AS(started.saved(), EcoevolityError);
        checkpoint::CheckpointFile saved;
        for (auto const & item : identity) {
            saved.add_field(item.first, item.second);
        }
        saved.add_field("generation", 20);
        REQUIRE_THROWS_AS(checkpoint::Plan::resume("copy.txt", "c.txt", 0, logs, identity, saved), EcoevolityError);
        const checkpoint::Plan resumed = checkpoint::Plan::resume("copy.txt", "c.txt", 10, logs, identity, saved);
        // The run goes on updating the checkpoint that goes with its logs, not
        // the copy it was resumed from
        REQUIRE(resumed.path() == "c.txt");
        // A checkpoint of another analysis or build gives no plan at all
        const checkpoint::Identity other = {std::make_pair(std::string("seed"), std::string("2"))};
        try {
            checkpoint::Plan::resume("copy.txt", "c.txt", 10, logs, other, saved);
            FAIL("no exception");
        }
        catch (EcoevolityError & e) {
            // and the refusal names the file that was given
            REQUIRE(std::string(e.what()).find("copy.txt") != std::string::npos);
        }
        REQUIRE(resumed.resuming());
        REQUIRE(resumed.saved().get_unsigned("generation") == 20);
    }

    SECTION("Testing a run ended by completing or by a signal, and nothing in between") {
        const checkpoint::Outcome done = checkpoint::Outcome::completed();
        REQUIRE(done.is_completed());
        REQUIRE_THROWS_AS(done.signal(), EcoevolityError);
        REQUIRE_THROWS_AS(done.generation(), EcoevolityError);
        const checkpoint::Outcome stopped = checkpoint::Outcome::stopped(SIGTERM, 80);
        REQUIRE(! stopped.is_completed());
        REQUIRE(stopped.signal() == SIGTERM);
        REQUIRE(stopped.generation() == 80);
    }
}

TEST_CASE("Testing a checkpoint is refused for a different build", "[checkpoint]") {

    SECTION("Testing the version and the arithmetic must match like everything else") {
        const checkpoint::Identity here = {
            std::make_pair(std::string("program_version"), std::string("1.1.2")),
            std::make_pair(std::string("arithmetic"), std::string("00000000000000aa")),
            std::make_pair(std::string("standard_library"), std::string("libstdc++/64-bit")),
            std::make_pair(std::string("threads"), std::string("4"))};
        checkpoint::CheckpointFile same;
        for (auto const & item : here) {
            same.add_field(item.first, item.second);
        }
        REQUIRE_NOTHROW(checkpoint::verify_identity(same, here, "c.txt"));

        for (std::size_t changed = 0; changed < here.size(); ++changed) {
            checkpoint::CheckpointFile other;
            for (std::size_t i = 0; i < here.size(); ++i) {
                other.add_field(here.at(i).first,
                        (i == changed) ? here.at(i).second + "x" : here.at(i).second);
            }
            INFO("changed " << here.at(changed).first);
            try {
                checkpoint::verify_identity(other, here, "c.txt");
                FAIL("no exception");
            }
            catch (EcoevolityError & e) {
                REQUIRE(std::string(e.what()).find(here.at(changed).second + "x") != std::string::npos);
            }
        }

        // A checkpoint that does not record something this run records
        checkpoint::CheckpointFile old;
        old.add_field("program_version", "1.1.2");
        REQUIRE_THROWS_AS(checkpoint::verify_identity(old, here, "c.txt"), EcoevolityError);
    }

    SECTION("Testing the arithmetic fingerprint is the same every time it is taken") {
        const std::string first = get_arithmetic_fingerprint();
        REQUIRE(first.size() == 16);
        REQUIRE(first.find_first_not_of("0123456789abcdef") == std::string::npos);
        REQUIRE(get_arithmetic_fingerprint() == first);
    }

    SECTION("Testing every kernel that this build and CPU run gives one fingerprint") {
        // The test binary is compiled without fused multiply-adds, so
        // kernels that do the same operations give the same bits, as on every
        // x86-64 build. If one kernel gave another fingerprint, a checkpoint
        // could not be resumed by another kernel for no reason.
        const std::vector<kernel_dispatch::Kernel> kernels = kernel_dispatch::available_kernels();
        REQUIRE(! kernels.empty());
        const std::string expected = get_arithmetic_fingerprint(kernels.front());
        for (const kernel_dispatch::Kernel & kernel : kernels) {
            INFO("kernel " << kernel.name());
            REQUIRE(get_arithmetic_fingerprint(kernel) == expected);
        }
        // and the automatic kernel is one of them
        REQUIRE(get_arithmetic_fingerprint() == expected);
    }
}

TEST_CASE("Testing a checkpoint is only written for logs that were written", "[checkpoint]") {

    SECTION("Testing a failed log stream stops the checkpoint") {
        std::ostringstream tree;
        std::ostringstream state;
        std::ostringstream ops;
        REQUIRE_NOTHROW(checkpoint::require_log_streams_ok(tree, state, ops, "so"));
        state.setstate(std::ios::badbit);
        try {
            checkpoint::require_log_streams_ok(tree, state, ops, "so it ends the message");
            FAIL("no exception");
        }
        catch (EcoevolityError & e) {
            REQUIRE(std::string(e.what()).find("state log") != std::string::npos);
            REQUIRE(std::string(e.what()).find("so it ends the message") != std::string::npos);
        }
        std::ostringstream failed;
        failed.setstate(std::ios::failbit);
        REQUIRE_THROWS_AS(checkpoint::require_log_streams_ok(failed, tree, ops, "so"), EcoevolityError);
        REQUIRE_THROWS_AS(checkpoint::require_log_streams_ok(tree, ops, failed, "so"), EcoevolityError);
    }

    SECTION("Testing the logs of a finished run have to be on disk before its checkpoint goes") {
        RandomNumberGenerator rng(77);
        const std::string tag = rng.random_string(10) + "-final-sync";
        const checkpoint::LogPaths logs = {
            "data/tmp-" + tag + "-trees.nex",
            "data/tmp-" + tag + "-state.log",
            "data/tmp-" + tag + "-operator.log"};
        std::ostringstream tree;
        std::ostringstream state;
        std::ostringstream ops;
        // A log that cannot be synced is as bad as one that cannot be written
        try {
            checkpoint::require_logs_on_disk(tree, state, ops, logs);
            FAIL("no exception");
        }
        catch (EcoevolityError & e) {
            REQUIRE(std::string(e.what()).find("tree log") != std::string::npos);
            REQUIRE(std::string(e.what()).find("synced") != std::string::npos);
        }
        for (const std::string & log : {logs.tree, logs.state, logs.operators}) {
            spit(log, "x\n");
        }
        REQUIRE_NOTHROW(checkpoint::require_logs_on_disk(tree, state, ops, logs));
        ops.setstate(std::ios::badbit);
        REQUIRE_THROWS_AS(checkpoint::require_logs_on_disk(tree, state, ops, logs), EcoevolityError);
        for (const std::string & log : {logs.tree, logs.state, logs.operators}) {
            std::remove(log.c_str());
        }
    }

    SECTION("Testing a log that fails after the last checkpoint keeps it") {
        // A tree log that takes nothing more once the last periodic checkpoint
        // is written, so that only what the run writes after it fails
        class FailsWhenArmed : public std::stringbuf {
            public:
                bool armed = false;
            protected:
                std::streamsize xsputn(const char * s, std::streamsize n) {
                    if (this->armed) {
                        return 0;
                    }
                    return std::stringbuf::xsputn(s, n);
                }
        };
        RandomNumberGenerator rng(4242);
        const std::string tag = rng.random_string(10) + "-final";
        const std::string cfg_path = "data/tmp-config-" + tag + ".yml";
        const std::string checkpoint_path = "data/tmp-config-" + tag + "-checkpoint-run-1.txt";
        const std::string tree_path = "data/tmp-" + tag + "-trees.nex";
        const std::string state_path = "data/tmp-" + tag + "-state.log";
        const std::string oper_path = "data/tmp-" + tag + "-operator.log";
        write_config(cfg_path);
        for (const std::string & log : {tree_path, state_path, oper_path}) {
            spit(log, "");
        }
        PopulationTreeSettings settings(cfg_path);
        BasePopulationTree tree(settings, rng, true, true, true, false);
        tree.use_data();
        GeneralTreeOperatorSchedule<BasePopulationTree> operator_schedule(
                settings.operator_settings, tree.get_leaf_node_count());
        const checkpoint::LogPaths logs = {tree_path, state_path, oper_path};
        const checkpoint::Identity identity = {std::make_pair(std::string("seed"), std::string("1"))};
        const checkpoint::Plan plan = checkpoint::Plan::start(checkpoint_path, 10, logs, identity);
        FailsWhenArmed tree_buffer;
        std::ostream tree_log(&tree_buffer);
        std::ostringstream state_log;
        std::ostringstream operator_log;
        LineWatcher screen_watcher(
            [&](const std::string & line) {
                if (line == "Checkpoint written after generation 30") {
                    tree_buffer.armed = true;
                }
            });
        std::ostream screen(&screen_watcher);
        try {
            mcmc<BasePopulationTree>(rng, tree, operator_schedule, 30, 10,
                    tree.get_leaf_node_count(), tree_log, state_log, operator_log,
                    screen, "\t", 18, 1, &plan);
            FAIL("no exception");
        }
        catch (EcoevolityError & e) {
            REQUIRE(std::string(e.what()).find("tree log could not be written") != std::string::npos);
            REQUIRE(std::string(e.what()).find("was kept") != std::string::npos);
        }
        REQUIRE(path::exists(checkpoint_path));

        std::remove(cfg_path.c_str());
        std::remove(checkpoint_path.c_str());
        std::remove(tree_path.c_str());
        std::remove(state_path.c_str());
        std::remove(oper_path.c_str());
    }
}

TEST_CASE("Testing a run that is going cannot be resumed", "[checkpoint]") {

    SECTION("Testing the lock is held for the life of the run") {
        RandomNumberGenerator rng(123);
        const std::string path = "data/tmp-lock-" + rng.random_string(10) + "-checkpoint.txt";
        const std::string lock_path = path + ".lock";
        {
            checkpoint::RunLock first(path);
            REQUIRE(path::exists(lock_path));
            REQUIRE_THROWS_AS([&]() { checkpoint::RunLock second(path); }(), EcoevolityError);
            // and the refusal leaves the holder's lock alone
            REQUIRE(path::exists(lock_path));
            REQUIRE_THROWS_AS([&]() { checkpoint::RunLock second(path); }(), EcoevolityError);
        }
        REQUIRE(! path::exists(lock_path));
        {
            checkpoint::RunLock again(path);
            REQUIRE(path::exists(lock_path));
        }
        REQUIRE(! path::exists(lock_path));
    }

    SECTION("Testing a lock never removes the file of another run") {
        RandomNumberGenerator rng(124);
        const std::string path = "data/tmp-lock-" + rng.random_string(10) + "-checkpoint.txt";
        const std::string lock_path = path + ".lock";
        {
            checkpoint::RunLock first(path);
            // Another process replaced the file, and now holds its own lock
            std::remove(lock_path.c_str());
            spit(lock_path, "another run");
        }
        REQUIRE(path::exists(lock_path));
        std::remove(lock_path.c_str());
    }

    SECTION("Testing phycoeval refuses to resume a checkpoint of a run that is going, and leaves its logs") {
        RandomNumberGenerator rng(839798);
        const std::string tag = rng.random_string(10) + "-lock";
        const std::string cfg_path = "data/tmp-config-" + tag + "-ckpt.yml";
        const std::string base = "data/tmp-config-" + tag + "-ckpt";
        const std::string state_path = base + "-state-run-1.log";
        const std::string tree_path = base + "-trees-run-1.nex";
        const std::string oper_path = base + "-operator-run-1.log";
        const std::string checkpoint_path = base + "-checkpoint-run-1.txt";
        write_config(cfg_path);
        for (const std::string & leftover : {state_path, tree_path, oper_path, checkpoint_path}) {
            std::remove(leftover.c_str());
        }
        // Stop a run, to have a checkpoint
        {
            LineWatcher watcher(
                [&](const std::string & line) {
                    if (line.compare(0, 4, "100\t") == 0) {
                        std::raise(SIGTERM);
                    }
                });
            CoutRedirect quiet(&watcher);
            REQUIRE(run_phycoeval({"phycoeval", "--seed", "7", "--checkpoint-every=1000",
                    cfg_path}) == checkpoint::EXIT_STATUS_STOPPED);
        }
        REQUIRE(path::exists(checkpoint_path));
        const std::string state_before = slurp(state_path);
        {
            // as if another process were still running it
            checkpoint::RunLock running(checkpoint_path);
            REQUIRE_THROWS_AS(
                    (run_phycoeval({"phycoeval", "--resume=" + checkpoint_path, cfg_path})),
                    EcoevolityError);
            REQUIRE(slurp(state_path) == state_before);
            // The lock goes with the logs, not with the file that was named:
            // a copy of the checkpoint finds the same lock
            const std::string copy_path = base + "-copy-of-checkpoint.txt";
            spit(copy_path, slurp(checkpoint_path));
            REQUIRE_THROWS_AS(
                    (run_phycoeval({"phycoeval", "--resume=" + copy_path, cfg_path})),
                    EcoevolityError);
            REQUIRE(slurp(state_path) == state_before);
            std::remove(copy_path.c_str());
        }
        // and resumes when it is not
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            REQUIRE(run_phycoeval({"phycoeval", "--resume=" + checkpoint_path, cfg_path}) == 0);
        }
        REQUIRE(! path::exists(checkpoint_path));
        REQUIRE(! path::exists(checkpoint_path + ".lock"));

        // A copy of a checkpoint resumes the run, which goes on with the
        // checkpoint of its logs and removes that one when it ends
        for (const std::string & leftover : {state_path, tree_path, oper_path}) {
            std::remove(leftover.c_str());
        }
        {
            LineWatcher watcher(
                [&](const std::string & line) {
                    if (line.compare(0, 4, "100\t") == 0) {
                        std::raise(SIGTERM);
                    }
                });
            CoutRedirect quiet(&watcher);
            REQUIRE(run_phycoeval({"phycoeval", "--seed", "7", "--checkpoint-every=1000",
                    cfg_path}) == checkpoint::EXIT_STATUS_STOPPED);
        }
        const std::string copy_path = base + "-copy-of-checkpoint.txt";
        spit(copy_path, slurp(checkpoint_path));
        {
            LineWatcher silent([](const std::string &) { });
            CoutRedirect quiet(&silent);
            REQUIRE(run_phycoeval({"phycoeval", "--resume=" + copy_path, cfg_path}) == 0);
        }
        REQUIRE(! path::exists(checkpoint_path));
        REQUIRE(! path::exists(checkpoint_path + ".lock"));
        REQUIRE(path::exists(copy_path));
        std::remove(copy_path.c_str());

        std::remove(cfg_path.c_str());
        std::remove(state_path.c_str());
        std::remove(tree_path.c_str());
        std::remove(oper_path.c_str());
    }
}
