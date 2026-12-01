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

#include "phycoeval.hpp"


void write_phy_splash(std::ostream& out) {
    std::string v = "Version ";
    v += PROJECT_DETAILED_VERSION;
    out << string_util::banner('=') << "\n" 
        << string_util::center("Phycoeval") << "\n"
        << string_util::center("Estimating phylogenetic coevality") << "\n\n"
        << string_util::center("Part of:") << "\n"
        << string_util::center(PROJECT_NAME) << "\n"
        << string_util::center(v) << "\n"
        << string_util::banner('=') << "\n";
}

void update_log_paths(
        std::string & tree_log_path,
        std::string & state_log_path,
        std::string & operator_log_path,
        unsigned int max_number_of_attempts) {
    unsigned int ntries = 0;
    while (true) {
        if (
                (! path::exists(tree_log_path))
                && (! path::exists(state_log_path))
                && (! path::exists(operator_log_path))
            ) {
            return;
        }
        increment_log_path(tree_log_path);
        increment_log_path(state_log_path);
        increment_log_path(operator_log_path);
        ++ntries;
        if (ntries > max_number_of_attempts) {
            throw EcoevolityError("Could not generate unique output files");
        }
    }
}

void increment_log_path(
        std::string & log_path) {
    std::vector<std::string> path_elements;
    std::pair<std::string, std::string> prefix_ext;
    std::string new_suffix;
    int run_number;

    prefix_ext = path::splitext(log_path);
    path_elements = string_util::split(prefix_ext.first, '-');
    run_number = std::stoi(path_elements.back());
    path_elements.pop_back();
    ++run_number;
    
    new_suffix = "-" + std::to_string(run_number) + prefix_ext.second;

    log_path = string_util::join(path_elements, "-") + new_suffix;
}

std::string get_checkpoint_path(const std::string & state_log_path) {
    const std::string marker = "-state-run-";
    std::pair<std::string, std::string> prefix_ext = path::splitext(state_log_path);
    std::string::size_type pos = prefix_ext.first.rfind(marker);
    if (pos == std::string::npos) {
        return state_log_path + ".checkpoint.txt";
    }
    return (prefix_ext.first.substr(0, pos) +
            "-checkpoint-run-" +
            prefix_ext.first.substr(pos + marker.size()) +
            ".txt");
}

std::string get_standard_library_name() {
    std::string name = "unknown";
#if defined(_LIBCPP_VERSION)
    name = "libc++";
#elif defined(__GLIBCXX__)
    name = "libstdc++";
#endif
    return name + "/" + std::to_string(sizeof(void *) * 8) + "-bit";
}

// The version of the program and, for a build from a git checkout, its commit,
// but not the branch or the date that PROJECT_DETAILED_VERSION adds: the same
// code built from another branch is the same program
std::string get_program_identity() {
    std::string identity = PROJECT_VERSION;
#if PROJECT_SOURCE_IDENTIFIED
    identity += std::string(" (") + PROJECT_GIT_SHA1 + ")";
#endif
    return identity;
}

std::string get_resume_command(
        int argc,
        char * argv[],
        const std::string & checkpoint_path) {
    auto quote = [](const std::string & s) -> std::string {
        if ((! s.empty()) &&
                (s.find_first_not_of(
                    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_@%+=:,./-")
                 == std::string::npos)) {
            return s;
        }
        std::string quoted = "\'";
        for (char c : s) {
            if (c == '\'') {
                quoted += "\'\\\'\'";
            }
            else {
                quoted += c;
            }
        }
        quoted += "\'";
        return quoted;
    };
    bool already_resuming = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if ((arg == "--resume") || (arg.compare(0, 9, "--resume=") == 0)) {
            already_resuming = true;
        }
    }
    std::string command = quote(argv[0]);
    if (! already_resuming) {
        command += " " + quote("--resume=" + checkpoint_path);
    }
    for (int i = 1; i < argc; ++i) {
        command += " " + quote(argv[i]);
    }
    return command;
}
