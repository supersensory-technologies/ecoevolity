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

// Low-level utilities for checkpointing and resuming an MCMC run:
//
//   - exact (hex-float) text encoding of doubles
//   - a small, checksummed text file format for checkpoints
//   - atomic, durable file writing
//   - bookkeeping needed to roll log files back to a checkpoint
//   - SIGINT/SIGTERM handling for a graceful stop

#ifndef ECOEVOLITY_CHECKPOINT_HPP
#define ECOEVOLITY_CHECKPOINT_HPP

#include <atomic>
#include <cerrno>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>

#include "error.hpp"

namespace checkpoint {

// Version of the checkpoint file format
const unsigned int FORMAT_VERSION = 1;

// Exit status when a run stopped on a signal after writing a checkpoint, and
// can be continued with --resume
const int EXIT_STATUS_STOPPED = 75;
// Exit status when a second signal forced an immediate exit; the most recent
// checkpoint (if any) is still valid, but nothing new was written
const int EXIT_STATUS_FORCED = 76;

// Number of bytes at the end of a log file that are hashed to verify that a
// log file really is the one a checkpoint was taken from
const unsigned long TAIL_BYTES = 65536;


//////////////////////////////////////////////////////////////////////////////
// Exact text encoding of numbers
//////////////////////////////////////////////////////////////////////////////

// Hexadecimal floating point (e.g., 0x1.8p+1) round-trips every double
// exactly, including infinities and NaN
inline std::string double_to_string(double x) {
    char buffer[64];
    int n = std::snprintf(buffer, sizeof(buffer), "%a", x);
    if ((n < 0) || (n >= static_cast<int>(sizeof(buffer)))) {
        throw EcoevolityError("checkpoint: could not encode a floating point number");
    }
    return std::string(buffer);
}

inline double string_to_double(const std::string & s) {
    if (s.empty()) {
        throw EcoevolityError("checkpoint: empty floating point field");
    }
    char * end = NULL;
    double x = std::strtod(s.c_str(), &end);
    if ((end == s.c_str()) || (*end != '\0')) {
        throw EcoevolityError(
                "checkpoint: could not parse floating point field \'" + s + "\'");
    }
    return x;
}

inline unsigned long long string_to_unsigned(const std::string & s) {
    if (s.empty() || (s.find_first_not_of("0123456789") != std::string::npos)) {
        throw EcoevolityError(
                "checkpoint: could not parse unsigned integer field \'" + s + "\'");
    }
    errno = 0;
    unsigned long long x = std::strtoull(s.c_str(), NULL, 10);
    if (errno != 0) {
        throw EcoevolityError(
                "checkpoint: unsigned integer field out of range \'" + s + "\'");
    }
    return x;
}

inline long long string_to_integer(const std::string & s) {
    if (s.empty()) {
        throw EcoevolityError("checkpoint: empty integer field");
    }
    if (s.at(0) == '-') {
        return -static_cast<long long>(string_to_unsigned(s.substr(1)));
    }
    return static_cast<long long>(string_to_unsigned(s));
}

inline bool string_to_bool(const std::string & s) {
    if (s == "1") {
        return true;
    }
    if (s == "0") {
        return false;
    }
    throw EcoevolityError(
            "checkpoint: could not parse boolean field \'" + s + "\'");
}

inline std::vector<std::string> split_tokens(const std::string & line) {
    std::vector<std::string> tokens;
    std::istringstream stream(line);
    std::string token;
    while (stream >> token) {
        tokens.push_back(token);
    }
    return tokens;
}


//////////////////////////////////////////////////////////////////////////////
// Hashing (FNV-1a, 64 bit); used to detect mismatched or corrupted files, not
// for security
//////////////////////////////////////////////////////////////////////////////

class Hash {
    protected:
        unsigned long long state_ = 14695981039346656037ULL;

    public:
        void update(const char * data, size_t length) {
            for (size_t i = 0; i < length; ++i) {
                this->state_ ^= static_cast<unsigned char>(data[i]);
                this->state_ *= 1099511628211ULL;
            }
        }
        void update(const std::string & s) {
            this->update(s.data(), s.size());
        }
        std::string hex() const {
            char buffer[32];
            std::snprintf(buffer, sizeof(buffer), "%016llx", this->state_);
            return std::string(buffer);
        }
};

inline std::string hash_string(const std::string & s) {
    Hash h;
    h.update(s);
    return h.hex();
}

// Hash of all bytes of a file
inline std::string hash_file(const std::string & path) {
    std::ifstream in(path.c_str(), std::ios::in | std::ios::binary);
    if (! in.is_open()) {
        throw EcoevolityError(
                "checkpoint: could not open \'" + path + "\' to hash it");
    }
    Hash h;
    std::vector<char> buffer(1 << 20);
    while (in) {
        in.read(&buffer[0], static_cast<std::streamsize>(buffer.size()));
        h.update(&buffer[0], static_cast<size_t>(in.gcount()));
    }
    if (in.bad()) {
        throw EcoevolityError("checkpoint: error reading \'" + path + "\'");
    }
    return h.hex();
}


//////////////////////////////////////////////////////////////////////////////
// Files
//////////////////////////////////////////////////////////////////////////////

inline unsigned long long file_size(const std::string & path) {
    struct stat info;
    if (::stat(path.c_str(), &info) != 0) {
        throw EcoevolityError(
                "checkpoint: could not get size of \'" + path + "\': " +
                std::strerror(errno));
    }
    return static_cast<unsigned long long>(info.st_size);
}

// Force the contents of a file (or directory) out to stable storage
inline bool sync_path(const std::string & path) {
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        return false;
    }
    int status = -1;
#ifdef F_FULLFSYNC
    status = ::fcntl(fd, F_FULLFSYNC);
#endif
    if (status != 0) {
        status = ::fsync(fd);
    }
    ::close(fd);
    return (status == 0);
}

inline void sync_parent_directory(const std::string & path) {
    std::string::size_type pos = path.find_last_of('/');
    std::string dir;
    if (pos == std::string::npos) {
        dir = ".";
    }
    else if (pos == 0) {
        dir = "/";
    }
    else {
        dir = path.substr(0, pos);
    }
    // Not every file system supports this; the file itself was already synced
    sync_path(dir);
}

// Replace the file at path with content such that a reader (or a crash)
// always sees either the complete old file or the complete new file
inline void write_file_atomically(
        const std::string & path,
        const std::string & content) {
    const std::string tmp_path = path + ".tmp";
    {
        std::ofstream out(tmp_path.c_str(),
                std::ios::out | std::ios::binary | std::ios::trunc);
        if (! out.is_open()) {
            throw EcoevolityError(
                    "checkpoint: could not open \'" + tmp_path + "\' for writing");
        }
        out.write(content.data(), static_cast<std::streamsize>(content.size()));
        out.flush();
        if (! out) {
            throw EcoevolityError(
                    "checkpoint: error writing \'" + tmp_path + "\'");
        }
    }
    if (! sync_path(tmp_path)) {
        throw EcoevolityError(
                "checkpoint: could not sync \'" + tmp_path + "\' to disk");
    }
    if (std::rename(tmp_path.c_str(), path.c_str()) != 0) {
        throw EcoevolityError(
                "checkpoint: could not rename \'" + tmp_path + "\' to \'" +
                path + "\': " + std::strerror(errno));
    }
    sync_parent_directory(path);
}

inline void truncate_file(const std::string & path, unsigned long long size) {
    if (::truncate(path.c_str(), static_cast<off_t>(size)) != 0) {
        throw EcoevolityError(
                "checkpoint: could not truncate \'" + path + "\': " +
                std::strerror(errno));
    }
}

// Hash of the last (at most) TAIL_BYTES bytes before the given offset in a
// file; tail_length is set to the number of bytes hashed
inline std::string hash_file_tail(
        const std::string & path,
        unsigned long long end_offset,
        unsigned long & tail_length) {
    std::ifstream in(path.c_str(), std::ios::in | std::ios::binary);
    if (! in.is_open()) {
        throw EcoevolityError(
                "checkpoint: could not open \'" + path + "\' to hash it");
    }
    tail_length = TAIL_BYTES;
    if (end_offset < tail_length) {
        tail_length = static_cast<unsigned long>(end_offset);
    }
    in.seekg(static_cast<std::streamoff>(end_offset - tail_length));
    std::vector<char> buffer(tail_length + 1);
    in.read(&buffer[0], static_cast<std::streamsize>(tail_length));
    if (static_cast<unsigned long>(in.gcount()) != tail_length) {
        throw EcoevolityError(
                "checkpoint: could not read the end of \'" + path + "\'");
    }
    Hash h;
    h.update(&buffer[0], tail_length);
    return h.hex();
}


//////////////////////////////////////////////////////////////////////////////
// Checkpoint file
//
// Layout (plain text, one item per line):
//
//     ecoevolity-checkpoint
//     <key>: <value>                (any number, no newline in either part)
//     @begin <section>
//     <lines>                       (must not start with '@')
//     @end <section>
//     @checksum <hash of all preceding bytes>
//////////////////////////////////////////////////////////////////////////////

class CheckpointFile {
    protected:
        std::vector< std::pair<std::string, std::string> > fields_;
        std::vector< std::pair<std::string, std::vector<std::string> > > sections_;

    public:
        static const char * magic() { return "ecoevolity-checkpoint"; }

        CheckpointFile() { }

        void add_field(const std::string & key, const std::string & value) {
            if ((key.empty()) ||
                    (key.find_first_of(":\n ") != std::string::npos) ||
                    (value.find('\n') != std::string::npos)) {
                throw EcoevolityError(
                        "checkpoint: invalid field \'" + key + "\'");
            }
            this->fields_.push_back(std::make_pair(key, value));
        }
        void add_field(const std::string & key, unsigned long long value) {
            this->add_field(key, std::to_string(value));
        }

        void add_section(
                const std::string & name,
                const std::string & text) {
            std::vector<std::string> lines;
            std::istringstream stream(text);
            std::string line;
            while (std::getline(stream, line)) {
                if ((! line.empty()) && (line.at(0) == '@')) {
                    throw EcoevolityError(
                            "checkpoint: invalid line in section \'" + name + "\'");
                }
                lines.push_back(line);
            }
            this->sections_.push_back(std::make_pair(name, lines));
        }

        bool has_field(const std::string & key) const {
            for (auto const & kv : this->fields_) {
                if (kv.first == key) {
                    return true;
                }
            }
            return false;
        }
        const std::string & get_field(const std::string & key) const {
            for (auto const & kv : this->fields_) {
                if (kv.first == key) {
                    return kv.second;
                }
            }
            throw EcoevolityError(
                    "checkpoint: file has no field \'" + key + "\'");
        }
        unsigned long long get_unsigned(const std::string & key) const {
            return string_to_unsigned(this->get_field(key));
        }

        const std::vector<std::string> & get_section(
                const std::string & name) const {
            for (auto const & kv : this->sections_) {
                if (kv.first == name) {
                    return kv.second;
                }
            }
            throw EcoevolityError(
                    "checkpoint: file has no section \'" + name + "\'");
        }

        std::string to_string() const {
            std::ostringstream out;
            out << magic() << "\n";
            for (auto const & kv : this->fields_) {
                out << kv.first << ": " << kv.second << "\n";
            }
            for (auto const & section : this->sections_) {
                out << "@begin " << section.first << "\n";
                for (auto const & line : section.second) {
                    out << line << "\n";
                }
                out << "@end " << section.first << "\n";
            }
            const std::string body = out.str();
            return body + "@checksum " + hash_string(body) + "\n";
        }

        void write(const std::string & path) const {
            write_file_atomically(path, this->to_string());
        }

        static CheckpointFile read(const std::string & path) {
            std::ifstream in(path.c_str(), std::ios::in | std::ios::binary);
            if (! in.is_open()) {
                throw EcoevolityError(
                        "Could not open checkpoint file \'" + path + "\'");
            }
            std::ostringstream buffer;
            buffer << in.rdbuf();
            const std::string text = buffer.str();
            const std::string corrupt =
                    "Checkpoint file \'" + path + "\' is corrupt or incomplete";

            // Verify the checksum, which is the last line
            if ((text.size() < 2) || (text.at(text.size() - 1) != '\n')) {
                throw EcoevolityError(corrupt);
            }
            std::string::size_type last_line_start =
                    text.find_last_of('\n', text.size() - 2);
            if (last_line_start == std::string::npos) {
                throw EcoevolityError(corrupt);
            }
            ++last_line_start;
            const std::string body = text.substr(0, last_line_start);
            const std::string trailer = text.substr(
                    last_line_start,
                    text.size() - last_line_start - 1);
            const std::string prefix = "@checksum ";
            if ((trailer.compare(0, prefix.size(), prefix) != 0) ||
                    (trailer.substr(prefix.size()) != hash_string(body))) {
                throw EcoevolityError(corrupt);
            }

            CheckpointFile file;
            std::istringstream stream(body);
            std::string line;
            if ((! std::getline(stream, line)) || (line != magic())) {
                throw EcoevolityError(
                        "File \'" + path + "\' is not a checkpoint file");
            }
            std::string section_name;
            std::string section_text;
            bool in_section = false;
            while (std::getline(stream, line)) {
                if (in_section) {
                    if (line == "@end " + section_name) {
                        file.add_section(section_name, section_text);
                        in_section = false;
                    }
                    else {
                        section_text += line + "\n";
                    }
                    continue;
                }
                if (line.compare(0, 7, "@begin ") == 0) {
                    section_name = line.substr(7);
                    section_text.clear();
                    in_section = true;
                    continue;
                }
                std::string::size_type pos = line.find(": ");
                if (pos == std::string::npos) {
                    throw EcoevolityError(corrupt);
                }
                file.add_field(line.substr(0, pos), line.substr(pos + 2));
            }
            if (in_section) {
                throw EcoevolityError(corrupt);
            }
            return file;
        }
};


//////////////////////////////////////////////////////////////////////////////
// Log files
//
// A checkpoint records the size of each log file (and a hash of its tail) at
// the moment the checkpoint was taken. To resume, anything written after
// that is cut off, so that the continued run appends exactly what the
// original run would have written next.
//////////////////////////////////////////////////////////////////////////////

// Flush a log file to disk and record where it ends
inline void record_log_file(
        CheckpointFile & file,
        const std::string & tag,
        const std::string & path) {
    if (! sync_path(path)) {
        throw EcoevolityError(
                "checkpoint: could not sync \'" + path + "\' to disk");
    }
    unsigned long long size = file_size(path);
    unsigned long tail_length = 0;
    std::string tail_hash = hash_file_tail(path, size, tail_length);
    file.add_field("log_" + tag + "_path", path);
    std::ostringstream value;
    value << size << " " << tail_length << " " << tail_hash;
    file.add_field("log_" + tag, value.str());
}

// Make sure a log file is the one the checkpoint was taken from; returns the
// size it had when the checkpoint was written
inline unsigned long long check_log_file(
        const CheckpointFile & file,
        const std::string & tag,
        const std::string & path) {
    std::vector<std::string> tokens = split_tokens(file.get_field("log_" + tag));
    if (tokens.size() != 3) {
        throw EcoevolityError("checkpoint: malformed log record for " + tag);
    }
    unsigned long long size = string_to_unsigned(tokens.at(0));
    unsigned long long expected_tail_length = string_to_unsigned(tokens.at(1));
    std::string pre = "Cannot resume: the " + tag + " log file \'" + path + "\' ";
    struct stat info;
    if (::stat(path.c_str(), &info) != 0) {
        throw EcoevolityError(pre + "does not exist");
    }
    if (file_size(path) < size) {
        std::ostringstream message;
        message << pre << "is shorter (" << file_size(path)
                << " bytes) than it was when the checkpoint was written ("
                << size << " bytes)";
        throw EcoevolityError(message.str());
    }
    unsigned long tail_length = 0;
    if (hash_file_tail(path, size, tail_length) != tokens.at(2) ||
            (tail_length != expected_tail_length)) {
        throw EcoevolityError(
                pre + "does not match the checkpoint; it was changed after the checkpoint was written");
    }
    return size;
}

// Make sure a log file is the one the checkpoint was taken from, and cut off
// everything after the checkpoint. To leave all the logs alone if any of
// them does not match, check them all with check_log_file first.
inline void roll_back_log_file(
        const CheckpointFile & file,
        const std::string & tag,
        const std::string & path) {
    unsigned long long size = check_log_file(file, tag, path);
    if (file_size(path) > size) {
        truncate_file(path, size);
    }
}

//////////////////////////////////////////////////////////////////////////////
// What a run checkpoints, and how it ended
//////////////////////////////////////////////////////////////////////////////

// The log files a run writes, which are rolled back to the checkpoint when
// resuming
struct LogPaths {
    std::string tree;
    std::string state;
    std::string operators;
};

// Settings that identify the run, recorded in every checkpoint (and verified
// when resuming): anything that has to be the same for a continued run to be
// the run that was stopped
typedef std::vector< std::pair<std::string, std::string> > Identity;

// Throws an informative error, listing the differences, if the checkpoint
// `file` (read from `checkpoint_path`) was not written by a run with
// `identity`
inline void verify_identity(
        const CheckpointFile & file,
        const Identity & identity,
        const std::string & checkpoint_path) {
    std::map<std::string, std::string> descriptions;
    descriptions["config_hash"] = "the config file (its contents)";
    descriptions["data_hash"] = "the data file (its contents)";
    descriptions["seed"] = "the seed";
    descriptions["prefix"] = "the --prefix";
    descriptions["chain_length"] = "the chain length";
    descriptions["sample_frequency"] = "the sample frequency";
    descriptions["moves_per_generation"] = "the number of moves per generation";
    descriptions["threads"] = "the number of threads";
    descriptions["ignore_data"] = "--ignore-data";
    descriptions["strict_on_constant_sites"] = "--relax-constant-sites";
    descriptions["strict_on_missing_sites"] = "--relax-missing-sites";
    descriptions["strict_on_triallelic_sites"] = "--relax-triallelic-sites";
    descriptions["standard_library"] = "the C++ standard library the program was built with";
    descriptions["program_version"] = "the version of the program";
    descriptions["arithmetic"] = "the arithmetic of the build (its compiler, target, vector kernel and C library)";

    std::ostringstream problems;
    for (auto const & item : identity) {
        std::string what = item.first;
        if (descriptions.count(item.first) > 0) {
            what = descriptions.at(item.first);
        }
        if (! file.has_field(item.first)) {
            problems << "    " << what << ": not recorded in the checkpoint\n";
            continue;
        }
        const std::string & saved = file.get_field(item.first);
        if (saved == item.second) {
            continue;
        }
        problems << "    " << what << ": checkpoint has \'" << saved
                 << "\', but this run has \'" << item.second << "\'\n";
    }
    if (! problems.str().empty()) {
        std::ostringstream message;
        message << "\n"
                << "#######################################################################\n"
                << "###############################  ERROR  ###############################\n"
                << "Cannot resume from the checkpoint \'" << checkpoint_path << "\':\n"
                << "it was not written by a run with the same data and settings.\n"
                << "Differences:\n"
                << problems.str()
                << "To continue a run, use exactly the same config file, data,\n"
                << "options, number of threads and build of the program as the run\n"
                << "that wrote the checkpoint.\n"
                << "#######################################################################\n";
        throw EcoevolityError(message.str());
    }
}

// Everything the MCMC loop needs to checkpoint a run. A plan is valid by
// construction: the interval is at least one generation, and a plan to
// resume carries the checkpoint it continues. A run that is not
// checkpointed has no plan (the loop is given a null pointer), which is the
// only way to say so.
class Plan {
    protected:
        std::string path_;
        unsigned long every_;
        LogPaths logs_;
        Identity identity_;
        bool resuming_;
        CheckpointFile saved_;

        Plan(const std::string & path,
                const unsigned long every,
                const LogPaths & logs,
                const Identity & identity,
                const bool resuming,
                const CheckpointFile & saved) :
                path_(path),
                every_(every),
                logs_(logs),
                identity_(identity),
                resuming_(resuming),
                saved_(saved) {
            if (path.empty()) {
                throw EcoevolityError("checkpoint: no path to write the checkpoint to");
            }
            if (every < 1) {
                throw EcoevolityError("checkpoint: the interval must be at least one generation");
            }
        }

    public:
        // A new run, which writes a checkpoint to `path` every `every`
        // generations
        static Plan start(
                const std::string & path,
                const unsigned long every,
                const LogPaths & logs,
                const Identity & identity) {
            return Plan(path, every, logs, identity, false, CheckpointFile());
        }

        // The continuation of the run recorded in `saved`, which was read from
        // `resumed_from` (a copy of the checkpoint will do) and which the run
        // goes on updating at `path`: the checkpoint that goes with its logs.
        // Throws, listing the differences, if `saved` was not written by a run
        // with this identity: a plan to resume a checkpoint of another
        // analysis or build does not exist.
        static Plan resume(
                const std::string & resumed_from,
                const std::string & path,
                const unsigned long every,
                const LogPaths & logs,
                const Identity & identity,
                const CheckpointFile & saved) {
            verify_identity(saved, identity, resumed_from);
            return Plan(path, every, logs, identity, true, saved);
        }

        const std::string & path() const { return this->path_; }
        unsigned long every() const { return this->every_; }
        const LogPaths & logs() const { return this->logs_; }
        const Identity & identity() const { return this->identity_; }
        bool resuming() const { return this->resuming_; }
        // The checkpoint a resuming run continues
        const CheckpointFile & saved() const {
            if (! this->resuming_) {
                throw EcoevolityError("checkpoint: a new run has no saved checkpoint");
            }
            return this->saved_;
        }
};

// How a checkpointed run ended: it ran to the end, or it stopped on a signal
// after writing a checkpoint, in the generation given
class Outcome {
    protected:
        bool completed_;
        int signal_;
        unsigned long generation_;

        Outcome(const bool completed, const int signal, const unsigned long generation) :
                completed_(completed), signal_(signal), generation_(generation) { }

    public:
        static Outcome completed() { return Outcome(true, 0, 0); }
        static Outcome stopped(const int signal, const unsigned long generation) {
            return Outcome(false, signal, generation);
        }

        bool is_completed() const { return this->completed_; }
        // Only for a run that stopped
        int signal() const {
            if (this->completed_) {
                throw EcoevolityError("checkpoint: a completed run was not stopped by a signal");
            }
            return this->signal_;
        }
        unsigned long generation() const {
            if (this->completed_) {
                throw EcoevolityError("checkpoint: a completed run was not stopped");
            }
            return this->generation_;
        }
};

// Throws if any of the (flushed) log streams has failed, as after a full
// disk: the samples written since are missing from the log. `consequence`
// says what that means for the checkpoint, and ends the message.
inline void require_log_streams_ok(
        const std::ostream & tree_log_stream,
        const std::ostream & state_log_stream,
        const std::ostream & operator_log_stream,
        const std::string & consequence) {
    const std::ostream * streams[] = {&tree_log_stream, &state_log_stream, &operator_log_stream};
    const char * names[] = {"tree", "state", "operator"};
    for (unsigned int i = 0; i < 3; ++i) {
        if (streams[i]->fail()) {
            throw EcoevolityError(
                    std::string("The ") + names[i] + " log could not be written "
                    "(is the disk full?), " + consequence);
        }
    }
}

// What a failure to get the end of the logs to disk means, to end the
// message with
const char * const LOGS_INCOMPLETE_CONSEQUENCE =
        "so the logs may be missing samples. A checkpoint, if one was "
        "written, was kept; make room and resume from it, which cuts the "
        "logs back to the checkpoint and carries on";

// Flushes the logs at the end of a run and gets them to disk (the way a
// checkpoint does), so that the caller can delete the last checkpoint: it is
// all that can recover a log that did not get its last samples. A full disk
// can show only at the sync, or at the close that follows, on file systems
// that accept writes they cannot keep (NFS, quotas).
inline void require_logs_on_disk(
        std::ostream & tree_log_stream,
        std::ostream & state_log_stream,
        std::ostream & operator_log_stream,
        const LogPaths & paths) {
    tree_log_stream.flush();
    state_log_stream.flush();
    operator_log_stream.flush();
    require_log_streams_ok(
            tree_log_stream, state_log_stream, operator_log_stream,
            LOGS_INCOMPLETE_CONSEQUENCE);
    const std::string * log_paths[] = {&paths.tree, &paths.state, &paths.operators};
    const char * names[] = {"tree", "state", "operator"};
    for (unsigned int i = 0; i < 3; ++i) {
        if (! sync_path(*log_paths[i])) {
            throw EcoevolityError(
                    std::string("The ") + names[i] + " log \'" + *log_paths[i] +
                    "\' could not be synced to disk, " +
                    LOGS_INCOMPLETE_CONSEQUENCE);
        }
    }
}

// Holds a lock for the life of a run on a file next to its checkpoint, so that
// nothing resumes (and cuts the logs of) a run that is still going. The lock
// is on a file of its own because the checkpoint itself is replaced by a
// rename at every write, which would leave the lock on a file that is gone. A
// file system that does not support locks gets a warning, and the run goes on
// unprotected.
//
// A run that ends removes the file. The lock belongs to the process, not to
// the file, so a file that a killed run leaves behind does not stop anything
// (except on a network file system whose server keeps the lock of a client
// that crashed: delete the file then).
class RunLock {
    protected:
        // Attempts at a lock on a file that keeps being replaced
        static const unsigned int MAX_ATTEMPTS = 100;

        std::string path_;
        int fd_;

        // Whether the file open as fd is the one at the path
        static bool holds_file_at_path(const int fd, const std::string & path) {
            struct stat held;
            struct stat named;
            return ((::fstat(fd, &held) == 0) &&
                    (::stat(path.c_str(), &named) == 0) &&
                    (held.st_dev == named.st_dev) &&
                    (held.st_ino == named.st_ino));
        }

    public:
        // `checkpoint_path` is the checkpoint that goes with the logs of the
        // run, whichever file the run was resumed from
        explicit RunLock(const std::string & checkpoint_path) :
                path_(checkpoint_path + ".lock"), fd_(-1) {
            for (unsigned int attempt = 0; attempt < MAX_ATTEMPTS; ++attempt) {
                fd_ = ::open(path_.c_str(), O_RDWR | O_CREAT, 0644);
                if (fd_ < 0) {
                    throw EcoevolityError(
                            "checkpoint: could not open \'" + path_ + "\': " +
                            std::strerror(errno));
                }
                if (::flock(fd_, LOCK_EX | LOCK_NB) != 0) {
                    const int error = errno;
                    if (error == EWOULDBLOCK) {
                        ::close(fd_);
                        fd_ = -1;
                        throw EcoevolityError(
                                "The checkpoint \'" + checkpoint_path + "\' belongs to a run "
                                "that is still going (it holds \'" + path_ + "\'). Stop that "
                                "run before resuming it: resuming cuts its logs. If no such "
                                "run exists (a node that crashed can leave its lock on a "
                                "network file system), delete \'" + path_ + "\'.");
                    }
                    std::cerr << "WARNING: Could not lock \'" << path_ << "\' ("
                              << std::strerror(error) << "), so a second process "
                              << "resuming this run would not be noticed.\n";
                    ::unlink(path_.c_str());
                    ::close(fd_);
                    fd_ = -1;
                    return;
                }
                // The run that held the lock before removes the file when it
                // ends. If that happened between our open and our lock we hold
                // a lock on a file that is gone, and a third process would lock
                // the file that replaces it: keep the lock only if the file we
                // hold is still the one at the path.
                if (holds_file_at_path(fd_, path_)) {
                    return;
                }
                ::close(fd_);
                fd_ = -1;
            }
            throw EcoevolityError(
                    "checkpoint: could not lock \'" + path_ + "\': it was "
                    "replaced " + std::to_string(MAX_ATTEMPTS) + " times in a row");
        }
        ~RunLock() {
            if (fd_ >= 0) {
                // Another process may have replaced the file already
                if (holds_file_at_path(fd_, path_)) {
                    ::unlink(path_.c_str());
                }
                ::close(fd_);
            }
        }
        RunLock(const RunLock &) = delete;
        RunLock & operator=(const RunLock &) = delete;
};


//////////////////////////////////////////////////////////////////////////////
// Graceful stop on SIGINT/SIGTERM (and SIGHUP)
//
// Handlers are only installed when checkpointing is turned on. The first
// signal sets a flag that the MCMC loop polls once per generation. A second
// signal exits immediately, unless it comes within STOP_SIGNAL_REPEAT_NS of
// the first: tools that stop a command by signalling it and then its whole
// process group (GNU timeout does) deliver the same signal twice within
// microseconds, and that is one request to stop, not two. A signal that was
// being ignored when the run started (e.g., SIGINT for a job started in the
// background by a script, or SIGHUP under "nohup") stays ignored.
//
// The flag is a lock-free atomic rather than a volatile sig_atomic_t because,
// with multiple threads, the handler can run on a different thread from the
// one that polls the flag.
//////////////////////////////////////////////////////////////////////////////

// Only lock-free atomics may be used in a signal handler
static_assert(ATOMIC_INT_LOCK_FREE == 2,
        "checkpoint: std::atomic<int> has to be lock-free to be used in a signal handler");

inline std::atomic<int> & signal_flag() {
    static std::atomic<int> flag(0);
    return flag;
}

// A repeat of the stop signal this soon after the first is ignored
const long long STOP_SIGNAL_REPEAT_NS = 1000000000LL;

static_assert(ATOMIC_LLONG_LOCK_FREE == 2,
        "checkpoint: std::atomic<long long> has to be lock-free to be used in a signal handler");

// CLOCK_MONOTONIC time of the first stop signal (0: none yet)
inline std::atomic<long long> & first_signal_time() {
    static std::atomic<long long> time_ns(0);
    return time_ns;
}

// clock_gettime is async-signal-safe
inline long long monotonic_time_ns() {
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (static_cast<long long>(now.tv_sec) * 1000000000LL) + now.tv_nsec + 1;
}

inline void stop_signal_handler(int signal_number) {
    // The first signal to get here records its time, before it sets the flag
    // (so anyone who finds the flag set finds the time too)
    const long long now = monotonic_time_ns();
    long long no_time = 0;
    first_signal_time().compare_exchange_strong(no_time, now);
    int no_signal = 0;
    if (signal_flag().compare_exchange_strong(no_signal, signal_number)) {
        return;
    }
    if ((now - first_signal_time().load()) < STOP_SIGNAL_REPEAT_NS) {
        return;
    }
    const char message[] =
            "\nSecond signal received; exiting immediately without writing a new checkpoint.\n";
    ssize_t ignored = ::write(2, message, sizeof(message) - 1);
    (void)ignored;
    ::_exit(EXIT_STATUS_FORCED);
}

struct SavedSignalAction {
    struct sigaction action;
    bool installed;
};

struct SavedSignalActions {
    SavedSignalAction interrupt;
    SavedSignalAction terminate;
    SavedSignalAction hangup;
    bool installed;
};

inline SavedSignalActions & saved_signal_actions() {
    static SavedSignalActions saved;
    return saved;
}

// Install the stop handler for a signal, unless the signal is being ignored
inline void install_stop_signal_handler(
        int signal_number,
        const struct sigaction & action,
        SavedSignalAction & saved) {
    saved.installed = false;
    struct sigaction current;
    if ((sigaction(signal_number, NULL, &current) == 0) &&
            (current.sa_handler != SIG_IGN) &&
            (sigaction(signal_number, &action, &saved.action) == 0)) {
        saved.installed = true;
    }
}

inline void restore_stop_signal_handler(
        int signal_number,
        SavedSignalAction & saved) {
    if (saved.installed) {
        sigaction(signal_number, &saved.action, NULL);
        saved.installed = false;
    }
}

inline void install_stop_signal_handlers() {
    SavedSignalActions & saved = saved_signal_actions();
    if (saved.installed) {
        return;
    }
    signal_flag().store(0);
    first_signal_time().store(0);
    struct sigaction action;
    std::memset(&action, 0, sizeof(action));
    action.sa_handler = stop_signal_handler;
    sigemptyset(&action.sa_mask);
    // The flag is polled, so nothing needs interrupting; restarting keeps a
    // stop signal during a checkpoint (fsync, open, a write to a pipe) from
    // failing the system call with EINTR and so the checkpoint.
    action.sa_flags = SA_RESTART;
    install_stop_signal_handler(SIGINT, action, saved.interrupt);
    install_stop_signal_handler(SIGTERM, action, saved.terminate);
    install_stop_signal_handler(SIGHUP, action, saved.hangup);
    saved.installed = true;
}

inline void restore_stop_signal_handlers() {
    SavedSignalActions & saved = saved_signal_actions();
    if (! saved.installed) {
        return;
    }
    restore_stop_signal_handler(SIGINT, saved.interrupt);
    restore_stop_signal_handler(SIGTERM, saved.terminate);
    restore_stop_signal_handler(SIGHUP, saved.hangup);
    saved.installed = false;
    signal_flag().store(0);
    first_signal_time().store(0);
}

// Zero if no stop was requested; otherwise the signal number
inline int pending_stop_signal() {
    return signal_flag().load();
}

// Intercept stop signals for as long as the object exists (if active)
class StopSignalGuard {
    protected:
        bool active_;

    public:
        explicit StopSignalGuard(bool active) : active_(active) {
            if (this->active_) {
                install_stop_signal_handlers();
            }
        }
        ~StopSignalGuard() {
            if (this->active_) {
                restore_stop_signal_handlers();
            }
        }
        StopSignalGuard(const StopSignalGuard &) = delete;
        StopSignalGuard & operator=(const StopSignalGuard &) = delete;
};

} // namespace checkpoint

#endif
