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

#ifndef ECOEVOLITY_CHECKPOINT_HPP
#define ECOEVOLITY_CHECKPOINT_HPP

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

#include "error.hpp"

namespace checkpoint {

// Version of the checkpoint file format
const unsigned int FORMAT_VERSION = 1;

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


//////////////////////////////////////////////////////////////////////////////
// Files
//////////////////////////////////////////////////////////////////////////////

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

} // namespace checkpoint

#endif
