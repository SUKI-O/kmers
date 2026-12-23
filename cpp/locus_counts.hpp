#pragma once

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace locus_counts {
namespace fs = std::filesystem;

struct Key {
    std::uint64_t target;
    // High bits are the BAM reference ID. Low bits are position + 1,
    // so zero represents a query base with no reference coordinate.
    std::uint64_t coordinate;

    bool operator<(const Key& other) const {
        return std::tie(target, coordinate) < std::tie(other.target, other.coordinate);
    }
    bool operator==(const Key& other) const {
        return target == other.target && coordinate == other.coordinate;
    }
};

struct Entry {
    Key key;
    std::uint64_t count;
};
static_assert(sizeof(Entry) == 24);

// These native binary records are temporary and read by the same process.
inline void write_entry(std::ofstream& out, const Entry& entry) {
    out.write(reinterpret_cast<const char*>(&entry), sizeof(entry));
    if (!out) throw std::runtime_error("failed writing a location spill file");
}

inline bool read_entry(std::ifstream& in, Entry& entry) {
    if (in.read(reinterpret_cast<char*>(&entry), sizeof(entry))) return true;
    if (in.eof() && !in.bad() && in.gcount() == 0) return false;
    throw std::runtime_error("failed reading a location spill file");
}

inline void close_spill(std::ofstream& out) {
    out.close();
    if (!out) throw std::runtime_error("failed closing a location spill file");
}

class Buffer {
  public:
    Buffer(fs::path directory, std::vector<fs::path>& runs)
        : directory_(std::move(directory)), runs_(runs) {}

    void add(Key key) {
        ++counts_[key];
        if (counts_.size() == distinct_limit) flush();
    }

    void flush() {
        if (counts_.empty()) return;
        fs::create_directories(directory_);
        const auto path = directory_ / (std::to_string(runs_.size()) + ".bin");
        std::ofstream out(path, std::ios::binary);
        if (!out) throw std::runtime_error("cannot create location spill: " + path.string());
        sorted_.reserve(counts_.size());
        for (const auto& [key, count] : counts_) sorted_.push_back({key, count});
        std::sort(sorted_.begin(), sorted_.end(), [](const Entry& a, const Entry& b) {
            return a.key < b.key;
        });
        out.write(reinterpret_cast<const char*>(sorted_.data()), sorted_.size() * sizeof(Entry));
        if (!out) throw std::runtime_error("failed writing a location spill file");
        close_spill(out);
        runs_.push_back(path);
        counts_.clear();
        sorted_.clear();
    }

  private:
    struct KeyHash {
        std::size_t operator()(const Key& key) const noexcept {
            auto value = key.coordinate ^ (key.target * 0x9e3779b97f4a7c15ULL);
            value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
            value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
            return static_cast<std::size_t>(value ^ (value >> 31));
        }
    };
    static constexpr std::size_t distinct_limit = 131072;
    fs::path directory_;
    std::vector<fs::path>& runs_;
    std::unordered_map<Key, std::uint64_t, KeyHash> counts_;
    std::vector<Entry> sorted_;
};

template <typename Emit>
void merge_group(const std::vector<fs::path>& paths, std::size_t first, std::size_t last, Emit emit) {
    struct Head {
        Entry entry;
        std::size_t source;
    };
    const auto later = [](const Head& a, const Head& b) { return b.entry.key < a.entry.key; };
    std::priority_queue<Head, std::vector<Head>, decltype(later)> heads(later);
    std::vector<std::ifstream> inputs(last - first);
    for (std::size_t i = 0; i < inputs.size(); ++i) {
        inputs[i].open(paths[first + i], std::ios::binary);
        if (!inputs[i]) throw std::runtime_error("cannot open location spill: " + paths[first + i].string());
        Entry entry{};
        if (read_entry(inputs[i], entry)) heads.push({entry, i});
    }
    std::optional<Entry> pending;
    while (!heads.empty()) {
        auto head = heads.top();
        heads.pop();
        if (pending && pending->key == head.entry.key) {
            pending->count += head.entry.count;
        } else {
            if (pending) emit(*pending);
            pending = head.entry;
        }
        if (read_entry(inputs[head.source], head.entry)) heads.push(head);
    }
    if (pending) emit(*pending);
}

template <typename Emit>
void merge(const fs::path& directory, std::vector<fs::path> runs, Emit emit) {
    constexpr std::size_t fan_in = 32;
    std::size_t pass = 0;
    while (runs.size() > fan_in) {
        std::vector<fs::path> next;
        for (std::size_t first = 0; first < runs.size(); first += fan_in) {
            const auto last = std::min(first + fan_in, runs.size());
            const auto path = directory / ("merge_" + std::to_string(pass) + "_" +
                                           std::to_string(first) + ".bin");
            std::ofstream out(path, std::ios::binary);
            if (!out) throw std::runtime_error("cannot create location spill: " + path.string());
            merge_group(runs, first, last, [&](const Entry& entry) { write_entry(out, entry); });
            close_spill(out);
            next.push_back(path);
            for (auto i = first; i < last; ++i) fs::remove(runs[i]);
        }
        runs = std::move(next);
        ++pass;
    }
    merge_group(runs, 0, runs.size(), emit);
    for (const auto& path : runs) fs::remove(path);
}
}
