#include <htslib/hts.h>
#include <htslib/sam.h>

#include "locus_counts.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <sstream>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

constexpr std::array<char, 4> SUPER_MAGIC{'S', 'M', 'B', '1'};
constexpr std::array<char, 4> COMPACT_MAGIC{'S', 'M', 'B', '2'};
constexpr std::array<char, 4> KEY_SHARD_MAGIC{'C', 'K', 'S', '1'};
constexpr std::array<char, 4> COUNT_MAGIC{'K', 'C', 'T', '1'};
constexpr int LONG_RECORD = 255;

enum class Partition { minimizer, canonical_hash };

struct Options {
    fs::path bam;
    fs::path output_dir;
    fs::path locate_targets;
    int k = 21;
    int s = 11;
    int m = 9;
    int prefix_bits = 6;
    int threads = 12;
    int bam_threads = 4;
    int count_threads = 8;
    int min_mapq = 0;
    std::size_t queue_capacity = 4096;
    std::uint64_t progress_every = 5'000'000;
    bool skip_duplicates = false;
    bool require_contiguous_mapping = true;
    bool keep_bins = false;
    bool compact_shards = false;
    std::optional<bool> location_by_locus;
    Partition partition = Partition::minimizer;

    bool by_locus() const {
        return !locate_targets.empty() && location_by_locus.value_or(true);
    }
};

struct ReadRecord {
    std::vector<std::uint8_t> bases;
    std::vector<std::uint32_t> cigar;
    std::int32_t reference_start = -1;
    std::int32_t reference_id = -1;
    std::string name;
    std::string contig;
    std::uint16_t flag = 0;
};

struct RunMetrics {
    std::atomic<std::uint64_t> eligible_reads{0};
    std::atomic<std::uint64_t> selected_syncmers{0};
    std::atomic<std::uint64_t> supermers{0};
    std::uint64_t packed_bin_bytes = 0;
    std::uint64_t shard_bytes = 0;
    std::uint64_t peak_packed_bin_bytes = 0;
    std::uint64_t distinct_kmers = 0;
    std::uint64_t total_occurrences = 0;
    double binning_seconds = 0.0;
    double merge_seconds = 0.0;
    double counting_seconds = 0.0;
    double total_seconds = 0.0;
};

template <typename T>
class BoundedQueue {
  public:
    explicit BoundedQueue(std::size_t capacity) : capacity_(capacity) {
        if (capacity == 0) throw std::invalid_argument("queue capacity must be positive");
    }

    void push(T value) {
        std::unique_lock lock(mutex_);
        not_full_.wait(lock, [&] { return queue_.size() < capacity_ || closed_; });
        if (closed_) throw std::runtime_error("push to closed queue");
        queue_.push(std::move(value));
        not_empty_.notify_one();
    }

    bool pop(T& value) {
        std::unique_lock lock(mutex_);
        not_empty_.wait(lock, [&] { return !queue_.empty() || closed_; });
        if (queue_.empty()) return false;
        value = std::move(queue_.front());
        queue_.pop();
        not_full_.notify_one();
        return true;
    }

    void close() {
        std::lock_guard lock(mutex_);
        closed_ = true;
        not_empty_.notify_all();
        not_full_.notify_all();
    }

  private:
    std::size_t capacity_;
    std::queue<T> queue_;
    bool closed_ = false;
    std::mutex mutex_;
    std::condition_variable not_empty_;
    std::condition_variable not_full_;
};

std::uint64_t low_mask(int bases) {
    const int width = 2 * bases;
    return width == 64 ? std::numeric_limits<std::uint64_t>::max()
                       : ((std::uint64_t{1} << width) - 1);
}

std::uint64_t splitmix64(std::uint64_t value) {
    value += 0x9E3779B97F4A7C15ULL;
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9ULL);
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EBULL);
    return value ^ (value >> 31);
}

std::uint64_t compute_minimizer(std::uint64_t kmer, int k, int m) {
    const auto mask = low_mask(m);
    const int reverse_shift = 2 * (m - 1);
    std::uint64_t forward = 0;
    std::uint64_t reverse = 0;
    std::uint64_t minimum = mask;
    for (int i = 0; i < k; ++i) {
        const auto base = (kmer >> (2 * (k - 1 - i))) & 3ULL;
        forward = ((forward << 2) | base) & mask;
        reverse = (reverse >> 2) | ((base ^ 3ULL) << reverse_shift);
        if (i >= m - 1) minimum = std::min({minimum, forward, reverse});
    }
    return minimum;
}

std::uint64_t canonical_kmer(std::uint64_t forward, std::uint64_t reverse) {
    return std::min(forward, reverse);
}

int key_bytes(int k) {
    return (k + 3) / 4;
}

void write_u32_be(std::ostream& out, std::uint32_t value) {
    const std::array<char, 4> bytes{
        static_cast<char>((value >> 24) & 0xff), static_cast<char>((value >> 16) & 0xff),
        static_cast<char>((value >> 8) & 0xff), static_cast<char>(value & 0xff)};
    out.write(bytes.data(), bytes.size());
}

void write_u64_be(std::ostream& out, std::uint64_t value) {
    std::array<char, 8> bytes;
    for (int i = 0; i < 8; ++i) bytes[i] = static_cast<char>(value >> (56 - 8 * i));
    out.write(bytes.data(), bytes.size());
}

std::optional<std::uint32_t> read_u32_be(std::istream& in, bool allow_eof) {
    std::array<unsigned char, 4> bytes{};
    in.read(reinterpret_cast<char*>(bytes.data()), bytes.size());
    if (allow_eof && in.gcount() == 0 && in.eof() && !in.bad()) return std::nullopt;
    if (!in) throw std::runtime_error("truncated 32-bit packed value");
    return (std::uint32_t{bytes[0]} << 24) | (std::uint32_t{bytes[1]} << 16) |
           (std::uint32_t{bytes[2]} << 8) | std::uint32_t{bytes[3]};
}

class ShardWriter {
  public:
    ShardWriter(const fs::path& path, bool compact, int key_width)
        : output_(path, std::ios::binary), compact_(compact),
          key_width_(key_width), key_buffer_(key_width ? 8192 : 0) {
        if (!output_) throw std::runtime_error("cannot create packed bin: " + path.string());
        const auto& magic = key_width ? KEY_SHARD_MAGIC : (compact_ ? COMPACT_MAGIC : SUPER_MAGIC);
        output_.write(magic.data(), magic.size());
    }

    void write_key(std::uint64_t key) {
        if (key_cursor_ + key_width_ > key_buffer_.size()) flush_keys();
        for (int shift = 8 * (key_width_ - 1); shift >= 0; shift -= 8) {
            key_buffer_[key_cursor_++] = static_cast<char>(key >> shift);
        }
    }

    void write(const std::vector<std::uint8_t>& bases, std::size_t start,
               std::size_t length, std::vector<unsigned char>& packed) {
        if (length == 0 || length > std::numeric_limits<std::uint32_t>::max()) {
            throw std::runtime_error("invalid super-mer length");
        }
        if (compact_ && length < LONG_RECORD) {
            output_.put(static_cast<char>(length));
        } else {
            if (compact_) output_.put(static_cast<char>(LONG_RECORD));
            write_u32_be(output_, static_cast<std::uint32_t>(length));
        }
        const std::size_t byte_width = (2 * length + 7) / 8;
        packed.assign(byte_width, 0);
        const std::size_t padding = byte_width * 8 - 2 * length;
        for (std::size_t i = 0; i < length; ++i) {
            const auto base = bases.at(start + i);
            if (base > 3) throw std::runtime_error("invalid base inside super-mer");
            const std::size_t bit = padding + 2 * i;
            packed[bit / 8] |= static_cast<unsigned char>(base << (6 - bit % 8));
        }
        output_.write(reinterpret_cast<const char*>(packed.data()), packed.size());
        if (!output_) throw std::runtime_error("failed writing packed super-mer");
    }

    void close() {
        if (key_cursor_) flush_keys();
        output_.close();
        if (!output_) throw std::runtime_error("failed closing packed bin");
    }

  private:
    void flush_keys() {
        output_.write(key_buffer_.data(), key_cursor_);
        if (!output_) throw std::runtime_error("failed writing canonical key shard");
        key_cursor_ = 0;
    }

    std::ofstream output_;
    bool compact_;
    int key_width_;
    std::vector<char> key_buffer_;
    std::size_t key_cursor_ = 0;
};

class WorkerBins {
  public:
    WorkerBins(fs::path directory, int bin_count, bool compact, int key_width)
        : directory_(std::move(directory)), writers_(bin_count), compact_(compact),
          key_width_(key_width) {
        fs::create_directories(directory_);
    }

    void write(int bin, const std::vector<std::uint8_t>& bases,
               std::size_t start, std::size_t length) {
        writer(bin).write(bases, start, length, packed_);
    }

    void write_key(int bin, std::uint64_t key) {
        writer(bin).write_key(key);
    }

    void close() {
        for (auto& writer : writers_) {
            if (writer) writer->close();
        }
    }

    static std::string padded(int value) {
        std::ostringstream out;
        out << std::setw(3) << std::setfill('0') << value;
        return out.str();
    }

  private:
    ShardWriter& writer(int bin) {
        auto& entry = writers_.at(bin);
        if (!entry) {
            auto path = directory_ / ("bin_" + padded(bin) + ".bin");
            entry = std::make_unique<ShardWriter>(path, compact_, key_width_);
        }
        return *entry;
    }

    fs::path directory_;
    std::vector<std::unique_ptr<ShardWriter>> writers_;
    std::vector<unsigned char> packed_;
    bool compact_;
    int key_width_;
};

void fill_reference_positions(const ReadRecord& read, std::vector<std::int32_t>& positions) {
    positions.assign(read.bases.size(), -1);
    std::size_t query = 0;
    std::int64_t reference = read.reference_start;
    for (const auto packed : read.cigar) {
        const int op = bam_cigar_op(packed);
        const std::uint32_t length = bam_cigar_oplen(packed);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            for (std::uint32_t i = 0; i < length && query < positions.size(); ++i) {
                positions[query++] = static_cast<std::int32_t>(reference++);
            }
        } else {
            if (bam_cigar_type(op) & 1) query += length;
            if (bam_cigar_type(op) & 2) reference += length;
        }
    }
}

bool contiguous_window(const std::vector<std::int32_t>& positions,
                       std::size_t start, int k) {
    if (positions.empty()) return true;
    if (start + static_cast<std::size_t>(k) > positions.size()) return false;
    for (int i = 0; i < k; ++i) {
        if (positions[start + i] < 0) return false;
        if (i > 0 && std::abs(positions[start + i] - positions[start + i - 1]) != 1) {
            return false;
        }
    }
    return true;
}

template <typename Emit>
void scan_syncmers(const ReadRecord& read, const Options& options,
                   const std::vector<std::int32_t>& positions, Emit emit) {
    const auto k_mask = low_mask(options.k);
    const auto s_mask = low_mask(options.s);
    const int k_reverse_shift = 2 * (options.k - 1);
    const int s_reverse_shift = 2 * (options.s - 1);
    std::uint64_t k_forward = 0, k_reverse = 0, s_forward = 0, s_reverse = 0;
    int valid = 0;
    std::deque<std::pair<int, std::uint64_t>> minima;

    for (std::size_t index = 0; index < read.bases.size(); ++index) {
        const auto base = read.bases[index];
        const int end = static_cast<int>(index) + 1;
        if (base > 3) {
            k_forward = k_reverse = s_forward = s_reverse = 0;
            valid = 0;
            minima.clear();
            continue;
        }
        const auto complement = base ^ 3U;
        k_forward = ((k_forward << 2) | base) & k_mask;
        k_reverse = (k_reverse >> 2) | (std::uint64_t{complement} << k_reverse_shift);
        s_forward = ((s_forward << 2) | base) & s_mask;
        s_reverse = (s_reverse >> 2) | (std::uint64_t{complement} << s_reverse_shift);
        ++valid;
        if (valid < options.s) continue;

        const auto canonical_smer = std::min(s_forward, s_reverse);
        const int left = end - options.k;
        const int right = end - options.s;
        while (!minima.empty() && minima.front().first < left) minima.pop_front();
        while (!minima.empty() && minima.back().second > canonical_smer) minima.pop_back();
        minima.emplace_back(right, canonical_smer);
        if (valid < options.k) continue;
        if (minima.front().first != left && canonical_smer != minima.front().second) continue;
        if (!contiguous_window(positions, left, options.k)) continue;
        emit(left, k_forward, k_reverse);
    }
}

void process_read(const ReadRecord& read, const Options& options, WorkerBins& bins,
                  RunMetrics& metrics) {
    std::vector<std::int32_t> positions;
    if (options.require_contiguous_mapping) fill_reference_positions(read, positions);
    const auto bin_mask = (std::uint64_t{1} << options.prefix_bits) - 1;
    const bool direct = options.partition == Partition::canonical_hash;
    bool active = false;
    int current_start = 0;
    int previous_position = 0;
    std::uint64_t previous_forward = 0;
    std::uint64_t current_minimizer = 0;
    const auto flush = [&] {
        if (!active) return;
        const auto length = static_cast<std::size_t>(previous_position - current_start + options.k);
        const auto bin = static_cast<int>(splitmix64(current_minimizer) & bin_mask);
        bins.write(bin, read.bases, current_start, length);
        metrics.supermers.fetch_add(1, std::memory_order_relaxed);
    };

    scan_syncmers(read, options, positions, [&](int left, std::uint64_t k_forward,
                                               std::uint64_t k_reverse) {
        metrics.selected_syncmers.fetch_add(1, std::memory_order_relaxed);
        if (direct) {
            const auto key = canonical_kmer(k_forward, k_reverse);
            const auto bin = static_cast<int>(splitmix64(key) & bin_mask);
            bins.write_key(bin, key);
            return;
        }
        const auto minimizer = compute_minimizer(k_forward, options.k, options.m);
        const int distance = left - previous_position;
        const bool merge = active && options.k > 1 && distance == 1 &&
                           minimizer == current_minimizer &&
                           (previous_forward & low_mask(options.k - 1)) == (k_forward >> 2);
        if (!merge) {
            flush();
            active = true;
            current_start = left;
            current_minimizer = minimizer;
        }
        previous_position = left;
        previous_forward = k_forward;
    });
    flush();
}

std::string elapsed_string(double seconds) {
    const auto rounded = static_cast<std::uint64_t>(seconds + 0.5);
    const auto hours = rounded / 3600;
    const auto minutes = (rounded % 3600) / 60;
    const auto secs = rounded % 60;
    std::ostringstream out;
    if (hours) out << hours << 'h' << ' ' << std::setw(2) << std::setfill('0') << minutes << 'm' << ' ';
    else if (minutes) out << minutes << 'm' << ' ';
    out << std::setw(2) << std::setfill('0') << secs << 's';
    return out.str();
}

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void check_hts(int status, const std::string& message) {
    if (status < 0) throw std::runtime_error(message);
}

void produce_reads(const Options& options, BoundedQueue<ReadRecord>& queue,
                   std::atomic<bool>& failed, std::exception_ptr& error,
                   std::mutex& error_mutex, std::vector<std::string>* reference_names) {
    samFile* raw_file = nullptr;
    sam_hdr_t* raw_header = nullptr;
    bam1_t* raw_record = nullptr;
    try {
        raw_file = sam_open(options.bam.c_str(), "rb");
        if (!raw_file) throw std::runtime_error("cannot open BAM: " + options.bam.string());
        check_hts(hts_set_threads(raw_file, options.bam_threads), "failed to set BAM threads");
        raw_header = sam_hdr_read(raw_file);
        if (!raw_header) throw std::runtime_error("cannot read BAM header");
        if (reference_names) {
            for (int tid = 0; tid < sam_hdr_nref(raw_header); ++tid) {
                const auto* name = sam_hdr_tid2name(raw_header, tid);
                if (!name) throw std::runtime_error("invalid reference name in BAM header");
                reference_names->emplace_back(name);
            }
        }
        raw_record = bam_init1();
        if (!raw_record) throw std::bad_alloc();

        int read_status = 0;
        while (!failed.load(std::memory_order_relaxed) &&
               (read_status = sam_read1(raw_file, raw_header, raw_record)) >= 0) {
            const auto flag = raw_record->core.flag;
            if (flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
            if (options.skip_duplicates && (flag & BAM_FDUP)) continue;
            if (raw_record->core.qual < options.min_mapq || raw_record->core.l_qseq < options.k) continue;

            ReadRecord read;
            read.reference_start = raw_record->core.pos;
            read.bases.resize(raw_record->core.l_qseq);
            const auto* encoded = bam_get_seq(raw_record);
            for (std::size_t i = 0; i < read.bases.size(); ++i) {
                const auto code = bam_seqi(encoded, i);
                switch (code) {
                    case 1: read.bases[i] = 0; break;  // A
                    case 2: read.bases[i] = 1; break;  // C
                    case 4: read.bases[i] = 2; break;  // G
                    case 8: read.bases[i] = 3; break;  // T
                    default: read.bases[i] = 4; break;
                }
            }
            if (options.by_locus()) {
                read.reference_id = raw_record->core.tid;
                if (read.reference_id < 0 || read.reference_id >= sam_hdr_nref(raw_header)) {
                    throw std::runtime_error("mapped alignment has an invalid contig");
                }
            } else if (!options.locate_targets.empty()) {
                read.name = bam_get_qname(raw_record);
                const auto* contig = sam_hdr_tid2name(raw_header, raw_record->core.tid);
                if (!contig) throw std::runtime_error("mapped alignment has an invalid contig");
                read.contig = contig;
                read.flag = flag;
            }
            if (options.require_contiguous_mapping || !options.locate_targets.empty()) {
                const auto* cigar = bam_get_cigar(raw_record);
                read.cigar.assign(cigar, cigar + raw_record->core.n_cigar);
            }
            queue.push(std::move(read));
        }
        if (read_status < -1) throw std::runtime_error("error while reading BAM records");
    } catch (...) {
        failed.store(true, std::memory_order_relaxed);
        std::lock_guard lock(error_mutex);
        if (!error) error = std::current_exception();
    }
    if (raw_record) bam_destroy1(raw_record);
    if (raw_header) sam_hdr_destroy(raw_header);
    if (raw_file) sam_close(raw_file);
    queue.close();
}

struct BinFiles {
    std::string name;
    std::vector<fs::path> paths;
};

std::vector<BinFiles> collect_shards(const Options& options) {
    const int bin_count = 1 << options.prefix_bits;
    const auto shard_root = options.output_dir / "shards";
    std::vector<BinFiles> bins;
    for (int bin = 0; bin < bin_count; ++bin) {
        BinFiles files{"bin_" + WorkerBins::padded(bin), {}};
        for (int worker = 0; worker < options.threads; ++worker) {
            const auto path = shard_root / ("worker_" + std::to_string(worker)) /
                              (files.name + ".bin");
            if (fs::exists(path)) files.paths.push_back(path);
        }
        if (!files.paths.empty()) bins.push_back(std::move(files));
    }
    return bins;
}

void merge_shards(std::vector<BinFiles>& bins, const fs::path& bin_root) {
    fs::create_directories(bin_root);
    std::array<char, 1 << 20> buffer{};
    for (auto& bin : bins) {
        const auto destination = bin_root / (bin.name + ".bin");
        std::ofstream output(destination, std::ios::binary);
        if (!output) throw std::runtime_error("cannot create merged bin");
        output.write(SUPER_MAGIC.data(), SUPER_MAGIC.size());
        for (const auto& shard : bin.paths) {
            std::ifstream input(shard, std::ios::binary);
            std::array<char, 4> magic{};
            input.read(magic.data(), magic.size());
            if (magic != SUPER_MAGIC) throw std::runtime_error("invalid shard header");
            while (input) {
                input.read(buffer.data(), buffer.size());
                output.write(buffer.data(), input.gcount());
                if (!output) throw std::runtime_error("failed writing merged bin");
            }
            if (input.bad() || !input.eof()) throw std::runtime_error("failed reading shard");
        }
        output.close();
        if (!output) throw std::runtime_error("failed closing merged bin");
        bin.paths = {destination};
    }
}

std::optional<std::uint32_t> read_packed_record(std::istream& input, bool compact,
                                               std::vector<unsigned char>& packed) {
    std::optional<std::uint32_t> length;
    if (compact) {
        const int prefix = input.get();
        if (prefix == std::char_traits<char>::eof()) {
            if (input.eof() && !input.bad()) return std::nullopt;
            throw std::runtime_error("failed reading compact packed record");
        }
        if (prefix == LONG_RECORD) {
            length = read_u32_be(input, false);
        } else {
            length = static_cast<std::uint32_t>(prefix);
        }
    } else {
        length = read_u32_be(input, true);
        if (!length) return std::nullopt;
    }
    const auto base_count = *length;
    if (base_count == 0) throw std::runtime_error("zero-length packed record");
    packed.resize((2ULL * base_count + 7) / 8);
    input.read(reinterpret_cast<char*>(packed.data()), packed.size());
    if (!input) throw std::runtime_error("truncated packed record body");
    return length;
}

struct BinCountResult {
    std::uint64_t distinct = 0;
    std::uint64_t occurrences = 0;
};

std::uint64_t count_key_shard(std::istream& input, int k,
                              std::unordered_map<std::uint64_t, std::uint64_t>& counts) {
    constexpr std::size_t keys_per_read = 8192;
    std::array<unsigned char, keys_per_read * 8> buffer;
    const auto width = static_cast<std::size_t>(key_bytes(k));
    std::uint64_t occurrences = 0;
    while (true) {
        input.read(reinterpret_cast<char*>(buffer.data()), keys_per_read * width);
        const auto bytes_read = static_cast<std::size_t>(input.gcount());
        if (input.bad() || (input.fail() && !input.eof()) || bytes_read % width != 0) {
            throw std::runtime_error("failed reading canonical key shard");
        }
        for (std::size_t offset = 0; offset < bytes_read; offset += width) {
            std::uint64_t key = 0;
            for (std::size_t i = 0; i < width; ++i) key = (key << 8) | buffer[offset + i];
            ++counts[key];
        }
        occurrences += bytes_read / width;
        if (input.eof()) return occurrences;
    }
}

BinCountResult count_bin(const BinFiles& bin, const fs::path& count_dir, int k) {
    std::unordered_map<std::uint64_t, std::uint64_t> counts;
    std::vector<unsigned char> packed;
    std::uint64_t occurrences = 0;
    const auto mask = low_mask(k);
    const int reverse_shift = 2 * (k - 1);
    const auto window = static_cast<std::size_t>(k);
    for (const auto& path : bin.paths) {
        std::ifstream input(path, std::ios::binary);
        std::array<char, 4> magic{};
        input.read(magic.data(), magic.size());
        if (magic == KEY_SHARD_MAGIC) {
            occurrences += count_key_shard(input, k, counts);
            continue;
        }
        if (magic != SUPER_MAGIC && magic != COMPACT_MAGIC) {
            throw std::runtime_error("invalid packed bin: " + path.string());
        }
        while (const auto length = read_packed_record(input, magic == COMPACT_MAGIC, packed)) {
            const auto base_count = *length;
            if (base_count < window) throw std::runtime_error("short super-mer");
            const std::size_t padding = packed.size() * 8 - 2ULL * base_count;
            std::uint64_t forward = 0, reverse = 0;
            for (std::size_t i = 0; i < base_count; ++i) {
                const auto bit = padding + 2 * i;
                const auto base = (packed[bit / 8] >> (6 - bit % 8)) & 3U;
                forward = ((forward << 2) | base) & mask;
                reverse = (reverse >> 2) | (std::uint64_t{base ^ 3U} << reverse_shift);
                if (i + 1 >= window) ++counts[canonical_kmer(forward, reverse)];
            }
            occurrences += base_count - window + 1;
        }
    }

    std::vector<std::pair<std::uint64_t, std::uint64_t>> sorted(counts.begin(), counts.end());
    std::sort(sorted.begin(), sorted.end());
    const auto output_path = count_dir / (bin.name + ".kct");
    std::ofstream output(output_path, std::ios::binary);
    if (!output) throw std::runtime_error("cannot create count file");
    output.write(COUNT_MAGIC.data(), COUNT_MAGIC.size());
    write_u32_be(output, static_cast<std::uint32_t>(k));
    write_u64_be(output, sorted.size());
    for (const auto& [key, count] : sorted) {
        write_u64_be(output, key);
        write_u64_be(output, count);
    }
    output.close();
    if (!output) throw std::runtime_error("failed writing count file: " + output_path.string());
    return {sorted.size(), occurrences};
}

BinCountResult count_bins(const Options& options, const std::vector<BinFiles>& bins) {
    const auto count_dir = options.output_dir / "counts";
    fs::create_directories(count_dir);
    std::atomic<std::size_t> next{0};
    std::atomic<std::uint64_t> distinct{0};
    std::atomic<std::uint64_t> occurrences{0};
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    std::mutex output_mutex;
    const int worker_count = std::max(1, std::min<int>(options.count_threads, bins.size()));
    std::vector<std::thread> workers;
    for (int worker = 0; worker < worker_count; ++worker) {
        workers.emplace_back([&] {
            try {
                while (!failed.load(std::memory_order_relaxed)) {
                    const auto index = next.fetch_add(1);
                    if (index >= bins.size()) break;
                    const auto result = count_bin(bins[index], count_dir, options.k);
                    distinct.fetch_add(result.distinct);
                    occurrences.fetch_add(result.occurrences);
                    std::lock_guard output_lock(output_mutex);
                    std::cerr << "Counted " << bins[index].name << ".bin: "
                              << result.distinct << " distinct k-mers\n";
                }
            } catch (...) {
                failed.store(true);
                std::lock_guard lock(error_mutex);
                if (!error) error = std::current_exception();
            }
        });
    }
    for (auto& worker : workers) worker.join();
    if (error) std::rethrow_exception(error);
    return {distinct.load(), occurrences.load()};
}

std::string json_escape(const std::string& value) {
    std::string result;
    for (const char c : value) {
        if (c == '\\' || c == '"') result.push_back('\\');
        result.push_back(c);
    }
    return result;
}

void write_metrics(const Options& options, const RunMetrics& metrics) {
    const bool direct = options.partition == Partition::canonical_hash;
    std::ofstream out(options.output_dir / "metrics.json");
    out << std::fixed << std::setprecision(6)
        << "{\n"
        << "  \"implementation\": \"cpp\",\n"
        << "  \"status\": \"success\",\n"
        << "  \"bam\": \"" << json_escape(fs::absolute(options.bam).string()) << "\",\n"
        << "  \"k\": " << options.k << ",\n"
        << "  \"s\": " << options.s << ",\n"
        << "  \"partition\": \"" << (direct ? "canonical-hash" : "minimizer") << "\",\n"
        << "  \"m\": " << (direct ? "null" : std::to_string(options.m)) << ",\n"
        << "  \"prefix_bits\": " << options.prefix_bits << ",\n"
        << "  \"threads\": " << options.threads << ",\n"
        << "  \"bam_threads\": " << options.bam_threads << ",\n"
        << "  \"count_threads\": " << options.count_threads << ",\n"
        << "  \"min_mapq\": " << options.min_mapq << ",\n"
        << "  \"skip_duplicates\": " << (options.skip_duplicates ? "true" : "false") << ",\n"
        << "  \"require_contiguous_mapping\": "
        << (options.require_contiguous_mapping ? "true" : "false") << ",\n"
        << "  \"eligible_reads\": " << metrics.eligible_reads.load() << ",\n"
        << "  \"selected_syncmers\": " << metrics.selected_syncmers.load() << ",\n"
        << "  \"supermers\": " << metrics.supermers.load() << ",\n"
        << "  \"compact_shards\": " << (options.compact_shards ? "true" : "false") << ",\n"
        << "  \"shard_bytes\": " << metrics.shard_bytes << ",\n"
        << "  \"packed_bin_bytes\": " << metrics.packed_bin_bytes << ",\n"
        << "  \"peak_packed_bin_bytes\": " << metrics.peak_packed_bin_bytes << ",\n"
        << "  \"distinct_kmers\": " << metrics.distinct_kmers << ",\n"
        << "  \"total_occurrences\": " << metrics.total_occurrences << ",\n"
        << "  \"binning_seconds\": " << metrics.binning_seconds << ",\n"
        << "  \"merge_seconds\": " << metrics.merge_seconds << ",\n"
        << "  \"counting_seconds\": " << metrics.counting_seconds << ",\n"
        << "  \"total_seconds\": " << metrics.total_seconds << "\n"
        << "}\n";
}

void usage(std::ostream& out) {
    out << "Usage: kmer_pipeline --bam FILE --output-dir DIR [options]\n\n"
        << "  --k N                         k-mer length (default 21)\n"
        << "  --s N                         closed-syncmer s length (default 11)\n"
        << "  --partition MODE              minimizer (default) or canonical-hash\n"
        << "  --m N                         minimizer length (default 9, minimizer mode only)\n"
        << "  --prefix-bits N               bin partition bits (default 6)\n"
        << "  --threads N                   syncmer worker threads (default 12)\n"
        << "  --bam-threads N               HTSlib decompression threads (default 4)\n"
        << "  --count-threads N             parallel bin counters (default 8)\n"
        << "  --queue-capacity N            maximum queued reads (default 4096)\n"
        << "  --min-mapq N                  minimum mapping quality (default 0)\n"
        << "  --skip-duplicates             exclude duplicate alignments\n"
        << "  --locate-targets FILE         write positions.tsv for canonical DNA/count pairs\n"
        << "  --by-locus                    aggregate location hits by k-mer, contig, and start (default)\n"
        << "  --per-read                    write one location row per occurrence\n"
        << "  --no-require-contiguous-mapping  skip CIGAR continuity filtering\n"
        << "  --keep-bins                   retain packed SMB1 intermediates\n"
        << "  --no-keep-bins                count directly from temporary shards (default)\n"
        << "  --compact-shards              use shorter temporary record prefixes (no-keep-bins only)\n";
}

Options parse_options(int argc, char** argv) {
    Options options;
    auto require_value = [&](int& i, const std::string& name) -> std::string {
        if (++i >= argc) throw std::invalid_argument("missing value for " + name);
        return argv[i];
    };
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            usage(std::cout);
            std::exit(0);
        } else if (arg == "--bam") options.bam = require_value(i, arg);
        else if (arg == "--output-dir") options.output_dir = require_value(i, arg);
        else if (arg == "--locate-targets") options.locate_targets = require_value(i, arg);
        else if (arg == "--k") options.k = std::stoi(require_value(i, arg));
        else if (arg == "--s") options.s = std::stoi(require_value(i, arg));
        else if (arg == "--m") options.m = std::stoi(require_value(i, arg));
        else if (arg == "--partition") {
            const auto mode = require_value(i, arg);
            if (mode == "minimizer") options.partition = Partition::minimizer;
            else if (mode == "canonical-hash") options.partition = Partition::canonical_hash;
            else throw std::invalid_argument("invalid partition mode: " + mode);
        }
        else if (arg == "--prefix-bits") options.prefix_bits = std::stoi(require_value(i, arg));
        else if (arg == "--threads") options.threads = std::stoi(require_value(i, arg));
        else if (arg == "--bam-threads") options.bam_threads = std::stoi(require_value(i, arg));
        else if (arg == "--count-threads") options.count_threads = std::stoi(require_value(i, arg));
        else if (arg == "--queue-capacity") options.queue_capacity = std::stoull(require_value(i, arg));
        else if (arg == "--min-mapq") options.min_mapq = std::stoi(require_value(i, arg));
        else if (arg == "--skip-duplicates") options.skip_duplicates = true;
        else if (arg == "--by-locus" || arg == "--per-read") {
            const bool by_locus = arg == "--by-locus";
            if (options.location_by_locus && options.location_by_locus != by_locus) {
                throw std::invalid_argument("--by-locus and --per-read are mutually exclusive");
            }
            options.location_by_locus = by_locus;
        }
        else if (arg == "--no-require-contiguous-mapping") options.require_contiguous_mapping = false;
        else if (arg == "--require-contiguous-mapping") options.require_contiguous_mapping = true;
        else if (arg == "--keep-bins") options.keep_bins = true;
        else if (arg == "--no-keep-bins") options.keep_bins = false;
        else if (arg == "--compact-shards") options.compact_shards = true;
        else throw std::invalid_argument("unknown argument: " + arg);
    }
    if (options.bam.empty() || options.output_dir.empty()) {
        throw std::invalid_argument("--bam and --output-dir are required");
    }
    const bool direct = options.partition == Partition::canonical_hash;
    if (!(1 <= options.s && options.s <= options.k && options.k <= 31)) {
        throw std::invalid_argument("require 1 <= s <= k <= 31");
    }
    if (options.locate_targets.empty() && !direct && !(1 <= options.m && options.m <= options.k)) {
        throw std::invalid_argument("require 1 <= m <= k in minimizer mode");
    }
    if (options.locate_targets.empty() &&
        (options.prefix_bits < 1 || options.prefix_bits > 16 ||
         (!direct && options.prefix_bits > 2 * options.m))) {
        throw std::invalid_argument("invalid prefix-bits");
    }
    if (std::min({options.threads, options.bam_threads, options.count_threads}) < 1 ||
        options.min_mapq < 0 || options.min_mapq > 255 || options.queue_capacity == 0) {
        throw std::invalid_argument("invalid thread, queue, or MAPQ setting");
    }
    if (!fs::is_regular_file(options.bam)) throw std::invalid_argument("BAM not found");
    if (options.location_by_locus.has_value() && options.locate_targets.empty()) {
        throw std::invalid_argument("--by-locus and --per-read require --locate-targets");
    }
    if (options.keep_bins && options.compact_shards) {
        throw std::invalid_argument("--compact-shards requires --no-keep-bins");
    }
    if (direct && (options.keep_bins || options.compact_shards)) {
        throw std::invalid_argument("canonical-hash uses fixed-width temporary keys; "
                                    "omit --keep-bins and --compact-shards");
    }
    if (fs::exists(options.output_dir)) throw std::invalid_argument("output directory already exists");
    return options;
}

template <typename ProcessWorker>
std::uint64_t scan_bam(const Options& options, ProcessWorker process_worker,
                       std::vector<std::string>* reference_names = nullptr) {
    const auto start = Clock::now();
    std::atomic<std::uint64_t> reads{0};
    BoundedQueue<ReadRecord> queue(options.queue_capacity);
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    std::mutex output_mutex;
    std::thread producer(produce_reads, std::cref(options), std::ref(queue),
                         std::ref(failed), std::ref(error), std::ref(error_mutex), reference_names);
    std::vector<std::thread> workers;
    for (int worker_id = 0; worker_id < options.threads; ++worker_id) {
        workers.emplace_back([&, worker_id] {
            try {
                process_worker(worker_id, [&](auto process) {
                    ReadRecord read;
                    while (!failed.load(std::memory_order_relaxed) && queue.pop(read)) {
                        process(read);
                        const auto completed = reads.fetch_add(1, std::memory_order_relaxed) + 1;
                        if (options.progress_every && completed % options.progress_every == 0) {
                            std::lock_guard lock(output_mutex);
                            std::cerr << "Processed " << completed << " eligible reads | elapsed "
                                      << elapsed_string(seconds_since(start)) << '\n';
                        }
                    }
                });
            } catch (...) {
                failed.store(true);
                queue.close();
                std::lock_guard lock(error_mutex);
                if (!error) error = std::current_exception();
            }
        });
    }
    producer.join();
    for (auto& worker : workers) worker.join();
    if (error) std::rethrow_exception(error);
    return reads;
}

int run(const Options& options) {
    const auto total_start = Clock::now();
    if (!fs::create_directories(options.output_dir)) {
        throw std::runtime_error("output directory already exists");
    }
    const auto shard_root = options.output_dir / "shards";
    fs::create_directory(shard_root);
    RunMetrics metrics;
    const bool direct = options.partition == Partition::canonical_hash;
    const auto binning_start = Clock::now();
    metrics.eligible_reads = scan_bam(options, [&](int worker_id, auto scan) {
        WorkerBins bins(shard_root / ("worker_" + std::to_string(worker_id)),
                        1 << options.prefix_bits, options.compact_shards,
                        direct ? key_bytes(options.k) : 0);
        scan([&](const ReadRecord& read) { process_read(read, options, bins, metrics); });
        bins.close();
    });

    auto bins = collect_shards(options);
    for (const auto& bin : bins) {
        for (const auto& path : bin.paths) metrics.shard_bytes += fs::file_size(path);
    }
    metrics.packed_bin_bytes = metrics.peak_packed_bin_bytes = metrics.shard_bytes;
    if (options.keep_bins) {
        const auto merge_start = Clock::now();
        merge_shards(bins, options.output_dir / "bins");
        metrics.packed_bin_bytes = 0;
        for (const auto& bin : bins) {
            metrics.packed_bin_bytes += fs::file_size(bin.paths.front());
        }
        metrics.peak_packed_bin_bytes += metrics.packed_bin_bytes;
        fs::remove_all(shard_root);
        metrics.merge_seconds = seconds_since(merge_start);
    }
    metrics.binning_seconds = seconds_since(binning_start);
    std::cerr << "Binning complete: " << metrics.eligible_reads.load() << " reads, "
              << metrics.selected_syncmers.load() << " selected syncmers";
    if (!direct) std::cerr << ", " << metrics.supermers.load() << " super-mers";
    std::cerr << " | " << elapsed_string(metrics.binning_seconds) << '\n';

    const auto counting_start = Clock::now();
    const auto count_result = count_bins(options, bins);
    metrics.counting_seconds = seconds_since(counting_start);
    metrics.distinct_kmers = count_result.distinct;
    metrics.total_occurrences = count_result.occurrences;
    if (metrics.total_occurrences != metrics.selected_syncmers.load()) {
        throw std::runtime_error("occurrence validation failed: recovered " +
                                 std::to_string(metrics.total_occurrences) + " but selected " +
                                 std::to_string(metrics.selected_syncmers.load()));
    }
    if (!options.keep_bins) fs::remove_all(shard_root);
    metrics.total_seconds = seconds_since(total_start);
    write_metrics(options, metrics);
    std::cerr << "Counting complete: " << metrics.distinct_kmers << " distinct k-mers, "
              << metrics.total_occurrences << " occurrences | "
              << elapsed_string(metrics.counting_seconds) << '\n'
              << "Total runtime: " << elapsed_string(metrics.total_seconds) << '\n';
    return 0;
}

struct LocationTarget {
    std::string dna;
    std::uint64_t expected;
};

void append_location_number(std::string& output, std::int32_t value) {
    char digits[16];
    const auto result = std::to_chars(digits, digits + sizeof(digits), value);
    output.append(digits, result.ptr);
}

std::uint64_t encode_target(const std::string& dna, int k) {
    if (dna.size() != static_cast<std::size_t>(k)) {
        throw std::invalid_argument("location target does not have k bases: " + dna);
    }
    const std::string bases = "ACGT";
    std::uint64_t forward = 0;
    std::uint64_t reverse = 0;
    for (std::size_t i = 0; i < dna.size(); ++i) {
        const auto base = bases.find(dna[i]);
        if (base == std::string::npos) throw std::invalid_argument("invalid location target: " + dna);
        forward = (forward << 2) | base;
        reverse |= static_cast<std::uint64_t>(base ^ 3U) << (2 * i);
    }
    if (forward > reverse) throw std::invalid_argument("location target must be canonical: " + dna);
    return forward;
}

using TargetIndex = std::unordered_map<std::uint64_t, std::size_t>;

template <typename ProcessWorker>
std::uint64_t scan_location_hits(const Options& options, const TargetIndex& index,
                                 ProcessWorker process_worker,
                                 std::vector<std::string>* reference_names = nullptr) {
    return scan_bam(options, [&](int worker_id, auto scan) {
        std::vector<std::int32_t> positions;
        const std::vector<std::int32_t> no_positions;
        process_worker(worker_id, [&](auto emit) {
            scan([&](const ReadRecord& read) {
                bool mapped_positions_ready = options.require_contiguous_mapping;
                if (mapped_positions_ready) fill_reference_positions(read, positions);
                const auto& selection_positions = options.require_contiguous_mapping ? positions : no_positions;
                scan_syncmers(read, options, selection_positions, [&](int left, std::uint64_t forward,
                                                                      std::uint64_t reverse) {
                    const auto match = index.find(canonical_kmer(forward, reverse));
                    if (match == index.end()) return;
                    if (!mapped_positions_ready) {
                        fill_reference_positions(read, positions);
                        mapped_positions_ready = true;
                    }
                    emit(match->second, read, left, positions[left]);
                });
            });
        });
    }, reference_names);
}

std::uint64_t write_locus_locations(const Options& options, const TargetIndex& index,
                                    const std::vector<LocationTarget>& targets,
                                    std::vector<std::uint64_t>& observed, std::ostream& out) {
    const auto spill_dir = options.output_dir / "locus_spills";
    std::vector<std::vector<fs::path>> worker_runs(options.threads);
    std::vector<std::string> reference_names;
    const auto reads = scan_location_hits(options, index, [&](int worker_id, auto scan) {
        locus_counts::Buffer buffer(spill_dir / std::to_string(worker_id), worker_runs[worker_id]);
        scan([&](std::size_t target, const ReadRecord& read, int, std::int32_t ref_start) {
            const auto position = ref_start < 0 ? 0 : std::uint64_t{1} + ref_start;
            const auto coordinate = (static_cast<std::uint64_t>(read.reference_id) << 32) | position;
            buffer.add({target, coordinate});
        });
        buffer.flush();
    }, &reference_names);

    std::vector<fs::path> runs;
    for (const auto& paths : worker_runs) runs.insert(runs.end(), paths.begin(), paths.end());
    std::cerr << "Merging " << runs.size() << " location spill files\n";
    out << "kmer\tcontig\tref_start\tcount\n";
    locus_counts::merge(spill_dir, std::move(runs), [&](const locus_counts::Entry& entry) {
        const auto target = entry.key.target;
        const auto tid = entry.key.coordinate >> 32;
        const auto position = static_cast<std::uint32_t>(entry.key.coordinate);
        out << targets.at(target).dna << '\t' << reference_names.at(tid) << '\t';
        if (position == 0) out << '.';
        else out << position - 1;
        out << '\t' << entry.count << '\n';
        if (!out) throw std::runtime_error("failed writing positions.tsv");
        observed.at(target) += entry.count;
    });
    if (fs::exists(spill_dir)) {
        for (int i = 0; i < options.threads; ++i) fs::remove(spill_dir / std::to_string(i));
        fs::remove(spill_dir);
    }
    return reads;
}

std::uint64_t write_read_locations(const Options& options, const TargetIndex& index,
                                   const std::vector<LocationTarget>& targets,
                                   std::vector<std::uint64_t>& observed, std::ostream& out) {
    out << "kmer\tread_id\tread_offset\tcontig\tref_start\talignment_strand\tbam_flag\n";
    std::mutex output_mutex;
    return scan_location_hits(options, index, [&](int, auto scan) {
        constexpr std::size_t flush_bytes = 1024 * 1024;
        std::string buffer;
        buffer.reserve(flush_bytes);
        std::vector<std::uint64_t> worker_counts(targets.size(), 0);
        const auto flush = [&] {
            if (buffer.empty()) return;
            std::lock_guard lock(output_mutex);
            out.write(buffer.data(), buffer.size());
            if (!out) throw std::runtime_error("failed writing positions.tsv");
            buffer.clear();
        };
        scan([&](std::size_t target, const ReadRecord& read, int left, std::int32_t ref_start) {
            buffer.append(targets[target].dna).push_back('\t');
            buffer.append(read.name).push_back('\t');
            append_location_number(buffer, left);
            buffer.push_back('\t');
            buffer.append(read.contig).push_back('\t');
            if (ref_start < 0) buffer.push_back('.');
            else append_location_number(buffer, ref_start);
            buffer.append((read.flag & BAM_FREVERSE) ? "\t-\t" : "\t+\t");
            append_location_number(buffer, read.flag);
            buffer.push_back('\n');
            ++worker_counts[target];
            if (buffer.size() >= flush_bytes) flush();
        });
        flush();
        std::lock_guard lock(output_mutex);
        for (std::size_t i = 0; i < observed.size(); ++i) observed[i] += worker_counts[i];
    });
}

int run_locations(const Options& options) {
    std::ifstream input(options.locate_targets);
    if (!input) throw std::runtime_error("cannot open targets: " + options.locate_targets.string());
    TargetIndex target_index;
    std::vector<LocationTarget> targets;
    std::string dna;
    while (input >> dna) {
        std::uint64_t expected = 0;
        if (!(input >> expected)) throw std::invalid_argument("missing expected count for " + dna);
        if (!target_index.emplace(encode_target(dna, options.k), targets.size()).second) {
            throw std::invalid_argument("duplicate location target: " + dna);
        }
        targets.push_back({dna, expected});
    }
    if (input.bad() || !input.eof()) throw std::runtime_error("failed reading location targets");
    if (targets.empty()) throw std::invalid_argument("no location targets");

    if (!fs::create_directories(options.output_dir)) {
        throw std::runtime_error("output directory already exists");
    }
    std::ofstream out(options.output_dir / "positions.tsv");
    if (!out) throw std::runtime_error("cannot create positions.tsv");
    std::vector<std::uint64_t> observed(targets.size(), 0);
    const auto reads = options.by_locus()
                           ? write_locus_locations(options, target_index, targets, observed, out)
                           : write_read_locations(options, target_index, targets, observed, out);
    out.close();
    if (!out) throw std::runtime_error("failed closing positions.tsv");
    std::uint64_t total = 0;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        const auto& target = targets[i];
        if (observed[i] != target.expected) {
            throw std::runtime_error("occurrence count mismatch for " + target.dna +
                                     ": expected " + std::to_string(target.expected) +
                                     ", found " + std::to_string(observed[i]));
        }
        total += observed[i];
    }
    std::cerr << "Validated " << total << " occurrences across " << targets.size()
              << " targets from " << reads << " eligible reads\n";
    return 0;
}

int main(int argc, char** argv) {
    try {
        const auto options = parse_options(argc, argv);
        return options.locate_targets.empty() ? run(options) : run_locations(options);
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
