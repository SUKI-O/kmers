#include <htslib/hts.h>
#include <htslib/sam.h>

#include <algorithm>
#include <array>
#include <atomic>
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
constexpr std::array<char, 4> COUNT_MAGIC{'K', 'C', 'T', '1'};

struct Options {
    fs::path bam;
    fs::path output_dir;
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
};

struct ReadRecord {
    std::vector<std::uint8_t> bases;
    std::vector<std::uint32_t> cigar;
    std::int32_t reference_start = -1;
};

struct RunMetrics {
    std::atomic<std::uint64_t> eligible_reads{0};
    std::atomic<std::uint64_t> selected_syncmers{0};
    std::atomic<std::uint64_t> supermers{0};
    std::uint64_t packed_bin_bytes = 0;
    std::uint64_t distinct_kmers = 0;
    std::uint64_t total_occurrences = 0;
    double binning_seconds = 0.0;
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

void write_u32_be(std::ostream& out, std::uint32_t value) {
    const std::array<char, 4> bytes{
        static_cast<char>((value >> 24) & 0xff), static_cast<char>((value >> 16) & 0xff),
        static_cast<char>((value >> 8) & 0xff), static_cast<char>(value & 0xff)};
    out.write(bytes.data(), bytes.size());
}

void write_u64_be(std::ostream& out, std::uint64_t value) {
    std::array<char, 8> bytes{};
    for (int i = 0; i < 8; ++i) bytes[i] = static_cast<char>(value >> (56 - 8 * i));
    out.write(bytes.data(), bytes.size());
}

std::uint32_t read_u32_be(std::istream& in) {
    std::array<unsigned char, 4> bytes{};
    in.read(reinterpret_cast<char*>(bytes.data()), bytes.size());
    if (!in) throw std::runtime_error("truncated 32-bit packed value");
    return (std::uint32_t{bytes[0]} << 24) | (std::uint32_t{bytes[1]} << 16) |
           (std::uint32_t{bytes[2]} << 8) | std::uint32_t{bytes[3]};
}

class PackedBinWriter {
  public:
    explicit PackedBinWriter(const fs::path& path) : output_(path, std::ios::binary) {
        if (!output_) throw std::runtime_error("cannot create packed bin: " + path.string());
        output_.write(SUPER_MAGIC.data(), SUPER_MAGIC.size());
    }

    void write(const std::vector<std::uint8_t>& bases, std::size_t start, std::size_t length) {
        if (length == 0 || length > std::numeric_limits<std::uint32_t>::max()) {
            throw std::runtime_error("invalid super-mer length");
        }
        write_u32_be(output_, static_cast<std::uint32_t>(length));
        const std::size_t byte_width = (2 * length + 7) / 8;
        std::vector<unsigned char> packed(byte_width, 0);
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

  private:
    std::ofstream output_;
};

class WorkerBins {
  public:
    WorkerBins(fs::path directory, int bin_count)
        : directory_(std::move(directory)), writers_(bin_count) {
        fs::create_directories(directory_);
    }

    void write(int bin, const std::vector<std::uint8_t>& bases,
               std::size_t start, std::size_t length) {
        if (!writers_.at(bin)) {
            auto path = directory_ / ("bin_" + padded(bin) + ".bin");
            writers_[bin] = std::make_unique<PackedBinWriter>(path);
        }
        writers_[bin]->write(bases, start, length);
    }

    static std::string padded(int value) {
        std::ostringstream out;
        out << std::setw(3) << std::setfill('0') << value;
        return out.str();
    }

  private:
    fs::path directory_;
    std::vector<std::unique_ptr<PackedBinWriter>> writers_;
};

std::vector<std::int32_t> reference_positions(const ReadRecord& read) {
    std::vector<std::int32_t> positions(read.bases.size(), -1);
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
    return positions;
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

void process_read(const ReadRecord& read, const Options& options, WorkerBins& bins,
                  RunMetrics& metrics) {
    const auto positions = options.require_contiguous_mapping
                               ? reference_positions(read)
                               : std::vector<std::int32_t>{};
    const auto k_mask = low_mask(options.k);
    const auto s_mask = low_mask(options.s);
    const int k_reverse_shift = 2 * (options.k - 1);
    const int s_reverse_shift = 2 * (options.s - 1);
    std::uint64_t k_forward = 0, k_reverse = 0, s_forward = 0, s_reverse = 0;
    int valid = 0;
    std::deque<std::pair<int, std::uint64_t>> minima;

    bool active = false;
    int current_start = 0;
    int previous_position = 0;
    std::uint64_t previous_forward = 0;
    std::uint64_t current_minimizer = 0;

    const auto flush = [&] {
        if (!active) return;
        const auto length = static_cast<std::size_t>(previous_position - current_start + options.k);
        const auto bin = static_cast<int>(splitmix64(current_minimizer) &
                                          ((std::uint64_t{1} << options.prefix_bits) - 1));
        bins.write(bin, read.bases, current_start, length);
        metrics.supermers.fetch_add(1, std::memory_order_relaxed);
    };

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

        metrics.selected_syncmers.fetch_add(1, std::memory_order_relaxed);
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
    }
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
                   std::mutex& error_mutex) {
    samFile* raw_file = nullptr;
    sam_hdr_t* raw_header = nullptr;
    bam1_t* raw_record = nullptr;
    try {
        raw_file = sam_open(options.bam.c_str(), "rb");
        if (!raw_file) throw std::runtime_error("cannot open BAM: " + options.bam.string());
        check_hts(hts_set_threads(raw_file, options.bam_threads), "failed to set BAM threads");
        raw_header = sam_hdr_read(raw_file);
        if (!raw_header) throw std::runtime_error("cannot read BAM header");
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
            if (options.require_contiguous_mapping) {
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

std::vector<fs::path> merge_shards(const Options& options) {
    const int bin_count = 1 << options.prefix_bits;
    const auto shard_root = options.output_dir / "shards";
    const auto bin_root = options.output_dir / "bins";
    fs::create_directories(bin_root);
    std::vector<fs::path> bins;
    std::array<char, 1 << 20> buffer{};
    for (int bin = 0; bin < bin_count; ++bin) {
        std::vector<fs::path> shards;
        for (int worker = 0; worker < options.threads; ++worker) {
            const auto path = shard_root / ("worker_" + std::to_string(worker)) /
                              ("bin_" + WorkerBins::padded(bin) + ".bin");
            if (fs::exists(path)) shards.push_back(path);
        }
        if (shards.empty()) continue;
        const auto destination = bin_root / ("bin_" + WorkerBins::padded(bin) + ".bin");
        std::ofstream output(destination, std::ios::binary);
        if (!output) throw std::runtime_error("cannot create merged bin");
        output.write(SUPER_MAGIC.data(), SUPER_MAGIC.size());
        for (const auto& shard : shards) {
            std::ifstream input(shard, std::ios::binary);
            std::array<char, 4> magic{};
            input.read(magic.data(), magic.size());
            if (magic != SUPER_MAGIC) throw std::runtime_error("invalid shard header");
            while (input) {
                input.read(buffer.data(), buffer.size());
                output.write(buffer.data(), input.gcount());
            }
        }
        bins.push_back(destination);
    }
    fs::remove_all(shard_root);
    return bins;
}

std::vector<std::uint8_t> read_packed_record(std::istream& input, bool& found) {
    std::array<char, 4> header{};
    input.read(header.data(), header.size());
    if (input.gcount() == 0) {
        found = false;
        return {};
    }
    if (input.gcount() != 4) throw std::runtime_error("truncated packed record header");
    const auto length = (std::uint32_t{static_cast<unsigned char>(header[0])} << 24) |
                        (std::uint32_t{static_cast<unsigned char>(header[1])} << 16) |
                        (std::uint32_t{static_cast<unsigned char>(header[2])} << 8) |
                        std::uint32_t{static_cast<unsigned char>(header[3])};
    if (length == 0) throw std::runtime_error("zero-length packed record");
    const std::size_t byte_width = (2ULL * length + 7) / 8;
    std::vector<unsigned char> packed(byte_width);
    input.read(reinterpret_cast<char*>(packed.data()), packed.size());
    if (static_cast<std::size_t>(input.gcount()) != packed.size()) {
        throw std::runtime_error("truncated packed record body");
    }
    std::vector<std::uint8_t> bases(length);
    const std::size_t padding = byte_width * 8 - 2ULL * length;
    for (std::size_t i = 0; i < length; ++i) {
        const auto bit = padding + 2 * i;
        bases[i] = (packed[bit / 8] >> (6 - bit % 8)) & 3U;
    }
    found = true;
    return bases;
}

struct BinCountResult {
    std::uint64_t distinct = 0;
    std::uint64_t occurrences = 0;
};

BinCountResult count_bin(const fs::path& path, const fs::path& count_dir, int k) {
    std::ifstream input(path, std::ios::binary);
    std::array<char, 4> magic{};
    input.read(magic.data(), magic.size());
    if (magic != SUPER_MAGIC) throw std::runtime_error("invalid packed bin: " + path.string());
    std::unordered_map<std::uint64_t, std::uint64_t> counts;
    std::uint64_t occurrences = 0;
    while (true) {
        bool found = false;
        auto bases = read_packed_record(input, found);
        if (!found) break;
        if (bases.size() < static_cast<std::size_t>(k)) throw std::runtime_error("short super-mer");
        const auto mask = low_mask(k);
        const int reverse_shift = 2 * (k - 1);
        std::uint64_t forward = 0, reverse = 0;
        for (std::size_t i = 0; i < bases.size(); ++i) {
            const auto base = bases[i];
            forward = ((forward << 2) | base) & mask;
            reverse = (reverse >> 2) | (std::uint64_t{base ^ 3U} << reverse_shift);
            if (i + 1 >= static_cast<std::size_t>(k)) {
                ++counts[canonical_kmer(forward, reverse)];
                ++occurrences;
            }
        }
    }

    std::vector<std::pair<std::uint64_t, std::uint64_t>> sorted(counts.begin(), counts.end());
    std::sort(sorted.begin(), sorted.end());
    const auto output_path = count_dir / (path.stem().string() + ".kct");
    std::ofstream output(output_path, std::ios::binary);
    if (!output) throw std::runtime_error("cannot create count file");
    output.write(COUNT_MAGIC.data(), COUNT_MAGIC.size());
    write_u32_be(output, static_cast<std::uint32_t>(k));
    write_u64_be(output, sorted.size());
    for (const auto& [key, count] : sorted) {
        write_u64_be(output, key);
        write_u64_be(output, count);
    }
    return {sorted.size(), occurrences};
}

BinCountResult count_bins(const Options& options, const std::vector<fs::path>& bins) {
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
                    std::cerr << "Counted " << bins[index].filename().string() << ": "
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
    std::ofstream out(options.output_dir / "metrics.json");
    out << std::fixed << std::setprecision(6)
        << "{\n"
        << "  \"implementation\": \"cpp\",\n"
        << "  \"status\": \"success\",\n"
        << "  \"bam\": \"" << json_escape(fs::absolute(options.bam).string()) << "\",\n"
        << "  \"k\": " << options.k << ",\n"
        << "  \"s\": " << options.s << ",\n"
        << "  \"m\": " << options.m << ",\n"
        << "  \"prefix_bits\": " << options.prefix_bits << ",\n"
        << "  \"threads\": " << options.threads << ",\n"
        << "  \"bam_threads\": " << options.bam_threads << ",\n"
        << "  \"count_threads\": " << options.count_threads << ",\n"
        << "  \"require_contiguous_mapping\": "
        << (options.require_contiguous_mapping ? "true" : "false") << ",\n"
        << "  \"eligible_reads\": " << metrics.eligible_reads.load() << ",\n"
        << "  \"selected_syncmers\": " << metrics.selected_syncmers.load() << ",\n"
        << "  \"supermers\": " << metrics.supermers.load() << ",\n"
        << "  \"packed_bin_bytes\": " << metrics.packed_bin_bytes << ",\n"
        << "  \"distinct_kmers\": " << metrics.distinct_kmers << ",\n"
        << "  \"total_occurrences\": " << metrics.total_occurrences << ",\n"
        << "  \"binning_seconds\": " << metrics.binning_seconds << ",\n"
        << "  \"counting_seconds\": " << metrics.counting_seconds << ",\n"
        << "  \"total_seconds\": " << metrics.total_seconds << "\n"
        << "}\n";
}

void usage(std::ostream& out) {
    out << "Usage: kmer_pipeline --bam FILE --output-dir DIR [options]\n\n"
        << "  --k N                         k-mer length (default 21)\n"
        << "  --s N                         closed-syncmer s length (default 11)\n"
        << "  --m N                         minimizer length (default 9)\n"
        << "  --prefix-bits N               bin partition bits (default 6)\n"
        << "  --threads N                   syncmer worker threads (default 12)\n"
        << "  --bam-threads N               HTSlib decompression threads (default 4)\n"
        << "  --count-threads N             parallel bin counters (default 8)\n"
        << "  --queue-capacity N            maximum queued reads (default 4096)\n"
        << "  --min-mapq N                  minimum mapping quality (default 0)\n"
        << "  --skip-duplicates             exclude duplicate alignments\n"
        << "  --no-require-contiguous-mapping  skip CIGAR continuity filtering\n"
        << "  --keep-bins                   retain packed SMB1 intermediates\n";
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
        else if (arg == "--k") options.k = std::stoi(require_value(i, arg));
        else if (arg == "--s") options.s = std::stoi(require_value(i, arg));
        else if (arg == "--m") options.m = std::stoi(require_value(i, arg));
        else if (arg == "--prefix-bits") options.prefix_bits = std::stoi(require_value(i, arg));
        else if (arg == "--threads") options.threads = std::stoi(require_value(i, arg));
        else if (arg == "--bam-threads") options.bam_threads = std::stoi(require_value(i, arg));
        else if (arg == "--count-threads") options.count_threads = std::stoi(require_value(i, arg));
        else if (arg == "--queue-capacity") options.queue_capacity = std::stoull(require_value(i, arg));
        else if (arg == "--min-mapq") options.min_mapq = std::stoi(require_value(i, arg));
        else if (arg == "--skip-duplicates") options.skip_duplicates = true;
        else if (arg == "--no-require-contiguous-mapping") options.require_contiguous_mapping = false;
        else if (arg == "--require-contiguous-mapping") options.require_contiguous_mapping = true;
        else if (arg == "--keep-bins") options.keep_bins = true;
        else if (arg == "--no-keep-bins") options.keep_bins = false;
        else throw std::invalid_argument("unknown argument: " + arg);
    }
    if (options.bam.empty() || options.output_dir.empty()) {
        throw std::invalid_argument("--bam and --output-dir are required");
    }
    if (!(1 <= options.s && options.s <= options.k && options.k <= 31 &&
          1 <= options.m && options.m <= options.k)) {
        throw std::invalid_argument("require 1 <= s,m <= k <= 31");
    }
    if (options.prefix_bits < 1 || options.prefix_bits > 16 ||
        options.prefix_bits > 2 * options.m) {
        throw std::invalid_argument("invalid prefix-bits");
    }
    if (std::min({options.threads, options.bam_threads, options.count_threads}) < 1 ||
        options.min_mapq < 0 || options.min_mapq > 255 || options.queue_capacity == 0) {
        throw std::invalid_argument("invalid thread, queue, or MAPQ setting");
    }
    if (!fs::is_regular_file(options.bam)) throw std::invalid_argument("BAM not found");
    if (fs::exists(options.output_dir)) throw std::invalid_argument("output directory already exists");
    return options;
}

int run(const Options& options) {
    const auto total_start = Clock::now();
    fs::create_directories(options.output_dir / "shards");
    RunMetrics metrics;
    BoundedQueue<ReadRecord> queue(options.queue_capacity);
    std::atomic<bool> failed{false};
    std::exception_ptr error;
    std::mutex error_mutex;
    std::mutex output_mutex;
    const auto binning_start = Clock::now();

    std::thread producer(produce_reads, std::cref(options), std::ref(queue),
                         std::ref(failed), std::ref(error), std::ref(error_mutex));
    std::vector<std::thread> workers;
    for (int worker_id = 0; worker_id < options.threads; ++worker_id) {
        workers.emplace_back([&, worker_id] {
            try {
                WorkerBins bins(options.output_dir / "shards" /
                                    ("worker_" + std::to_string(worker_id)),
                                1 << options.prefix_bits);
                ReadRecord read;
                while (!failed.load(std::memory_order_relaxed) && queue.pop(read)) {
                    process_read(read, options, bins, metrics);
                    const auto completed = metrics.eligible_reads.fetch_add(1) + 1;
                    if (options.progress_every && completed % options.progress_every == 0) {
                        std::lock_guard lock(output_mutex);
                        std::cerr << "Processed " << completed << " eligible reads | elapsed "
                                  << elapsed_string(seconds_since(binning_start)) << '\n';
                    }
                }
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

    auto bins = merge_shards(options);
    metrics.binning_seconds = seconds_since(binning_start);
    for (const auto& path : bins) metrics.packed_bin_bytes += fs::file_size(path);
    std::cerr << "Binning complete: " << metrics.eligible_reads.load() << " reads, "
              << metrics.selected_syncmers.load() << " selected syncmers, "
              << metrics.supermers.load() << " super-mers | "
              << elapsed_string(metrics.binning_seconds) << '\n';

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
    if (!options.keep_bins) fs::remove_all(options.output_dir / "bins");
    metrics.total_seconds = seconds_since(total_start);
    write_metrics(options, metrics);
    std::cerr << "Counting complete: " << metrics.distinct_kmers << " distinct k-mers, "
              << metrics.total_occurrences << " occurrences | "
              << elapsed_string(metrics.counting_seconds) << '\n'
              << "Total runtime: " << elapsed_string(metrics.total_seconds) << '\n';
    return 0;
}

int main(int argc, char** argv) {
    try {
        return run(parse_options(argc, argv));
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
