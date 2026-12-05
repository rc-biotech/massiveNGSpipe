// Single-end insert boundaries. Coordinates are zero-based and half-open.
#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <deque>
#include <mutex>
#include <exception>
#include <functional>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <zlib.h>
#ifdef HAVE_ISAL
#include "igzip_lib.h"
#endif

using std::array;
using std::string;
using std::string_view;
using std::vector;

namespace {
constexpr int seed_length = 10;
constexpr int window = 22;
constexpr int max_flank = 18;
constexpr int core_length = 14;
constexpr int no_match = -1;

int base(char c) {
    switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
    }
}

bool id_base(char c) { return base(c) >= 0; }

struct Reader {
    // Buffered reader: large blocks split at newlines (gzgets per line was a large share of the run time).
    // Built with -DHAVE_ISAL, .gz input is inflated with ISA-L (as trimcollapse), several times faster than zlib.
    gzFile file = nullptr;
    string line;
    vector<char> buf;
    size_t pos = 0, len = 0;
    bool eof = false;
#ifdef HAVE_ISAL
    FILE *raw = nullptr;
    vector<unsigned char> in;
    size_t ipos = 0, ilen = 0;
    bool in_eof = false;
    inflate_state st{};
#endif
    explicit Reader(const char *path) : buf(1 << 20) {
#ifdef HAVE_ISAL
        const size_t n = std::strlen(path);
        if (n > 3 && std::strcmp(path + n - 3, ".gz") == 0) {
            raw = std::fopen(path, "rb");
            if (!raw) throw std::runtime_error("Cannot open FASTQ");
            in.resize(1 << 22);
            isal_inflate_init(&st);
            st.crc_flag = ISAL_GZIP;
            return;
        }
#endif
        file = gzopen(path, "rb");
        if (!file) throw std::runtime_error("Cannot open FASTQ");
        gzbuffer(file, 1 << 17);
    }
    ~Reader() {
        if (file) gzclose(file);
#ifdef HAVE_ISAL
        if (raw) std::fclose(raw);
#endif
    }
    Reader(const Reader &) = delete;
    Reader &operator=(const Reader &) = delete;

#ifdef HAVE_ISAL
    size_t inflate_some() {
        size_t got = 0;
        while (got < buf.size()) {
            if (ipos >= ilen && !in_eof) {
                ilen = std::fread(in.data(), 1, in.size(), raw);
                ipos = 0;
                if (!ilen) {
                    if (std::ferror(raw)) throw std::runtime_error("Error reading FASTQ");
                    in_eof = true;
                }
            }
            if (st.block_state == ISAL_BLOCK_FINISH) {            // next gzip member, if any
                if (ipos >= ilen && in_eof) break;
                isal_inflate_reset(&st);
                st.crc_flag = ISAL_GZIP;
            }
            st.next_in = in.data() + ipos;
            st.avail_in = uint32_t(ilen - ipos);
            st.next_out = reinterpret_cast<uint8_t *>(buf.data()) + got;
            st.avail_out = uint32_t(buf.size() - got);
            if (isal_inflate(&st) < 0) throw std::runtime_error("Error reading FASTQ (gzip)");
            const size_t used = (ilen - ipos) - st.avail_in;
            ipos += used;
            const size_t made = (buf.size() - got) - st.avail_out;
            got += made;
            if (!made && !used && in_eof) {
                if (st.block_state != ISAL_BLOCK_FINISH) throw std::runtime_error("Error reading FASTQ (truncated gzip)");
                break;
            }
        }
        return got;
    }
#endif
    bool fill() {
        if (eof) return false;
#ifdef HAVE_ISAL
        if (raw) {
            const size_t got = inflate_some();
            if (!got) { eof = true; return false; }
            pos = 0;
            len = got;
            return true;
        }
#endif
        const int got = gzread(file, buf.data(), unsigned(buf.size()));
        if (got < 0) throw std::runtime_error("Error reading FASTQ");
        if (got == 0) {
            int err = Z_OK;
            gzerror(file, &err);
            if (err != Z_OK && err != Z_BUF_ERROR) throw std::runtime_error("Error reading FASTQ");
            if (!gzeof(file)) throw std::runtime_error("Error reading FASTQ");
            eof = true;
            return false;
        }
        pos = 0;
        len = size_t(got);
        return true;
    }
    bool get_line() {
        line.clear();
        bool any = false;
        for (;;) {
            if (pos == len && !fill()) break;
            any = true;
            const char *start = buf.data() + pos;
            const void *nl = std::memchr(start, '\n', len - pos);
            if (nl) {
                const size_t n = size_t(static_cast<const char *>(nl) - start);
                line.append(start, n);
                pos += n + 1;
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            }
            line.append(start, len - pos);
            pos = len;
        }
        if (!line.empty() && line.back() == '\r') line.pop_back();
        return any && !line.empty();
    }
    bool read(string &id, string &seq) {
        if (!get_line()) return false;
        if (line.empty() || line.front() != '@')
            throw std::runtime_error("Invalid FASTQ header");
        id = line.substr(1, line.find_first_of(" \t", 1) - 1);
        if (!get_line()) throw std::runtime_error("Missing FASTQ sequence");
        seq = line;
        for (char &c : seq) if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
        if (!get_line() || line.empty() || line.front() != '+' ||
            !get_line() || line.size() != seq.size())
            throw std::runtime_error("Invalid FASTQ separator or quality");
        return true;
    }
};

struct Profile {
    array<int, 4> counts{};
    int total = 0;
    void add(char c) {
        int b = base(c);
        if (b < 0) return;
        ++counts[b];
        ++total;
    }
    char mode() const {
        return "ACGT"[std::max_element(counts.begin(), counts.end()) - counts.begin()];
    }
    double fraction(char c) const {
        return total && id_base(c) ? double(counts[base(c)]) / total : 0;
    }
    double major() const { return fraction(mode()); }
    double entropy() const {
        double h = 0;
        for (int n : counts) if (n) {
            double p = double(n) / total;
            h -= p * std::log2(p);
        }
        return h;
    }
};

const vector<string> known = {
    "AGATCGGAAGAGCACACGTCT", "GATCGGAAGAGCACACGTCT",
    "TGGAATTCTCGGGTGCCAAG", "CTGTAGGCACCATCAAT",
    "TCTCCTTGCATAATCACCAACC", "CTGTCTCTTATACACATCT",
    "TCGTATGCCGTCTTCTGCTTG", "GTGTCAGTCACTTCCAGCGG"
};

struct EndBlock {
    int start = 0;
    int width = 0;
    vector<string> words;
};

struct Layout {
    string anchor;
    string adapter;
    string linker;
    EndBlock fixed5, fixed3;
    int front = 0;
    int tail = 0;
    int random5 = 0;
    int random3 = 0;
    int nta3 = 0;
    int nta5_fixed = 0;
    int anchor_low = 0;
    int anchor_high = 0;
    int anchor_median = 0;
    bool poly_a = false;
    bool mixed = false;
    bool pretrimmed = false;
    bool end_unknown = false;
    double support = 0;
    double other_support = 0;
    double nta5_fraction = 0;
    char nta5_base = 'N';
    vector<Profile> left_profile;
    vector<Profile> right_profile;
};

struct GuardedLayout {
    string adapter;
    int front;
    int tail;
    // v4 (F2): further adapters of a mixed-adapter library (comma-separated GUARDED_ADAPTER); each read is cut at
    // whichever adapter it carries (earliest junction)
    vector<string> alts{};
};

struct Call {
    int start = -1;
    int end = -1;
    int lo = -1;
    int hi = -1;
    int anchor = -1;
    const char *status = "abstain";
    int start_hi = -1;
    int start_lo = -1;
};

bool high_quality(const string &quality, int start, int end) {
    return std::all_of(quality.begin() + start, quality.begin() + end,
                       [](char q) { return q >= '?'; });
}

using SeedCount = array<unsigned, 2>;

bool complex_seed(unsigned code) {
    unsigned original = code;
    array<int, 4> frequencies{};
    for (int i = 0; i < seed_length; ++i, code >>= 2) ++frequencies[code & 3];
    int classes = 0;
    for (int n : frequencies) classes += n > 0;
    if (classes < 3 || *std::max_element(frequencies.begin(), frequencies.end()) > 6)
        return false;
    // Periodic sequence and a homopolymer immediately followed by an adapter
    // are both common downstream of real insert boundaries.
    for (int period : {2, 3}) {
        unsigned shifted = original >> (2 * period);
        unsigned mask = (1u << (2 * (seed_length - period))) - 1;
        if ((original & mask) == shifted) return false;
    }
    return true;
}

string decode(unsigned code) {
    string seed(seed_length, 'A');
    for (int i = seed_length - 1; i >= 0; --i, code >>= 2)
        seed[i] = "ACGT"[code & 3];
    return seed;
}

vector<string> candidate_seeds(const vector<string> &reads) {
    constexpr unsigned mask = (1u << (2 * seed_length)) - 1;
    vector<SeedCount> counts(mask + 1);
    for (const auto &seq : reads) {
        unsigned code = 0;
        int valid = 0;
        for (int i = 0; i < int(seq.size()); ++i) {
            int b = base(seq[i]);
            if (b < 0) {
                valid = 0;
                continue;
            }
            code = ((code << 2) | unsigned(b)) & mask;
            ++valid;
            const int pos = i + 1 - seed_length;
            if (valid >= seed_length && pos >= 8)
                ++counts[code][pos <= 60 ? 0 : 1];
        }
    }
    vector<unsigned> shortlist;
    const unsigned minimum = std::max(24u, unsigned(reads.size() / 30));
    for (unsigned code = 0; code <= mask; ++code)
        if (counts[code][0] >= minimum && complex_seed(code)) shortlist.push_back(code);
    auto score = [&](unsigned code) { return counts[code][0] + 0.2 * counts[code][1]; };
    auto order = [&](unsigned a, unsigned b) {
        if (score(a) != score(b)) return score(a) > score(b);
        return a < b;
    };
    const auto n = std::min<std::size_t>(28, shortlist.size());
    std::partial_sort(shortlist.begin(), shortlist.begin() + n, shortlist.end(), order);
    vector<string> seeds;
    for (const auto &motif : known) seeds.push_back(motif.substr(0, seed_length));
    for (std::size_t i = 0; i < n; ++i) {
        string kmer = decode(shortlist[i]);
        if (std::find(seeds.begin(), seeds.end(), kmer) == seeds.end()) seeds.push_back(kmer);
    }
    return seeds;
}

int quantile(vector<int> values, double q) {
    if (values.empty()) return 0;
    auto at = values.begin() + std::size_t((values.size() - 1) * q);
    std::nth_element(values.begin(), at, values.end());
    return *at;
}

struct Junction {
    string sequence;
    int start = 0;
    int early = 0;
    double score = 0;
};

Junction model_junction(const vector<string> &reads, const string &seed) {
    constexpr int before = 26;
    constexpr int after = 27;
    array<Profile, before + after> profile;
    vector<int> starts;
    for (const auto &seq : reads) {
        auto p = seq.find(seed);
        if (p == string::npos) continue;
        int pos = int(p);
        starts.push_back(pos);
        for (int i = std::max(0, pos - before); i < std::min(int(seq.size()), pos + after); ++i)
            profile[before + i - pos].add(seq[i]);
    }
    if (starts.size() < std::max<std::size_t>(24, reads.size() / 14)) return {};
    int left = before;
    while (left > 0 && profile[left - 1].major() >= .84 &&
           profile[left - 1].total >= int(starts.size() / 2)) --left;
    int right = before + seed_length;
    while (right < before + after && profile[right].major() >= .84 &&
           profile[right].total >= int(starts.size() / 5)) ++right;
    const int median = quantile(starts, .5) + left - before;
    const bool known_seed = std::any_of(known.begin(), known.end(), [&](const string &motif) {
        return motif.compare(0, seed_length, seed) == 0;
    });
    if ((!known_seed && median < 10) || median > 95) return {};
    string sequence;
    for (int i = left; i < right; ++i) sequence += profile[i].mode();

    // An upstream fixed barcode can legitimately form part of a composite anchor.
    // A long A run has a separate model, even when a few downstream cycles are fixed.
    const auto first_non_a = sequence.find_first_not_of('A');
    if (first_non_a != string::npos && first_non_a >= 4) {
        sequence.erase(0, first_non_a);
        left += int(first_non_a);
    }
    if (sequence.size() < seed_length) return {};
    int early = quantile(starts, .15) + left - before;
    double score = starts.size() * (1 + .003 * std::min<int>(25, sequence.size()));
    score *= std::exp(-.009 * std::max(0, median - 25));
    return {sequence, median, early, score};
}

// Prefer a short exact match plus another seed, and check the full observed prefix.
// A truncated overlap has stronger requirements and must lie in the learned range.
int find_anchor(const string &read, const string &anchor, int low, int high) {
    if (anchor.empty()) return no_match;
    const int n = int(read.size());
    const int width = std::min<int>(18, anchor.size());
    int best_pos = no_match, best_score = -100, second_score = -100;
    for (int p = 0; p + 5 <= n && p <= high; ++p) {
        const int overlap = std::min(width, n - p);
        const int first = (read[p] != anchor[0]) + (read[p + 1] != anchor[1]) +
                          (read[p + 2] != anchor[2]) + (read[p + 3] != anchor[3]) +
                          (read[p + 4] != anchor[4]);
        if (first > 2) continue;
        const bool short_overlap = overlap < 8;
        if (short_overlap && (p < low || first)) continue;
        int mismatches = first;
        for (int i = 5; i < overlap && mismatches <= 3; ++i)
            mismatches += read[p + i] != anchor[i];
        const int allowed = overlap >= 14 ? 2 : overlap >= 8 ? 1 : 0;
        int score = mismatches <= allowed ? 2 * overlap - 7 * mismatches : -100;
        // One indel within a well-observed anchor. Leave gaps at the junction
        // itself unresolved because they do not identify a unique cut.
        if (first <= 1 && overlap >= 13 && mismatches > 1) {
            for (int shift : {-1, 1}) {
                const int right = std::min(width, n - p - std::max(shift, 0));
                for (int gap = 5; gap + 4 < right; ++gap) {
                    int errors = first;
                    for (int i = 5; i < right && errors <= 1; ++i) {
                        if (shift == -1 && i == gap) continue;
                        errors += read[p + i + (i >= gap ? shift : 0)] != anchor[i];
                    }
                    if (errors <= 1) score = std::max(score, 2 * right - 9 - 7 * errors);
                }
            }
        }
        if (score == -100) continue;
        if (score > best_score) {
            second_score = best_score;
            best_score = score;
            best_pos = p;
        } else {
            second_score = std::max(second_score, score);
        }
    }
    return best_score > second_score ? best_pos : no_match;
}

int a_run_start(const string &seq, int end) {
    int p = end;
    // Permit an error only when an A-rich stretch supports it on both sides.
    while (p > 0) {
        if (seq[p - 1] == 'A') {
            --p;
        } else if (p >= 4 && end - p >= 2 && seq[p - 2] == 'A' &&
                   seq[p - 3] == 'A' && seq[p - 4] == 'A') {
            p -= 4;
        } else {
            break;
        }
    }
    return p;
}

int a_tail_start(const string &seq, int end) {
    int lower = end;
    for (int k = 0; k <= 1 && k < end; ++k) {
        const int start = a_run_start(seq, end - k);
        if (end - k - start >= 6) lower = std::min(lower, start);
    }
    return lower;
}

// When the read stops a few cycles into the adapter, the short suffix
// alone is weak evidence. Its conjunction with the A run is informative.
int poly_tail_stop(const string &seq, const string &anchor) {
    const int n = int(seq.size());
    int offset = !anchor.empty() && anchor[0] == 'A' ? 1 : 0;
    for (int k = std::min<int>(7, anchor.size() - offset); k >= 1; --k) {
        const int stop = n - k;
        if (stop < 7 || seq.compare(stop, k, anchor, offset, k) != 0) continue;
        if (stop - a_tail_start(seq, stop) >= 7) return stop;
    }
    return n;
}

EndBlock repertoire(const vector<string> &parts, bool from_right) {
    EndBlock best;
    for (int start = 0; start < (from_right ? 3 : 13); ++start) {
        for (int width = 3; width <= 10 && start + width <= max_flank; ++width) {
            std::unordered_map<string, int> counts;
            int n = 0;
            for (const auto &part : parts) {
                if (int(part.size()) < start + width) continue;
                const int offset = from_right ? int(part.size()) - start - width : start;
                string word = part.substr(offset, width);
                if (!std::all_of(word.begin(), word.end(), id_base)) continue;
                ++counts[word];
                ++n;
            }
            vector<string> words;
            int support = 0;
            for (const auto &entry : counts) if (entry.second >= std::max(10, n / 20)) {
                words.push_back(entry.first);
                support += entry.second;
            }
            // A block extension that admits nearly every base adds no barcode evidence.
            auto informative_edge = [&](bool left) {
                std::unordered_map<string, unsigned> choices;
                for (const auto &word : words) {
                    const string rest = left ? word.substr(1) : word.substr(0, width - 1);
                    auto &mask = choices[rest];
                    mask |= 1u << base(left ? word.front() : word.back());
                    if (mask == 15) return false;
                }
                int shorter_support = 0;
                for (const auto &entry : counts) {
                    const auto &word = entry.first;
                    if (choices.count(left ? word.substr(1) : word.substr(0, width - 1)))
                        shorter_support += entry.second;
                }
                return shorter_support - support <= .10 * n;
            };
            const double minimum = width == 3 ? .88 : .83;
            if (n >= 80 && words.size() <= 8 && support >= minimum * n &&
                width > best.width && informative_edge(true) && informative_edge(false)) {
                std::sort(words.begin(), words.end());
                best = {start, width, words};
            }
        }
    }
    return best;
}

struct DuplicateProfile {
    array<double, window> left{}, right{};
    int pairs = 0;
};

DuplicateProfile duplicate_profile(const vector<string> &segments) {
    struct Group { const string *first; int pairs; };
    std::unordered_map<string, Group> groups;
    DuplicateProfile out;
    array<int, window> n_left{}, n_right{};
    for (const auto &s : segments) {
        const int n = int(s.size());
        if (n < 20 || n > 85) continue;
        const int offset = (n - core_length) / 2;
        string key = s.substr(offset, core_length);
        if (!std::all_of(key.begin(), key.end(), id_base)) continue;
        key += char(n);
        auto result = groups.emplace(key, Group{&s, 0});
        if (result.second || result.first->second.pairs >= 12) continue;
        ++result.first->second.pairs;
        const auto &other = *result.first->second.first;
        ++out.pairs;
        for (int i = 0; i < std::min(window, n); ++i) {
            if (id_base(s[i]) && id_base(other[i])) {
                ++n_left[i];
                out.left[i] += s[i] == other[i];
            }
            const auto at = n - i - 1;
            if (id_base(s[at]) && id_base(other[at])) {
                ++n_right[i];
                out.right[i] += s[at] == other[at];
            }
        }
    }
    for (int i = 0; i < window; ++i) {
        if (n_left[i]) out.left[i] /= n_left[i];
        if (n_right[i]) out.right[i] /= n_right[i];
    }
    return out;
}

int flank_transition(const array<double, window> &match, const vector<Profile> &profile,
                     int mandatory, const EndBlock &fixed, int pairs) {
    if (pairs < 35) return mandatory;
    int boundary = mandatory;
    for (int i = 0; i < max_flank; ++i) {
        const int fix_from = fixed.start, fix_to = fixed.start + fixed.width;
        if (i >= fix_from && i < fix_to) continue;
        if (i < mandatory || profile[i].total < 50) continue;
        const double value = match[i];
        if (value < .57 && (profile[i].entropy() >= 1.35 || i == mandatory) &&
            match[i + 1] >= .67 && match[i + 2] >= .67) {
            boundary = i + 1;
            break;
        }
        if (i + 2 < max_flank && value >= .68 && match[i + 1] >= .68 &&
            match[i + 2] >= .68) break;
    }
    return boundary;
}

bool matches_block(const string &seq, int start, const EndBlock &block) {
    if (!block.width) return true;
    if (start < 0 || start + block.width > int(seq.size())) return false;
    for (const auto &word : block.words) {
        int errors = 0;
        for (int i = 0; i < block.width; ++i) errors += seq[start + i] != word[i];
        if (errors <= (block.width >= 4 ? 1 : 0)) return true;
    }
    return false;
}

Layout infer(const vector<string> &sample) {
    Layout layout;
    layout.left_profile.resize(window);
    layout.right_profile.resize(window);
    if (sample.size() < 80) return layout;
    const auto seeds = candidate_seeds(sample);
    Junction best;
    for (const auto &seed : seeds) {
        const auto j = model_junction(sample, seed);
        if (j.score > best.score) best = j;
    }
    layout.anchor = best.sequence;
    vector<int> positions;
    vector<string> unmatched;
    vector<string> before_anchor, segments;
    std::unordered_map<int, int> lengths;
    int tail_reads = 0, poly_adapter_reads = 0, poly_adapter_tails = 0;
    int n_lengths = 0;
    const string poly_adapter = known[1];
    for (const auto &seq : sample) {
        ++lengths[int(seq.size())];
        const int p = find_anchor(seq, layout.anchor, std::max(12, best.early - 5), best.start + 62);
        if (p >= 0) {
            if (p >= 12) positions.push_back(p);
        } else {
            unmatched.push_back(seq);
        }
        const auto tail_seed = seq.find(poly_adapter.substr(0, 9));
        if (tail_seed != string::npos) {
            ++poly_adapter_reads;
            poly_adapter_tails += int(tail_seed) - a_tail_start(seq, int(tail_seed)) >= 7;
        }
        const int stop = p >= 0 ? p : poly_tail_stop(seq, poly_adapter);
        tail_reads += stop - a_tail_start(seq, stop) >= 7;
    }
    layout.support = 1.0 - double(unmatched.size()) / sample.size();
    for (const auto &entry : lengths)
        n_lengths = std::max(n_lengths, entry.second);
    layout.anchor_low = std::max(12, quantile(positions, .05) - 3);
    layout.anchor_high = std::max(best.start + 25, quantile(positions, .995) + 12);
    layout.anchor_median = quantile(positions, .5);
    layout.poly_a = tail_reads >= .35 * sample.size();
    if (layout.poly_a && poly_adapter_tails >= 12 && poly_adapter_tails >= .70 * poly_adapter_reads &&
        layout.anchor.compare(0, 10, poly_adapter, 0, 10) != 0) {
        layout.anchor = poly_adapter;
        layout.anchor_low = 8;
        layout.anchor_high = 120;
    } else if (layout.support < .12) {
        layout.anchor.clear();
        layout.pretrimmed = !layout.poly_a && n_lengths < .82 * sample.size();
        layout.end_unknown = !layout.poly_a && !layout.pretrimmed;
    } else if (unmatched.size() >= .17 * sample.size()) {
        for (const auto &seed : seeds) {
            const auto alt = model_junction(unmatched, seed);
            if (alt.sequence.empty()) continue;
            int supported = 0;
            for (const auto &seq : unmatched)
                supported += find_anchor(seq, alt.sequence, 12, alt.start + 45) >= 0;
            layout.other_support = std::max(layout.other_support, double(supported) / sample.size());
        }
        layout.mixed = layout.other_support > .16;
    }
    if (!layout.anchor.empty()) {
        layout.adapter = layout.anchor;
        layout.linker.clear();
        for (const auto &motif : known) {
            const auto pos = layout.anchor.find(motif.substr(0, 8));
            if (pos == string::npos) continue;
            const string prefix = layout.anchor.substr(0, pos);
            if (motif == known[2] || motif == known[0] || motif == known[1]) {
                layout.adapter = layout.anchor.substr(pos);
                if (prefix.size() && prefix.size() <= 10 && !layout.poly_a)
                    layout.fixed3 = {0, int(prefix.size()), {prefix}};
                if (!prefix.empty() && prefix.size() > 10) layout.linker = prefix;
                break;
            }
            if (pos == 0) layout.linker = motif;
        }
        if (!layout.linker.empty() && layout.adapter == layout.anchor) {
            for (const auto &motif : known) {
                if (motif == layout.linker) continue;
                int linked = 0;
                for (const auto &seq : sample) {
                    auto px = seq.find(layout.linker.substr(0, 10));
                    if (px != string::npos)
                        linked += seq.find(motif.substr(0, 10), px + layout.linker.size()) != string::npos;
                }
                if (linked >= .22 * sample.size()) {
                    layout.adapter = motif;
                    break;
                }
            }
        }
        // A/G immediately upstream of the shifted OTTR adapter is itself technical.
        if (layout.anchor.compare(0, 10, known[1], 0, 10) == 0 && !layout.fixed3.width) {
            if (layout.poly_a) layout.adapter = "A" + layout.anchor;
            else layout.nta3 = 1;
        }
    }
    vector<string> prefixes;
    for (const auto &seq : sample) {
        const int p = find_anchor(seq, layout.anchor, layout.anchor_low, layout.anchor_high);
        if (p < 0 && !layout.poly_a && !layout.pretrimmed) continue;
        int end = p < 0 ? int(seq.size()) : p;
        if (layout.poly_a) {
            if (p < 0) end = poly_tail_stop(seq, layout.anchor);
            end = a_tail_start(seq, end);
        }
        if (end < 20 || end > 90) continue;
        segments.push_back(seq.substr(0, end));
        prefixes.push_back(seq.substr(0, std::min(end, max_flank)));
        before_anchor.push_back(seq.substr(std::max(0, end - max_flank), std::min(end, max_flank)));
        for (int i = 0; i < std::min(end, window); ++i) {
            layout.left_profile[i].add(seq[i]);
            layout.right_profile[i].add(seq[end - 1 - i]);
        }
    }
    // Retain left-end evidence when all reads end before the adapter can be seen.
    if (segments.empty() && layout.end_unknown) {
        for (const auto &seq : sample) if (seq.size() >= 20) {
            segments.push_back(seq);
            prefixes.push_back(seq.substr(0, max_flank));
            for (int i = 0; i < window && i < int(seq.size()); ++i)
                layout.left_profile[i].add(seq[i]);
        }
    }
    layout.fixed5 = repertoire(prefixes, false);
    int front_fixed = layout.fixed5.start + layout.fixed5.width;
    if (!front_fixed) {
        while (front_fixed < 3 && layout.left_profile[front_fixed].major() >= .86)
            ++front_fixed;
    }
    auto fixed_upstream = layout.poly_a ? EndBlock{} : repertoire(before_anchor, true);
    if (fixed_upstream.width && !layout.fixed3.width) layout.fixed3 = fixed_upstream;
    const auto duplicates = duplicate_profile(segments);
    int right_fixed = fixed_upstream.start + fixed_upstream.width;
    if (!layout.poly_a && layout.right_profile[0].fraction('A') >= .58 &&
        layout.right_profile[0].fraction('A') < .94 &&
        duplicates.right[0] < .8 && duplicates.right[1] > .74 &&
        !right_fixed && !layout.nta3) layout.nta3 = 1;
    layout.front = flank_transition(duplicates.left, layout.left_profile, front_fixed,
                                    layout.fixed5, duplicates.pairs);
    layout.tail = layout.poly_a || layout.end_unknown ? 0 :
        flank_transition(duplicates.right, layout.right_profile, std::max(right_fixed, layout.nta3),
                         fixed_upstream, duplicates.pairs);
    layout.random5 = std::max(0, layout.front - (layout.fixed5.width ? layout.fixed5.width : front_fixed));
    if (layout.poly_a && front_fixed == 3 && layout.fixed5.start == 0 &&
        (layout.fixed5.words.empty() || std::all_of(layout.fixed5.words.begin(), layout.fixed5.words.end(),
            [](const string &word) { return word == "GGG" || word == "CCC"; }))) {
        layout.nta5_fixed = 3;
    }
    layout.random3 = std::max(0, layout.tail - right_fixed - layout.nta3);
    if (layout.front + 2 < window) {
        const auto &junction = layout.left_profile[layout.front];
        char letter = junction.mode();
        const double background = (layout.left_profile[layout.front + 1].fraction(letter) +
                                   layout.left_profile[layout.front + 2].fraction(letter)) * .5;
        const double excess = (junction.fraction(letter) - background) / std::max(.15, 1 - background);
        if (excess >= .10 && duplicates.left[layout.front] >= .57 &&
            duplicates.left[layout.front] < .88) {
            layout.nta5_base = letter;
            layout.nta5_fraction = excess;
        }
    }
    return layout;
}

Call locate(const string &seq, const Layout &layout) {
    Call out;
    if (layout.mixed || int(seq.size()) < layout.front ||
        !matches_block(seq, layout.fixed5.start, layout.fixed5)) return out;
    out.start = layout.front;
    out.start_hi = out.start;
    if (out.start < int(seq.size())) {
        const bool linker_t = (layout.anchor.compare(0, 10, "CTGTAGGCAC") == 0 ||
                               layout.anchor.compare(0, 10, "TCTCCTTGCA") == 0 ||
                               layout.anchor.compare(0, 10, "CTCCTTGCAT") == 0 ||
                               layout.anchor.compare(0, 10, "ATCGTAGATC") == 0);
        if ((linker_t && seq[out.start] == 'T') ||
            (layout.nta5_fraction >= .10 && seq[out.start] == layout.nta5_base)) {
            ++out.start_hi;
            const int max_addition = linker_t ? 1 : (layout.poly_a ? 3 : 2);
            while (out.start_hi < out.start + max_addition && out.start_hi < int(seq.size()) &&
                   seq[out.start_hi] == layout.nta5_base) ++out.start_hi;
        }
    }
    if (layout.end_unknown) {
        out.status = "right_unknown";
        return out;
    }
    const int anchor = find_anchor(seq, layout.anchor, layout.anchor_low, layout.anchor_high);
    out.anchor = anchor;
    if (anchor < 0 && !layout.poly_a && !layout.pretrimmed) {
        out.status = "right_unknown";
        return out;
    }
    const int stop = anchor < 0 ? (layout.poly_a ? poly_tail_stop(seq, layout.anchor) :
                                   int(seq.size())) : anchor;
    if (layout.poly_a) {
        const int lo = a_tail_start(seq, stop);
        if (lo == stop) {
            out.status = "right_unknown";
            return out;
        }
        if (lo <= layout.front && stop - layout.front >= 4) {
            out.status = "dimer";
            return out;
        }
        if (lo < layout.front) return out;
        out.lo = lo;
        out.hi = stop;
        out.end = lo;
        out.status = "ambiguous";
        return out;
    }
    if (layout.fixed3.width &&
        !matches_block(seq, stop - layout.fixed3.start - layout.fixed3.width, layout.fixed3) &&
        !matches_block(seq, stop + layout.fixed3.start, layout.fixed3)) {
        out.status = "right_unknown";
        return out;
    }
    out.end = stop - layout.tail;
    if (anchor >= 0 && (out.end <= out.start ||
        (out.end == out.start + 1 && layout.nta5_fraction >= .10 &&
         seq[out.start] == layout.nta5_base))) {
        out.end = -1;
        out.status = "dimer";
        return out;
    }
    if (out.end <= out.start) {
        out.end = -1;
        return out;
    }
    out.lo = out.hi = out.end;
    out.status = "called";
    return out;
}

// A prior cut is an explicit coordinate convention supplied by the guarded
// detector. Use its earliest adapter evidence within that convention.
int guarded_junction(const string &seq, const string &adapter, int front) {
    const int n = int(seq.size());
    if (adapter.empty()) return n;
    const int width = int(adapter.size());
    const int skip = width >= 16 ? 4 : width >= 12 ? 3 : width >= 8 ? 2 : 0;
    for (int p = std::max(0, front - skip); p + 5 <= n; ++p) {
        const int overlap = std::min(width, n - p);
        const int allowed = overlap / 8;
        int errors = 0;
        for (int k = std::max(0, front - p); k < overlap && errors <= allowed; ++k)
            errors += seq[p + k] != adapter[k];
        if (errors <= allowed) return std::max(front, p);
    }
    return n;
}

Call locate_guarded(const string &seq, const Layout &layout, const GuardedLayout &guard,
                    Call native) {
    const int n = int(seq.size());
    const bool guarded_poly = guard.adapter.size() >= 8 &&
                              guard.adapter.find_first_not_of('A') == string::npos;
    const bool multi = !guard.alts.empty();
    // A pooled barcode repertoire identifies a read's layout directly. Not with several guarded adapters: their
    // shared downstream part (index / P7) then looks like an anchor behind a pool of 3' "barcodes".
    if (!multi && native.anchor >= 0 && native.end >= 0 &&
        (layout.fixed5.words.size() > 1 || layout.fixed3.words.size() > 1))
        return native;
    const int front = guard.front;
    if (front >= n) return {};
    int p = guarded_junction(seq, guard.adapter, front);
    for (const auto &alt : guard.alts) p = std::min(p, guarded_junction(seq, alt, front));
    if (multi) native = Call{};   // the native layout learned one 3' context: not valid for the other adapters
    const bool downstream_p7 = guard.adapter.compare(0, 8, "TCGTATGC") == 0 &&
                               layout.support >= .80 && native.anchor >= 0 &&
                               native.anchor + 12 < p;
    Call out;
    out.start = front;
    out.start_hi = native.start >= 0 && native.start <= front ?
        std::max(front, native.start_hi) : front;
    out.anchor = p < n ? p : no_match;
    if (!guarded_poly && native.end > front &&
        (downstream_p7 || (p == n && !guard.adapter.empty() && layout.pretrimmed))) {
        native.start = front;
        native.start_hi = out.start_hi;
        return native;
    }
    if (guarded_poly) {
        if (native.status == string("ambiguous") && native.end > front) {
            native.start = front;
            native.start_hi = out.start_hi;
            return native;
        }
        if (p < n) {
            const int stop = a_tail_start(seq, n) <= p ? n : poly_tail_stop(seq, layout.anchor);
            const int lo = a_tail_start(seq, stop);
            if (lo <= p && p < stop && lo > front) {
                out.end = out.lo = lo;
                out.hi = stop;
                out.status = "ambiguous";
                return out;
            }
        }
    }
    // A full-length read with no observed junction is right-censored unless
    // the guarded layout explicitly describes input with adapters removed.
    if (p == n && !guard.adapter.empty()) {
        if (native.end >= 0 && native.anchor >= 0 && !layout.mixed && !guarded_poly &&
            native.end > front) {
            native.start = front;
            native.start_hi = out.start_hi;
            return native;
        }
        out.lo = n;
        out.status = "right_unknown";
        return out;
    }
    const int end = p - guard.tail;
    if (end <= front) {
        out.status = p < n ? "dimer" : "right_unknown";
        return out;
    }
    out.end = out.lo = end;
    out.hi = guarded_poly ? p + int(guard.adapter.size()) : end;
    out.hi = std::min(n, out.hi);
    out.status = guarded_poly ? "ambiguous" : "called";
    return out;
}

// A strongly anchored molecule in the sample can corroborate a weaker
// junction in a subsequent read. Count whole inserts for the 5' comparison.
struct SampleEvidence {
    std::unordered_map<string, int> inserts;
    std::unordered_set<string> ends;
    array<int, 101> poly_lengths{};
    int poly_count = 0;
    int start = -1;
    char addition = 'N';
    bool dominant_addition = false;
};

bool exact_prefix(const string &seq, int at, const string &motif, int width) {
    return at >= 0 && width > 0 && width <= int(motif.size()) &&
           at + width <= int(seq.size()) && seq.compare(at, width, motif, 0, width) == 0;
}

int poly_sequence_point(const string &seq, int lower, int stop) {
    int pos = stop;
    // A boundary base followed by a clean A stretch can have been bridged
    // by the error-tolerant scan. Preserve the original lower bound.
    if (pos > lower && seq[pos - 1] != 'A') --pos;
    const int run_end = pos;
    while (pos > lower && seq[pos - 1] == 'A') --pos;
    if (run_end - pos < 6) return lower;
    // Anchored oligo(dT) RT primers put one non-A base between two A runs
    // (D-Plex / CATS primer: A10 C A10 in read orientation). A single non-A
    // with >= 6 As on both sides belongs to the primer, not to the insert:
    // continue to the start of the upstream run (within the interval).
    if (pos - 1 > lower && seq[pos - 1] != 'A') {
        int q = pos - 1;
        const int anchor_end = q;
        while (q > lower && seq[q - 1] == 'A') --q;
        if (anchor_end - q >= 6) return q;
    }
    return pos;
}

SampleEvidence fit_sample(const vector<string> &sample, const Layout &layout,
                          const GuardedLayout *guard) {
    SampleEvidence model;
    model.start = guard ? guard->front : layout.front;
    const string &motif = guard && !guard->adapter.empty() ? guard->adapter : layout.anchor;
    array<Profile, 3> profiles;
    for (const auto &seq : sample) {
        auto call = locate(seq, layout);
        if (guard) call = locate_guarded(seq, layout, *guard, call);
        if (call.start != model.start || call.end - call.start < 20) continue;
        if (call.lo < call.hi) {
            const int width = poly_sequence_point(seq, call.lo, call.hi) - call.start;
            if (width >= 20 && width < int(model.poly_lengths.size())) {
                ++model.poly_lengths[width];
                ++model.poly_count;
            }
        } else if (exact_prefix(seq, call.anchor, motif, 10) ||
                   (guard && std::any_of(guard->alts.begin(), guard->alts.end(), [&](const string &a) {
                        return exact_prefix(seq, call.anchor, a, 10); }))) {
            model.ends.insert(seq.substr(call.end - 20, 20));
        } else {
            continue;
        }
        const string insert = seq.substr(call.start, call.end - call.start);
        ++model.inserts[insert];
        for (int i = 0; i < int(profiles.size()); ++i) profiles[i].add(insert[i]);
    }
    const char letter = profiles[0].mode();
    const double background = (profiles[1].fraction(letter) + profiles[2].fraction(letter)) / 2;
    const double observed = profiles[0].fraction(letter);
    int nested = 0, same = 0;
    if (observed >= .48 && observed - background >= .22) {
        for (const auto &entry : model.inserts) {
            const auto &insert = entry.first;
            if (insert.size() <= 20 || !model.inserts.count(insert.substr(1))) continue;
            ++nested;
            same += insert.front() == letter;
        }
    }
    if (nested >= 12 && same >= .8 * nested) {
        model.addition = letter;
        model.dominant_addition = background <= .40 && observed - background >= .45;
    }
    return model;
}

Call apply_sample(const string &seq, const string &quality, const Layout &layout,
                  const GuardedLayout *guard, const SampleEvidence &model, Call call) {
    call.start_lo = call.start;
    if (call.start < 0) return call;
    if (call.end < 0 && string_view(call.status) == "right_unknown") {
        const string &motif = guard ? guard->adapter : layout.anchor;
        const int tail = guard ? guard->tail : layout.tail;
        const int n = int(seq.size());
        if (!layout.mixed && !layout.poly_a && !model.ends.empty() && tail <= n) {
            int end = -1, accepted_anchor = -1;
            for (int overlap : {3, 4}) {
                const int anchor = n - overlap;
                const int candidate = anchor - tail;
                if (candidate - call.start < 20 || !exact_prefix(seq, anchor, motif, overlap) ||
                    !high_quality(quality, candidate, n) ||
                    !model.ends.count(seq.substr(candidate - 20, 20))) continue;
                if (end >= 0) return call;
                end = candidate;
                accepted_anchor = anchor;
            }
            if (end >= 0) {
                call.end = call.lo = call.hi = end;
                call.anchor = accepted_anchor;
                call.status = "called";
            }
        }
    }
    if (call.end - call.start < 20) return call;
    if (call.lo < call.hi && string_view(call.status) == "ambiguous") {
        const int point = poly_sequence_point(seq, call.lo, call.hi);
        const bool interrupted = point > call.lo && high_quality(quality, point - 1, point) &&
                                 id_base(seq[point - 1]);
        if (interrupted) call.end = point;
        if (model.poly_count >= 500) {
            const int original = call.end - call.start;
            int weight = original < 101 ? model.poly_lengths[original] : 0;
            for (int shift : {1, 2}) {
                const int end = call.end + shift;
                const int width = end - call.start;
                if (end + 6 > call.hi || width >= 101 ||
                    seq.compare(call.end, shift, shift == 1 ? "A" : "AA") != 0 ||
                    model.poly_lengths[width] < 40 ||
                    model.poly_lengths[width] < (shift == 1 ? 5 : 10) * (weight + 5)) continue;
                call.end = end;
                break;
            }
        }
    }
    if (call.start == model.start && call.end - call.start > 20 &&
        high_quality(quality, call.start, call.start + 1)) {
        const char first = seq[call.start];
        if (first == model.addition) call.start_hi = std::max(call.start_hi, call.start + 1);
        if (call.start_hi > call.start) {
            const auto insert = seq.substr(call.start, call.end - call.start);
            const auto current = model.inserts.find(insert);
            const auto shorter = model.inserts.find(insert.substr(1));
            const int count = current == model.inserts.end() ? 0 : current->second;
            if ((first == model.addition && model.dominant_addition) ||
                (shorter != model.inserts.end() && shorter->second >= 6 &&
                 shorter->second >= 5 * (count + 1))) ++call.start;
        }
    }
    return call;
}

void print_words(std::ostream &out, const EndBlock &block) {
    for (std::size_t i = 0; i < block.words.size(); ++i) {
        if (i) out << ',';
        out << block.words[i];
    }
}

void write_layout(std::ostream &out, const Layout &layout) {
    out << "anchor\t" << layout.anchor << "\nadapter\t" << layout.adapter
        << "\nlinker\t" << layout.linker << "\nfront\t" << layout.front
        << "\ntail\t" << layout.tail << "\nrandom5\t" << layout.random5
        << "\nrandom3\t" << layout.random3 << "\nnta3\t" << layout.nta3
        << "\nnta5_fixed\t" << layout.nta5_fixed
        << "\nfixed5_start\t" << layout.fixed5.start << "\nfixed5_width\t"
        << (layout.nta5_fixed ? 0 : layout.fixed5.width)
        << "\nfixed5_words\t";
    print_words(out, layout.fixed5);
    out << "\nfixed3_start\t" << layout.fixed3.start << "\nfixed3_width\t" << layout.fixed3.width
        << "\nfixed3_words\t";
    print_words(out, layout.fixed3);
    out << "\nanchor_median\t" << layout.anchor_median << "\nanchor_support\t" << layout.support
        << "\nsecondary_support\t" << layout.other_support << "\npoly_a\t" << layout.poly_a
        << "\nmixed\t" << layout.mixed << "\npretrimmed\t" << layout.pretrimmed
        << "\nend_unknown\t" << layout.end_unknown << "\nnta5_base\t" << layout.nta5_base
        << "\nnta5_fraction\t" << layout.nta5_fraction << '\n';
    for (int i = 0; i < int(layout.left_profile.size()); ++i) {
        out << "left_entropy_" << i << '\t' << layout.left_profile[i].entropy()
            << "\nright_entropy_" << i << '\t' << layout.right_profile[i].entropy() << '\n';
    }
}
}  // namespace

int main(int argc, char **argv) {
    try {
        int min_insert = 19;
        int threads = 1;
        constexpr string_view min_arg = "--min-insert=";
        constexpr string_view threads_arg = "--threads=";
        // trailing options, any order: --min-insert=N --threads=N
        while (argc > 1) {
            const string_view last(argv[argc - 1]);
            if (last.substr(0, min_arg.size()) == min_arg) {
                min_insert = std::stoi(string(last.substr(min_arg.size())));
                if (min_insert < 1) throw std::runtime_error("Invalid minimum insert width");
            } else if (last.substr(0, threads_arg.size()) == threads_arg) {
                threads = std::stoi(string(last.substr(threads_arg.size())));
                if (threads < 1) throw std::runtime_error("Invalid thread count");
            } else {
                break;
            }
            --argc;
        }
        if (argc != 5 && argc != 8) throw std::runtime_error(
            "Usage: insertfinder INPUT.fastq[.gz] SAMPLE_READS MAX_READS LAYOUT.tsv"
            " [GUARDED_ADAPTER GUARDED_FRONT GUARDED_TAIL] [--min-insert=N] [--threads=N]");
        GuardedLayout guard{};
        if (argc == 8) {
            guard = {string(argv[5]) == "-" ? "" : argv[5], std::stoi(argv[6]), std::stoi(argv[7])};
            // v4 (F2): "A1,A2,...": A1 is the guarded adapter, the others are alternatives (mixed adapters)
            {
                vector<string> parts;
                string piece;
                std::stringstream list(guard.adapter);
                while (std::getline(list, piece, ',')) parts.push_back(piece);
                if (guard.adapter.find(',') != string::npos) {
                    if (parts.size() < 2) throw std::runtime_error("Invalid guarded layout");
                    guard.adapter = parts[0];
                    guard.alts.assign(parts.begin() + 1, parts.end());
                    for (const auto &a : parts)
                        if (a.size() < 5 || !std::all_of(a.begin(), a.end(), id_base))
                            throw std::runtime_error("Invalid guarded layout");
                }
            }
            if (guard.front < 0 || guard.tail < 0 ||
                (!guard.adapter.empty() && (guard.adapter.size() < 5 ||
                 !std::all_of(guard.adapter.begin(), guard.adapter.end(), id_base))))
                throw std::runtime_error("Invalid guarded layout");
        }
        const long sample_n = std::stol(argv[2]);
        const long limit = std::stol(argv[3]);
        if (sample_n < 1 || limit < 0) throw std::runtime_error("Invalid read limit");
        vector<string> sample;
        string id, seq;
        {
            Reader reader(argv[1]);
            while (long(sample.size()) < sample_n && reader.read(id, seq)) sample.push_back(seq);
        }
        auto layout = infer(sample);
        const auto *recipe = argc == 8 ? &guard : nullptr;
        const auto evidence = fit_sample(sample, layout, recipe);
        std::ofstream report(argv[4]);
        if (!report) throw std::runtime_error("Cannot create layout report");
        report << std::setprecision(6);
        write_layout(report, layout);
        report << "sample_insert_sequences\t" << evidence.inserts.size()
               << "\nsample_right_contexts\t" << evidence.ends.size()
               << "\nsample_addition_base\t" << evidence.addition
               << "\nsample_poly_lengths\t" << evidence.poly_count << '\n';
        if (argc == 8) {
            report << "guarded_adapter\t" << guard.adapter;
            for (const auto &a : guard.alts) report << ',' << a;
            report << "\nguarded_front\t" << guard.front << "\nguarded_tail\t" << guard.tail << '\n';
        }
        report.close();
        if (!report) throw std::runtime_error("Cannot write layout report");
        // Calls: reads in batches; each batch is called and formatted on `threads` threads (the calls are pure
        // functions of the read and the learned layout), then written in input order. Output identical for any
        // thread count.
        std::fflush(stdout);
        if (std::fputs("id\tstart\tend\tend_lo\tend_hi\tanchor\tstatus\tstart_hi\tstart_lo\traw_length\tkeep\n",
                       stdout) < 0) throw std::runtime_error("Cannot write insert calls");
        Reader reader(argv[1]);
        constexpr size_t batch = 1 << 16;
        struct Batch { vector<string> ids, seqs, quals, outs; size_t n = 0; };
        array<Batch, 2> sets;
        for (auto &set : sets) {
            set.ids.resize(batch); set.seqs.resize(batch); set.quals.resize(batch); set.outs.resize(batch);
        }
        long done = 0;
        bool more = true;
        // Reading (decompression + parsing) of the next batch overlaps calling and writing the current one.
        auto fill = [&](Batch &set) {
            set.n = 0;
            while (set.n < batch && (limit == 0 || done < limit) && reader.read(set.ids[set.n], set.seqs[set.n])) {
                set.quals[set.n].swap(reader.line);
                ++set.n;
                ++done;
            }
            more = set.n == batch && (limit == 0 || done < limit);
        };
        auto work = [&](Batch &set, size_t from, size_t to) {
            char row[256];
            for (size_t k = from; k < to; ++k) {
                const string &read = set.seqs[k];
                auto call = locate(read, layout);
                if (recipe) call = locate_guarded(read, layout, guard, call);
                call = apply_sample(read, set.quals[k], layout, recipe, evidence, call);
                const string_view status(call.status);
                const bool keep = (status == "called" || status == "ambiguous") &&
                                  call.start >= 0 && call.end - call.start >= min_insert;
                const int w = std::snprintf(row, sizeof row, "\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%d\t%zu\t%d\n",
                                            call.start, call.end, call.lo, call.hi, call.anchor, call.status,
                                            call.start_hi, call.start_lo, read.size(), int(keep));
                set.outs[k].assign(set.ids[k]);
                set.outs[k].append(row, size_t(w));
            }
        };
        // Writing runs in its own thread behind a bounded queue: when the calls go into a pipe (trimcollapse
        // --cuts /dev/stdin), calling continues while the consumer is busy instead of both taking turns.
        std::mutex queue_mutex;
        std::condition_variable queue_ready, queue_space;
        std::deque<vector<string>> written;
        constexpr size_t max_queued = 16;
        bool finished = false, write_failed = false;
        std::thread writer([&] {
            for (;;) {
                vector<string> rows;
                {
                    std::unique_lock<std::mutex> lock(queue_mutex);
                    queue_ready.wait(lock, [&] { return !written.empty() || finished; });
                    if (written.empty()) return;
                    rows = std::move(written.front());
                    written.pop_front();
                }
                queue_space.notify_one();
                bool ok = true;
                for (const auto &row : rows)
                    if (std::fwrite(row.data(), 1, row.size(), stdout) != row.size()) { ok = false; break; }
                if (!ok) {
                    std::lock_guard<std::mutex> lock(queue_mutex);
                    write_failed = true;
                    queue_space.notify_all();
                    return;
                }
            }
        });
        auto stop_writer = [&] {
            {
                std::lock_guard<std::mutex> lock(queue_mutex);
                finished = true;
            }
            queue_ready.notify_one();
            if (writer.joinable()) writer.join();
        };
        try {
        fill(sets[0]);
        for (int cur = 0; sets[cur].n; cur ^= 1) {
            Batch &set = sets[cur];
            Batch &next = sets[cur ^ 1];
            next.n = 0;
            std::thread reading;
            std::exception_ptr read_error;
            if (more) reading = std::thread([&] { try { fill(next); } catch (...) { read_error = std::current_exception(); } });
            const size_t n = set.n;
            const size_t t = std::min<size_t>(size_t(threads), (n + 4095) / 4096);
            if (t <= 1) {
                work(set, 0, n);
            } else {
                vector<std::thread> pool;
                const size_t step = (n + t - 1) / t;
                for (size_t from = 0; from < n; from += step)
                    pool.emplace_back(work, std::ref(set), from, std::min(n, from + step));
                for (auto &th : pool) th.join();
            }
            set.outs.resize(n);
            {
                std::unique_lock<std::mutex> lock(queue_mutex);
                queue_space.wait(lock, [&] { return written.size() < max_queued || write_failed; });
                if (write_failed) throw std::runtime_error("Cannot write insert calls");
                written.push_back(std::move(set.outs));
            }
            queue_ready.notify_one();
            set.outs.assign(batch, string());
            if (reading.joinable()) reading.join();
            if (read_error) std::rethrow_exception(read_error);
        }
        } catch (...) {
            stop_writer();
            throw;
        }
        stop_writer();
        if (write_failed) throw std::runtime_error("Cannot write insert calls");
        if (std::fflush(stdout) != 0) throw std::runtime_error("Cannot write insert calls");
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "insertfinder: " << error.what() << '\n';
        return 1;
    }
}
