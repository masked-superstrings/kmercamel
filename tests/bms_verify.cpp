// A checker of BMS archives produced by `kmercamel bms`.
//
// Usage: bms_verify [-u] -k K <unitigs.fa[.gz]> <prefix of .superstr, .mask and .joins>
//
// It decodes the unitigs from the archive, checks that these are exactly the input unitigs (up to their order and,
// unless -u is given, up to reverse complements), and checks that the order of the unitigs and their overlaps in the
// superstring can be produced by the global greedy algorithm (see greedy_verifier.h).
// It uses neither the code of the greedy algorithm nor the one of reading the input in KmerCamel.

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <unistd.h>
#include <zlib.h>
#include "../src/kseq.h"
KSEQ_INIT(gzFile, gzread)

#include "greedy_verifier.h"

namespace {

std::string ReverseComplement(const std::string &s) { return greedy_verifier::StringKeys::ReverseComplement(s); }

struct Hash {
    uint64_t first, second;
    bool operator<(const Hash &other) const { return first != other.first ? first < other.first : second < other.second; }
    bool operator==(const Hash &other) const { return first == other.first && second == other.second; }
};

/// A 128-bit hash of the string.
Hash HashString(const std::string &s) {
    uint64_t a = 0x9E3779B97F4A7C15ULL, b = 0xC2B2AE3D27D4EB4FULL;
    for (unsigned char c : s) {
        a = (a ^ c) * 0x100000001B3ULL;
        a ^= a >> 29;
        b = (b + c) * 0xFF51AFD7ED558CCDULL;
        b ^= b >> 31;
    }
    return {a ^ s.size(), b};
}

struct InputUnitig {
    Hash hash;
    size_t index;
    /// Whether the unitig was reverse complemented to get the hashed string.
    bool flipped;
    bool used;
    bool operator<(const InputUnitig &other) const { return hash < other.hash; }
};

std::string ReadLine(const std::string &path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Cannot open '" << path << "'." << std::endl;
        exit(2);
    }
    std::string line;
    std::getline(in, line);
    return line;
}

int Fail(const std::string &message) {
    std::cout << "INVALID: " << message << std::endl;
    return 1;
}

} // namespace

int main(int argc, char **argv) {
    int k = 0;
    bool complements = true;
    int opt;
    while ((opt = getopt(argc, argv, "k:u")) != -1) {
        if (opt == 'k') k = atoi(optarg);
        else if (opt == 'u') complements = false;
        else return 2;
    }
    if (k <= 0 || argc - optind != 2) {
        std::cerr << "Usage: bms_verify [-u] -k K <unitigs.fa[.gz]> <prefix of .superstr, .mask and .joins>" << std::endl;
        return 2;
    }
    const std::string unitigs_path = argv[optind], prefix = argv[optind + 1];

    // Read the input unitigs; keep only their hashes and the k-1-mers at their ends (the whole unitigs if k is large).
    const bool use_integers = k <= 33;
    greedy_verifier::IntegerKeys integer_keys(k);
    greedy_verifier::StringKeys string_keys(k);
    std::vector<InputUnitig> input;
    size_t input_length = 0;
    {
        gzFile fp = gzopen(unitigs_path.c_str(), "r");
        if (fp == nullptr) {
            std::cerr << "Cannot open '" << unitigs_path << "'." << std::endl;
            return 2;
        }
        kseq_t *seq = kseq_init(fp);
        while (kseq_read(seq) >= 0) {
            std::string unitig(seq->seq.s, seq->seq.l);
            for (char &c : unitig) c = toupper(c);
            if (unitig.size() < (size_t)k) return Fail("an input sequence is shorter than k");
            if (unitig.find_first_not_of("ACGT") != std::string::npos) return Fail("an input sequence contains a non-ACGT character");
            if (use_integers) integer_keys.Add(unitig);
            else string_keys.Add(unitig);
            bool flipped = false;
            if (complements) {
                std::string reverse = ReverseComplement(unitig);
                if (reverse < unitig) {
                    unitig = reverse;
                    flipped = true;
                }
            }
            input.push_back({HashString(unitig), input.size(), flipped, false});
            input_length += unitig.size();
        }
        kseq_destroy(seq);
        gzclose(fp);
    }
    const size_t n = input.size();
    std::sort(input.begin(), input.end());

    const std::string superstring = ReadLine(prefix + ".superstr"), mask = ReadLine(prefix + ".mask"), joins = ReadLine(prefix + ".joins");
    const size_t length = superstring.size();
    if (mask.size() != length || joins.size() != length) return Fail("the superstring, the mask, and the joins have different lengths");
    if (superstring.find_first_not_of("ACGT") != std::string::npos) return Fail("the superstring contains a character not in ACGT");
    if (mask.find_first_not_of("01") != std::string::npos) return Fail("the mask contains a character not in 01");
    if (joins.find_first_not_of("01") != std::string::npos) return Fail("the joins contain a character not in 01");
    if (n > 0 && (length < (size_t)k || mask[0] != '1')) return Fail("the mask does not start with 1");
    for (size_t i = length - std::min(length, (size_t)k - 1); i < length; ++i) {
        if (mask[i] != '0') return Fail("the mask does not end with k-1 zeros");
    }

    // Decode the unitigs in the order of the superstring and find the corresponding input unitigs.
    std::vector<size_t> partner(2 * n, greedy_verifier::NO_PARTNER);
    std::vector<int> overlap(2 * n, -1);
    size_t decoded = 0, previous_exit = greedy_verifier::NO_PARTNER;
    int previous_overlap = -1;
    for (size_t start = 0; start < length && mask[start] == '1';) {
        if (joins[start] == '1' && previous_overlap != k - 1) return Fail("a join at position " + std::to_string(start) + " not inside a run of ones");
        // The unitig consists of the k-mers at the ones up to the next join or zero.
        size_t end = start + 1;
        while (end < length && mask[end] == '1' && joins[end] == '0') ++end;
        std::string unitig = superstring.substr(start, end - start + k - 1);
        if (unitig.size() != end - start + k - 1) return Fail("the superstring ends inside a unitig");
        bool decoded_flipped = false;
        if (complements) {
            std::string reverse = ReverseComplement(unitig);
            if (reverse < unitig) {
                unitig = reverse;
                decoded_flipped = true;
            }
        }
        InputUnitig probe{HashString(unitig), 0, false, false};
        auto found = std::lower_bound(input.begin(), input.end(), probe);
        while (found != input.end() && found->hash == probe.hash && found->used) ++found;
        if (found == input.end() || !(found->hash == probe.hash)) {
            return Fail("the unitig at position " + std::to_string(start) + " is not among the (remaining) input unitigs");
        }
        found->used = true;
        ++decoded;
        // The unitig is reverse complemented in the superstring if exactly one of the two was flipped to be canonical.
        const bool reversed = decoded_flipped != found->flipped;
        const size_t entry = reversed ? found->index + n : found->index;
        const size_t exit = reversed ? found->index : found->index + n;
        if (previous_exit != greedy_verifier::NO_PARTNER) {
            partner[previous_exit] = entry;
            partner[entry] = previous_exit;
            overlap[previous_exit] = overlap[entry] = previous_overlap;
        }
        previous_exit = exit;
        // The overlap with the next unitig is given by the number of zeros behind the unitig.
        size_t zeros = 0;
        while (end + zeros < length && mask[end + zeros] == '0') {
            if (joins[end + zeros] != '0') return Fail("a join at a zero of the mask at position " + std::to_string(end + zeros));
            ++zeros;
        }
        if (end + zeros < length && zeros > (size_t)k - 1) return Fail("more than k-1 zeros of the mask at position " + std::to_string(end));
        previous_overlap = k - 1 - (int)zeros;
        start = end + zeros;
    }
    if (decoded != n) return Fail("the archive contains " + std::to_string(decoded) + " unitigs instead of " + std::to_string(n));

    std::string problem = use_integers ? greedy_verifier::Verify(integer_keys, k, complements, false, partner, overlap)
                                       : greedy_verifier::Verify(string_keys, k, complements, false, partner, overlap);
    if (!problem.empty()) return Fail(problem);
    std::cout << "VALID: " << n << " unitigs of total length " << input_length << " in a greedy superstring of length " << length << std::endl;
    return 0;
}
