// A checker of masked superstrings produced by `kmercamel compute`.
//
// Usage: ms_verify [-u] [-z MIN_FREQUENCY] [-s] -k K <input.fa[.gz]> <masked superstring>
//
// It checks that the k-mers represented by the masked superstring (those starting at the upper-case characters) are
// exactly the k-mers of the input (those occurring at least MIN_FREQUENCY times; canonical ones unless -u is given),
// each represented once, and, unless -s is given, that the order of the k-mers and their overlaps in the superstring
// can be produced by the global greedy algorithm applied to the k-mers (see greedy_verifier.h).
// It uses neither the code of the greedy algorithm nor the one of reading the input in KmerCamel.
// The k-mers are kept as strings, so it is meant for inputs with up to a few million k-mers.

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <unistd.h>
#include <zlib.h>
#include "../src/kseq.h"
KSEQ_INIT(gzFile, gzread)

#include "greedy_verifier.h"

namespace {

std::string ReverseComplement(const std::string &s) { return greedy_verifier::StringKeys::ReverseComplement(s); }

int Fail(const std::string &message) {
    std::cout << "INVALID: " << message << std::endl;
    return 1;
}

/// The sequences of all records of the file.
std::vector<std::string> ReadSequences(const std::string &path) {
    gzFile fp = gzopen(path.c_str(), "r");
    if (fp == nullptr) {
        std::cerr << "Cannot open '" << path << "'." << std::endl;
        exit(2);
    }
    std::vector<std::string> sequences;
    kseq_t *seq = kseq_init(fp);
    while (kseq_read(seq) >= 0) sequences.emplace_back(seq->seq.s, seq->seq.l);
    kseq_destroy(seq);
    gzclose(fp);
    return sequences;
}

} // namespace

int main(int argc, char **argv) {
    int k = 0;
    unsigned min_frequency = 1;
    bool complements = true, set_only = false;
    int opt;
    while ((opt = getopt(argc, argv, "k:uz:s")) != -1) {
        if (opt == 'k') k = atoi(optarg);
        else if (opt == 'u') complements = false;
        else if (opt == 'z') min_frequency = atoi(optarg);
        else if (opt == 's') set_only = true;
        else return 2;
    }
    if (k <= 0 || argc - optind != 2) {
        std::cerr << "Usage: ms_verify [-u] [-z MIN_FREQUENCY] [-s] -k K <input.fa[.gz]> <masked superstring>" << std::endl;
        return 2;
    }
    auto canonical = [complements](const std::string &kmer) {
        if (!complements) return kmer;
        std::string reverse = ReverseComplement(kmer);
        return reverse < kmer ? reverse : kmer;
    };

    // The k-mers of the input with the numbers of their occurrences.
    std::map<std::string, unsigned> counts;
    for (std::string &sequence : ReadSequences(argv[optind])) {
        for (char &c : sequence) c = toupper(c);
        size_t valid = 0;
        for (size_t i = 0; i < sequence.size(); ++i) {
            valid = std::string("ACGT").find(sequence[i]) == std::string::npos ? 0 : valid + 1;
            if (valid >= (size_t)k) ++counts[canonical(sequence.substr(i + 1 - k, k))];
        }
    }
    std::vector<std::string> kmers;
    for (auto &[kmer, count] : counts) {
        if (count >= min_frequency) kmers.push_back(kmer);
    }
    const size_t n = kmers.size();

    std::vector<std::string> records = ReadSequences(argv[optind + 1]);
    if (records.size() != 1) return Fail("the masked superstring is not a single record");
    const std::string &superstring = records[0];
    std::string upper = superstring;
    for (char &c : upper) c = toupper(c);
    if (upper.find_first_not_of("ACGT") != std::string::npos) return Fail("the superstring contains a character not in ACGT");

    // The k-mers in the order of the superstring and the joins between them.
    std::vector<size_t> partner(2 * n, greedy_verifier::NO_PARTNER);
    std::vector<int> overlap(2 * n, -1);
    std::vector<bool> represented(n, false);
    size_t count = 0, previous_position = 0, previous_exit = 0;
    for (size_t position = 0; position < superstring.size(); ++position) {
        if (superstring[position] != upper[position]) continue;
        if (position + k > superstring.size()) return Fail("a k-mer behind the end of the superstring");
        const std::string kmer = upper.substr(position, k);
        auto found = std::lower_bound(kmers.begin(), kmers.end(), canonical(kmer));
        if (found == kmers.end() || *found != canonical(kmer)) {
            return Fail("the k-mer " + kmer + " at position " + std::to_string(position) + " is not a k-mer of the input");
        }
        const size_t index = found - kmers.begin();
        if (represented[index]) return Fail("the k-mer " + kmer + " at position " + std::to_string(position) + " is represented more than once");
        represented[index] = true;
        // The k-mer is entered through its left end unless it is reverse complemented in the superstring.
        const bool reversed = *found != kmer;
        const size_t entry = reversed ? index + n : index, exit = reversed ? index : index + n;
        if (count > 0) {
            if (position - previous_position > (size_t)k) return Fail("no represented k-mer at " + std::to_string(k) + " positions before " + std::to_string(position));
            partner[previous_exit] = entry;
            partner[entry] = previous_exit;
            overlap[previous_exit] = overlap[entry] = k - int(position - previous_position);
        }
        previous_position = position;
        previous_exit = exit;
        ++count;
    }
    if (count != n) return Fail("the superstring represents " + std::to_string(count) + " k-mers instead of " + std::to_string(n));
    if (set_only) {
        std::cout << "VALID: " << n << " k-mers in a superstring of length " << superstring.size() << std::endl;
        return 0;
    }

    std::string problem = k <= 33 ? greedy_verifier::VerifyStrings<greedy_verifier::IntegerKeys>(kmers, k, complements, false, partner, overlap)
                                  : greedy_verifier::VerifyStrings<greedy_verifier::StringKeys>(kmers, k, complements, false, partner, overlap);
    if (!problem.empty()) return Fail(problem);
    std::cout << "VALID: " << n << " k-mers in a greedy superstring of length " << superstring.size() << std::endl;
    return 0;
}
