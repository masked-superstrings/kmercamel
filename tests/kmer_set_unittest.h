#pragma once
#include "../src/kmer_set.h"
#include "../src/global_sparse.h"
#include "../src/lower_bound.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "kmer_types.h"
#include "greedy_verifier.h"

#include "gtest/gtest.h"

namespace {
    /// The largest k supported by the k-mer type.
    constexpr int KMER_SET_MAX_K = 4 * sizeof(kmer_t) - 1;

    std::string KMerSetReverseComplement(const std::string &s) { return greedy_verifier::StringKeys::ReverseComplement(s); }
    std::string KMerSetCanonical(const std::string &s, bool complements) {
        return complements ? std::min(s, KMerSetReverseComplement(s)) : s;
    }
    kmer_t KMerSetFromString(const std::string &s) {
        kmer_t kmer = 0;
        for (char c : s) kmer = (kmer << 2) | kmer_t(nucleotideToInt[(uint8_t)c]);
        return kmer;
    }
    std::string KMerSetRandomSequence(std::mt19937_64 &random, size_t length, const std::string &alphabet = "ACGT") {
        std::string sequence(length, 'A');
        for (char &c : sequence) c = alphabet[random() % alphabet.size()];
        return sequence;
    }

    /// Sequences with many shared k-mers: parts of a few similar genomes in both orientations, optionally with
    /// characters other than ACGT.
    std::vector<std::string> KMerSetRandomSequences(std::mt19937_64 &random, int k, size_t count, bool with_invalid) {
        std::vector<std::string> genomes{KMerSetRandomSequence(random, 4 * k + random() % (60 * k + 10), random() % 4 == 0 ? "AC" : "ACGT")};
        for (int g = 0; g < 3; ++g) {
            std::string copy = genomes[0];
            for (char &c : copy) if (random() % (2 * k + 3) == 0) c = "ACGT"[random() % 4];
            genomes.push_back(copy);
        }
        std::vector<std::string> sequences;
        for (size_t i = 0; i < count; ++i) {
            const std::string &genome = genomes[random() % genomes.size()];
            size_t begin = random() % genome.size();
            std::string part = genome.substr(begin, 1 + random() % (3 * k + 20));
            if (random() % 2) part = KMerSetReverseComplement(part);
            if (with_invalid && random() % 5 == 0) part[random() % part.size()] = "NnRx-"[random() % 5];
            if (random() % 4 == 0) for (char &c : part) c = tolower(c);
            sequences.push_back(part);
        }
        return sequences;
    }

    /// The k-mers of the sequences (canonical if complements) with the numbers of their occurrences and with their
    /// extensions (as defined in KMerSet), computed in a straightforward way.
    struct ReferenceKMers {
        std::map<std::string, unsigned> counts;
        std::map<std::string, uint8_t> extensions;
    };
    ReferenceKMers KMerSetReference(const std::vector<std::string> &sequences, int k, bool complements) {
        ReferenceKMers reference;
        auto valid = [](char c) { return std::string("ACGT").find(toupper(c)) != std::string::npos; };
        for (const std::string &original : sequences) {
            std::string sequence = original;
            for (char &c : sequence) c = toupper(c);
            for (size_t i = 0; i + k <= sequence.size(); ++i) {
                bool all_valid = true;
                for (int j = 0; j < k; ++j) all_valid &= valid(sequence[i + j]);
                if (!all_valid) continue;
                const std::string kmer = sequence.substr(i, k);
                // The nucleotides next to the k-mer if they give k-mers of the sequence, too.
                int left = i > 0 && valid(sequence[i - 1]) ? nucleotideToInt[(uint8_t)sequence[i - 1]] : -1;
                int right = i + k < sequence.size() && valid(sequence[i + k]) ? nucleotideToInt[(uint8_t)sequence[i + k]] : -1;
                std::string stored = kmer;
                if (complements && KMerSetReverseComplement(kmer) < kmer) {
                    stored = KMerSetReverseComplement(kmer);
                    std::swap(left, right);
                    if (left >= 0) left = 3 - left;
                    if (right >= 0) right = 3 - right;
                }
                ++reference.counts[stored];
                reference.extensions[stored] |= uint8_t((right >= 0 ? 1 << right : 0) | (left >= 0 ? 16 << left : 0));
            }
        }
        return reference;
    }

    std::string KMerSetWriteFasta(const std::vector<std::string> &sequences, const std::string &name) {
        std::string path = (std::filesystem::temp_directory_path() / name).string();
        std::ofstream out(path);
        for (size_t i = 0; i < sequences.size(); ++i) {
            out << ">" << i << "\n";
            // Some sequences on more lines.
            if (i % 3 == 0 && sequences[i].size() > 4) out << sequences[i].substr(0, sequences[i].size() / 2) << "\n" << sequences[i].substr(sequences[i].size() / 2) << "\n";
            else out << sequences[i] << "\n";
        }
        return path;
    }

    template <typename T>
    void TestMixing(std::mt19937_64 &random) {
        typedef kmer_set_detail::Mixer<T> Mixer;
        const T limit = T(1) << Mixer::BITS;
        std::set<uint64_t> low_parts;
        for (int i = 0; i < 3000; ++i) {
            // Values with various numbers of bits, also small and consecutive ones.
            T value = 0;
            const int bits = 1 + random() % Mixer::BITS;
            for (int b = 0; b < bits; b += 16) value = (value << 16) | T(random() & 0xFFFF);
            value = value & (limit - T(1));
            if (i < 500) value = T(i);
            const T mixed = Mixer::Mix(value);
            ASSERT_TRUE(mixed < limit);
            ASSERT_TRUE(Mixer::Unmix(mixed) == value) << i;
            if (i < 500) low_parts.insert(static_cast<uint64_t>(mixed >> (Mixer::BITS - 12)));
        }
        // The highest bits of the mixed forms of 500 consecutive values (which select the partitions) take many values.
        ASSERT_GT(low_parts.size(), size_t(400));
    }

    TEST(KMerSet, Mixing) {
        std::mt19937_64 random(1);
        TestMixing<uint64_t>(random);
        TestMixing<__uint128_t>(random);
        TestMixing<uint256_t>(random);
    }

    // The set created from a FASTA file has the k-mers of the file with their extensions, for any number of threads,
    // also when only the k-mers occurring more times are kept.
    TEST(KMerSet, FromFasta) {
        std::mt19937_64 random(17);
        const std::vector<int> ks = {1, 2, 3, 5, 9, 13, 21, 31, 32, 33, 47, 63, 64, 65, 96, 127};
        for (int iteration = 0; iteration < 48; ++iteration) {
            const int k = ks[iteration % ks.size()];
            if (k > KMER_SET_MAX_K) continue;
            const bool complements = iteration % 2 == 0;
            std::vector<std::string> sequences = KMerSetRandomSequences(random, k, iteration % 7 == 0 ? 3 : 400, iteration % 3 != 0);
            std::string path = KMerSetWriteFasta(sequences, "kmercamel_kmer_set_test.fa");
            ReferenceKMers reference = KMerSetReference(sequences, k, complements);
            for (unsigned min_frequency : {1u, 2u, 5u}) {
                std::map<std::string, uint8_t> want;
                for (auto &[kmer, count] : reference.counts) if (count >= min_frequency) want[kmer] = reference.extensions[kmer];
                for (int threads : {1, 4}) {
                    ScopedThreads scoped(threads);
                    gzFile file = OpenFile(path);
                    KMerSet<kmer_t> set = KMerSetFromFasta<kmer_t>(file, k, complements, min_frequency);
                    gzclose(file);
                    ASSERT_EQ(want.size(), set.size()) << "k=" << k << " complements=" << complements << " min frequency " << min_frequency;
                    const auto find = set.finder();
                    std::set<std::string> got;
                    for (const kmer_t &kmer : set.ToVector()) {
                        const std::string text = NumberToKMer(kmer, k);
                        ASSERT_TRUE(got.insert(text).second);
                        auto expected = want.find(text);
                        ASSERT_TRUE(expected != want.end()) << text;
                        ASSERT_TRUE(set.Contains(kmer));
                        ASSERT_EQ(expected->second, *find.Extensions(set.Find(kmer))) << text << " k=" << k << " threads=" << threads;
                    }
                    // K-mers which are not in the set.
                    for (int i = 0; i < 50; ++i) {
                        const std::string other = KMerSetCanonical(KMerSetRandomSequence(random, k), complements);
                        ASSERT_EQ(want.count(other) > 0, set.Contains(KMerSetFromString(other)));
                    }
                }
            }
            std::remove(path.c_str());
        }
    }

    // Many k-mers with repetitions added by several threads.
    TEST(KMerSet, Collector) {
        std::mt19937_64 random(5);
        const int k = std::min(21, KMER_SET_MAX_K);
        const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
        std::vector<kmer_t> distinct(60000);
        for (kmer_t &kmer : distinct) kmer = kmer_t(random()) & mask;
        std::vector<std::pair<kmer_t, uint8_t>> added;
        std::map<std::string, std::pair<unsigned, uint8_t>> want;
        for (int i = 0; i < 400000; ++i) {
            // Some k-mers are added many times.
            const kmer_t kmer = distinct[random() % (i % 3 ? distinct.size() : 50)];
            const uint8_t extensions = uint8_t(1 << (random() % 8));
            added.emplace_back(kmer, extensions);
            auto &entry = want[NumberToKMer(kmer, k)];
            ++entry.first;
            entry.second |= extensions;
        }
        for (unsigned min_count : {1u, 3u, 200u}) {
            for (int threads : {1, 3, 8}) {
                ScopedThreads scoped(threads);
                KMerCollector<kmer_t> collector(k, min_count > 1);
                std::vector<KMerCollector<kmer_t>::Local> locals;
                locals.reserve(threads);
                for (int i = 0; i < threads; ++i) locals.emplace_back(collector);
                ParallelFor(64, [&](size_t part, int thread) {
                    for (size_t i = added.size() * part / 64; i < added.size() * (part + 1) / 64; ++i) locals[thread].Add(added[i].first, added[i].second);
                });
                for (auto &local : locals) local.Flush();
                KMerSet<kmer_t> set = collector.Finish(min_count);
                size_t expected_size = 0;
                for (auto &[text, entry] : want) expected_size += entry.first >= min_count;
                ASSERT_EQ(expected_size, set.size()) << "min count " << min_count << " threads " << threads;
                const auto find = set.finder();
                for (const kmer_t &kmer : set.ToVector()) {
                    auto entry = want.find(NumberToKMer(kmer, k));
                    ASSERT_TRUE(entry != want.end());
                    ASSERT_GE(entry->second.first, min_count);
                    ASSERT_EQ(entry->second.second, *find.Extensions(set.Find(kmer)));
                }
            }
        }
    }

    /// Check that the simplitigs consist of the given k-mers (canonical if complements), each exactly once.
    void CheckSimplitigs(const PackedSequences &simplitigs, const std::set<std::string> &kmers, int k, bool complements, const std::string &context) {
        std::set<std::string> seen;
        for (size_t i = 0; i < simplitigs.size(); ++i) {
            const std::string simplitig = simplitigs.to_string(i);
            ASSERT_GE(simplitig.size(), size_t(k)) << context;
            for (size_t j = 0; j + k <= simplitig.size(); ++j) {
                const std::string kmer = KMerSetCanonical(simplitig.substr(j, k), complements);
                ASSERT_TRUE(kmers.count(kmer)) << kmer << " " << context;
                ASSERT_TRUE(seen.insert(kmer).second) << kmer << " twice, " << context;
            }
        }
        ASSERT_EQ(kmers.size(), seen.size()) << context;
    }

    // Simplitigs computed from the set of the k-mers of a file and from a vector of k-mers.
    TEST(KMerSet, Simplitigs) {
        std::mt19937_64 random(23);
        const std::vector<int> ks = {1, 2, 3, 4, 7, 12, 16, 31, 32, 33, 34, 63, 64, 65, 97, 127};
        for (int iteration = 0; iteration < 64; ++iteration) {
            const int k = ks[iteration % ks.size()];
            if (k > KMER_SET_MAX_K) continue;
            const bool complements = iteration % 2 == 0;
            std::vector<std::string> sequences = KMerSetRandomSequences(random, k, iteration % 5 == 0 ? 2 : 300, iteration % 4 == 1);
            std::string path = KMerSetWriteFasta(sequences, "kmercamel_kmer_set_simplitigs_test.fa");
            ReferenceKMers reference = KMerSetReference(sequences, k, complements);
            std::set<std::string> kmers;
            std::vector<kmer_t> kmer_vector;
            for (auto &[kmer, count] : reference.counts) {
                kmers.insert(kmer);
                kmer_vector.push_back(KMerSetFromString(kmer));
            }
            // (In some iterations, the simplitigs found by a thread are split into many small parts.)
            const greedy_detail::GreedyParameters saved = greedy_detail::GreedyParams();
            if (iteration % 3 != 0) {
                greedy_detail::GreedyParams().simplitig_part_nucleotides = 1 + random() % (iteration % 3 == 1 ? 3 * k : 500);
                greedy_detail::GreedyParams().simplitig_part_sequences = 1 + random() % 5;
            }
            for (int threads : {1, 2, 5}) {
                ScopedThreads scoped(threads);
                const std::string context = "k=" + std::to_string(k) + " complements=" + std::to_string(complements) + " threads=" + std::to_string(threads);
                gzFile file = OpenFile(path);
                KMerSet<kmer_t> set = KMerSetFromFasta<kmer_t>(file, k, complements);
                gzclose(file);
                CheckSimplitigs(SimplitigsFromKMerSet(std::move(set), complements), kmers, k, complements, context + " from the file");
                std::vector<kmer_t> copy = kmer_vector;
                CheckSimplitigs(SimplitigsFromKMers(copy, k, complements), kmers, k, complements, context + " from the vector");
            }
            greedy_detail::GreedyParams() = saved;
            std::remove(path.c_str());
        }
    }

    /// Check that the masked superstring represents exactly the given k-mers (canonical if complements), each once, and
    /// that the joins of the k-mers which it consists of can be produced by the global greedy algorithm for k-mers;
    /// return a description of a problem or an empty string.
    std::string VerifyKMerSuperstring(const std::vector<std::string> &kmers, int k, bool complements, const std::string &superstring) {
        const size_t n = kmers.size();
        std::map<std::string, size_t> index;
        for (size_t i = 0; i < n; ++i) index[kmers[i]] = i;
        std::vector<size_t> partner(2 * n, greedy_verifier::NO_PARTNER);
        std::vector<int> overlap(2 * n, -1);
        std::string upper = superstring;
        for (char &c : upper) c = toupper(c);
        size_t count = 0, previous_position = 0, previous_exit = 0;
        std::vector<bool> represented(n, false);
        for (size_t position = 0; position < superstring.size(); ++position) {
            if (!isupper(superstring[position])) continue;
            if (position + k > superstring.size()) return "a k-mer behind the end of the superstring";
            const std::string kmer = upper.substr(position, k);
            auto found = index.find(KMerSetCanonical(kmer, complements));
            if (found == index.end()) return "the k-mer " + kmer + " is not in the set";
            if (represented[found->second]) return "the k-mer " + kmer + " is represented twice";
            represented[found->second] = true;
            const bool reversed = found->first != kmer;
            // The k-mer is entered through its left end unless it is reversed.
            const size_t entry = reversed ? found->second + n : found->second, exit = reversed ? found->second : found->second + n;
            if (count > 0) {
                if (position - previous_position > size_t(k)) return "k-mers which are too far from each other";
                partner[previous_exit] = entry;
                partner[entry] = previous_exit;
                overlap[previous_exit] = overlap[entry] = k - int(position - previous_position);
            }
            previous_position = position;
            previous_exit = exit;
            ++count;
        }
        if (count != n) return "the superstring represents " + std::to_string(count) + " k-mers instead of " + std::to_string(n);
        return greedy_verifier::VerifyStrings<greedy_verifier::StringKeys>(kmers, k, complements, false, partner, overlap);
    }

    // The check of the masked superstrings used below recognizes superstrings which are not greedy or not valid.
    TEST(KMerSet, VerifyKMerSuperstring) {
        const std::vector<std::string> kmers = {"ACG", "CGT", "GTA", "TTT"};
        // ACG, CGT and GTA joined by their overlaps of length two; TTT overlaps with nothing that could be joined to it.
        EXPECT_EQ("", VerifyKMerSuperstring(kmers, 3, false, "ACGtaTtt"));
        EXPECT_EQ("", VerifyKMerSuperstring(kmers, 3, false, "TttACGta"));
        // The first two k-mers are not joined by their overlap of length two.
        EXPECT_NE("", VerifyKMerSuperstring(kmers, 3, false, "AcgCGtaTtt"));
        // A missing k-mer, a k-mer which is not in the set, and a k-mer represented twice.
        EXPECT_NE("", VerifyKMerSuperstring(kmers, 3, false, "ACGta"));
        EXPECT_NE("", VerifyKMerSuperstring(kmers, 3, false, "ACGTATtt"));
        EXPECT_NE("", VerifyKMerSuperstring(kmers, 3, false, "ACGtaTttAcg"));
        // With reverse complements: TAC (the reverse complement of GTA) and ACG overlap by two, TTT and TAC by one.
        EXPECT_EQ("", VerifyKMerSuperstring({"ACG", "GTA", "AAA"}, 3, true, "TtTAcg"));
        EXPECT_EQ("", VerifyKMerSuperstring({"ACG", "GTA", "AAA"}, 3, true, "CGtAaa"));
        // The overlap of GTA and AAA is not used.
        EXPECT_NE("", VerifyKMerSuperstring({"ACG", "GTA", "AAA"}, 3, true, "AaaCGta"));
    }

    // The masked superstring computed directly from k-mers is a result of the greedy algorithm for these k-mers.
    TEST(KMerSet, GlobalSparseIsGreedy) {
        std::mt19937_64 random(31);
        const std::vector<int> ks = {2, 3, 4, 5, 8, 11, 15, 31, 32, 33, 63, 64, 65, 127};
        for (int iteration = 0; iteration < 70; ++iteration) {
            const int k = ks[iteration % ks.size()];
            if (k > KMER_SET_MAX_K) continue;
            const bool complements = iteration % 2 == 0;
            std::vector<std::string> sequences = KMerSetRandomSequences(random, k, iteration % 6 == 0 ? 2 : 60, false);
            ReferenceKMers reference = KMerSetReference(sequences, k, complements);
            std::vector<std::string> kmers;
            std::vector<kmer_t> kmer_vector;
            for (auto &[kmer, count] : reference.counts) {
                kmers.push_back(kmer);
                kmer_vector.push_back(KMerSetFromString(kmer));
            }
            if (kmers.empty()) continue;
            for (int threads : {1, 4}) {
                ScopedThreads scoped(threads);
                std::vector<kmer_t> copy = kmer_vector;
                std::stringstream of;
                GlobalSparse(wrapper, copy, of, nullptr, k, complements);
                ASSERT_EQ("", VerifyKMerSuperstring(kmers, k, complements, of.str()))
                        << "k=" << k << " complements=" << complements << " threads=" << threads << " iteration=" << iteration;
                // The same when the simplitigs follow the k-mers next to each other in the sequences.
                std::string path = KMerSetWriteFasta(sequences, "kmercamel_kmer_set_greedy_test.fa");
                gzFile file = OpenFile(path);
                KMerSet<kmer_t> set = KMerSetFromFasta<kmer_t>(file, k, complements);
                gzclose(file);
                std::remove(path.c_str());
                PackedSequences simplitigs = SimplitigsFromKMerSet(std::move(set), complements);
                std::stringstream from_file;
                Global(wrapper, kmer_t(0), simplitigs, from_file, nullptr, k, complements);
                ASSERT_EQ("", VerifyKMerSuperstring(kmers, k, complements, from_file.str()))
                        << "from a file, k=" << k << " complements=" << complements << " threads=" << threads << " iteration=" << iteration;
            }
        }
    }

    // The lower bound computed through simplitigs equals the one for the k-mers kept as separate sequences.
    TEST(KMerSet, LowerBoundLengthSparse) {
        std::mt19937_64 random(37);
        for (int iteration = 0; iteration < 40; ++iteration) {
            const int k = std::min(2 + int(random() % 30), KMER_SET_MAX_K);
            const bool complements = iteration % 2 == 0;
            std::vector<std::string> sequences = KMerSetRandomSequences(random, k, 80, false);
            ReferenceKMers reference = KMerSetReference(sequences, k, complements);
            std::vector<kmer_t> kmers;
            for (auto &[kmer, count] : reference.counts) kmers.push_back(KMerSetFromString(kmer));
            if (kmers.empty()) continue;
            const size_t want = LowerBoundLength(KMersAsSequences(kmers, k), k, complements);
            for (int threads : {1, 4}) {
                ScopedThreads scoped(threads);
                std::vector<kmer_t> copy = kmers;
                ASSERT_EQ(want, LowerBoundLengthSparse(wrapper, copy, k, complements)) << "k=" << k << " complements=" << complements;
            }
        }
    }
}
