#include <iostream>
#include <string>

#include "unistd.h"
#include "version.h"
#include "ac/global_ac.h"
#include "global.h"
#include "global_sparse.h"
#include "local.h"
#include "ac/local_ac.h"
#include "parser.h"
#include "ac/parser_ac.h"
#include "streaming.h"
#include "khash_utils.h"
#include "conversions.h"

#include <iostream>
#include <string>
#include <type_traits>
#include <getopt.h>
#include "unistd.h"
#include "version.h"
#include "masks.h"
#include "lower_bound.h"
#include "bms.h"

int usage() {
    std::cerr << std::endl;
    std::cerr << "Program: KmerCamel - a tool for computation of masked superstrings." << std::endl;
    std::cerr << "Version: " << VERSION << std::endl;
    std::cerr << "Contact: Ondrej Sladky (ondra.sladky@gmail.com)" << std::endl << std::endl;
    std::cerr << "Usage:   kmercamel <command> [options]" << std::endl << std::endl;
    std::cerr << "Command:" << std::endl;
    std::cerr << "    compute    - Compute an approximately shortest masked superstring from input FASTA." << std::endl;
    std::cerr << "    maskopt    - Optimize a given masked superstring." << std::endl;
    std::cerr << "    ms2mssep   - Split a masked superstring into a superstring and a mask." << std::endl;
    std::cerr << "    mssep2ms   - Join a masked superstring from a superstring and a mask." << std::endl;
    std::cerr << "    ms2spss    - Compute rSPSS from a masked superstring (may be of much larger total length)." << std::endl;
    std::cerr << "    spss2ms    - Compute masked superstring corresponding to (r)SPSS." << std::endl;
    std::cerr << "    lowerbound - Compute the lower bound on masked superstring size of a k-mer set." << std::endl;
    std::cerr << "    bms        - Compute the BMS archive (superstring, mask, unitig joins, abundances) from unitigs." << std::endl;
    std::cerr << "    bms2unitigs - Decode the unitigs (and abundances) from a BMS archive." << std::endl;
    std::cerr << std::endl;
    return 1;
}

int usage_subcommand(std::string subcommand) {
    std::cerr << std::endl;
    std::cerr << "Usage:   kmercamel " << subcommand << " [options]";
    if (subcommand == "compute" || subcommand == "lowerbound" || subcommand == "spss2ms")
    std::cerr << " <fasta>";
    else if (subcommand == "bms")
    std::cerr << " <unitigs.fa>";
    else if (subcommand == "bms2unitigs")
    std::cerr << " <prefix>";
    else if (subcommand != "mssep2ms")
    std::cerr << " <ms>";

    std::cerr  << std::endl << std::endl;
    std::cerr << "Options:" << std::endl;
    if (subcommand != "mssep2ms" && subcommand != "ms2mssep")
    std::cerr << "  -k INT   - k-mer size [required; up to 127]" << std::endl;

    if (subcommand == "compute")
    std::cerr << "  -a STR   - the algorithm to be run [greedy (default), streaming, local-greedy, greedy-ac (experimental), local-greedy-ac (experimental)]" << std::endl;

    else if (subcommand == "maskopt")
    std::cerr << "  -t STR   - the target mask type to be run [max-one (default), min-one, min-run, approx-min-run]" << std::endl;

    if (subcommand == "bms") {
    std::cerr << "  -o STR   - prefix of the output files PREFIX.superstr, PREFIX.mask, PREFIX.joins, PREFIX.abundances;" << std::endl;
    std::cerr << "             default: the input path without .gz and .fa/.fasta/.fna extensions" << std::endl;
    std::cerr << "  -A       - output also unitig abundances (ka:f: or km:f: header tags) multiplied by 10" << std::endl;
    }

    if (subcommand == "bms2unitigs") {
    std::cerr << "  -o FILE  - output file with the unitigs; default: PREFIX.unitigs.fa" << std::endl;
    std::cerr << "  -A       - add the abundances from PREFIX.abundances to the headers (ka:f: tag)" << std::endl;
    }

    if (subcommand != "lowerbound" && subcommand != "ms2mssep" && subcommand != "bms" && subcommand != "bms2unitigs")
    std::cerr << "  -o FILE  - output for the (min-one) masked superstring; if not specified, printed to stdout" << std::endl;
    
    if (subcommand == "compute")
    std::cerr << "  -M FILE  - if given, print also ms with mask maximizing ones (only with greedy)" << std::endl;

    
    if (subcommand == "compute" || subcommand == "lowerbound")
    std::cerr << "  -S       - optimize for the input being pre-computed simplitigs or unitigs (only with greedy)" << std::endl;

    if (subcommand == "compute" || subcommand == "bms") {
    std::cerr << "  -E, --memory-efficient" << std::endl;
    std::cerr << "           - use a variant of greedy which needs several times less memory but more time and runs in a single" << std::endl;
    std::cerr << "             thread" << (subcommand == "compute" ? " (only with -S)" : "") << std::endl;
    }

    if (subcommand == "compute")
    std::cerr << "  -d INT   - d_max for local-greedy; default 5" << std::endl;

    if (subcommand == "compute" || subcommand == "maskopt" || subcommand == "lowerbound" || subcommand == "bms")
    std::cerr << "  -u       - treat k-mer and its reverse complement as distinct" << std::endl;
    
    if (subcommand == "compute" || subcommand == "lowerbound")
    std::cerr << "  -z INT   - minimum frequency to represent a k-mer; default 1" << std::endl;

    if (subcommand == "compute" || subcommand == "lowerbound" || subcommand == "bms")
    std::cerr << "  -t INT   - number of threads; default 1" << std::endl;
    if (subcommand == "maskopt")
    std::cerr << "  -T INT   - number of threads (for max-one and min-one); default 1" << std::endl;

    if (subcommand == "mssep2ms") {
    std::cerr << "  -m FILE  - input file with mask" << std::endl;
    std::cerr << "  -s FILE  - input file with superstring" << std::endl;
    }
    if (subcommand == "ms2mssep") {
    std::cerr << "  -m FILE  - output file with mask" << std::endl;
    std::cerr << "  -s FILE  - output file with superstring" << std::endl;
    }
    std::cerr << "  -h       - print help" << std::endl;
    std::cerr << std::endl;
    return 1;
}

constexpr int MAX_K = 127;
constexpr int MAX_THREADS = 1024;

/// The long versions of the options of the subcommands with the memory-efficient variant.
static const option MEMORY_EFFICIENT_OPTIONS[] = {{"memory-efficient", no_argument, nullptr, 'E'}, {nullptr, 0, nullptr, 0}};

/// Set the number of threads given by the option; return false (after printing a message) if it is invalid.
static bool set_threads(int threads, const char *option = "-t") {
    if (threads < 1 || threads > MAX_THREADS) {
        std::cerr << "The number of threads '" << option << "' must be between 1 and " << MAX_THREADS << "." << std::endl;
        return false;
    }
    SetThreads(threads);
    return true;
}

/// Return false (after printing a message) if the memory-efficient variant was combined with more threads.
static bool check_memory_efficient_threads(bool memory_efficient) {
    if (!memory_efficient || Threads() == 1) return true;
    std::cerr << "The memory-efficient variant (-E) uses a single thread; do not combine it with '-t'." << std::endl;
    return false;
}

// For backward compatibility
static std::string normalize_compute_algorithm(const std::string &algorithm) {
    if (algorithm == "global") return "greedy";
    if (algorithm == "local") return "local-greedy";
    if (algorithm == "globalAC") return "greedy-ac";
    if (algorithm == "localAC") return "local-greedy-ac";
    if (algorithm == "localgreedy") return "local-greedy";
    if (algorithm == "greedyAC") return "greedy-ac";
    if (algorithm == "localgreedyAC") return "local-greedy-ac";
    return algorithm;
}

// For backward compatibility
static std::string normalize_maskopt_algorithm(const std::string &algorithm) {
    if (algorithm == "maxone") return "max-one";
    if (algorithm == "minone") return "min-one";
    if (algorithm == "minrun") return "min-run";
    if (algorithm == "approxminrun") return "approx-min-run";
    return algorithm;
}

void Version() {
    std::cerr << VERSION << std::endl;
}

/// Run KmerCamel with the given parameters.
template <typename kmer_t, typename kh_wrapper_t>
int kmercamel(kh_wrapper_t wrapper, kmer_t kmer_type, std::string path, int k, int d_max, std::ostream *of, std::ostream *maskf, bool complements, bool masks,
                    std::string algorithm, bool lower_bound, bool assume_simplitigs, uint16_t min_frequency) {
    if (masks) {
        WriteLog("Started optimization of a masked superstring from '" + path + "'.");
        int ret = Optimize(wrapper, kmer_type, algorithm, path, *of, k, complements);
        if (ret) usage_subcommand("maskopt");
        WriteLog("Finished optimization.");
        return ret;
    }

    if (!lower_bound) WriteLog("Started computation of a masked superstring from '" + path +
                              "' (starting from " + (assume_simplitigs ? "simplitigs" : "k-mers") + ").");
    else WriteLog("Started computation of a masked superstring length lower bound from '" + path + "'.");

    /* Handle streaming algorithm separately. */
    if (algorithm == "streaming") {
        WriteName(path, algorithm, k, false, !complements, *of);
        if (min_frequency == 1) Streaming(wrapper, kmer_type, path, *of,  k , complements);
        else StreamingFiltered(wrapper, kmer_type, path, *of,  k , complements, min_frequency);
        WriteLog("Finished masked superstring computation.");
    }
    /* The global greedy starts from simplitigs, which are either given or computed from the sorted set of k-mers. */
    else if (algorithm == "greedy") {
        PackedSequences simplitigs;
        const std::string subcommand = lower_bound ? "lowerbound" : "compute";
        if (!assume_simplitigs) {
            gzFile file = OpenFile(path);
            KMerSet<kmer_t> kMers;
            try {
                kMers = KMerSetFromFasta<kmer_t>(file, k, complements, min_frequency);
            } catch (...) {
                gzclose(file);
                throw;
            }
            gzclose(file);
            if (kMers.empty()) {
                std::cerr << "Path '" << path << "' contains no k-mers. Make sure that your file is a FASTA or gzipped FASTA." << std::endl;
                return usage_subcommand(subcommand);
            }
            WriteLog("Finished collecting k-mers: " + std::to_string(kMers.size()) + " " + std::to_string(k) + "-mers.");
            simplitigs = SimplitigsFromKMerSet(std::move(kMers), complements);
        } else {
            simplitigs = simplitigs_from_fasta(path, k);
            if (simplitigs.empty()) {
                std::cerr << "Path '" << path << "' contains no k-mers. Make sure that your file is a FASTA or gzipped FASTA." << std::endl;
                return usage_subcommand(subcommand);
            }
        }
        if (!lower_bound) WriteName(path, algorithm, k, false, !complements, *of);
        if (maskf != nullptr) WriteName(path, algorithm, k, true, !complements, *maskf);
        WriteLog("Finished 1. part: simplitigs (" + std::to_string(simplitigs.size()) +
                 " simplitigs, l=" + std::to_string(simplitigs.total_length()) + ").");
        // The greedy algorithm on simplitigs is efficient even if most of them are isolated k-mers.
        if (lower_bound) std::cout << LowerBoundLength(simplitigs, k, complements);
        else Global(wrapper, kmer_type, simplitigs, *of, maskf, k, complements);
    }
    /* Handle hash table based algorithms separately so that they consume less memory. */
    else if (algorithm == "local-greedy") {

        auto *kMers = wrapper.kh_init_set();
        if (!assume_simplitigs) {
            if (min_frequency == 1) {
                ReadKMers(kMers, wrapper, kmer_type, path, k, complements);
            } else {
                ReadKMersFiltered(kMers, wrapper, kmer_type, path, k, complements, min_frequency);
            }

            if (!kh_size(kMers)) {
                std::cerr << "Path '" << path << "' contains no k-mers. Make sure that your file is a FASTA or gzipped FASTA." << std::endl;
                return usage_subcommand("compute");
            }
            WriteLog("Finished collecting k-mers: " + std::to_string(kh_size(kMers)) + " " + std::to_string(k) + "-mers.");
        }
        
        d_max = std::min(k - 1, d_max);
        WriteName(path, algorithm, k, false, !complements, *of);
        Local(kMers, wrapper, kmer_type, *of, k, d_max, complements);
        WriteLog("Finished masked superstring computation.");
    } else {
        auto data = ReadFasta(path);
        if (data.empty()) {
            std::cerr << "Path '" << path << "' not to a fasta file." << std::endl;
            return usage_subcommand("compute");
        }
        d_max = std::min(k - 1, d_max);

        auto kMers = ConstructKMers(data, k, complements);
        WriteName(path, algorithm, k, false, !complements, *of);
        if (algorithm == "greedy-ac") {
            GlobalAC(kMers, *of, complements);
        }
        else if (algorithm == "local-greedy-ac") {
            LocalAC(kMers, *of, k, d_max, complements);
        }
        else {
            std::cerr << "Algorithm '" << algorithm << "' not supported." << std::endl;
            return usage_subcommand("compute");
        }
        WriteLog("Finished masked superstring computation.");
    }
    *of << std::endl;
    return 0;
}

/// Compute a masked superstring from simplitigs or unitigs by the memory-efficient variant of the greedy algorithm.
int kmercamel_memory_efficient(std::string path, int k, std::ostream &of, bool complements) {
    WriteLog("Started computation of a masked superstring from '" + path + "' (starting from simplitigs, memory-efficient variant).");
    const CompactSequences simplitigs = compact_simplitigs_from_fasta(path, k);
    if (simplitigs.empty()) {
        std::cerr << "Path '" << path << "' contains no k-mers. Make sure that your file is a FASTA or gzipped FASTA." << std::endl;
        return usage_subcommand("compute");
    }
    WriteName(path, "greedy", k, false, !complements, of);
    WriteLog("Finished 1. part: simplitigs (" + std::to_string(simplitigs.size()) +
             " simplitigs, l=" + std::to_string(simplitigs.total_length()) + ").");
    GlobalCompact(simplitigs, of, k, complements);
    of << std::endl;
    return 0;
}

int camel_compute(int argc, char **argv) {
    std::string subcommand = "compute";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }
    int k = 0;
    int d_max = 5;
    std::ofstream output;
    std::ostream *of = &std::cout;
    std::ofstream maskOutput;
    std::ostream *maskf = nullptr;
    std::string algorithm = "greedy";
    bool complements = true;
    bool d_set = false;
    bool assume_simplitigs = false;
    bool memory_efficient = false;
    int opt;
    int threads = 1;
    uint16_t min_frequency = 1;
    try {
        while ((opt = getopt_long(argc, argv, "k:d:a:o:huxM:Sz:t:E", MEMORY_EFFICIENT_OPTIONS, nullptr))  != -1) {
            switch(opt) {
                case 't':
                    threads = std::stoi(optarg);
                    break;
                case 'o':
                    output.open(optarg);
                    of = &output;
                    break;
                case  'k':
                    k = std::stoi(optarg);
                    break;
                case  'd':
                    d_set = true;
                    d_max = std::stoi(optarg);
                    break;
                case  'a':
                    algorithm = optarg;
                    break;
                case  'u':
                    complements = false;
                    break;
                case 'x':
                    std::cerr << "Warning: The parameter -x currently has no effect due to the improvement in the underlying algorithm." <<std::endl;
                    break;
                case 'M':
                    maskOutput.open(optarg);
                    maskf = &maskOutput;
                    break;
                case 'S':
                    assume_simplitigs = true;
                    break;
                case 'E':
                    memory_efficient = true;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                case 'z':
                    min_frequency = std::stoi(optarg);
                    break;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    algorithm = normalize_compute_algorithm(algorithm);
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    } else if (d_max < 0) {
        std::cerr << "d must be non-negative." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k > MAX_K && (algorithm == "local-greedy" || algorithm == "greedy")) {
        std::cerr << "k > " << MAX_K << " not supported for the algorithm '" + algorithm + "'. Use the  AC version of the algorithm instead." << std::endl;
        return usage_subcommand(subcommand);
    } else if (d_set && (algorithm == "greedy-ac" || algorithm == "greedy" || algorithm == "streaming")) {
        std::cerr << "Unsupported argument d for algorithm '" + algorithm + "'." << std::endl;
        return usage_subcommand(subcommand);
    } else if (maskf != nullptr && algorithm != "greedy") {
        std::cerr << "Outputting mask maximizing number of ones is possible only with greedy. For other algorithms, use separately kmercamel optimize." << std::endl;
        return usage_subcommand(subcommand);
    } else if (assume_simplitigs && algorithm != "greedy") {
        std::cerr << "Optimization for the input being simplitigs is possible only with greedy." << std::endl;
        return usage_subcommand(subcommand);
    } else if (min_frequency >= 256 || min_frequency < 1) {
        std::cerr << "Minimum frequency '-z' must be between 1 and 255." << std::endl;
        return usage_subcommand(subcommand);
    } else if (min_frequency != 1 && assume_simplitigs) {
        std::cerr << "Inputting simplitigs is not compatible with frequency filterring." << std::endl;
        return usage_subcommand(subcommand); 
    } else if (memory_efficient && !assume_simplitigs) {
        std::cerr << "The memory-efficient variant is possible only for the input being simplitigs or unitigs (-S)." << std::endl;
        return usage_subcommand(subcommand);
    } else if (memory_efficient && maskf != nullptr) {
        std::cerr << "The memory-efficient variant does not output the mask maximizing number of ones. Use separately kmercamel maskopt." << std::endl;
        return usage_subcommand(subcommand);
    } else if (!set_threads(threads) || !check_memory_efficient_threads(memory_efficient)) {
        return usage_subcommand(subcommand);
    }
    if (memory_efficient) return kmercamel_memory_efficient(path, k, *of, complements);
    if (k < 32) {
        return kmercamel(kmer_dict64_t(), kmer64_t(0), path, k, d_max, of, maskf, complements, false, algorithm, false, assume_simplitigs, min_frequency);
    } else if (k < 64) {
        return kmercamel(kmer_dict128_t(), kmer128_t(0), path, k, d_max, of, maskf, complements, false, algorithm, false, assume_simplitigs, min_frequency);
    } else {
        return kmercamel(kmer_dict256_t(), kmer256_t(0), path, k, d_max, of, maskf, complements, false, algorithm, false, assume_simplitigs, min_frequency);
    }
}

/// Return the default prefix of BMS output files: the path without .gz and FASTA extensions.
std::string BMSPrefix(std::string path) {
    auto strip = [&path](const std::string &suffix) {
        if (path.size() > suffix.size() && path.compare(path.size() - suffix.size(), suffix.size(), suffix) == 0) {
            path.resize(path.size() - suffix.size());
            return true;
        }
        return false;
    };
    strip(".gz");
    strip(".fa") || strip(".fasta") || strip(".fna");
    return path;
}

/// Compute the BMS archive with the given prefix from the unitigs, either by the common or the memory-efficient variant.
template <bool MEMORY_EFFICIENT>
int kmercamel_bms(std::string path, int k, const std::string &prefix, bool complements, bool output_abundances) {
    WriteLog("Started computation of BMS from unitigs '" + path + "'" + (MEMORY_EFFICIENT ? " (memory-efficient variant)" : "") + ".");
    std::conditional_t<MEMORY_EFFICIENT, CompactIntegers, RawVector<int64_t>> abundances;
    std::conditional_t<MEMORY_EFFICIENT, CompactSequences, PackedSequences> unitigs;
    try {
        unitigs = ReadUnitigs(path, k, output_abundances ? &abundances : nullptr);
    } catch (std::exception &e) {
        std::cerr << "Error reading '" << path << "': " << e.what() << std::endl;
        return 1;
    }
    if (unitigs.empty()) {
        std::cerr << "Path '" << path << "' contains no sequences. Make sure that your file is a FASTA or gzipped FASTA." << std::endl;
        return 1;
    }
    WriteLog("Finished 1. part: reading unitigs (" + std::to_string(unitigs.size()) + " unitigs, l=" +
             std::to_string(unitigs.total_length()) + ").");

    std::vector<std::string> extensions = {"superstr", "mask", "joins"};
    if (output_abundances) extensions.push_back("abundances");
    std::vector<std::ofstream> outputs(extensions.size());
    for (size_t i = 0; i < extensions.size(); ++i) {
        std::string output_path = prefix + "." + extensions[i];
        outputs[i].open(output_path);
        if (!outputs[i]) {
            std::cerr << "Cannot open output file '" << output_path << "'." << std::endl;
            return 1;
        }
    }
    BMS(unitigs, k, complements, outputs[0], outputs[1], outputs[2],
        output_abundances ? &abundances : nullptr, output_abundances ? &outputs[3] : nullptr);
    for (size_t i = 0; i < extensions.size(); ++i) {
        outputs[i].close();
        if (!outputs[i]) {
            std::cerr << "Failed to write output file '" << prefix + "." + extensions[i] << "'." << std::endl;
            return 1;
        }
    }
    WriteLog("Finished BMS computation: " + prefix + ".{" + [&]() {
        std::string joined;
        for (size_t i = 0; i < extensions.size(); ++i) joined += (i ? "," : "") + extensions[i];
        return joined;
    }() + "}.");
    return 0;
}

int camel_bms(int argc, char **argv) {
    std::string subcommand = "bms";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }
    int k = 0;
    bool complements = true;
    bool output_abundances = false;
    bool memory_efficient = false;
    std::string prefix;
    int opt;
    int threads = 1;
    try {
        while ((opt = getopt_long(argc, argv, "k:o:uAht:E", MEMORY_EFFICIENT_OPTIONS, nullptr))  != -1) {
            switch(opt) {
                case 't':
                    threads = std::stoi(optarg);
                    break;
                case 'k':
                    k = std::stoi(optarg);
                    break;
                case 'o':
                    prefix = optarg;
                    break;
                case 'u':
                    complements = false;
                    break;
                case 'A':
                    output_abundances = true;
                    break;
                case 'E':
                    memory_efficient = true;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k > MAX_K) {
        std::cerr << "k > " << MAX_K << " not supported." << std::endl;
        return usage_subcommand(subcommand);
    } else if (!set_threads(threads) || !check_memory_efficient_threads(memory_efficient)) {
        return usage_subcommand(subcommand);
    }
    if (prefix.empty()) prefix = BMSPrefix(path);
    if (memory_efficient) return kmercamel_bms<true>(path, k, prefix, complements, output_abundances);
    return kmercamel_bms<false>(path, k, prefix, complements, output_abundances);
}

int camel_bms_to_unitigs(int argc, char **argv) {
    std::string subcommand = "bms2unitigs";
    std::string prefix;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        prefix = argv[argc - 1];
        argc--;
    }
    int k = 0;
    bool input_abundances = false;
    std::string output_path;
    int opt;
    try {
        while ((opt = getopt(argc, argv, "k:o:Ah"))  != -1) {
            switch(opt) {
                case 'k':
                    k = std::stoi(optarg);
                    break;
                case 'o':
                    output_path = optarg;
                    break;
                case 'A':
                    input_abundances = true;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (prefix.empty()) {
        std::cerr << "Required positional parameter prefix of the BMS archive not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k > MAX_K) {
        std::cerr << "k > " << MAX_K << " not supported." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (output_path.empty()) output_path = prefix + ".unitigs.fa";

    std::vector<std::string> extensions = {"superstr", "mask", "joins"};
    if (input_abundances) extensions.push_back("abundances");
    std::vector<std::ifstream> inputs(extensions.size());
    for (size_t i = 0; i < extensions.size(); ++i) {
        std::string input_path = prefix + "." + extensions[i];
        inputs[i].open(input_path);
        if (!inputs[i]) {
            std::cerr << "Cannot open input file '" << input_path << "'." << std::endl;
            return 1;
        }
    }
    std::ofstream output(output_path);
    if (!output) {
        std::cerr << "Cannot open output file '" << output_path << "'." << std::endl;
        return 1;
    }

    WriteLog("Started decoding unitigs from BMS '" + prefix + "'.");
    size_t unitigs;
    try {
        unitigs = BMSToUnitigs(inputs[0], inputs[1], inputs[2], input_abundances ? &inputs[3] : nullptr, k, output);
    } catch (std::exception &e) {
        std::cerr << "Error decoding BMS '" << prefix << "': " << e.what() << std::endl;
        return 1;
    }
    output.close();
    if (!output) {
        std::cerr << "Failed to write output file '" << output_path << "'." << std::endl;
        return 1;
    }
    WriteLog("Finished decoding " + std::to_string(unitigs) + " unitigs to '" + output_path + "'.");
    return 0;
}

int camel_optimize(int argc, char **argv) {
    std::string subcommand = "maskopt";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }
    int k = 0;
    std::ofstream output;
    std::ostream *of = &std::cout;
    std::string algorithm = "max-one";
    bool complements = true;
    int opt;
    int threads = 1;
    try {
        while ((opt = getopt(argc, argv, "k:t:o:huT:"))  != -1) {
            switch(opt) {
                case 'T':
                    threads = std::stoi(optarg);
                    break;
                case 'o':
                    output.open(optarg);
                    of = &output;
                    break;
                case  'k':
                    k = std::stoi(optarg);
                    break;
                case  't':
                    algorithm = optarg;
                    break;
                case  'u':
                    complements = false;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    algorithm = normalize_maskopt_algorithm(algorithm);
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    } else if (!set_threads(threads, "-T")) {
        return usage_subcommand(subcommand);
    }
    if (k < 32) {
        return kmercamel(kmer_dict64_t(), kmer64_t(0), path, k, 0, of, nullptr, complements, true, algorithm, false, false, 1);
    } else if (k < 64) {
        return kmercamel(kmer_dict128_t(), kmer128_t(0), path, k, 0, of, nullptr, complements, true, algorithm, false, false, 1);
    } else {
        return kmercamel(kmer_dict256_t(), kmer256_t(0), path, k, 0, of, nullptr, complements, true, algorithm, false, false, 1);
    }
}

int camel_lowerbound(int argc, char **argv) {
    std::string subcommand = "lowerbound";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }
    int k = 0;
    std::ostream *of = &std::cout;
    bool complements = true;
    bool assume_simplitigs = false;
    uint16_t min_frequency = 1;
    int opt;
    int threads = 1;
    try {
        while ((opt = getopt(argc, argv, "k:huxSz:t:"))  != -1) {
            switch(opt) {
                case 't':
                    threads = std::stoi(optarg);
                    break;
                case  'k':
                    k = std::stoi(optarg);
                    break;
                case 'u':
                    complements = false;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                case 'x':
                    std::cerr << "Warning: The parameter -x currently has no effect due to the improvement in the underlying algorithm." <<std::endl;
                    break;
                case 'S':
                    assume_simplitigs = true;
                    break;
                case 'z':
                    min_frequency = std::stoi(optarg);
                    break;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    } else if (min_frequency >= 256 || min_frequency < 1) {
        std::cerr << "Minimum frequency '-z' must be between 1 and 255." << std::endl;
        return usage_subcommand(subcommand);
    } else if (min_frequency != 1 && assume_simplitigs) {
        std::cerr << "Inputting simplitigs is not compatible with frequency filterring." << std::endl;
        return usage_subcommand(subcommand);
    } else if (!set_threads(threads)) {
        return usage_subcommand(subcommand);
    }
    if (k < 32) {
        return kmercamel(kmer_dict64_t(), kmer64_t(0), path, k, 0, of, nullptr, complements, false, "greedy", true, assume_simplitigs, min_frequency);
    } else if (k < 64) {
        return kmercamel(kmer_dict128_t(), kmer128_t(0), path, k, 0, of, nullptr, complements, false, "greedy", true, assume_simplitigs, min_frequency);
    } else {
        return kmercamel(kmer_dict256_t(), kmer256_t(0), path, k, 0, of, nullptr, complements, false, "greedy", true, assume_simplitigs, min_frequency);
    }
}

int camel_split_ms(int argc, char **argv) {
    std::string subcommand = "ms2mssep";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }

    bool mask_set = false;
    std::ofstream mask;
    std::ostream *maskf = &std::cout;

    bool superstring_set = false;
    std::ofstream superstring;
    std::ostream *superstringf = &std::cout;
    
    int opt;
    try {
        while ((opt = getopt(argc, argv, "m:s:h"))  != -1) {
            switch(opt) {
                case  'm':
                    if (mask_set) {
                        std::cerr << "Error: -m parameter provided multiple times" << std::endl;
                        return usage_subcommand(subcommand);
                    }
                    mask_set = true;
                    mask.open(optarg);
                    maskf = &mask;
                    break;
                case 's':
                    if (superstring_set) {
                        std::cerr << "Error: -s parameter provided multiple times" << std::endl;
                        return usage_subcommand(subcommand);
                    }
                    superstring.open(optarg);
                    superstringf = &superstring;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (!mask_set && !superstring_set) {
        std::cerr << "Cannot have both superstring and mask redirected to stdout." << std::endl;
        return usage_subcommand(subcommand);
    }
    WriteLog("Started splitting masked superstring '" + path + "'.");
    split_ms(*superstringf, *maskf, path);
    WriteLog("Finished masked superstring splitting.");
    return 0;    
}

int camel_join_ms(int argc, char **argv) {
    std::string subcommand = "mssep2ms";

    bool mask_set = false;
    std::ifstream mask;
    std::istream *maskf = &std::cin;

    bool superstring_set = false;
    std::ifstream superstring;
    std::istream *superstringf = &std::cin;

    std::ofstream output;
    std::ostream *of = &std::cout;
    
    
    int opt;
    try {
        while ((opt = getopt(argc, argv, "m:s:o:h"))  != -1) {
            switch(opt) {
                case  'm':
                    if (mask_set) {
                        std::cerr << "Error: -m parameter provided multiple times" << std::endl;
                        return usage_subcommand(subcommand);
                    }
                    mask_set = true;
                    mask.open(optarg);
                    maskf = &mask;
                    break;
                case 's':
                    if (superstring_set) {
                        std::cerr << "Error: -s parameter provided multiple times" << std::endl;
                        return usage_subcommand(subcommand);
                    }
                    superstring_set = true;
                    superstring.open(optarg);
                    superstringf = &superstring;
                    break;
                case 'o':
                    output.open(optarg);
                    of = &output;
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (!mask_set && !superstring_set) {
        std::cerr << "Cannot have both superstring and mask redirected from stdin." << std::endl;
        return usage_subcommand(subcommand);
    }
    WriteLog("Started masked superstring joining.");
    join_ms(*superstringf, *maskf, *of);
    WriteLog("Finished masked superstring joining.");
    return 0;    
}

int camel_ms_to_spss(int argc, char **argv) {
    std::string subcommand = "ms2spss";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }

    std::ofstream output;
    std::ostream *of = &std::cout;

    int k = 0;
    
    int opt;
    try {
        while ((opt = getopt(argc, argv, "o:k:h"))  != -1) {
            switch(opt) {
                case  'o':
                    output.open(optarg);
                    of = &output;
                    break;
                case 'k':
                    k = std::stoi(optarg);
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    }
    WriteLog("Started rSPSS computation from masked supertring '" + path + "'.");
    ms_to_spss(path, *of, k);
    WriteLog("Finished computing a rSPSS representing the same set.");
    return 0;
}

int camel_spss_to_ms(int argc, char **argv) {
    std::string subcommand = "spss2ms";
    std::string path;
    if (argc > 1 && std::string(argv[argc - 1]) != "-h") {
        path = argv[argc - 1];
        argc--;
    }

    std::ofstream output;
    std::ostream *of = &std::cout;

    int k = 0;
    
    int opt;
    try {
        while ((opt = getopt(argc, argv, "o:k:h"))  != -1) {
            switch(opt) {
                case  'o':
                    output.open(optarg);
                    of = &output;
                    break;
                case 'k':
                    k = std::stoi(optarg);
                    break;
                case 'h':
                    usage_subcommand(subcommand);
                    return 0;
                default:
                    return usage_subcommand(subcommand);
            }
        }
    } catch (std::invalid_argument&) {
        return usage_subcommand(subcommand);
    }
    if (path.empty()) {
        std::cerr << "Required positional parameter path to the file not set." << std::endl;
        return usage_subcommand(subcommand);
    }
    if (k == 0) {
        std::cerr << "Required parameter k not set." << std::endl;
        return usage_subcommand(subcommand);
    } else if (k < 0) {
        std::cerr << "k must be positive." << std::endl;
        return usage_subcommand(subcommand);
    }
    WriteLog("Started masked superstring computation corresponding to (r)SPSS '" + path + "'.");
    spss_to_ms(path, *of, k);
    WriteLog("Finished computing a masked superstring corresponding to the (r)SPSS.");
    return 0;
}

int run(int argc, char **argv) {
    if (argc == 1 || std::string(argv[1]) == "-h") {
        usage();
        return 0;
    } else if (std::string(argv[1]) == "compute") {
        return camel_compute(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "maskopt") {
        return camel_optimize(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "lowerbound") {
        return camel_lowerbound(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "mssep2ms") {
        return camel_join_ms(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "ms2mssep") {
        return camel_split_ms(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "ms2spss") {
        return camel_ms_to_spss(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "spss2ms") {
        return camel_spss_to_ms(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "bms") {
        return camel_bms(argc - 1, argv + 1);
    } else if (std::string(argv[1]) == "bms2unitigs") {
        return camel_bms_to_unitigs(argc - 1, argv + 1);
    } else {
        std::cerr << "Command '" << argv[1] << "' not recognized." << std::endl;
        return usage(); 
    }
}

int main(int argc, char **argv) {
    // The output is written in large blocks; there is no need to synchronize the C++ streams with stdio.
    std::ios_base::sync_with_stdio(false);
    try {
        return run(argc, argv);
    } catch (std::exception &e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
