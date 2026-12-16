#pragma once

#include "parser.h"
#include "output_buffer.h"
#include <iostream>

inline bool is_upper(char c) {
    return c <= 'Z';
}

inline char to_upper(char c) {
    constexpr int alphabet_shift = 'a' - 'A';
    bool upper = is_upper(c);
    return upper ? c : c - alphabet_shift;
}

// The outputs of the conversions are written in blocks, which is much faster than writing the characters one by one.

void split_ms(std::ostream &superstring, std::ostream &mask, std::string path) {
    gzFile fp = OpenFile(path);
    kseq_t *seq = kseq_init(fp);

    int64_t l = kseq_read(seq);

    {
        OutputBuffer superstring_out(superstring), mask_out(mask);
        constexpr int64_t BLOCK = 1 << 16;
        for (int64_t begin = 0; begin < l; begin += BLOCK) {
            const int64_t count = std::min(BLOCK, l - begin);
            const char *in = seq->seq.s + begin;
            char *superstring_place = superstring_out.reserve(count), *mask_place = mask_out.reserve(count);
            for (int64_t i = 0; i < count; ++i) {
                mask_place[i] = is_upper(in[i]) ? '1' : '0';
                superstring_place[i] = to_upper(in[i]);
            }
        }
        mask_out.put('\n');
        superstring_out.put('\n');
    }
    mask.flush();
    superstring.flush();

    kseq_destroy(seq);
    gzclose(fp);
}

void join_ms(std::istream &superstringf, std::istream &maskf, std::ostream &of) {
    std::string superstring, mask;
    superstringf >> superstring;
    maskf >> mask;
    of << ">superstring" << std::endl;
    {
        OutputBuffer out(of);
        constexpr size_t BLOCK = 1 << 16;
        for (size_t begin = 0; begin < superstring.length(); begin += BLOCK) {
            const size_t count = std::min(BLOCK, superstring.length() - begin);
            char *place = out.reserve(count);
            // (A mask which is too short is extended by zeros.)
            for (size_t i = 0; i < count; ++i) place[i] = Masked(superstring[begin + i], begin + i < mask.length() && mask[begin + i] == '1');
        }
        out.put('\n');
    }
    of.flush();
}

void ms_to_spss(std::string path, std::ostream &of, int k) {
    gzFile fp = OpenFile(path);
    kseq_t *seq = kseq_init(fp);

    int64_t l = kseq_read(seq);

    {
        OutputBuffer out(of);
        bool masked = false;
        size_t counter = 0;
        for (int64_t i = 0; i < l; ++i) {
            if (is_upper(seq->seq.s[i])) {
                if (!masked) {
                    const std::string header = ">" + std::to_string(counter++) + "\n";
                    std::memcpy(out.reserve(header.size()), header.data(), header.size());
                    // The whole run of upper-case characters at once.
                    int64_t end = i;
                    while (end < l && is_upper(seq->seq.s[end])) ++end;
                    std::memcpy(out.reserve(end - i), seq->seq.s + i, end - i);
                    i = end - 1;
                }
                masked = true;
            } else {
                if (!masked) continue;
                masked = false;
                const int64_t count = std::min<int64_t>(k - 1, l - i);
                char *place = out.reserve(count + 1);
                for (int64_t j = 0; j < count; ++j) place[j] = to_upper(seq->seq.s[i + j]);
                place[count] = '\n';
            }
        }
    }
    of.flush();

    kseq_destroy(seq);
    gzclose(fp);
}

void spss_to_ms(std::string path, std::ostream &of, int k) {
    gzFile fp = OpenFile(path);
    kseq_t *seq = kseq_init(fp);

    int64_t l = 0;

    of << ">superstring " << path << std::endl;

    {
        OutputBuffer out(of);
        while ((l = kseq_read(seq)) >= 0) {
            if (l < k) continue;
            char *place = out.reserve(l);
            for (int64_t i = 0; i < l; ++i) place[i] = Masked(seq->seq.s[i], i <= l - k);
        }
        out.put('\n');
    }
    of.flush();

    kseq_destroy(seq);
    gzclose(fp);
}

