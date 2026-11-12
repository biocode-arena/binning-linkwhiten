#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

using namespace std;
constexpr int D = 136;
using Profile = array<float, D>;
array<int, 256> canonical;
array<int, 256> dna;

void initialize_alphabet() {
    dna.fill(-1);
    dna['A'] = dna['a'] = 0;
    dna['C'] = dna['c'] = 1;
    dna['G'] = dna['g'] = 2;
    dna['T'] = dna['t'] = 3;
    int index = 0;
    for (int word = 0; word < 256; ++word) {
        int x = word, reverse = 0;
        for (int j = 0; j < 4; ++j) {
            reverse = (reverse << 2) | (3 - (x & 3));
            x >>= 2;
        }
        if (word <= reverse) canonical[word] = canonical[reverse] = index++;
    }
}

Profile profile(const string &sequence, size_t begin, size_t end) {
    // Integer counts remain exact on long eukaryotic chromosomes.
    array<uint64_t, D> counts{};
    uint64_t total = 0;
    int word = 0, valid = 0;
    for (size_t j = begin; j < end; ++j) {
        int base = dna[static_cast<unsigned char>(sequence[j])];
        if (base < 0) {
            word = valid = 0;
            continue;
        }
        word = ((word << 2) | base) & 255;
        if (valid < 4) ++valid;
        if (valid == 4) {
            ++counts[canonical[word]];
            ++total;
        }
    }
    Profile result{};
    if (total) {
        for (int j = 0; j < D; ++j) result[j] = static_cast<double>(counts[j]) / total;
    }
    return result;
}

struct Record { string name, sequence; };

int main(int argc, char **argv) {
    if (argc != 4) {
        cerr << "Usage: features contigs.fna output_prefix threads\n";
        return 2;
    }
    initialize_alphabet();
    ifstream input(argv[1]);
    ofstream names(string(argv[2]) + ".names");
    ofstream features(string(argv[2]) + ".bin", ios::binary);
    ofstream chunks(string(argv[2]) + ".chunks", ios::binary);
    if (!input || !names || !features || !chunks) {
        cerr << "Unable to open FASTA or temporary feature files\n";
        return 1;
    }
    omp_set_num_threads(max(1, atoi(argv[3])));
    vector<Record> batch;
    size_t bytes = 0, first_index = 0;
    string line, name, sequence;

    auto flush = [&]() {
        if (batch.empty()) return;
        vector<Profile> full(batch.size());
        vector<vector<Profile>> parts(batch.size());
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < batch.size(); ++i) {
            const auto &s = batch[i].sequence;
            full[i] = profile(s, 0, s.size());
            if (s.size() >= 3000) {
                int n = s.size() >= 20000 ? min(20, static_cast<int>(s.size() / 10000)) : 2;
                for (int j = 0; j < n; ++j) {
                    parts[i].push_back(profile(s, size_t(j) * s.size() / n,
                                              size_t(j + 1) * s.size() / n));
                }
            }
        }
        // Emit in input order, independently of OpenMP scheduling.
        for (size_t i = 0; i < batch.size(); ++i) {
            names << batch[i].name << '\t' << batch[i].sequence.size() << '\n';
            features.write(reinterpret_cast<const char *>(full[i].data()), D * sizeof(float));
            for (const auto &part : parts[i]) {
                uint32_t index = first_index + i;
                uint32_t length = batch[i].sequence.size() / parts[i].size();
                chunks.write(reinterpret_cast<const char *>(&index), 4);
                chunks.write(reinterpret_cast<const char *>(&length), 4);
                chunks.write(reinterpret_cast<const char *>(part.data()), D * sizeof(float));
            }
        }
        first_index += batch.size();
        batch.clear();
        bytes = 0;
    };
    auto add = [&]() {
        if (name.empty()) return;
        bytes += sequence.size();
        batch.push_back({move(name), move(sequence)});
        name.clear();
        sequence.clear();
        if (bytes >= 64000000) flush();
    };
    while (getline(input, line)) {
        if (!line.empty() && line[0] == '>') {
            add();
            name = line.substr(1);
            auto separator = name.find_first_of(" \t\r");
            if (separator != string::npos) name.resize(separator);
        } else {
            size_t begin = 0, end = line.size();
            while (begin < end && isspace(static_cast<unsigned char>(line[begin]))) ++begin;
            while (end > begin && isspace(static_cast<unsigned char>(line[end - 1]))) --end;
            sequence.append(line, begin, end - begin);
        }
    }
    add();
    flush();
    return 0;
}
