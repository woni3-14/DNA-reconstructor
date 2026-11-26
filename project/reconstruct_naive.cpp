#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using namespace chrono;

const string BASES = "ACGT";

struct ReadSet {
    vector<string> reads;
    vector<size_t> true_starts;
};

enum MappingStatus { Mapped, Ambiguous, Unmapped };

struct MappingResult {
    MappingStatus status;
    size_t start;
    size_t mismatches;
};

struct ConsensusResult {
    string sequence;
    vector<size_t> uncovered;
    vector<size_t> consensus_ties;
};

struct ReconstructionResult {
    ConsensusResult consensus;
    vector<MappingResult> mappings;
};

string generate_sequence(size_t length, unsigned int seed) {
    mt19937 gen(seed);
    uniform_int_distribution<int> pick_base(0, 3);
    string sequence;
    for (size_t i = 0; i < length; i++) {
        sequence += BASES[pick_base(gen)];
    }
    return sequence;
}

ReadSet generate_reads(const string& original, size_t L, size_t C, unsigned int seed) {
    mt19937 gen(seed);
    uniform_int_distribution<size_t> pick_start(0, original.size() - L);
    size_t read_count = (original.size() * C + L - 1) / L;
    ReadSet result;

    for (size_t i = 0; i < read_count; i++) {
        size_t start = pick_start(gen);
        result.reads.push_back(original.substr(start, L));
        result.true_starts.push_back(start);
    }
    return result;
}

string make_reference(const string& original, double mutation_rate, unsigned int seed) {
    mt19937 gen(seed);
    uniform_int_distribution<int> pick_base(0, 2);
    string reference = original;
    vector<size_t> positions(original.size());
    for (size_t i = 0; i < positions.size(); i++) {
        positions[i] = i;
    }
    shuffle(positions.begin(), positions.end(), gen);

    size_t count = static_cast<size_t>(round(original.size() * mutation_rate));
    for (size_t i = 0; i < count; i++) {
        size_t pos = positions[i];
        string choices;
        for (char base : BASES) {
            if (base != original[pos]) {
                choices += base;
            }
        }
        reference[pos] = choices[pick_base(gen)];
    }
    return reference;
}

size_t count_mismatches(const string& reference, const string& read, size_t start) {
    size_t mismatches = 0;
    for (size_t j = 0; j < read.size(); j++) {
        if (read[j] != reference[start + j]) {
            mismatches++;
        }
    }
    return mismatches;
}

MappingResult map_read(const string& reference, const string& read, size_t D) {
    size_t best_mismatches = D + 1;
    size_t best_start = 0;
    size_t best_count = 0;

    for (size_t start = 0; start <= reference.size() - read.size(); start++) {
        size_t mismatches = count_mismatches(reference, read, start);
        if (mismatches > D) continue;

        if (mismatches < best_mismatches) {
            best_mismatches = mismatches;
            best_start = start;
            best_count = 1;
        } else if (mismatches == best_mismatches) {
            best_count++;
        }
    }

    if (best_count == 0) return {Unmapped, 0, 0};
    if (best_count == 1) return {Mapped, best_start, best_mismatches};
    return {Ambiguous, 0, best_mismatches};
}

void add_votes(vector<array<size_t, 4>>& votes, const string& read, size_t start) {
    for (size_t j = 0; j < read.size(); j++) {
        size_t base = BASES.find(read[j]);
        votes[start + j][base]++;
    }
}

ConsensusResult build_consensus(const string& reference, const vector<array<size_t, 4>>& votes) {
    ConsensusResult result;
    result.sequence = reference;

    for (size_t i = 0; i < reference.size(); i++) {
        size_t best_base = 0;
        size_t most_votes = 0;
        bool tied = false;
        for (size_t base = 0; base < BASES.size(); base++) {
            if (votes[i][base] > most_votes) {
                most_votes = votes[i][base];
                best_base = base;
                tied = false;
            } else if (votes[i][base] == most_votes) {
                tied = true;
            }
        }

        if (most_votes == 0) {
            result.uncovered.push_back(i);
        } else if (tied) {
            result.consensus_ties.push_back(i);
        } else {
            result.sequence[i] = BASES[best_base];
        }
    }
    return result;
}

ReconstructionResult reconstruct(const string& reference, const vector<string>& reads, size_t D) {
    vector<array<size_t, 4>> votes(reference.size(), {0, 0, 0, 0});
    ReconstructionResult result;

    for (const string& read : reads) {
        MappingResult mapping = map_read(reference, read, D);
        result.mappings.push_back(mapping);
        if (mapping.status == Mapped) {
            add_votes(votes, read, mapping.start);
        }
    }
    result.consensus = build_consensus(reference, votes);
    return result;
}

void print_positions(const string& label, const vector<size_t>& positions) {
    cout << label;
    if (positions.empty()) cout << " -";
    for (size_t pos : positions) {
        cout << ' ' << pos;
    }
    cout << '\n';
}

void print_result(const ReconstructionResult& result) {
    cout << "sequence " << result.consensus.sequence << '\n';
    cout << "read status start mismatches\n";
    for (size_t i = 0; i < result.mappings.size(); i++) {
        const MappingResult& mapping = result.mappings[i];
        cout << i << ' ';
        if (mapping.status == Mapped) {
            cout << "mapped " << mapping.start << ' ' << mapping.mismatches << '\n';
        } else if (mapping.status == Ambiguous) {
            cout << "ambiguous - " << mapping.mismatches << '\n';
        } else {
            cout << "unmapped - -\n";
        }
    }
    print_positions("uncovered", result.consensus.uncovered);
    print_positions("consensus_ties", result.consensus.consensus_ties);
}

void print_metrics(const ReconstructionResult& result, const string& original,
                   const string& reference, const vector<size_t>& true_starts) {
    size_t mapped = 0, ambiguous = 0, unmapped = 0, correct_starts = 0;
    for (size_t i = 0; i < result.mappings.size(); i++) {
        const MappingResult& mapping = result.mappings[i];
        if (mapping.status == Mapped) {
            mapped++;
            if (mapping.start == true_starts[i]) correct_starts++;
        } else if (mapping.status == Ambiguous) {
            ambiguous++;
        } else {
            unmapped++;
        }
    }

    size_t matches = 0, mutations = 0, recovered = 0, false_changes = 0;
    for (size_t i = 0; i < original.size(); i++) {
        bool matches_original = result.consensus.sequence[i] == original[i];
        if (matches_original) matches++;

        if (reference[i] != original[i]) {
            mutations++;
            if (matches_original) recovered++;
        } else if (!matches_original) {
            false_changes++;
        }
    }

    cout << "mapped " << mapped << " ambiguous " << ambiguous << " unmapped " << unmapped << '\n';
    cout << "correct_starts " << correct_starts << '/' << mapped << '\n';
    cout << "sequence_match_pct " << 100.0 * matches / original.size() << '\n';
    cout << "mutation_recovery_pct ";
    if (mutations == 0) {
        cout << "N/A\n";
    } else {
        cout << 100.0 * recovered / mutations << " (" << recovered << '/' << mutations << ")\n";
    }
    cout << "false_changes " << false_changes << '\n';
}

int main() {
    const size_t N = 1000, L = 30, C = 6, D = 2;
    const unsigned int sequence_seed = 17, read_seed = 42, reference_seed = 31;
    const double mutation_rates[] = {0.0, 0.01, 0.03, 0.05};

    string original = generate_sequence(N, sequence_seed);
    ReadSet data = generate_reads(original, L, C, read_seed);

    for (double rate : mutation_rates) {
        string reference = make_reference(original, rate, reference_seed);
        auto start = steady_clock::now();
        ReconstructionResult result = reconstruct(reference, data.reads, D);
        auto elapsed = duration_cast<microseconds>(steady_clock::now() - start);

        cout << "\nmutation_rate_pct " << rate * 100 << '\n';
        print_result(result);
        print_metrics(result, original, reference, data.true_starts);
        cout << "candidates " << data.reads.size() * (N - L + 1) << '\n';
        cout << "time_us " << elapsed.count() << '\n';
    }
    return 0;
}
