#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using namespace chrono;

const string BASES = "ACGT";
using Index = unordered_map<string, vector<int>>; // K-mer별 reference 시작 위치

struct ReadSet {
    vector<string> reads;
    vector<int> starts; // 각 read를 뽑은 실제 시작 위치
};

enum MS { Mapped, Ambiguous, Unmapped }; // read 맵핑 상태

struct MR { // read 하나의 맵핑 결과
    MS status;
    int pos; // 유일하게 맵핑된 시작 위치
    int mis; // 허용 범위 내 최소 mismatch 수
};

struct CR { // 염기 투표로 만든 복구 서열과 위치별 기록
    string seq;
    vector<int> uncovered; // 표가 없는 위치
    vector<int> ties; // 최다 득표가 동률인 위치
};

struct RR { // 전체 복구 결과와 read별 맵핑 결과
    CR cons;
    vector<MR> maps;
    long long cand_cnt = 0; // read 전체를 비교한 후보 수
};

string generate_sequence(int N, unsigned int seed) {
    mt19937 gen(seed);
    uniform_int_distribution<int> dist(0, 3);
    string s;
    for (int i = 0; i < N; i++) {
        s += BASES[dist(gen)];
    }
    return s;
}

ReadSet generate_reads(const string& orig, int L, int C, unsigned int seed) {
    int N = orig.size();
    int M = (1LL * N * C + L - 1) / L;
    mt19937 gen(seed);
    uniform_int_distribution<int> dist(0, N - L);
    ReadSet rs;

    for (int i = 0; i < M; i++) {
        int p = dist(gen);
        rs.reads.push_back(orig.substr(p, L));
        rs.starts.push_back(p);
    }
    return rs;
}

string make_reference(const string& orig, double rate, unsigned int seed) {
    int N = orig.size();
    mt19937 gen(seed);
    uniform_int_distribution<int> dist(0, 2);
    string ref = orig;
    vector<int> pos(N);
    for (int i = 0; i < N; i++) {
        pos[i] = i;
    }
    shuffle(pos.begin(), pos.end(), gen);

    int cnt = round(N * rate);
    for (int i = 0; i < cnt; i++) {
        int p = pos[i];
        string s;
        for (char c : BASES) {
            if (c != orig[p]) {
                s += c;
            }
        }
        ref[p] = s[dist(gen)];
    }
    return ref;
}

Index build_index(const string& T, int k) {
    Index idx;
    if (k == 0) return idx;

    int N = T.size();
    for (int i = 0; i <= N - k; i++) {
        idx[T.substr(i, k)].push_back(i);
    }
    return idx;
}

vector<int> find_candidates(const string& P, int N, int D, int k, const Index& idx) {
    int L = P.size();
    vector<int> pos;

    if (k == 0) { // 모든 글자가 달라도 허용되면 전수 탐색
        for (int i = 0; i <= N - L; i++) {
            pos.push_back(i);
        }
        return pos;
    }

    // 겹치지 않는 seed D+1개 중 하나는 완전히 일치해야 함
    for (int i = 0; i <= D; i++) {
        int off = i * k;
        auto it = idx.find(P.substr(off, k));
        if (it == idx.end()) continue;

        for (int p : it->second) {
            int s = p - off; // seed 위치에서 read 시작 위치로 변환
            // read 안에서 인덱스 3에 있는 조각이 참조 서열의 인덱스 10에서 맞았다면, read 전체는 10 - 3 = 7에서 시작
            if (0 <= s && s <= N - L) {
                pos.push_back(s);
            }
        }
    }

    sort(pos.begin(), pos.end());
    pos.erase(unique(pos.begin(), pos.end()), pos.end());
    return pos;
}

int count_mismatches(const string& T, const string& P, int pos) {
    int L = P.size();
    int mis = 0;
    for (int i = 0; i < L; i++) {
        if (P[i] != T[pos + i]) {
            mis++;
        }
    }
    return mis;
}

MR map_read(const string& T, const string& P, int D, const vector<int>& pos) {
    int best_mis = D + 1, best_pos = 0;
    int best_cnt = 0; // 최소 mismatch를 기록한 후보 수

    for (int p : pos) {
        int mis = count_mismatches(T, P, p);
        if (mis > D) continue;

        if (mis < best_mis) { // 새 최솟값 발견
            best_mis = mis;
            best_pos = p;
            best_cnt = 1;
        } else if (mis == best_mis) {
            best_cnt++; // 동률이면 최솟값을 기록한 후보 수++
        }
    }

    if (best_cnt == 0) return {Unmapped, 0, 0}; // 제대로 된 후보가 하나도 없음
    if (best_cnt == 1) return {Mapped, best_pos, best_mis};
    return {Ambiguous, 0, best_mis}; // 최소 불일치 수 후보가 두 개 이상..
}

void add_votes(vector<array<int, 4>>& votes, const string& P, int pos) {
    int L = P.size();
    for (int i = 0; i < L; i++) {
        int b = BASES.find(P[i]); // A->0, C->1, G->2, T->3
        votes[pos + i][b]++; // 참조 서열의 pos + i 위치에서, 해당 염기 b의 표++
    }
}

CR build_consensus(const string& ref, const vector<array<int, 4>>& votes) {
    int N = ref.size();
    CR rs;
    rs.seq = ref;

    for (int i = 0; i < N; i++) {
        int best = 0, cnt = 0;
        bool tie = false;
        for (int j = 0; j < 4; j++) {
            if (votes[i][j] > cnt) {
                cnt = votes[i][j];
                best = j;
                tie = false;
            } else if (votes[i][j] == cnt) {
                tie = true;
            }
        }

        if (cnt == 0) {
            rs.uncovered.push_back(i);
        } else if (tie) {
            rs.ties.push_back(i);
        } else {
            rs.seq[i] = BASES[best];
        }
    }
    return rs;
}

RR reconstruct(const string& ref, const vector<string>& reads, int D, int k, const Index& idx) {
    int N = ref.size();
    vector<array<int, 4>> votes(N, {0, 0, 0, 0});
    RR rs;

    for (const string& s : reads) {
        vector<int> pos = find_candidates(s, N, D, k, idx);
        rs.cand_cnt += pos.size();
        MR v = map_read(ref, s, D, pos);
        rs.maps.push_back(v);
        if (v.status == Mapped) {
            add_votes(votes, s, v.pos);
        }
    }
    rs.cons = build_consensus(ref, votes);
    return rs;
}

void print_positions(ostream& out, const string& s, const vector<int>& pos) {
    out << s;
    if (pos.empty()) out << " -";
    for (int p : pos) {
        out << ' ' << p;
    }
    out << '\n';
}

void save_mapping(ofstream& fout, const RR& rs) {
    fout << "sequence " << rs.cons.seq << '\n';
    fout << "read status start mismatches\n";
    int M = rs.maps.size();
    for (int i = 0; i < M; i++) {
        const MR& v = rs.maps[i];
        fout << i << ' ';
        if (v.status == Mapped) {
            fout << "mapped " << v.pos << ' ' << v.mis << '\n';
        } else if (v.status == Ambiguous) {
            fout << "ambiguous - " << v.mis << '\n';
        } else {
            fout << "unmapped - -\n";
        }
    }
}

void print_metrics(ostream& out, const RR& rs, const string& orig,
                   const string& ref, const vector<int>& starts) {
    int M = rs.maps.size(), N = orig.size();
    int mapped = 0, amb = 0, unmapped = 0, correct = 0;
    for (int i = 0; i < M; i++) {
        const MR& v = rs.maps[i];
        if (v.status == Mapped) {
            mapped++;
            if (v.pos == starts[i]) correct++;
        } else if (v.status == Ambiguous) {
            amb++;
        } else {
            unmapped++;
        }
    }

    int match = 0, mut = 0, rec = 0, false_chg = 0;
    for (int i = 0; i < N; i++) {
        bool same = rs.cons.seq[i] == orig[i];
        if (same) match++;

        if (ref[i] != orig[i]) {
            mut++;
            if (same) rec++;
        } else if (!same) {
            false_chg++;
        }
    }

    out << "mapped " << mapped << " ambiguous " << amb << " unmapped " << unmapped << '\n';
    out << "correct_starts " << correct << '/' << mapped << '\n';
    out << "sequence_match_pct " << 100.0 * match / N << '\n';
    out << "mutation_recovery_pct ";
    if (mut == 0) {
        out << "N/A\n";
    } else {
        out << 100.0 * rec / mut << " (" << rec << '/' << mut << ")\n";
    }
    out << "false_changes " << false_chg << '\n';
}

int main() {
    int N, L, C, D;
    cerr << "N L C D 순서로 입력하세요.\n";
    if (!(cin >> N >> L >> C >> D) || L < 1 || L > N || C < 1 || D < 0 || D > L) {
        cerr << "입력 범위는 1 <= L <= N, C >= 1, 0 <= D <= L입니다.\n";
        return 1;
    }

    const unsigned int seq_seed = 17, read_seed = 42, ref_seed = 31;
    const double rates[] = {0.0, 0.01, 0.1, 0.2, 0.3};

    string orig = generate_sequence(N, seq_seed);
    ReadSet data = generate_reads(orig, L, C, read_seed);
    int k = L / (D + 1);

    ofstream summary("index_summary_result.txt");
    if (!summary) {
        cerr << "index_summary_result.txt 파일을 열 수 없음.\n";
        return 1;
    }
    summary << "N=" << N << " L=" << L << " C=" << C << " D=" << D << "\n\n";

    int i = 1;
    for (double rate : rates) {
        string name = "index_mapping_result_" + to_string(i) + ".txt";
        ofstream fout(name);
        if (!fout) {
            cerr << name << " 파일을 열 수 없음.\n";
            return 1;
        }
        i++;

        string ref = make_reference(orig, rate, ref_seed);
        auto t0 = steady_clock::now();
        Index idx = build_index(ref, k);
        auto t1 = steady_clock::now();
        RR rs = reconstruct(ref, data.reads, D, k, idx);
        auto t2 = steady_clock::now();

        fout << "mutation_rate_pct " << rate * 100 << '\n';
        save_mapping(fout, rs);

        ostringstream out;
        print_positions(out, "uncovered", rs.cons.uncovered);
        print_positions(out, "consensus_ties", rs.cons.ties);
        print_metrics(out, rs, orig, ref, data.starts);
        out << "candidates " << rs.cand_cnt << '\n';
        out << "index_us " << duration_cast<microseconds>(t1 - t0).count() << '\n';
        out << "reconstruct_us " << duration_cast<microseconds>(t2 - t1).count() << '\n';
        out << "time_us " << duration_cast<microseconds>(t2 - t0).count() << "\n\n";

        string s = out.str();
        cout << s;
        summary << "mutation_rate " << rate * 100 << "%\n";
        summary << s;
    }
    return 0;
}
