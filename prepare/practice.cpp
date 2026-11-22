#include <iostream>
#include <chrono>
#include <fstream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using namespace chrono;

class SequenceGenerator {
    mt19937 gen;
    uniform_int_distribution<int> dist;
public:
    SequenceGenerator() : gen(random_device{}()), dist(0, 3) {}
    char get_random() {
        int v = dist(gen);
        switch (v) {
        case 0: return 'A';
        case 1: return 'T';
        case 2: return 'G';
        case 3: return 'C';
        }
        return '?';
    }
    string generate_sequence(int length) {
        string rs = "";
        for (int i = 0; i < length; i++) rs += get_random();
        return rs;
    }
    string generate_file(string index, int length) {
        string file_name = "sequence_output_" + index + ".txt";
        ofstream fout(file_name);
        string rs = generate_sequence(length);
        fout << rs;
        fout.close();
        cout << file_name << " 생성 완료" << endl;
        return rs;
    }
};

class ReadGenerator {
    mt19937 gen;
public:
    ReadGenerator(int seed) : gen(seed) {}
    vector<string> generate_average(const string& sequence, int L, int C) {
        vector<string> reads;
        int n = (sequence.size() * C + L - 1) / L;
        uniform_int_distribution<int> dist(0, sequence.size() - L);
        for (int i = 0; i < n; i++) {
            int s = dist(gen);
            reads.push_back(sequence.substr(s, L));
        }
        return reads;
    }
};

vector<int> brute_force(const string& T, const string& P) {
    vector<int> result;
    for (int i = 0; i <= T.size() - P.size(); i++) {
        int j;
        for (j = 0; j < P.size(); j++)
            if (P[j] != T[i + j]) break;
        if (j == P.size()) result.push_back(i);
    }
    return result;
}

vector<int> make_SP(const string& P) {
    vector<int> SP(P.size(), 0);
    int k = 0;
    for (int i = 1; i < P.size(); i++) {
        while (k > 0 && P[k] != P[i]) k = SP[k - 1];
        if (P[k] == P[i]) k++;
        SP[i] = k;
    }
    return SP;
}

vector<int> KMP(const string& text, const string& pattern) {
    vector<int> result;
    int n = text.size(), m = pattern.size();
    vector<int> lps = make_SP(pattern);
    int j = 0;
    for (int i = 0; i < n; i++) {
        while (j > 0 && text[i] != pattern[j]) j = lps[j - 1];
        if (text[i] == pattern[j]) j++;
        if (j == m) {
            result.push_back(i - m + 1);
            j = lps[j - 1];
        }
    }
    return result;
}

vector<int> rabin_karp(const string& T, const string& P) {
    vector<int> result;
    int n = T.size(), m = P.size();
    int d = 256, q = 1000003;
    int D = 1;
    for (int i = 0; i < m - 1; i++) D = (D * d) % q;
    int h = 0, t = 0;
    for (int i = 0; i < m; i++) {
        h = (d * h + P[i]) % q;
        t = (d * t + T[i]) % q;
    }
    for (int s = 0; s <= n - m; s++) {
        if (h == t) {
            int i;
            for (i = 0; i < m; i++)
                if (P[i] != T[s + i]) break;
            if (i == m) result.push_back(s);
        }
        if (s < n - m)
            t = (d * (t - T[s] * D % q + q) + T[s + m]) % q;
    }
    return result;
}

void saveResults(const string& filename, const vector<vector<int>>& results) {
    ofstream fout(filename);
    if (!fout) {
        cout << "error";
        return;
    }
    for (int i = 0; i < results.size(); i++) {
        fout << "read " << i << ":" << endl;
        for (int p : results[i])
            fout << "패턴이 텍스트의 " << p << "번째부터 나타남" << endl;
    }
}

vector<vector<int>> search_reads(const string& T, const vector<string>& reads, vector<int> (*search)(const string&, const string&)) {
    vector<vector<int>> result;
    for (string read : reads) result.push_back(search(T, read));
    return result;
}

int main(void) {
    SequenceGenerator g;
    string sequence = g.generate_file("만", 10000);
    g.generate_file("십만", 100000);
    g.generate_file("백만", 1000000);
    g.generate_file("천만", 10000000);

    ReadGenerator rg(42);
    int L[] = {15, 30, 45};
    ofstream time_file("time_results.csv");
    time_file << "read_length,read_count,brute_total(us),brute_average(us),KMP_total(us),KMP_average(us),rabin_karp_total(us),rabin_karp_average(us)" << endl;
    for (int l : L) {
        cout<<endl;
        vector<string> reads = rg.generate_average(sequence, l, 5);
        string read_file_name = "reads_" + to_string(l) + ".txt";
        ofstream read_file(read_file_name);
        for (string read : reads) read_file << read << endl;
        cout << l << " 길이 read 추출 완료" << endl;

        auto start = high_resolution_clock::now();
        vector<vector<int>> brute_result = search_reads(sequence, reads, brute_force);
        auto end = high_resolution_clock::now();
        long long brute_time = duration_cast<microseconds>(end - start).count();

        string file_name = "brute_force_" + to_string(l) + ".txt";
        saveResults(file_name, brute_result);
        cout << "Brute Force 결과 파일 생성 완료: " << file_name << endl;

        start = high_resolution_clock::now();
        vector<vector<int>> kmp_result = search_reads(sequence, reads, KMP);
        end = high_resolution_clock::now();
        long long kmp_time = duration_cast<microseconds>(end - start).count();

        file_name = "KMP_" + to_string(l) + ".txt";
        saveResults(file_name, kmp_result);
        cout << "KMP 결과 파일 생성 완료: " << file_name << endl;

        start = high_resolution_clock::now();
        vector<vector<int>> rk_result = search_reads(sequence, reads, rabin_karp);
        end = high_resolution_clock::now();
        long long rk_time = duration_cast<microseconds>(end - start).count();

        file_name = "rabin_karp_" + to_string(l) + ".txt";
        saveResults(file_name, rk_result);
        cout << "Rabin-Karp 결과 파일 생성 완료: " << file_name << endl;

        time_file << l << "," << reads.size() << ","
                  << brute_time << "," << (double)brute_time / reads.size() << ","
                  << kmp_time << "," << (double)kmp_time / reads.size() << ","
                  << rk_time << "," << (double)rk_time / reads.size() << endl;
        cout << "시간 결과 저장 완료" << endl;
    }
}
