#include <iostream>
#include <vector>
#include <string>
using namespace std;

vector<int> make_SP(const string &P){
    vector<int> SP(P.size(),0);
    int k=0;
    for(int i=1;i<P.size();i++){
        while(k>0 && P[k]!=P[i]) k=SP[k-1];
        if(P[k]==P[i]) k++;
        SP[i]=k;
    }
    return SP;
}

vector<int> KMP(const string& text, const string& pattern) {
    int n = text.size();
    int m = pattern.size();

    vector<int> result;
    if (m == 0) return result;

    vector<int> lps = make_SP(pattern);

    int j = 0;
    for (int i = 0; i < n; i++) {
        while (j > 0 && text[i] != pattern[j]) {
            j = lps[j - 1];
        }

        if (text[i] == pattern[j]) {
            j++;
        }

        if (j == m) {
            result.push_back(i - m + 1);
            j = lps[j - 1];
        }
    }

    return result;
}