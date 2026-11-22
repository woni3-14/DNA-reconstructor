#include <iostream>
#include <string>
using namespace std;

void rabin_karp(const string& T, const string& P, int d, int q){
    int n = T.size(), m = P.size();
    if(m > n || m == 0) return;

    int D = 1;
    for(int i = 0; i < m-1; i++)
        D = (D*d) % q;

    int h = 0, t = 0;
    for(int i = 0; i < m; i++){
        h = (d*h + P[i]) % q;
        t = (d*t + T[i]) % q;
    }

    for(int s = 0; s <= n-m; s++){
        if(h == t){
            int i;
            for(i = 0; i < m; i++)
                if(P[i] != T[s+i]) break;
            if(i == m)
                cout << "패턴이 위치 " << s << "에서 발생" << endl;
        }
        if(s < n-m)
            t = (d*(t - T[s]*D % q + q) + T[s+m]) % q;
    }
}

int main(){
    string text="987431234701938794802812", pattern="1234";
    rabin_karp(text,pattern,10,13);
}