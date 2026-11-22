#include <iostream>
#include <string>
using namespace std;

void brute_force(string T,string P){
    for(int i=0;i<=T.size()-P.size();i++){
        int j;
        for(j=0;j<P.size();j++)
            if(P[j]!=T[i+j]) break;
        if(j==P.size()) cout<<"패턴이 텍스트의 "<<i<<"번째부터 나타남"<<endl;
    }
}

int main(){
    string text="abacabababcabababbacaac", pattern="abababca";
    brute_force(text,pattern);
}